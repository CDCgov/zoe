//! Serialization of [SAM](https://en.wikipedia.org/wiki/SAM_(file_format))
//! records into a [BAM](https://en.wikipedia.org/wiki/Binary_Alignment_Map)
//! stream.
//!
//! [`BamWriterConfig`] configures a streaming [`BamWriter`] that emits
//! BGZF-wrapped BAM records.

use crate::data::{
    bam::{
        EncodeBamFields, EncodedBamRecord, encode_record,
        error::{BamError, BamRecordError},
        header::BamHeaderInfo,
        writer::{bai::BaiWriter, bgzf::BgzfWriter},
    },
    err::ResultWithErrorContext,
};
use std::{
    fs::File,
    io::Write,
    path::{Path, PathBuf},
};

mod bai;
mod bgzf;

pub use bgzf::{BlockCompressor, NoCompression};

/// Streaming writer for BAM records backed by a BGZF output stream.
///
/// Compression is controlled by the type parameter `C`, which implements
/// [`BlockCompressor`]. By default this type is [`NoCompression`], which always
/// writes stored-DEFLATE BGZF blocks. Downstream crates can provide their own
/// compression backend by implementing [`BlockCompressor`] and passing it to
/// [`with_compressor`].
///
/// Start [`BamWriter`] configuration with [`configure`], then optionally call:
///
/// - [`with_compressor`]: replace the default compression strategy with a
///   caller-provided one.
/// - [`with_bai`]: enable a companion BAI index at a caller-provided path. With
///   BAI enabled, records must be in coordinate order.
///
/// Then call [`open_path`] to create or truncate a BAM file, or [`open_writer`]
/// to wrap an existing [`Write`] output destination. Both open methods
/// serialize the configured header and creates the writer. Choose one of two
/// record-writing workflows:
///
/// - **Encode and write directly:** call [`write_record`] for each SAM record.
///   The writer uses the header passed to [`configure`] to encode the record.
/// - **Encode separately, then write:** call [`encode_record`] for each record,
///   then pass each [`EncodedBamRecord`] to [`write_encoded_record`]. The
///   encoding header and the header passed to [`configure`] must be the same.
///   This separation lets callers encode records independently, such as with
///   multiple encoding threads, before writing them through a single writer.
///
/// The BAM header is written by [`open_path`] or [`open_writer`] when the
/// writer is created. With BAI enabled, records must be in coordinate order.
///
/// Calling [`finish`] is recommended because it is the only way to observe
/// errors from final BGZF block flushing, EOF marker writing, and optional BAI
/// index writing. Dropping the writer also attempts finalization, but any error
/// is ignored.
///
/// ## Restrictions Compared to SAM Format
///
/// The BAM writer is more restrictive than the SAM reader in several ways:
///
/// - **Header references**: `@SQ` lines must contain unique, NUL-free `SN`
///   values and positive signed-32-bit `LN` values. Other header lines are
///   preserved as text but are not parsed for record encoding.
/// - **QNAME**: Must match SAM/BAM's `[!-?A-~]{1,254}` rule.
/// - **RNAME**: Any value other than `*` must be declared in an `@SQ` header
///   line in the [`BamHeaderInfo`].
/// - **SEQ/QUAL/CIGAR consistency**: If SEQ is not missing, SEQ length must
///   match the query-consuming length of a non-empty CIGAR. QUAL must be
///   missing when SEQ is missing; otherwise QUAL may be missing or must match
///   SEQ length.
/// - **CIGAR operations**: CIGAR strings must parse into valid operations with
///   non-zero increments, and each operation's length cannot exceed 268,435,455
///   (BAM's 28-bit CIGAR length limit). Records with more than 65,535 encoded
///   CIGAR operations use BAM's long-CIGAR placeholder and a synthesized
///   `CG:B:I` auxiliary field. Input `CG` tags are reserved and rejected.
/// - **Auxiliary fields**: Optional fields must parse as SAM `A`, `i`, `f`,
///   `Z`, `H`, or `B` values. Strings (`Z` type) and hex data (`H` type) cannot
///   contain embedded NUL bytes. Integer values must fit BAM's signed or
///   unsigned 32-bit auxiliary encodings.
/// - **Flags**: Standard flag bits are preserved. Reserved bits are cleared.
/// - **Mate information**: A missing RNEXT (`None`, empty, or `*`) is encoded
///   as reference ID `-1`. `=` uses the current reference ID and requires an
///   available RNAME. Other names must be declared in an `@SQ` header line.
///   PNEXT must be in `0..=2^31-1` and is encoded as `-1` for `0` or as a
///   zero-based position otherwise. TLEN must be in `[-(2^31-1), 2^31-1]`.
///   Missing PNEXT and TLEN getters default to `0`. Mate fields are validated
///   independently, consistency with other records is not checked.
/// - **Sequence encoding**: `U` is encoded as `T`, and unrecognized sequence
///   symbols are encoded as `N`. The `U` to `T` mapping is an intentional *Zoe*
///   choice that deviates from the SAM/BAM spec.
/// - **Reference IDs**: Reference IDs must fit in BAM's signed 32-bit `refID`
///   fields.
/// - **Coordinates and indexing**: This writer uses classic BAI-compatible BAM
///   binning. For every mapped or placed-unmapped record, the reference
///   interval `[beg, end)` must lie within `[0, 2^29)`. See [Section
///   5](https://samtools.github.io/hts-specs/SAMv1.pdf).
///
/// ## Parameters
///
/// - `'a`: The lifetime of the borrowed [`BamHeaderInfo`] used for encoding
///   records.
/// - `W`: The underlying [`Write`] destination receiving the BAM bytes, by
///   default [`File`].
/// - `C`: The [`BlockCompressor`] implementation used to encode BGZF blocks, by
///   default [`NoCompression`].
///
/// [`configure`]: BamWriter::configure
/// [`open_path`]: BamWriterConfig::open_path
/// [`open_writer`]: BamWriterConfig::open_writer
/// [`with_compressor`]: BamWriterConfig::with_compressor
/// [`with_bai`]: BamWriterConfig::with_bai
/// [`write_record`]: BamWriter::write_record
/// [`encode_record`]: crate::data::records::bam::encode_record
/// [`write_encoded_record`]: BamWriter::write_encoded_record
/// [`finish`]: BamWriter::finish
pub struct BamWriter<'a, W: Write, C: BlockCompressor> {
    /// BAM header written and used for encoding.
    header: &'a BamHeaderInfo,
    /// BGZF output stream receiving BAM bytes.
    bgzf:   Option<BgzfWriter<W, C>>,
    /// Optional companion BAI index writer.
    bai:    Option<BaiWriter>,
}

impl BamWriter<'_, File, NoCompression> {
    /// Starts configuring a BAM writer with the given `header`.
    ///
    /// The returned builder uses [`NoCompression`] by default. Call
    /// [`with_compressor`] or [`with_bai`] before selecting an output with
    /// [`open_path`] or [`open_writer`].
    ///
    /// [`with_compressor`]: BamWriterConfig::with_compressor
    /// [`with_bai`]: BamWriterConfig::with_bai
    /// [`open_path`]: BamWriterConfig::open_path
    /// [`open_writer`]: BamWriterConfig::open_writer
    pub fn configure(header: &BamHeaderInfo) -> BamWriterConfig<'_> {
        BamWriterConfig {
            header,
            compressor: NoCompression,
            bai_path: None,
        }
    }
}

impl<W: Write, C: BlockCompressor> BamWriter<'_, W, C> {
    /// Encodes `record` and writes it to the BAM using the header passed to
    /// [`configure`]. If BAI indexing is enabled, records must be in coordinate
    /// order.
    ///
    /// ## Errors
    ///
    /// Returns an error if the record cannot be encoded, indexed records are
    /// out of order, the writer is finalized, or writing to the output fails.
    ///
    /// [`configure`]: BamWriter::configure
    pub fn write_record(&mut self, record: &impl EncodeBamFields) -> Result<(), BamError> {
        let encoded = encode_record(self.header, record)?;
        self.write_encoded_record(&encoded)
    }

    /// Writes one encoded BAM record.
    ///
    /// `record` must have been encoded using a [`BamHeaderInfo`] that is the
    /// same as this writer's. The header is serialized when [`open_path`] or
    /// [`open_writer`] creates the writer. If BAI indexing is enabled, records
    /// must be in coordinate order.
    ///
    /// ## Errors
    ///
    /// Returns an error if the indexed records are out of order, the writer is
    /// finalized, or writing to the output fails.
    ///
    /// [`configure`]: BamWriter::configure
    /// [`open_path`]: BamWriterConfig::open_path
    /// [`open_writer`]: BamWriterConfig::open_writer
    pub fn write_encoded_record(&mut self, record: &EncodedBamRecord) -> Result<(), BamError> {
        if self.bgzf.is_none() {
            return Err(BamError::WriterFinalized);
        }
        if let Some(bai) = self.bai.as_ref()
            && !bai.is_coordinate_ordered(record.metadata().ref_id, record.metadata().pos0)
        {
            return Err(BamError::record(Some(record.qname()), BamRecordError::UnsortedRecord));
        }

        // This uses take instead of as_mut to prevent double mutable borrow
        let mut bgzf = self.bgzf.take().ok_or(BamError::WriterFinalized)?;

        match self.bai.as_mut() {
            Some(bai) => {
                let chunk_beg = bgzf.virtual_offset().map_err(|source| BamError::Index { source })?;
                bgzf.write_all(record.as_bytes())?;
                let chunk_end = bgzf.virtual_offset().map_err(|source| BamError::Index { source })?;

                bai.add_record_to_index(
                    record.metadata().ref_id,
                    record.metadata().bin,
                    record.metadata().ref_interval.as_ref(),
                    record.metadata().is_unmapped,
                    (chunk_beg, chunk_end),
                );
                bai.update_last_coord(record.metadata().ref_id, record.metadata().pos0);
            }
            None => {
                bgzf.write_all(record.as_bytes())?;
            }
        }

        self.bgzf = Some(bgzf);

        Ok(())
    }

    /// Attempts to finalize the BAM stream and append the mandatory BGZF EOF
    /// marker.
    ///
    /// Once finalization starts, [`Drop`] will not retry it, even if this
    /// method returns an error.
    ///
    /// ## Errors
    ///
    /// Returns an error if the BGZF stream cannot be finalized or if the
    /// optional BAI index cannot be written.
    pub fn finish(mut self) -> Result<(), BamError> {
        let Some(bgzf) = self.bgzf.take() else {
            return Ok(());
        };

        bgzf.finish().map_err(BamError::from)?;

        if let Some(bai) = self.bai.take() {
            bai.write_index()?;
        }

        Ok(())
    }
}

impl<W: Write, C: BlockCompressor> Drop for BamWriter<'_, W, C> {
    /// Attempts to finalize the BGZF stream and write the BAI index, ignoring
    /// all errors.
    fn drop(&mut self) {
        let Some(bgzf) = self.bgzf.take() else {
            return;
        };

        if bgzf.finish().is_err() {
            return;
        }

        if let Some(bai) = self.bai.take() {
            let _ = bai.write_index();
        }
    }
}

/// A temporary configuration struct for creating a [`BamWriter`].
///
/// Construct this by passing the BAM header to [`BamWriter::configure`].
/// Optionally set a compressor or BAI path, then choose [`open_path`] or
/// [`open_writer`] to create the writer.
///
/// [`open_path`]: BamWriterConfig::open_path
/// [`open_writer`]: BamWriterConfig::open_writer
#[must_use]
pub struct BamWriterConfig<'a, C: BlockCompressor = NoCompression> {
    header:     &'a BamHeaderInfo,
    compressor: C,
    bai_path:   Option<PathBuf>,
}

impl<'a, C: BlockCompressor> BamWriterConfig<'a, C> {
    /// Creates the BAM writer for the given path, creating or truncating it.
    ///
    /// By default [`NoCompression`] is used, unless [`with_compressor`] was
    /// called. This method also creates the BAI index is a path was configured
    /// with [`with_bai`].
    ///
    /// ## Errors
    ///
    /// Returns an error if `bam_path` cannot be created for writing, the BAI
    /// path conflicts with `bam_path`, the BAI file cannot be created, or the
    /// header or BGZF stream cannot be written.
    ///
    /// [`with_compressor`]: BamWriterConfig::with_compressor
    /// [`with_bai`]: BamWriterConfig::with_bai
    pub fn open_path(self, bam_path: impl AsRef<Path>) -> std::io::Result<BamWriter<'a, File, C>> {
        let bam_path = bam_path.as_ref();

        if let Some(bai_path) = self.bai_path.as_deref()
            && bam_path == bai_path
        {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "BAI path must differ from BAM path",
            ));
        }

        let file = File::create(bam_path).with_path_context("Cannot create BAM file to write", bam_path)?;

        self.open_writer(file)
    }

    /// Creates the BAM writer for writing BAM data to `writer`.
    ///
    /// By default [`NoCompression`] is used, unless [`with_compressor`] was
    /// called. This method also creates the BAI index is a path was configured
    /// with [`with_bai`].
    ///
    /// ## Errors
    ///
    /// Returns an error if a BAI file cannot be created or the header or BGZF
    /// stream cannot be written.
    ///
    /// [`with_compressor`]: BamWriterConfig::with_compressor
    /// [`with_bai`]: BamWriterConfig::with_bai
    pub fn open_writer<W: Write>(self, writer: W) -> std::io::Result<BamWriter<'a, W, C>> {
        let mut bai = match self.bai_path {
            Some(path) => {
                let mut bai = BaiWriter::from_path(path)?;
                bai.initialize_index(self.header.ref_count());
                Some(bai)
            }
            None => None,
        };

        let mut bgzf = BgzfWriter::new(writer).with_compressor(self.compressor);
        self.header.write_to(&mut bgzf)?;

        Ok(BamWriter {
            header: self.header,
            bgzf:   Some(bgzf),
            bai:    bai.take(),
        })
    }

    /// Sets the compression strategy with `compressor`.
    pub fn with_compressor<D: BlockCompressor>(self, compressor: D) -> BamWriterConfig<'a, D> {
        BamWriterConfig {
            header: self.header,
            compressor,
            bai_path: self.bai_path,
        }
    }

    /// Enables BAI indexing at `bai_path`.
    ///
    /// The index file is created or truncated when [`open_path`] or
    /// [`open_writer`] creates the writer, and is written when [`finish`]
    /// finalizes the BAM stream.
    ///
    /// If used, records must be written in coordinate order to the
    /// [`BamWriter`].
    ///
    /// [`open_path`]: BamWriterConfig::open_path
    /// [`open_writer`]: BamWriterConfig::open_writer
    /// [`finish`]: BamWriter::finish
    pub fn with_bai(mut self, bai_path: impl AsRef<Path>) -> Self {
        self.bai_path = Some(bai_path.as_ref().to_path_buf());
        self
    }
}
