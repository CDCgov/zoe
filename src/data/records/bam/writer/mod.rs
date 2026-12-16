//! Serialize [SAM](https://en.wikipedia.org/wiki/SAM_(file_format)) records
//! into a [BAM](https://en.wikipedia.org/wiki/Binary_Alignment_Map) stream.
//!
//! The streaming writer [`BamWriter`] uses a BAM header to encode and write
//! records, and emits BGZF-wrapped BAM.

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
/// Construct with:
///
/// - [`from_path`]: create or truncate a BAM file at a filesystem path and use
///   the default stored-DEFLATE strategy.
/// - [`from_writer`]: wrap an existing [`Write`] output destination and use the
///   default stored-DEFLATE strategy.
///
/// then optionally call:
///
/// - [`with_compressor`]: replace the default compression strategy with a
///   caller-provided one.
/// - [`with_bai`]: enable a companion BAI index at a caller-provided path.
///
/// Construct the header before creating the writer, then choose one of two
/// record-writing workflows:
///
/// - **Encode and write directly:** call [`write_record`] for each SAM record.
///   The writer encodes each record using its header, then writes it.
/// - **Encode separately, then write:** call [`encode_record`] for each record,
///   then pass each [`EncodedBamRecord`] to [`write_encoded_record`]. The
///   encoding and writer headers must have the same reference dictionary. This
///   separation lets callers encode records independently, for example with
///   multiple encoding threads, before writing them through a single writer.
///
/// The BAM header is written lazily just before the first record, or during
/// [`finish`] if no records were written. With BAI enabled, records must be in
/// coordinate order. The writer checks their order but does not sort them.
///
/// Calling [`finish`] is recommended because it is the only way to observe
/// errors from final header writing, pending BGZF block flushing, EOF marker
/// writing, and optional BAI index writing. Dropping the writer also attempts
/// finalization, but any error is ignored.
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
/// - **Flags**: Unsupported, reserved, paired-template, and mate-dependent flag
///   bits are cleared. The preserved bits are `0x4`, `0x10`, `0x100`, `0x200`,
///   `0x400`, and `0x800`. A missing CIGAR sets the unmapped flag.
/// - **Mate information**: The `RNEXT`, `PNEXT`, and `TLEN` fields from the
///   input are *currently* ignored; BAM records are always written with `RNEXT
///   = -1`, `PNEXT = -1`, and `TLEN = 0`. In the future *Zoe* may implement
///   these fields in SAM/BAM.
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
/// [`from_path`]: BamWriter::from_path
/// [`from_writer`]: BamWriter::from_writer
/// [`with_compressor`]: BamWriter::with_compressor
/// [`with_bai`]: BamWriter::with_bai
/// [`write_record`]: BamWriter::write_record
/// [`encode_record`]: crate::data::records::bam::encode_record
/// [`write_encoded_record`]: BamWriter::write_encoded_record
/// [`finish`]: BamWriter::finish
pub struct BamWriter<'a, W: Write = File, C: BlockCompressor = NoCompression> {
    /// File path of the output BAM file.
    bam_path:    Option<PathBuf>,
    /// BGZF output stream receiving BAM bytes.
    bgzf:        Option<BgzfWriter<W, C>>,
    /// Accumulated header lines and parsed reference dictionary.
    header:      &'a BamHeaderInfo,
    /// Whether the BAM header has already been serialized to `bgzf`.
    header_done: bool,
    /// Optional companion BAI index writer.
    bai:         Option<BaiWriter>,
}

impl<'a> BamWriter<'a, File, NoCompression> {
    /// Creates a new BAM writer at `bam_path` using [`NoCompression`].
    ///
    /// The file is created or truncated immediately, while the BAM header is
    /// buffered until [`write_record`], [`write_encoded_record`], or
    /// [`finish`] is called.
    ///
    /// ## Errors
    ///
    /// Returns an error if `bam_path` cannot be created for writing.
    /// Compression uses the default stored-DEFLATE strategy.
    ///
    /// [`write_record`]: BamWriter::write_record
    /// [`write_encoded_record`]: BamWriter::write_encoded_record
    /// [`finish`]: BamWriter::finish
    pub fn from_path(bam_path: impl AsRef<Path>, header: &'a BamHeaderInfo) -> std::io::Result<Self> {
        let bam_path = bam_path.as_ref();
        let file = File::create(bam_path).with_path_context("Cannot create BAM file to write", bam_path)?;

        let mut bam_writer = Self::from_writer(file, header);
        bam_writer.bam_path = Some(bam_path.to_path_buf());
        Ok(bam_writer)
    }
}

impl<'a, W: Write> BamWriter<'a, W, NoCompression> {
    /// Wraps `writer` in a BAM writer using [`NoCompression`].
    ///
    /// The BAM header is buffered until [`write_record`],
    /// [`write_encoded_record`], or [`finish`] is called. Call
    /// [`with_compressor`] to replace the default stored-DEFLATE strategy
    /// before writing data.
    ///
    /// [`write_record`]: BamWriter::write_record
    /// [`write_encoded_record`]: BamWriter::write_encoded_record
    /// [`finish`]: BamWriter::finish
    /// [`with_compressor`]: BamWriter::with_compressor
    pub fn from_writer(writer: W, header: &'a BamHeaderInfo) -> Self {
        BamWriter::<'a> {
            bam_path: None,
            bgzf: Some(BgzfWriter::new(writer)),
            header,
            header_done: false,
            bai: None,
        }
    }

    /// Replaces the default [`NoCompression`] strategy with `compressor`.
    ///
    /// ## Errors
    ///
    /// Returns an error if attempting to set the compression strategy after
    /// serialization has already begun.
    pub fn with_compressor<C: BlockCompressor>(mut self, compressor: C) -> Result<BamWriter<'a, W, C>, BamError> {
        if self.header_done {
            return Err(BamError::CannotChangeConfiguration);
        }

        // `self` implements `Drop`, so fields must be extracted via
        // `take`/`mem::take` rather than moved out directly
        Ok(BamWriter {
            bam_path:    self.bam_path.take(),
            bgzf:        self.bgzf.take().map(|b| b.with_compressor(compressor)),
            header:      self.header,
            header_done: self.header_done,
            bai:         self.bai.take(),
        })
    }
}

impl<W: Write, C: BlockCompressor> BamWriter<'_, W, C> {
    /// Enables BAI indexing and stores the result in `bai_path` when finalized.
    ///
    /// The file is created or truncated immediately. Records must be written in
    /// coordinate order.
    ///
    /// ## Errors
    ///
    /// Returns an error if `path` cannot be created, if attempting to enable
    /// indexing after serialization has already begun, or if the BAI path is
    /// the same as the BAM path.
    pub fn with_bai(mut self, bai_path: impl AsRef<Path>) -> Result<Self, BamError> {
        if self.header_done {
            return Err(BamError::CannotChangeConfiguration);
        }

        let bai_path = bai_path.as_ref();
        if self.bam_path.as_deref() == Some(bai_path) {
            return Err(std::io::Error::new(std::io::ErrorKind::InvalidInput, "BAI path must differ from BAM path").into());
        }

        let bai = BaiWriter::from_path(bai_path)?;
        self.bai = Some(bai);
        Ok(self)
    }

    /// Encodes `record` using this writer's header and writes it to the BAM.
    ///
    /// The header is written before the first record. If BAI indexing is
    /// enabled, records must be in coordinate order.
    ///
    /// ## Errors
    ///
    /// Returns an error if the record cannot be encoded, indexed records are
    /// out of order, the writer is finalized, or writing to the output fails.
    pub fn write_record(&mut self, record: &impl EncodeBamFields) -> Result<(), BamError> {
        let encoded = encode_record(self.header, record)?;
        self.write_encoded_record(&encoded)
    }

    /// Writes one encoded BAM record.
    ///
    /// `record` must have been encoded using a header with the same reference
    /// dictionary passed to this writer. On the first call, the header is
    /// written before the record. If BAI indexing is enabled, records must be
    /// in coordinate order.
    ///
    /// ## Errors
    ///
    /// Returns an error if the indexed records are out of order, the writer is
    /// finalized, or writing to the output fails.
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
        self.write_header_if_pending(&mut bgzf)?;

        match self.bai.as_mut() {
            Some(bai) => {
                let chunk_beg = bgzf.virtual_offset().map_err(|source| BamError::Index { source })?;
                bgzf.write_all(record.as_bytes())?;
                let chunk_end = bgzf.virtual_offset().map_err(|source| BamError::Index { source })?;

                bai.add_record_to_index(
                    record.metadata().ref_id,
                    record.metadata().bin,
                    record.metadata().ref_interval.as_ref(),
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
    /// If no records were written, this still serializes the accumulated BAM
    /// header before finalizing the file. Once finalization starts, [`Drop`]
    /// will not retry it, even if this method returns an error.
    ///
    /// ## Errors
    ///
    /// Returns an error if the pending BAM header or BGZF stream cannot be
    /// finalized, or if the optional BAI index cannot be written.
    pub fn finish(mut self) -> Result<(), BamError> {
        let Some(mut bgzf) = self.bgzf.take() else {
            return Ok(());
        };

        self.write_header_if_pending(&mut bgzf)?;
        bgzf.finish().map_err(BamError::from)?;

        if let Some(bai) = self.bai.take() {
            bai.write_index()?;
        }

        Ok(())
    }

    /// Writes the accumulated header if pending. `header_done` is set to true
    /// on an attempted write.
    fn write_header_if_pending(&mut self, bgzf: &mut BgzfWriter<W, C>) -> Result<(), BamError> {
        if !self.header_done {
            self.header_done = true;
            self.header.write_to(bgzf)?;

            if let Some(bai) = self.bai.as_mut() {
                bai.initialize_index(self.header.ref_count());
            }
        }

        Ok(())
    }
}

impl<W: Write, C: BlockCompressor> Drop for BamWriter<'_, W, C> {
    /// Attempts to write any pending header, BGZF EOF marker, and BAI index,
    /// ignoring all errors.
    fn drop(&mut self) {
        let Some(mut bgzf) = self.bgzf.take() else {
            return;
        };

        if self.write_header_if_pending(&mut bgzf).is_err() {
            return;
        }

        if bgzf.finish().is_err() {
            return;
        }

        if let Some(bai) = self.bai.take() {
            let _ = bai.write_index();
        }
    }
}
