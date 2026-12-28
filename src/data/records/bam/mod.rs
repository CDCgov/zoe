//! Write [BAM](https://en.wikipedia.org/wiki/BAM_(file_format)) files from
//! [SAM](https://samtools.github.io/hts-specs/SAMv1.pdf) data.
//!
//! This module provides [`BamWriterConfig`] for configuring a [`BamWriter`] and
//! [`encode_record`] for encoding individual records implementing
//! [`EncodeBamFields`].
//!
//! Output is BGZF-wrapped BAM with the EOF marker. Compression is controlled by
//! the builder: the default uses stored-DEFLATE, and downstream crates can
//! provide custom raw-DEFLATE backends through [`BlockCompressor`].
//!
//! Alignment records are validated more strictly than the SAM reader alone can
//! validate, because several SAM values have narrower or more structured
//! encodings in BAM.
//!
//! ## Writing BAM
//!
//! 1. Add SAM header lines to a [`BamHeaderInfo`].
//! 2. Configure a [`BamWriter`] with [`configure`], optionally use
//!    [`with_compressor`] or [`with_bai`], and finish with [`open_path`] or
//!    [`open_writer`]. BAI indexing requires records in coordinate order.
//!    Records can be sorted with [`coordinate_sort`]. The chosen `open_*`
//!    method creates the writer and serializes the header into the BGZF stream.
//! 3. Choose one of two record-writing workflows:
//!    - **Encode and write directly:** call [`write_record`] for each SAM
//!      record. The writer uses the header passed to [`configure`] to encode
//!      it.
//!    - **Encode separately, then write:** call [`encode_record`] for each
//!      record, then pass each resulting [`EncodedBamRecord`] to
//!      [`write_encoded_record`]. The header used for encoding must be the same
//!      as the header passed to [`configure`]. This separation lets callers
//!      encode records independently, for example with multiple encoding
//!      threads, before writing them through a single writer.
//! 4. Call [`finish`] to flush the BAM stream, append the BGZF EOF marker, and
//!    write the optional index.
//!
//! [`BamHeaderInfo`]: crate::data::records::bam::header::BamHeaderInfo
//! [`BamWriter`]: crate::data::records::bam::writer::BamWriter
//! [`coordinate_sort`]: crate::data::records::sam::SamDataSort::coordinate_sort
//! [`BamWriterConfig`]: writer::BamWriterConfig
//! [`EncodedBamRecord`]: crate::data::records::bam::EncodedBamRecord
//! [`write_record`]: writer::BamWriter::write_record
//! [`write_encoded_record`]: writer::BamWriter::write_encoded_record
//! [`configure`]: writer::BamWriter::configure
//! [`open_path`]: writer::BamWriterConfig::open_path
//! [`open_writer`]: writer::BamWriterConfig::open_writer
//! [`with_compressor`]: writer::BamWriterConfig::with_compressor
//! [`with_bai`]: writer::BamWriterConfig::with_bai
//! [`finish`]: writer::BamWriter::finish
//! [`BlockCompressor`]: crate::data::records::bam::writer::BlockCompressor
//! [`EncodeBamFields`]:
//!     crate::data::records::bam::get_bam_fields::EncodeBamFields
//! [`encode_record`]: crate::data::records::bam::encoder::encode_record

mod encoder;
pub mod error;
mod get_bam_fields;
mod header;
pub mod writer;

#[cfg(feature = "dev-bam-sorter")]
pub mod sorter;

pub use encoder::{EncodedBamRecord, encode_record};
pub use get_bam_fields::*;
pub use header::BamHeaderInfo;

/// Builds a sort key from a BAM reference ID and zero-based position.
///
/// Records without a reference ID sort after records with a reference ID.
fn coordinate(ref_id: i32, pos0: i32) -> (u8, i32, i32) {
    if ref_id < 0 { (1, 0, 0) } else { (0, ref_id, pos0) }
}
