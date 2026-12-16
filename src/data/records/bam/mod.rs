//! Write [BAM](https://en.wikipedia.org/wiki/BAM_(file_format)) files from
//! [SAM](https://samtools.github.io/hts-specs/SAMv1.pdf) data.
//!
//! This module provides [`BamWriter`] for writing records implementing
//! [`EncodeBamFields`] to a BAM output stream, and [`encode_record`] for
//! encoding individual records.
//!
//! Output is BGZF-wrapped BAM with the EOF marker. Compression is controlled by
//! the writer: the default [`BamWriter`] uses stored-DEFLATE, and downstream
//! crates can provide custom raw-DEFLATE backends through [`BlockCompressor`].
//!
//! Alignment records are validated more strictly than the SAM reader alone can
//! validate, because several SAM values have narrower or more structured
//! encodings in BAM.
//!
//! ## Writing BAM
//!
//! 1. Add SAM header lines to a [`BamHeaderInfo`] and create a [`BamWriter`].
//! 2. Optionally configure [`with_compressor`] or [`with_bai`] before writing.
//!    BAI indexing requires records in coordinate order. Records can be sorted
//!    with [`coordinate_sort`].
//! 3. Choose one of two record-writing workflows:
//!    - **Encode and write directly:** call [`write_record`] for each SAM
//!      record. The writer encodes each record using its header, then writes
//!      it.
//!    - **Encode separately, then write:** call [`encode_record`] for each
//!      record, then pass each resulting [`EncodedBamRecord`] to
//!      [`write_encoded_record`]. The header used for encoding must have the
//!      same reference dictionary as the writer's header. This separation lets
//!      callers encode records independently, for example with multiple
//!      encoding threads, before writing them through a single writer.
//! 4. Call [`finish`] to flush the BAM stream, append the BGZF EOF marker, and
//!    write the optional index.
//!
//! [`BamHeaderInfo`]: crate::data::records::bam::header::BamHeaderInfo
//! [`BamWriter`]: crate::data::records::bam::writer::BamWriter
//! [`coordinate_sort`]: crate::data::records::sam::SamDataSort::coordinate_sort
//! [`EncodedBamRecord`]: crate::data::records::bam::EncodedBamRecord
//! [`write_record`]: writer::BamWriter::write_record
//! [`write_encoded_record`]: writer::BamWriter::write_encoded_record
//! [`with_compressor`]: writer::BamWriter::with_compressor
//! [`with_bai`]: writer::BamWriter::with_bai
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

pub use encoder::{EncodedBamRecord, encode_record};
pub use get_bam_fields::*;
pub use header::BamHeaderInfo;
