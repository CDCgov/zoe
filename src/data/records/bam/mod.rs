//! Write [BAM](https://en.wikipedia.org/wiki/BAM_(file_format)) files from
//! [SAM](https://samtools.github.io/hts-specs/SAMv1.pdf) data.
//!
//! This module provides [`BamWriter`] for writing records implementing
//! [`EncodeBamFields`] to a BAM output stream, and [`encode_record`]
//! for encoding individual records.
//!
//! Output is BGZF-wrapped BAM with the EOF marker. Compression is controlled by
//! the writer: the default [`BamWriter`] uses stored-DEFLATE, and downstream
//! crates can provide custom raw-DEFLATE backends through [`BlockCompressor`].
//!
//! Alignment records are validated more strictly than the SAM reader alone can
//! validate, because several SAM values have narrower or more structured
//! encodings in BAM.
//!
//! ## Writing BAM from encoded records
//!
//! To assemble a BAM stream from individually encoded records:
//!
//! 1. Create a [`BamHeaderInfo`] with `default()` and add all SAM header lines
//!    with [`push_header_line`].
//! 2. Wrap the output in [`BgzfWriter::new`], optionally select a compressor
//!    with [`BgzfWriter::with_compressor`], and write the header with
//!    [`BamHeaderInfo::write_to`].
//! 3. Encode each record with [`encode_record`] and write its bytes after the
//!    header with [`write_all`]; import [`std::io::Write`] to use this method.
//!    Write records in the desired order, consistent with the header's sort
//!    order if one is declared.
//! 4. After all records have been written, call [`BgzfWriter::finish`] to
//!    flush the stream and append the BGZF EOF marker. Handle errors from each
//!    step.
//!
//! Records may be encoded independently, including before the header is
//! written or on multiple threads, but encoding must use the same reference
//! dictionary as the output header. This workflow does not sort records or
//! create a BAI index.
//!
//! [`BamHeaderInfo`]: crate::data::records::bam::header::BamHeaderInfo
//! [`BamHeaderInfo::write_to`]: crate::data::records::bam::header::BamHeaderInfo::write_to
//! [`BamWriter`]: crate::data::records::bam::writer::BamWriter
//! [`BgzfWriter::new`]: crate::data::records::bam::writer::BgzfWriter::new
//! [`BgzfWriter::with_compressor`]: crate::data::records::bam::writer::BgzfWriter::with_compressor
//! [`BgzfWriter::finish`]: crate::data::records::bam::writer::BgzfWriter::finish
//! [`BlockCompressor`]: crate::data::records::bam::writer::BlockCompressor
//! [`EncodeBamFields`]: crate::data::records::bam::get_bam_fields::EncodeBamFields
//! [`encode_record`]: crate::data::records::bam::encoder::encode_record
//! [`push_header_line`]: crate::data::records::bam::header::BamHeaderInfo::push_header_line
//! [`std::io::Write`]: std::io::Write
//! [`write_all`]: std::io::Write::write_all

mod encoder;
pub mod error;
mod get_bam_fields;
mod header;
pub mod writer;

pub use encoder::encode_record;
pub use get_bam_fields::*;
pub use header::BamHeaderInfo;
