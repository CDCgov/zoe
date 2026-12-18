//! In-memory coordinate sorting for BAM records

use crate::data::bam::{
    EncodedBamRecord, coordinate,
    error::BamError,
    writer::{BamWriter, BlockCompressor},
};
use std::io::Write;

/// Buffers encoded records for in-memory coordinate sorting.
///
/// Records are ordered by reference ID and position, with records lacking a
/// reference ID last. Read names break coordinate ties.
#[derive(Default)]
pub struct BamSorter {
    records: Vec<EncodedBamRecord>,
}

impl BamSorter {
    /// Adds an encoded record to the sort buffer.
    ///
    /// ## Errors
    ///
    /// Returns an error if the record was encoded with a different shared
    /// header.
    pub fn push(&mut self, record: EncodedBamRecord) {
        self.records.push(record);
    }

    /// Consumes the sorter and returns its records in coordinate order.
    #[must_use]
    fn into_sorted(mut self) -> Vec<EncodedBamRecord> {
        self.records.sort_unstable_by(|a, b| {
            coordinate(a.metadata().ref_id, a.metadata().pos0)
                .cmp(&coordinate(b.metadata().ref_id, b.metadata().pos0))
                .then_with(|| a.qname().cmp(b.qname()))
        });
        self.records
    }

    /// Sorts and writes all buffered records without finalizing `writer`.
    ///
    /// ## Errors
    ///
    /// Returns an error if a record cannot be written, including when the
    /// writer uses a different shared header or indexed output is out of
    /// order. Earlier records may already have been written.
    pub fn write_sorted<W: Write, C: BlockCompressor>(self, writer: &mut BamWriter<W, C>) -> Result<(), BamError> {
        for record in self.into_sorted() {
            writer.write_encoded_record(&record)?;
        }

        Ok(())
    }
}
