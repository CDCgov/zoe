//! In-memory sorting for BAM records

use crate::data::bam::{
    EncodedBamRecord, coordinate,
    error::BamError,
    writer::{BamWriter, BlockCompressor},
};
use std::{cmp::Ordering, io::Write};

/// Buffers encoded records for in-memory sorting.
///
/// By default, records are ordered by reference ID, position, and read name
/// with records lacking a reference ID last. Records with equal keys retain
/// their original order. Use [`write_sorted_by`] for a custom, unstable
/// ordering. A preallocated vector of records can be passed directly with
/// [`From`].
///
/// [`write_sorted_by`]: Self::write_sorted_by
#[derive(Default)]
pub struct BamSorter {
    records: Vec<EncodedBamRecord>,
}

impl From<Vec<EncodedBamRecord>> for BamSorter {
    fn from(records: Vec<EncodedBamRecord>) -> Self {
        Self { records }
    }
}

impl BamSorter {
    /// Adds an encoded record to the sort buffer.
    pub fn push(&mut self, record: EncodedBamRecord) {
        self.records.push(record);
    }

    /// Consumes the sorter and returns its records in coordinate order.
    #[must_use]
    fn into_sorted(mut self) -> Vec<EncodedBamRecord> {
        self.records.sort_by(|a, b| {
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
    /// Returns an error if a record cannot be written, including when indexed
    /// output is out of order. Earlier records may already have been written.
    pub fn write_sorted<W: Write, C: BlockCompressor>(self, writer: &mut BamWriter<W, C>) -> Result<(), BamError> {
        Self::write_records(self.into_sorted(), writer)
    }

    /// Sorts with `compare` and writes all buffered records without finalizing
    /// `writer`.
    ///
    /// For example, compare positions with `|a, b| a.pos().cmp(&b.pos())`.
    /// This compares positions across references and sorts missing positions
    /// (`-1`) first. Custom ordering must still be coordinate order when
    /// writing with BAI indexing enabled.
    ///
    /// ## Errors
    ///
    /// Returns an error if a record cannot be written, including when indexed
    /// output is out of order. Earlier records may already have been written.
    pub fn write_sorted_by<W: Write, C: BlockCompressor, F>(
        mut self, writer: &mut BamWriter<W, C>, compare: F,
    ) -> Result<(), BamError>
    where
        F: FnMut(&EncodedBamRecord, &EncodedBamRecord) -> Ordering, {
        self.records.sort_unstable_by(compare);
        Self::write_records(self.records, writer)
    }

    fn write_records<W: Write, C: BlockCompressor>(
        records: Vec<EncodedBamRecord>, writer: &mut BamWriter<W, C>,
    ) -> Result<(), BamError> {
        for record in records {
            writer.write_encoded_record(&record)?;
        }

        Ok(())
    }
}
