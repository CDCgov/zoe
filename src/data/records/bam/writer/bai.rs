//! Structs and methods for building an in-memory BAI index (while BAM records
//! are streamed).

use crate::data::{
    bam::{
        coordinate,
        error::{BamEncodingError, BamError, NumberSizeTarget},
    },
    err::ResultWithErrorContext,
};
use std::{
    collections::HashMap,
    fs::File,
    io::{BufWriter, Write},
    ops::Range,
    path::Path,
};

/// Magic bin number holding per-reference metadata
const METADATA_BIN: u32 = 37450;
/// Number of coordinate bits represented by one linear-index window.
const LINEAR_INDEX_SHIFT: u32 = 14;
/// Sentinel for empty linear offset.
const EMPTY_LINEAR_OFFSET: u64 = u64::MAX;

/// Accumulates BAI data and writes it to a companion output stream.
pub(super) struct BaiWriter {
    inner:           BufWriter<File>,
    index:           BaiIndex,
    last_coordinate: Option<(u8, i32, i32)>,
}

impl BaiWriter {
    /// Creates an index writer for `path`.
    pub(super) fn from_path(path: impl AsRef<Path>) -> std::io::Result<Self> {
        let file = File::create(&path).with_path_context("Cannot create .bai file to write", path)?;

        Ok(Self {
            inner:           BufWriter::new(file),
            index:           BaiIndex::default(),
            last_coordinate: None,
        })
    }

    /// Serializes the accumulated BAI index and flushes the output stream.
    pub(super) fn write_index(mut self) -> Result<(), BamError> {
        const BAI_MAGIC: &[u8; 4] = b"BAI\x01";

        self.inner.write_all(BAI_MAGIC)?;

        let n_ref = i32::try_from(self.index.references.len()).map_err(|_| BamError::Index {
            source: BamEncodingError::SizeOverflow {
                field:  "Number of references",
                target: NumberSizeTarget::MaxExclusive(1 << 31),
            },
        })?;

        self.inner.write_all(&n_ref.to_le_bytes())?;

        for reference in &mut self.index.references {
            reference.fill_linear_index_gaps();
            reference.write_to(&mut self.inner)?;
        }

        self.inner.write_all(&self.index.n_no_coord.to_le_bytes())?;

        self.inner.flush()?;

        Ok(())
    }

    /// Checks if the incoming coordinate is in the correct sort order.
    pub(super) fn is_coordinate_ordered(&self, ref_id: i32, pos0: i32) -> bool {
        let coordinate = coordinate(ref_id, pos0);

        match self.last_coordinate {
            Some(last) => coordinate >= last,
            None => true,
        }
    }

    /// Updates the last seen record coordinate.
    pub(super) fn update_last_coord(&mut self, ref_id: i32, pos0: i32) {
        self.last_coordinate = Some(coordinate(ref_id, pos0));
    }

    /// Pre-allocates the index based on the number of references.
    pub(super) fn initialize_index(&mut self, n_ref: usize) {
        self.index.references = (0..n_ref).map(|_| ReferenceIndex::default()).collect();
        self.index.n_no_coord = 0;
    }

    /// Adds the current record meta-data to the index.
    pub(super) fn add_record_to_index(
        &mut self, ref_id: i32, bin: u16, ref_interval: Option<&Range<u32>>, is_unmapped: bool, chunk: (u64, u64),
    ) {
        let Ok(ref_id) = usize::try_from(ref_id) else {
            self.index.n_no_coord += 1;
            return;
        };

        let Some(reference) = self.index.references.get_mut(ref_id) else {
            return;
        };

        reference.update_metadata(chunk, is_unmapped);

        let chunks = reference.bins.entry(bin).or_default();
        // Merge chunks sharing a compressed block or insert new chunk.
        match chunks.last_mut() {
            // Chunks are bit-shifted to recover their compressed offset from
            // their virtual offset.
            Some(last) if chunk.0 >> 16 <= last.1 >> 16 => {
                last.1 = last.1.max(chunk.1);
            }
            _ => chunks.push(chunk),
        }

        if let Some(ref_interval) = ref_interval {
            reference.update_linear_index(ref_interval, chunk);
        }
    }
}

/// In-memory BAI index accumulated from encoded BAM records.
#[derive(Default)]
struct BaiIndex {
    /// Per-reference indexes in BAM reference-ID order.
    references: Vec<ReferenceIndex>,
    /// Number of records with no BAM reference ID.
    n_no_coord: u64,
}

/// Index entries for one reference sequence.
#[derive(Default)]
struct ReferenceIndex {
    /// BAI bin numbers mapped to their BGZF virtual-offset chunks.
    bins:         HashMap<u16, Vec<(u64, u64)>>,
    /// Earliest chunk offset for each 16 KiB reference window.
    linear_index: Vec<u64>,
    /// Pseudo-bin contents, or `None` if no record is placed on this reference.
    metadata:     Option<ReferenceMetadata>,
}

impl ReferenceIndex {
    /// Updates every window overlapped by `ref_interval` with the earliest
    /// virtual offset of `chunk`.
    fn update_linear_index(&mut self, ref_interval: &Range<u32>, chunk: (u64, u64)) {
        let first_window = (ref_interval.start >> LINEAR_INDEX_SHIFT) as usize;
        let last_window = ((ref_interval.end - 1) >> LINEAR_INDEX_SHIFT) as usize;

        if self.linear_index.len() <= last_window {
            self.linear_index.resize(last_window + 1, EMPTY_LINEAR_OFFSET);
        }

        for offset in &mut self.linear_index[first_window..=last_window] {
            if *offset == EMPTY_LINEAR_OFFSET || chunk.0 < *offset {
                *offset = chunk.0;
            }
        }
    }

    /// Writes this reference's bins, chunks, and linear index in BAI format.
    ///
    /// # Errors
    ///
    /// Returns an error if a section length exceeds the BAI field size or if
    /// writing fails.
    fn write_to<W: Write>(&self, writer: &mut W) -> Result<(), BamError> {
        let n_bin = i32::try_from(self.bins.len() + usize::from(self.metadata.is_some())).map_err(|_| BamError::Index {
            source: BamEncodingError::SizeOverflow {
                field:  "Number of bins",
                target: NumberSizeTarget::MaxExclusive(1 << 31),
            },
        })?;

        writer.write_all(&n_bin.to_le_bytes())?;

        let mut bins = self.bins.iter().collect::<Vec<_>>();
        bins.sort_unstable_by_key(|&(&bin, _)| bin);

        for (&bin, chunks) in bins {
            let bin = u32::from(bin);
            writer.write_all(&bin.to_le_bytes())?;

            let n_chunk = i32::try_from(chunks.len()).map_err(|_| BamError::Index {
                source: BamEncodingError::SizeOverflow {
                    field:  "Number of chunks",
                    target: NumberSizeTarget::MaxExclusive(1 << 31),
                },
            })?;

            writer.write_all(&n_chunk.to_le_bytes())?;

            for &chunk in chunks {
                writer.write_all(&chunk.0.to_le_bytes())?;
                writer.write_all(&chunk.1.to_le_bytes())?;
            }
        }

        if let Some(metadata) = &self.metadata {
            const N_CHUNK: i32 = 2;

            writer.write_all(&METADATA_BIN.to_le_bytes())?;
            writer.write_all(&N_CHUNK.to_le_bytes())?;

            for value in [metadata.ref_beg, metadata.ref_end, metadata.n_mapped, metadata.n_unmapped] {
                writer.write_all(&value.to_le_bytes())?;
            }
        }

        let lin_indx_len = i32::try_from(self.linear_index.len()).map_err(|_| BamError::Index {
            source: BamEncodingError::SizeOverflow {
                field:  "Linear index length",
                target: NumberSizeTarget::MaxExclusive(1 << 31),
            },
        })?;
        writer.write_all(&lin_indx_len.to_le_bytes())?;

        for ioffset in &self.linear_index {
            writer.write_all(&ioffset.to_le_bytes())?;
        }

        Ok(())
    }

    fn fill_linear_index_gaps(&mut self) {
        let Some((last_offset, offsets)) = self.linear_index.split_last_mut() else {
            return;
        };
        let mut next_offset = *last_offset;

        for offset in offsets.iter_mut().rev() {
            if *offset == EMPTY_LINEAR_OFFSET {
                *offset = next_offset;
            } else {
                next_offset = *offset;
            }
        }

        // `update_linear_index` overwrites the last entry whenever it extends
        // the index, so the reverse scan fills every gap.
        debug_assert!(self.linear_index.iter().all(|&offset| offset != EMPTY_LINEAR_OFFSET));
    }

    fn update_metadata(&mut self, chunk: (u64, u64), is_unmapped: bool) {
        let metadata = self.metadata.get_or_insert(ReferenceMetadata {
            ref_beg:    chunk.0,
            ref_end:    chunk.1,
            n_mapped:   0,
            n_unmapped: 0,
        });

        metadata.ref_end = chunk.1;

        if is_unmapped {
            metadata.n_unmapped += 1;
        } else {
            metadata.n_mapped += 1;
        }
    }
}

/// Contents of the metadata pseudo-bin for one reference.
struct ReferenceMetadata {
    /// Virtual offset where the first record on this reference starts.
    ref_beg:    u64,
    /// Virtual offset where the last record on this reference ends.
    ref_end:    u64,
    n_mapped:   u64,
    n_unmapped: u64,
}
