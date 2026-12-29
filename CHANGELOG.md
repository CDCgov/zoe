# Zoe Changelog

All notable changes to this project will be documented in this file. The format
is roughly based on [Keep a Changelog], and this project tries to adheres to
[Semantic Versioning].

## [0.0.39] - TBD

### Added

- Added `BamSorter::write_sorted_by` for custom unstable sorting and conversion
  from `Vec<EncodedBamRecord>`. `EncodedBamRecord` now exposes `ref_id`, `pos`,
  and `qname` getters for custom comparisons
- Added the optional `crc32fast` feature for faster BGZF checksums when writing
  BAM files

### Changed

- `BamSorter::write_sorted` now uses a stable coordinate sort

### Fixed

- BAI indexes written by `BamWriter` now include metadata pseudo-bins with
  per-reference mapped and unmapped counts.

### Removed

- Removed deprecated code: `ProfileError::EmptySequence`, `nw_score_from_path`,
  `NwScoringError`, `sw_score_from_path`, and `SwScoringError`

## [0.0.38] - 2026-12-29

### Added

- Added public `RNEXT`, `PNEXT`, and `TLEN` fields to `SamData` and
  `SamDataView`, along with associated getters and mutable getters in the
  generic SAM field traits
- Added public `BamHeaderInfo` for building the header used by BAM encoding and
  writing. Header lines can be added with `push_header_line`
- Added `encode_record`, `EncodedBamRecord`, and
  `BamWriter::write_encoded_record` for separating the encoding and writing
  steps with BAM files (as a more customizable alternative to
  `BamWriter::write_record`)
- Added the `BamSorter` for in-memory sorting of encoded records (behind the
  `dev-bam-sorter` feature)
- Added `DnaDisambiguation::merge` and `DnaDisambiguation::merge_unchecked` for
  returning the proper IUPAC code to represent a given set of bases
- Added `Alignment::map_score`
- Added standalone functions for annotation parsing: `get_annotations`,
  `split_annotations`, and `split_off_annotations`
- Added `from_parts` for re-creating a `ByteIndexCounts` struct from its inner
  array and `ByteIndexMap`

### Changed

- Switched `FastaReader` to return a typed error instead of `std::io::Error`.
  The error type can be converted into `std::io::Error` with `Into::into` or the
  `?` operator, or can be used to recover from the error
- Constructors for record readers now return `OpenReaderError` to allow users to
  handle empty file errors
- `BamWriter` construction now uses `BamWriter::configure` followed by
  `with_compressor`, `with_bai`, and either `open_path` or `open_writer`
- The storage of parameters in pHMMs via `LayerParams` has changed. The match
  emission parameters are stored in their corresponding layer rather than offset
  as before. The structure of `CorePhmm` has been altered accordingly, including
  altered constructors and indexing. `GetLayer` is replaced with a new
  `GetParams`. Traversal methods now require `T: PhmmNumber`. Infallible
  indexing is removed
- pHMM traversal from alignments now uses `Alignment` to guide the traversal
  rather than `AlignmentStates` and start indices. Changed `score_from_path` to
  `Alignment::rescore_*_viterbi`. Constructors have been altered
- Alignment methods `get_aligned_seqs`, `get_aligned_iter`, and
  `get_aligned_query` now use the query range field instead of the soft clipping
  in the CIGAR string to infer starting location
- SAM coordinate sorting is now unstable, so records with the same `RNAME`,
  `POS`, and `QNAME` may change relative order
- The generic parameters of `BamWriter` no longer have defaults in the type
- `SkipSampler::new` and `downsample_known_size` now return a typed error to
  enable recovery
- Deprecating `LenInAlignment` in favor of `CigarLengths`, with methods renamed
  from `ref_len_in_alignment` to `ref_len_consumed` (and similar for query)
- Removed allocation from `cut_to_start` on `Nucleotides`, `AminoAcids`, and
  `QualityScores`
- Reduced allocations and improved runtime of `SamReader`

### Fixed

- Fixed a bug with the user-specified generic record type getting ignored in
  `SamReader`
- `SamData::to_alignment` returns `ToAlignmentError::MissingCigar` for mapped
  records with a missing or `*` CIGAR
- Fixed BAM encoding to preserve the unmapped flag when CIGAR is missing
- Fixed BAM encoding/sorting of empty or missing `QNAME` and `RNAME` fields
- Fixed panic message in `ByteIndexCounts::get_count`
- Improved error message formatting in `SamOptRaw::get` and `SamOptRawView::get`

### Removed

- Removed `BamWriter::write_header_line`. Build the header with
  `BamHeaderInfo::push_header_line` before creating the writer
- Removed `BamError::HeaderAlreadyWritten`
- Deprecated `pairwise_align_with` in favor of `Alignment::get_aligned_seqs`

## [0.0.37] - 2026-11-23

### Added

- Added `UnmappedSamRecord` trait providing an `unmapped` method on generic SAM
  structs (using `GetSamFieldsMut` and `Default`)
- All *Zoe* error types now implement `From<_> for ErrorWithContext` and
  `From<_> for std::io::Error`
- Implemented `PeekCigletMut` for `CigletOpIter`
- Added `iter` method to `PhmmStateArr` and `PhmmStateOrModuleArr`

### Changed

- When constructing profiles for sequence alignment, `ScoreParams` is now
  passed, which combines a weight matrix and the affine gap parameters.
  Construction of `ScoreParams` is fallible, but profile construction is no
  longer fallible. Empty sequences are now supported in profiles. The
  `ProfileSets` trait now has different getter methods
- `with_context`, `with_subitem`, and `with_path_context` now accept a generic
  `ErrorContext` instead of `Into<String>` or `Display`. Among the implementors,
  closures are implemented so that lazy context can be used to reduce
  allocations or extra formatting work
- `SAMReader` has been renamed to `SamReader`, and it now has a generic
  parameter enabling a record type other than `SamData` to be parsed into. Use
  the `with_record_type` method to set this. Error messages were improved as
  well
- `SamData::to_alignment` now has stricter error checking to ensure invariants
  of `Alignment` are upheld, and it returns an enum error `ToAlignmentError`
- `SamData` and `SamDataView` constructors (including `from_alignment`) now
  properly store empty fields instead of `*` for QNAME, RNAME, SEQ, and QUAL
  when passed `*` or when calling `unmapped`
- `BamWriter::from_path` now returns `std::io::Error` instead of `BamError`
- Improved the performance of `FastaReader` by up to 38% reductions in runtime.
  Error messages and behavior after an error is yielded may differ from before
- `find_repeating_at_start` and `find_repeating_at_end` now return `None`
  instead of an empty range (only matters when `min_reps` is 0)
- `FastaReader` and `FastQReader` now implement `FusedIterator`. The behavior of
  `FastQReader` has changed to accomodate this (records are not yielded after
  EOF)
- Deprecated `sw_score_from_path` and `nw_score_from_path` in favor of
  `Alignment` methods `rescore_sw` and `rescore_nw` with simpler APIs using
  `ScoreParams`
- Associated types in `GetSamFields` are now required to be `Sized`
- Replaced first generic on `AlignmentIter` with a lifetime parameter instead as
  a simplification
- `SamData::to_alignment` no longer has any trait bounds on the score `T`
- Added `infinite_perc` field to `FloatSpecs` to help fuzzer generate infinite
  floats (behind `fuzzing` feature gate)

## Fixed

- `FastaReader::new` now properly handles empty files without erroring
- `SemiLocalPhmm::normalize` and `LocalPhmm::normalize` no longer overwrite
  zero-probability transitions out of the END state
- `GlobalPhmm::forward` has slightly changed order of floating point operations
- `VecSpecs` now properly ignores invalid `min_len` or `max_len` fields when
  `len` is set (behind `fuzzing` feature gate)

### Removed

- `BamError` no longer implements `From<ErrorWithContext>` to guard against
  lossy conversions
- Deprecated `ProfileError::EmptySequence`
- Removed deprecated API: `PairwiseSequence`, `SAMReader` with ignored optional
  fields, and `ScoringError`

## [0.0.36] - 2026-10-30

### Added

- Added `sw_simd_align_with_buf` and similar methods on `ProfileSets` to perform
  1-pass alignment while reusing a traceback allocation
- Added `GetSamFieldsMut` and `ParseSamFields` for parsing generic structs
  containing SAM data
- Added implementation for forward algorithm to `GlobalPhmm` (for scoring all
  paths)
- Added `normalize` methods to pHMMs to normalize the parameters so that they
  correspond to a true probability distribution
- Added `wrap` method for errors and results to transparently wrap the errors in
  `ErrorWithContext` (as compared to `with_context`, which adds a line to the
  error stack)
- Implemented `DoubleEndedIterator` for `CigletIteratorChecked`
- Implemented `Default` for `SamData` and `SamDataView`, with all fields set to
  their default/missing value in the SAM specs
- Added `StrictAlignmentStatesSpecs` for generating arbitrary `AlignmentStates`
  containing only M/D/I operations but allowing configuration of exact query,
  reference, or total increments (behind `fuzzing` feature gate)

### Changed

- `SAMReader` now fills QNAME and RNAME as an empty string if the file contains
  `*` for the field
- `GetSamFields` now has explicit associated types for each field (and is hence
  more flexible). Displaying functionality is moved into the
  automatically-implemented `DisplaySamFields` trait. BAM-writing functionality
  is moved into the automatically-implemented `EncodeBamFields` trait.
- `CigletIteratorChecked` now returns `None` after any error is yielded
- Changed the `Debug` implementations for `Nucleotides`, `AminoAcids`, and
  `Cigar` (and view types) to avoid losing information when they contain bytes
  other than graphic ASCII
- The `PhmmNumber` trait has changes impacting external implementations:
  additional supertraits (`Sub`, `Neg`, and `SubAssign`), new `LN_2` associated
  constant, and new methods `max`, `exp`, and `ln_1p`
- `FloatSpecs` now has `min` and `max` fields, and the `nonnegative` field has
  been removed since it can be specified with `min` as 0 (behind `fuzzing`
  feature gate)

### Fixed

- `SamData::to_alignment` now properly returns `Unmapped` when the CIGAR string
  is all clipping
- Fixed bug with incorrect score being used in `SemiLocalPhmm` traversal code at
  the end of the pHMM

### Removed

- Removed the deprecated `CigarViewMut`
- Removed the implementation of `ClampAlignment` for `Cigar` (behind `fuzzing`
  feature gate)

## [0.0.35] - 2026-10-16

### Added

- Added `Fasta` and view types containing a generic sequence type, defaulting to
  `Vec<u8>` but also supporting `Nucleotides` and `AminoAcids`
- Added `unaligned_query_start`, `unaligned_query_end`, `unaligned_ref_start`,
  `unaligned_ref_end`, and `is_unmapped` to `Alignment`
- Added `from_bufreader` constructor for `SAMReader`
- Added `From<Cigar> for Vec<u8>` implementation to access inner bytes
- Expanded implementations for `AssocOwnedType`, `AssocViewType`, and
  `AssocViewMutType`
- Added additional options for generating arbitrary nucleotide and amino acid
  data (behind `fuzzing` feature gate)

### Changed

- Replaced `u8` with an enum `AlignOp` in `Ciglet`, resulting in better type
  state and checking. This impacts methods of `AlignmentStates` and the traits
  in pHMM traversal
- Iteration on `Cigar` and `CigarView` now produces a fallible checked iterator
  by default. To use unchecked and truncating iteration, use `iter_unchecked`
- Changed the field `name` to `header` in FASTA types
- `FastaSeq`, `FastaNT`, and `FastaAA` are now type aliases to `Fasta` with the
  relevant generic
- `Alignment` methods `get_aligned_seqs`, `get_aligned_iter`,
  `get_aligned_query`, and `to_verbose_sequence_matching` now accept a generic
  byte-sequence type via the trait `ByteSeq`, and produce owned corresponding
  types (e.g., passing `NucleotidesView` causes a `Nucleotides` to be returned).
  These methods no longer directly support `Box<[u8]>` or `[u8; N]` without
  first converting to a slice
- The same `Alignment` methods now panic explicitly if incorrect query or
  reference lengths are passed. Previously, sequences that were longer than
  expected were silently accepted
- `SamOptRaw` now stores the tags using a tab-delimited `String` to improve
  performance and reduce allocations. Some methods return different concrete
  iterator types
- Moved `Ciglet::op_consumes_query` to `AlignOp::consumes_query` and similarly
  for `reference`
- MSRV is now 1.100 to default to the new borrow checker.
- Deprecated `ScoringError` in favor of `SwScoringError` and `NwScoringError`, separate enums for each function
- `AlignmentIter` now has different generics
- Improved performance of banded Smith Waterman and `recode_dna_reads`
- Changed `NwScoringError::InvalidCigarOp` to `NnScoringError::Clipping` and
  removed `SwScoringError::InvalidCigarOp` (behind `alignment-diagnostics`
  feature gate)
- Moved fields from `CigletSpecs` into new `AlignOpSpecs` (behind `fuzzing`
  feature gate)

### Fixed

- Fixed bug with incorrect score being used in `LocalPhmm` traversal code at the
  end of the pHMM
- `BaiWriter` now correctly preserves the final linear index entry
- `FastQReader::from_bufreader` now retries automatically on
  `ErrorKind::Interrupted`
- Improved the performance of `FastQReader` to avoid unnecessary allocations

### Removed

- Deprecated `PairwiseSequence` in favor of similar methods on `Alignment`
- Deprecated `SAMReader` constructors that ignore optional fields
- Removed the deprecated API: `FastaNTAnnot`, `SamDataViewMut`,
  `SamData::is_unmapped`, and `KmerEncoder::encode_kmer_checked`

## [0.0.34] - 2026-10-01

### Added

- Stabilized the `phmm` module, offering global, local, semilocal, and domain
  models; alignment via the Viterbi algorithm; parsing and writing models in the
  [SAM][sam phmm] format; sampling sequences/alignments probabilistically; and
  traversing models
- `BamWriter` can now optionally write a BAI index with coordinate-order
  validation using `with_bai`
- Added `GetSamFields` trait, which provides a way of unifying generic SAM data
  (like `SamData`, `SamDataView`, and custom application structs)
- The `Float` trait has been made public for unifying `f32` and `f64`
- Added `NoConstraintSpecs` wrapper type for bridging `Arbitrary` and
  `ArbitrarySpecs` traits (behind `fuzzing` feature gate)

### Changed

- `SamData` now holds a `Flag` type for the FLAG field, offering getters and
  setters for each bit flag
- `BamWriter` now accepts a generic record implementing `GetSamFields` instead
  of only `SamData`
- Reworded the debug implementation for `ErrorWithContext`

### Fixed

- Fixed possible performance issue in `sw_simd_align` when using more than one
  codegen unit
- Removed an extra newline in the debug implementation for `ErrorWithContext`

### Removed

- Removed `BamWriter::from_path_with_compressor` and
  `BamWriter::from_writer_with_compressor`; use `with_compressor` after
  `from_path` or `from_writer`
- Deprecated `SamData::is_unmapped` in favor of `Flag::is_unmapped` methods and
  calling `ref_len_in_alignment`
- Deprecated `CigarViewMut`

## [0.0.33] - 2026-09-17

### Added

- Added `IndexedKmerCounter` and `IndexedKmerSet` structs as more efficient
  alternatives when k-mer size is small
- Added `OrFail::unwrap_or_exit` for exiting with an explicit
  application-selected error code
- Added a version of `RangeSearch` that is compatible with UTF-8 `&str`
- The 2-bit k-mer encoder now has support for `get_variants` with 2-10
  mismatches
- Added `process_results_many` for simultaneously handling multiple fallible
  iterators
- Added `CigletIteratorChecked` and `to_ciglet_iter_checked` to provide a
  fallible iterator over `Cigar`
- Added traits for retrieving or splitting off annotations from record headers
- `SamDataView` now contains a view of the optional fields
- The raw tags are now exposed in `SamOptRaw` via `iter_raw`
- Added `op_consumes_query` and `op_consumes_ref` methods to `Ciglet`
- `SamOptField` now implements `FromStr` and `IntoIterator`, and `SamOptField`
  and `SamOptRaw` now implement `Display`
- Added `sample_one_weighted` function for weighted sampling without allocation
  (behind `rand` feature gate)

### Changed

- Multiversion updated to 0.9, which brings a measurable bump in performance on
  AVX-512 capable machines for a modest binary size increase.
- `encode_kmer` now panics if the k-mer length is incorrect for the given
  encoder, and added `encode_kmer_unchecked` which does no check
- `KmerSet` set operations now `panic` if the `kmer_length` of the encoders of
  the sets are not equal
- Empty `qname`, `rname`, or `cigar` fields are now displayed as `*` by
  `SamData` and view types
- `Cigar` constructors now replace `*` with an empty vector
- Renamed `KmerSet` methods `difference` to `difference_encoded`, `intersection`
  to `intersection_encoded`, `symmetric_difference` to
  `symmetric_difference_encoded`, and `union` to `union_encoded`
- The order of the generics has been reversed in `ThreeBitMismatchIter` for
  consistency
- `OrFail` and `Fail` now find raw OS error codes directly in the error source
  chain and otherwise use exit code 1
- `or_stop` with `process_results_many` now uses a new iterator called `OrStop`
- `KmerCounter` now supports indexing with either encoded or decoded k-mers

### Removed

- Removed deprecated `SAMReader` constructors
- Deprecated `SamDataViewMut`
- Removed the `GetCode` trait
- Deprecated `FastaNTAnnot`
- Deprecated `encode_kmer_checked`

## [0.0.32] - 2026-09-02

### Added

- Added `BamWriter` for streaming SAM records to BGZF-compressed BAM, including BAM header and record encoding, custom compression backends, and BAI-compatible binning
- The 2-bit k-mer encoder now has support for `get_variants` with 1 mismatch
- Added `new_with_path` constructor for `ErrorWithContext`
- `define_whichever` and `impl_traits` now support `DoubleEndedIterator`, `FusedIterator`, and `ExactSizeIterator`
- Added additional `From` and `TryFrom` impls for sequence types
- Added additional `DisplayErrStack` convenience implementations
- Added addition `Arbitrary` code for SAM data, including options to configure compatibility with `BamWriter` (behind `fuzzing` feature gate)
- Added fields to `AlignmentStatesSpecs` for preventing clipping within the interior of the alignment (behind `fuzzing` feature gate)
- Added an `include_infinite` option to `FloatSpecs` (behind `fuzzing` feature gate)
- Added length specifications to `StringSpecs` (behind `fuzzing` feature gate)
- Added more public methods to `ByteSpecs` (behind `fuzzing` feature gate)
- Added additional fields for customizing the operation in `CigletSpecs` (behind `fuzzing` feature gate)

### Changed

- `ErrorWithContext` now automatically pretty-prints the error when using `Debug` to support returning it directly from `main.rs`
- `SamDataSort::coordinate_sort` now returns a SAM `@HD` line declaring coordinate sort order
- `ByteSet::Custom` now holds `Cow` to support owned data (behind `fuzzing` feature gate)
- `ByteSet`, `StringSpecs`, `AminoAcidSpecs`, and `NucleotidesSpecs` no longer implement `Copy` (behind `fuzzing` feature gate)

### Removed

- Removes some `From` implementations for `ByteSpecs` (behind `fuzzing` feature gate)

### Fixed

- `QUAL` and `SEQ` fields read by `SAMReader` now hold an empty sequence when `*` is present in the file
- `define_whichever` and `impl_traits` now permit more flexible generics and bounds
- Fixed a bug where `annotate_clipping` could cause an empty ciglet in `AlignmentSpecs`
- `ToRangeSearch` is now implemented on unsized types
- Fixed a bug in the display implementation of `SamOptValue` for arrays

## [0.0.31] - 2026-07-15

### Added

- Added preliminary two-bit k-mer encoder. Future support for `get_variants` will be added later.
- Added a by-operation iterator for alignment states (`CigletOpIter`)
- `CigarError` now has a new variant `MergeIncOverflow` to handle the case where an increment overflow occurs due to merging two consecutive ciglets
- `DisplayErrStack` now works for `&dyn Error` (so it can be called on `Error::source`)
- Added `QualityScoresSpecs` and a corresponding field in `SamDataSpecs` for controlling quality scores during arbitrary data generation (behind `fuzzing` feature gate)
- Added `max_inc` field to `CigletSpecs` (behind `fuzzing` feature gate)

### Changed

- `SamData::to_alignment` now throws an error when the seq field is empty, where before it only did this for `*`
- The display implementation of `SamData` now shows `*` for empty `SEQ` or `QUAL` fields, and similarly for views
- `ProcessResults` no longer is a fused iterator unless the fallible iterator is fused. The first error still terminates `ProcessResults`
- `replace_all_bytes` no longer has a generic argument

### Fixed

- Fixed a `QualityScores` soundness hole by removing the safe `AsMut` impls and mutable iteration that could violate its graphic ASCII invariant
- Fixed panic where `find_next_aa_in_frame` when used with `RangeSearch` fails for short haystacks
- Fixed issue where `dna_substitution_matrix` was returning the transpose of the intended matrix; nucleotide distance calculations are unaffected by the fix
- Fixed incorrect fusing behavior in the `try_fold` and `try_rfold` implementations for `ProcessResults`
- `TryFrom` impls for `AlignmentStates` now return `MergeIncOverflow` instead of panicking or wrapping when this error occurs
- Fixed possible overflow in `get_nth_codon` and `get_nth_codon_mut`
- Fixed an edge case where `fuzzy_substring_match` overflows when the allowable number of differences is `u8::MAX`
- Fixed an edge case where length checking failed for `ByteMap::map_range` when passing a singleton and an empty range
- Methods for prepending/appending to an `AlignmentStates` now use strict addition to ensure no wrapping occurs during overflow in release mode

## [0.0.30] - 2026-06-24

### Added

- Added `coordinate_sort` for performing coordinate sort on `SamData` records
- Added conversion from `ByteSpecs` into `AminoAcidSpecs` and `NucleotideSpecs` (behind `fuzzing` feature gate)
- Added `display_stack` for displaying an error and its stack (similar to `OrFail` without aborting)

### Changed

- `SAMReader` no longer automatically uppercases the nucleotide sequence
- `ViewAssocTypes` has been split into `AssocOwnedType`, `AssocViewType`, and `AssocViewMutType` (enabling cases where mutable views aren't possible)
- `DataOwned`, `DataView`, and `DataViewMut` have been split into `AsView`, `AsViewMut`, `ToView`, and `ToOwnedData`
- The inherent `slice` methods on views have been replaced with `SliceCopy`
- The trait bounds for `get_variants` have been simplified
- `encode_base` and `decode_base` and now inherent methods on `ThreeBitKmerEncoder`
- `encode_kmer` now uses an unnamed generic
- Constructors for nucleotides, amino acids, quality scores, and CIGAR strings are `const`
- `AminoAcidsDistance` now has a blanket implementation
- `StatesSequence` and `StatesSequenceMut` have been replaced with smaller traits `PeekOp`, `PeekCiglet`, `PeekCigletMut`, `NextCiglet`, `NextCigletMut`, and `TakeOp`

### Removed

- The `visibility` optional dependency has been removed, in favor of module reorganization and manually applying `cfg`

## [0.0.29] - 2026-06-02

### Added

- Adds `with_subitem` to add an indented message beneath an error.
- `ErrorWithContext` can now be constructed directly from a message with a `new` method.
- Adds `DnaDisambiguation` for checking whether an ambiguous residue potentially codes for an A, C, G, or T.
- Adds `maybe_stop_codon` to check whether a codon with ambiguous residues potentially codes for a stop codon.
- Adds `SamData::unmapped` similarly to `SamDataView::unmapped`.
- Adds `hamming_distance` to the `DistanceFromMatrix` trait for calculating Hamming distance from an existing substitution matrix.

### Changed

- `SamData::tags` is renamed to `opt_fields`, and `SamTags` is renamed to `SamOptRaw`.
- `SAMReader` methods with ending in `ignore_tags` are deprecated and renamed to `ignore_opt`.
- Each field in `SamOptRaw` can now be parsed into `SamOptField` which supports all optional field types `A`, `i`, `f`, `Z`, `H`, and `B`.
- `~` is no longer treated as a gap character when assessing partial codons. If `~` is being used to represent gaps, it should be converted to `-` or `.`.
- The style of the backtrace has been improved for the `OrFail` and `Fail` traits.

### Fixed

- The `define_whichever` and `impl_traits` macros now allow the type to have more flexible names for the generics.

### Removed

- `PairedMergeStats` and method `SamData::merge_pair_using_reference` have been removed and added to `irma-core` downstream.

## [0.0.28] - 2026-04-29

### Added

- Similar to the `OrFail` trait for `Result`, a `Fail` trait has been introduced to handle errors directly
- Added `*_mapped` versions for many string/byte search functions, which search a lazily-mapped haystack
- Added `as_map` accessor to convert `ByteIndexMap` to `ByteMap`
- `Nucleotides` and `AminoAcids` (and view types) can now be converted into `Vec`, slices, and `Cow` using `From`
- `NucleotidesView`, `AminoAcidsView`, and `QualityScoresView` now have inherent `slice` methods offering a longer lifetime of the returned view

### Changed

- `LocalProfiles` and `SharedProfiles` now can hold either a borrowed or an owned sequence, enabling sequences and profiles to be stored in the same struct without becoming self-referential
- `CigletIterator` now yields empty ciglets when a CIGAR string contains an explicit increment that is 0. A missing increment field ends the iterator early
- `find_mapped_match_simd` better handles needles with a single repeating byte, but now only supports lane counts greater than 2

### Fixed

- Fixed incorrect ranges returned by `Alignment::to_reverse` and `Alignment::make_reverse`
- Methods in `StatesSequence` and `StatesSequenceMut` now properly skip empty `Ciglet`s (with an increment of 0)
- Pre-alignment filter `sneaky_snake` now properly handles inputs with length differences greater than provided threshold.
- Subsequent calls to `next_back` in `CigletIterator` now properly return `None` after invalid state is reached
- Equality comparisons between `Cigar` and `AlignmentStates` now properly return false for an overflowing increment
- Fixes the potential of overflow in `hamming`

## [0.0.27] - 2026-04-15

### Added

- Added `ByteMap` for defining and representing maps from `u8` values to other `u8` values (e.g., for sanitization/recoding), as well as many pre-defined maps
- Added `ByteValidator` for defining alphabets or subsets of valid bytes
- Added `SanitizeBase` extension trait for `u8` to perform DNA validation, recoding, and refinement on a single byte
- Added `find_start_codon` as well as a modified string search routine supporting lazy transformations of the haystack (`find_mapped_match_simd`)
- Added `to_aa_iter_exact` and `to_aa_iter_exact_with` for amino acid translation that does not include a partial codon for codons with less than 3 bases at the end of a sequence
- Added `find_next_aa` and `find_next_aa_in_frame` to `RangeSearch`
- Added `find_byte` to `ByteSubstring` (for searching strings and for use with `RangeSearch`)
- Added `as_mut_vec` to `AlignmentStates`, `Nucleotides`, and `AminoAcids` to enable custom editing
- Added `push`, `starts_with`, and `ends_with` to `Nucleotides` and `AminoAcids`
- Implemented `Extend` for `Nucleotides` and `AminoAcids`
- Added `AcgtNoGapsUc` strategy for retaining/recoding DNA

### Changed

- Renamed `from_filename` to `from_path` for *Zoe*'s readers, deprecating the old functions
- Renamed `with_file_context` to `with_path_context` for errors, deprecating the old functions
- Renamed `is_valid_codon` to `is_resolvable_codon` in `CodonExtension`
- `is_amino_acid` now behaves the same as `is_known_amino_acid`, and `is_known_amino_acid` is removed
- `RangeSearch` now contains a generic with the original type to allow search methods to restrict the types of data they are used on
- `StdGeneticCode` now translates codons with mixed `-` and `.` bytes to `.`
- `OrFail` is now only implemented on errors with a `'static` lifetime
- `retain_by_recoding` now uses `ByteMap`, and `retain_by_validation` now uses `ByteValidator`
- Implemented `Copy` for several immutable views

### Removed

- Removes `open_nonempty_file`, which produces incorrect results for piped inputs
- `itoa` is no longer a dependency of Zoe.

### Fixes

- Fixes a bug where pipes are interpreted as empty files with `FastQReader::from_filename` (and similarly for `FastaReader` and `SAMReader`)
- Fixes a bug in `p_distance_acgt` where longer sequences could be normalized incorrectly.
- Fixes a bug in `physiochemical` distance to ensure invalid sequences are not comparable

## [0.0.26] - 2026-03-06

### Added

- Adds the `sneaky_snake` pre-alignment filter for imposing an edit distance threshold
- Added convenience methods for checking the variant of `SeqSrc`
- Implemented `to_reverse` and `make_reverse` for `MaybeAligned<Alignment<_>>`
- Implemented `SequenceReadable` for profile sets
- Implemented `PartialOrd` for `Alignment` and `MaybeAligned`

### Changed

- Development features now only use internal documentation on GitHub
- Generalized sampling methods to accept any random generator (behind `rand` feature gate)
- Updated to use `rand` v0.10.0, which includes breaking changes (behind `rand` feature gate)

### Fixed

- Fixed the constructors for `SharedProfiles` to match those of `LocalProfiles`

## [0.0.25] - 2026-02-04

### Added

- Adds methods to pad and extend `Nucleotides` and `AminoAcids`

### Changed

- Zoe's MSRV is now 1.95 (nightly).

### Fixed

- Fixed Zoe to use the latest sync'd portable SIMD in Rust nightly 1.95. For earlier versions, try Rust nightly 1.94.

## [0.0.24] - 2026-01-26

### Added

- Stabilized the `dev-3pass` feature for performing a memory-efficient three-pass local alignment routine, as well as other helper algorithms
- Added `WithErrorContext` and `ResultWithErrorContext` traits using the new `ErrorWithContext` struct for updated error-handling
- Added `prepend_state`, `prepend_ciglet`, and `prepend_inc_op` to `AlignmentStates`
- Added `get_first_codon`, `get_last_codon`, and `get_tail_codon` to `GetCodons` trait, with mutable equivalents in `GetCodonsMut`
- Added `CodonExtension` trait for `[u8; 3]` with convenience codon characterization methods
- Added `StatesSequenceMut` trait and `AlignmentStates::as_mut_slice` to provide mutable access to ciglets while iterating/processing
- Added `ToCigletIterator` trait, implemented on structs which can be converted to an iterator of ciglets
- Added `LenInAlignment` trait, replacing the previous `match_len` and offering a more flexible API
- Added methods and implementations to iterate over CIGAR views
- Added `to_alignment` to convert `SamData` to `Alignment`
- Added ability to push tags to `SamTags`
- Added `InspectCigar` for checking for indels in CIGAR strings or `AlignmentStates`
- Added `VARIANTS` constants and index comparison methods for pHMMs (behind `dev-phmm` feature gate)
- Added row and column accessors to `TransitionParams` (behind `dev-phmm` and `alignment-diagnostics` feature gates)

### Changed

- Modified alignment methods on profiles to take a `SeqSrc` enum as an argument, allowing the returned alignment to properly reflect which sequence is the query and which is the reference
- Renamed alignment methods/functions to use the terminology `sw` instead of `smith_waterman` and `align` instead of `alignment`
- Alignment methods returning indices or ranges now return specialized structs
- The `arbitrary` module now uses specification structs to allow various restrictions to be enforced when generating *Zoe* data types. See the module level documentation for more details
- Updated error handling logic and style for `OrFail` trait
- Standalone function `zoe::data::err::open_nonempty_file` is now public
- `SharedProfiles` no longer holds the sequence as `Box<u8>`, instead using `&'a [u8]`
- Condensed the `PhmmParamKind` variants in the `visit_params` API (behind `dev-phmm` feature gate)

### Fixed

- Fixed spelling of `filter_to_dna_uanligned` to `filter_to_dna_unaligned` in trait `ToDNA`
- Fixed bug for parsing -128 in a weight matrix using `MatParser`

### Removed

- Removed the `match_len` method from CIGAR strings in favor of `LenInAlignment`
- Removed `CheckedCigar` in favor of `LenInAlignment` (checked methods are behind the `fuzzing` feature gate)

## [0.0.23] - 2025-11-24

### Added

- Added `nw_scalar_score` and `nw_scalar_alignment` for performing global sequence alignment
- Added random downsampling for iterators of known and unknown lengths in `iter_utils::sampling`
- Added the method `process_results` to more robustly work with iterators of results
- Added `get_aligned_query`, similar to `get_aligned_seqs` but returning only the query sequence
- Added additional getters and convenience methods on `SamTags` and `SamTagValue`
- Added `to_eq_x` to `Alignment` and `AlignmentStates`, which converts `M` to either `=` or `X` in the alignment
- Added `SequenceReadable` getter trait to record types and sequence types
- Added `from_ciglets_unchecked` and `from_cigar_unchecked` to `AlignmentStates`
- Added `decode_iter` to `KmerEncoder`
- Added `nw_score_from_path` for rescoring a global alignment (behind `alignment-diagnostics` feature gate)
- Introduced the `AlignmentAndSeqs` and `AminoAcidsIupacX` arbitrary wrappers (behind `fuzzing` feature gate)
- Added `visit_params` methods to pHMMs as a diagnostic tool for inspecting the parameters that are visited along a given path (behind `dev-phmm` and `alignment-diagnostics` feature gates)
- Added the ability to remove layers from a pHMM (behind `dev-phmm` and `alignment-diagnostics` feature gates)

### Changed

- `TryFrom` for `AlignmentStates` now merges adjacent ciglets with the same operation
- An iterator of ciglets now collects into a `Result<AlignmentStates, CigarError>` instead of `AlignmentStates`, and performs merging as above
- The view traits have been refactored so that all associated types are defined in the `ViewAssocTypes` trait
- `reborrow_view` has been added to allow invariant lifetimes to be shortened in views
- `Vec<u8>`, `&[u8]`, and `&mut [u8]` now implement the various view traits
- Pairs of methods accepting encoded and decoded k-mers have been merged
- `KmerCounter` has had its methods renamed from `insert` to `tally`
- Iterators over encoded k-mers from `KmerSet` now return owned values
- `KmerCollectionContains` is renamed to `FindKmersInSeq`
- The `kmer` module has been restructured to simplify the docs
- Implemented `std::fmt::Binary` for `ThreeBitEncodedKmer`, and added it as a trait bound to `AnyInt`
- `sw_score_from_path` and `sw_scalar_alignment_override` are now behind the `alignment-diagnostics` feature gate
- Modified the behavior of `AlignmentArbitrary` and `AlignmentStatesArbitrary` (behind `fuzzing` feature gate)
- Refactored the organization/visibility of pHMM code; modified `SamHmmParser` constructors; applied compact bit representation for Viterbi traceback; switched to eager evaluation for `next_index` and `prev_index` (behind `dev-phmm` feature gate)
- The inner fields of `SAMReader` and `FastQReader` are now properly private, and `SliceRange` is properly public

### Fixed

- The `fuzzing` feature now successfully compiles even when `dev-phmm` is not enabled
- Fixed another NaN error that would occur when certain transitions in a pHMM were zero probability (behind `dev-phmm` feature gate)

### Removed

- Removed checked methods from `KmerEncoder` (they only provided partial checking and proved not useful)

## [0.0.22] - 2025-09-25

### Added

- Added banded Smith Waterman implementation as a more memory-efficient alternative for long sequence alignment
- Added `HeaderReadable` getter trait for record types
- Added `slice_to_ref_range` method for `Alignment`, in order to slice/clip an alignment to a desired portion of the reference
- Added `CheckedCigar` trait for summing the lengths for operations consuming the query/reference (behind `fuzzing` feature fate)
- Implemented `Arbitrary` for `AlignmentStates` and `Alignment` along with additional wrapper types (behind `fuzzing` feature gate)
- Added Viterbi algorithm for `DomainPhmm` (behind `dev-phmm` feature gate)
- Implemented `Arbitrary` for `SemiLocalPhmm` and `DomainPhmm` (behind `fuzzing` and `dev-phmm` feature gates)
- Added `sw_scalar_alignment_override` for more flexible testing of dynamic programming alignment algorithms (behind `fuzzing` feature gate)

### Changed

- The wrapper types for generating arbitrary CIGAR strings have been modified (behind `fuzzing` feature gate)
- pHMM types and algorithms now rely on the more general `PhmmNumber` trait instead of `Float` (behind `dev-phmm` feature gate)

### Fixes

- `ProfileSets` is re-exported in the prelude
- Fixed the initialization of the first match score for the semilocal Viterbi algorithm (behind `dev-phmm` feature gate)
- Fixed the calculation of the end score for semilocal Viterbi algorithm to allow passing through the END state (behind `dev-phmm` feature gate)
- Avoid error with NaN that may appear when using the `score_from_path` function on local or domain pHMMs (behind `dev-phmm` feature gate)

## [0.0.21] - 2025-09-05

### Added

- Added `sw_simd_score_ends` for getting the score *and end coordinates* of the alignment
- Added byte index map for amino acids, BLOSUM scoring matrices, and PAM scoring matrices
- Added display implementation for `WeightMatrix`
- Added `get_subset` to `WeightMatrix` for subsetting a weight matrix with a different alphabet
- Added `parse_matrix` for parsing a `WeightMatrix` from a file at compile time
- Added accessor `byte_keys()` for `ByteIndexMap`
- Added unchecked constructors for `ScalarProfile` and `StripedProfile`
- Added `SamDataView` and `SamDataViewMut`
- Added `map` attribute syntax to `define_whichever` and `impl_traits`, so that a map can be applied when implementing iterator
- Added `dev-3pass` feature gate for additional alignment functions that return coordinates, as well as a three-pass alignment function with reduced memory usage
- Added `score_from_path` and `viterbi` for `LocalPhmm` (behind `dev-phmm` feature gate)
- Added `DomainPhmm`, along with `score_from_path` for it (behind `dev-phmm` feature gate)
- Added `SemiLocalPhmm`, along with `score_from_path` and `viterbi` for it (behind `dev-phmm` feature gate)

### Changed

- `MaybeAligned` now can hold other types besides `Alignment`, and score-only functions now return `MaybeAligned<u32>`
- `into_biased_matrix` has been renamed to `to_biased_matrix` and takes `&self`
- `WeightMatrix` is now imported under `data::matrices` in addition to `data`
- `WeightMatrix` now has an additional lifetime generic for the `ByteIndexMap`
- `WeightMatrix` no longer implements `Copy`
- The `@` symbol is no longer included at the beginning of a header in a `FastQ` record (the reader strips it, and the display implementation re-adds it)
- Added `tags` field to `SamData`, as well as the ability to opt out of storing the tags in `SamReader`
- Changed `Debug` impl of `CigarViewMut` and derived more traits
- Various Smith-Waterman profile set methods have been moved to trait methods
  for `ProfileSets`.
- Updated traceback in `viterbi` to not use nested vecs (behind `dev-phmm` feature gate)
- Removed `as_u32` from `Alignment`, since the integer type for scores has been standardized

### Fixes

- Fixes a bug in `AlignmentStates::add_ciglet()` for `inc` > 1

## [0.0.20] - 2025-08-18

### Added

- Added a portable, generic striped Smith-Waterman alignment function (full matrix version) and related convenience functions.
- Added `MaybeAligned` as the return type for alignments.
- Added `new_with_w*` constructors for `SharedProfiles` and `LocalProfiles` for balanced profile creation for a segment width.
- Added `ref_len` and `query_len` fields to the `Alignment` struct, as well as `to_reverse` and `make_reverse` methods.
- Added `IntoIterator` and `FromIterator` implementations for `AlignmentStates` as well as an `iter()` method.
- Added `StatesSequence` trait for working with slices/iterators of `Ciglet` elements.
- Added `PartialEq` between `Cigar` and `AlignmentStates` without allocating on the heap.
- Added structs `CigarView` and `CigarViewMut`.
- Added macros for easily implementing traits on enums and wrapper types (`define_whichever` and `impl_traits`).
- Added `score_from_path` and the Viterbi algorithm for `GlobalPhmm`.
- Added `CorePhmm` struct storing PHMM layers (without other end modules or model information).
- Added `LocalPhmm` and structs towards supporting other alignment modes in pHMMs.

### Changed

- `Alignment` now uses `AlignmentStates` instead of `Cigar`, and alignment algorithms return `MaybeAligned` with scores as `u32` instead of `u64`.
- Modified `ScalarProfile` for alignments to hold a reference to the weight matrix.
- Methods `into_*_profile()` for `Nucleotides` now returns balanced profiles for register widths of 256.
- Improved performance of profile creation.
- All pHMM functionality is behind the feature gate `dev-phmm`.
- Moved `clear` and `restrict` methods for views into a separate `Restrict` trait.
- Extend the lifetimes returned by `as_bytes` and other methods for non-mutable views.
- Changed the `Debug` format for `AlignmentStates`, and converted `AlignmentStates::reverse()` to `make_reverse` and `to_reverse`.
- Replace ad-hoc casting methods in `AnyInt` and `Float` with generic `cast_as` and `cast_from`.
- Improved error messages for `ScoringError`.
- Errors for FASTQ, FASTA, and SAM will save `PathBuf` information for display when opening a file.
- Implement `Ord` and `PartialOrd` for `Cigar` and `QualityScores`.
- Removes an extra allocation when calling `Cigar::is_valid`.

### Removed

- Removed `new_with_i8()` and `new_with_i16()` from `SharedProfiles` and `LocalProfiles`.
- Removed `i64` profiles from `LocalProfiles` and `SharedProfiles`.

### Fixed

- `GetCode` now correctly retrieves nested IO error codes even if the outer IO error doesn't have one.
- `sw_score_from_path` no longer panics if the query or reference are not long enough

## [0.0.19] - 2025-06-11

### Added

- Added accessor methods to `SamRow` enum variants; added `is_unmapped` to `SamData`.
- Added macros for facilitating floating point comparisons under the `fuzzing` feature
- Implemented `Arbitrary` for PHMM-related types under the `fuzzing feature
- Added `SamHmmWriter` for writing pHMMs to SAM model files
- Added `expanded_cigar_iter` for iterating over the operations in a CIGAR string
- Added `peek_op`, `next_if_op`, and other related helper methods to `CigletIterator`
- Added `IsValidDNA` strategies for non-ambiguous bases
- Exposed `AlignmentStates`, a struct for incrementally building up CIGAR strings
- Add `invert` method to `Alignment`
- Added `sw_score_from_path` to obtain the local smith waterman alignment score from a CIGAR string

### Changed

- MSRV bumped to 1.88 (nightly)
- Renamed `arbitrary` feature to `fuzzing`
- Add additional error checks and improve error messages for `FastQReader` and `FastaReader`.
- `SamData` is no longer boxed in `SamRow`; `SamAligned` and `SamInsertion` are now private.
- `merge_pair_using_reference` now includes clipping in the output.

## [0.0.18] - 2025-05-09

### Added

- An iterator of `Ciglet`s can now be collected into a `Result<Cigar, CigarError>`

### Fixed

- Specified dependencies.
- Corrected `SamParser` to handle case when all parameters are on one line

## [0.0.17] - 2025-05-06

### Added

- Introduce `ByteIndexCounts`, a generalization of `NucleotideCounts`
- Added an `Alignment` struct to improve the ergonomics of *Zoe*'s alignment algorithms

### Changed

- `from_filename` on the different readers now throw an error for empty files, and `from_readable` is introduced to enable the same check for any input type
- Implement `DoubleEndedIterator` for `CigletIterator`

## [0.0.16] - 2025-04-28

### Added

- Added new `From` and `TryFrom` implementations to sequence types
- Implemented `Arbitrary` for `KmerSet` when the `arbitrary` feature is enabled
- Added functions for retrieving the codons from `Nucleotides`
- Add `make_uppercase` to `RecodeNucleotides`
- Add `to_view` for downgrading mutable views to immutable views
- Add preliminary struct for representing profile hidden Markov models and parsing them from SAM model files.
- Added functions such as `find_next_aa` for locating aa translations within nucleotide sequences

### Changed

- `ToDNA` now has a blanket impl to support the trait being used on more types
- The `Arbitrary` implementation for `Kmer` can now generate non-graphic ASCII
- Many traits have been sealed to prevent SemVer breakage. They will be unsealed as the API stabilizes.
- Reduces restrictions for implementing `KmerEncoder`.

### Fixed

## [0.0.15] - 2025-04-11

### Added

- Added new DNA validation / recoding functions, including a SIMD-accelerated `is_acgtn_uc` function
- Added constant `DEFAULT_SIMD_LANES` to standardize SIMD lane count
- Added more comprehensive documentation and tests for DNA mapping and sanitzation functions
- Added impl for `TryFrom`, method `is_valid`, and enum `CigarError` for the CIGAR module.

### Changed

- Restructured DNA nucleotide validation and recoding using strategy enums:
  - `IsValidDNA` for validation strategies
  - `RefineDNAStrat` for filtering and/or recoding strategies
  - `RecodeDNAStrat` for recoding strategies
- Improved mapping functions for handling gaps and non-standard characters
- Improved translation code to handle user specified partial codons

### Fixed

- Fixed documentation inconsistencies in alphabet and mapping modules
- Apply U to T recoding where possible for DNA mappings

## [0.0.14] - 2025-03-18

### Added

- Implemented `Arbitrary` traits for amino acids, vecs of bounded length, and kmers
- Added `clear()` to various structs and traits.
- Added `starts_with_repeating` and `ends_with_repeating` to `ByteSubstring`
- Added consuming kmer sequence iterators
- Added `position` and `rposition` functions for range searching
- Added `align_with_cigar_iter` function
- Added `find_all_kmers` and `find_all_kmers_rev` with supporting methods

### Changed

- MSRV is now nightly 1.87; we switch to using `shift_elements_{left,right}` from upstream.
- Restructured `FrequencyTable` to use struct instead of trait
- Improved quality score documentation and `QualityStats` implementations
- Improved naming consistency and testing of alphabet mapping/checking functions.

### Fixed

- Fixes functions that map IUPAC to ACGTN like `recode_iupac_to_acgtn_uc()`.

## [0.0.13] - 2025-02-18

### Added

- Updated README notices for open-sourcing Zoe on Github!
- Added optional feature "arbitrary" to support fuzzing Zoe types
- Added supported for the *signed* striped SW scoring function (generally faster)
- Added set operations for k-mer sets and anew trait for finding k-mers in sequences
- Added support for restricted range searching in `ByteSubstring` and `FindKmers`
- Added `make_reverse_complement_simd` and `translate_to_stop` functions
- Added `SimdAnyInt` + `FromSameSignedness` traits to improve integer generics
- Added note / warning documentation styles

### Changed

- Profile set structs now use signed integers
- `SimpleWeightMatrix` and `BiasedWeightMatrix` are now `WeightMatrix`
- Improved AA translation efficiency
- Updates integer traits and implementations for `Cigar`
- Doc improvements

## [0.0.12] - 2025-01-22

### Added

- Added a k-mer module for membership and counting queries. A 3-bit k-mer encoder is initially provided.
- View types have been added to fundamental types (e.g., `Nucleotides`) and some record types (e.g., FASTQ).
- Added new documentation and this changelog.
- Adds license info, notices, and disclaimers

### Changed

- Zoe now uses Rust 2024.
- Major refactor of data modules, including visibility and traits implemented.
- The standard genetic code now uses `static` instead of lazy statics.
- Upates Cargo.toml metadata and revises how contributors are accounted

## [0.0.11] - 2024-12-20

- **Changed**: Updated documentation.
- **Fixed**: Bug fix for `ByteIndexMap` by adding synonym functionality to T and U.

## [0.0.10] - 2024-12-12

### Added

- Adds an initial Striped Smith-Waterman score algorithm.
- Lazy profile building ergonomics for unsigned integer types are also included.
- Created `ByteIndexMap` type and related ergonomics for mapping bytes.
- Adds a Bibliography document and updates README with a FAQ.

## [0.0.9] - 2024-12-11

### Changed

- Optimizes quality score median calculations via a new trait.
- The `test` feature is now conditional and not required for building Zoe.
- Updates the documentation.

## [0.0.8] - 2024-10-30

- **Changed**: Reduces allocations in `fuzzy_substring_match_simd`.
- **Fixed**: Corrects a performance-related off-by-one error in the fuzzy search function.

## [0.0.7] - 2024-10-04

- **Added**: Added optional dependency `multiversion` for SIMD functions.
- **Changed**: Improves correct handling of FASTA and FASTQ formats. The `rand` feature is now optional.

## [0.0.6] - 2024-09-18

- **Changed**: Improves amino acid translation using a custom perfect hash.
- **Removed**: Removes `ahash` dependency.

## [0.0.5] - 2024-09-17

- **Added**: Introduces the `find_k_repeating` algorithm to the search module.
- **Changed**: Improves correctness of Cigar string processing.
- **Removed**: Removes `atoi` dependency.

## [0.0.4] - 2024-09-12

- **Added**: DNA distance functions such as JC69 and TN93.

## [0.0.3] - 2024-09-04

- **Changed**: Improved string search capability and some re-organization.

## [0.0.2] - 2024-04-23

- **Changed**: A major refactor of Zoe.
- **Added**: Some search, validation, and alignment features put in place.

## [0.0.1] - 2023-12-07

- **Added**: Initial internal release. Provides various readers and types for bioinformatics data manipulation.

<!-- Versions -->
[0.0.39]: https://github.com/CDCgov/zoe/compare/v0.0.38...v0.0.39
[0.0.38]: https://github.com/CDCgov/zoe/compare/v0.0.37...v0.0.38
[0.0.37]: https://github.com/CDCgov/zoe/compare/v0.0.36...v0.0.37
[0.0.36]: https://github.com/CDCgov/zoe/compare/v0.0.35...v0.0.36
[0.0.35]: https://github.com/CDCgov/zoe/compare/v0.0.34...v0.0.35
[0.0.34]: https://github.com/CDCgov/zoe/compare/v0.0.33...v0.0.34
[0.0.33]: https://github.com/CDCgov/zoe/compare/v0.0.32...v0.0.33
[0.0.32]: https://github.com/CDCgov/zoe/compare/v0.0.31...v0.0.32
[0.0.31]: https://github.com/CDCgov/zoe/compare/v0.0.30...v0.0.31
[0.0.30]: https://github.com/CDCgov/zoe/compare/v0.0.29...v0.0.30
[0.0.29]: https://github.com/CDCgov/zoe/compare/v0.0.28...v0.0.29
[0.0.28]: https://github.com/CDCgov/zoe/compare/v0.0.27...v0.0.28
[0.0.27]: https://github.com/CDCgov/zoe/compare/v0.0.26...v0.0.27
[0.0.26]: https://github.com/CDCgov/zoe/compare/v0.0.25...v0.0.26
[0.0.25]: https://github.com/CDCgov/zoe/compare/v0.0.24...v0.0.25
[0.0.24]: https://github.com/CDCgov/zoe/compare/v0.0.23...v0.0.24
[0.0.23]: https://github.com/CDCgov/zoe/compare/v0.0.22...v0.0.23
[0.0.22]: https://github.com/CDCgov/zoe/compare/v0.0.21...v0.0.22
[0.0.21]: https://github.com/CDCgov/zoe/compare/v0.0.20...v0.0.21
[0.0.20]: https://github.com/CDCgov/zoe/compare/v0.0.19...v0.0.20
[0.0.19]: https://github.com/CDCgov/zoe/compare/v0.0.18...v0.0.19
[0.0.18]: https://github.com/CDCgov/zoe/compare/v0.0.17...v0.0.18
[0.0.17]: https://github.com/CDCgov/zoe/compare/v0.0.16...v0.0.17
[0.0.16]: https://github.com/CDCgov/zoe/compare/v0.0.15...v0.0.16
[0.0.15]: https://github.com/CDCgov/zoe/compare/v0.0.14...v0.0.15
[0.0.14]: https://github.com/CDCgov/zoe/compare/v0.0.13...v0.0.14
[0.0.13]: https://github.com/CDCgov/zoe/compare/v0.0.12...v0.0.13
[0.0.12]: https://github.com/CDCgov/zoe/compare/v0.0.11...v0.0.12
[0.0.11]: https://github.com/CDCgov/zoe/compare/v0.0.10...v0.0.11
[0.0.10]: https://github.com/CDCgov/zoe/compare/v0.0.9...v0.0.10
[0.0.9]: https://github.com/CDCgov/zoe/compare/v0.0.8...v0.0.9
[0.0.8]: https://github.com/CDCgov/zoe/compare/v0.0.7...v0.0.8
[0.0.7]: https://github.com/CDCgov/zoe/compare/v0.0.6...v0.0.7
[0.0.6]: https://github.com/CDCgov/zoe/compare/v0.0.5...v0.0.6
[0.0.5]: https://github.com/CDCgov/zoe/compare/v0.0.4...v0.0.5
[0.0.4]: https://github.com/CDCgov/zoe/compare/v0.0.3...v0.0.4
[0.0.3]: https://github.com/CDCgov/zoe/compare/v0.0.2...v0.0.3
[0.0.2]: https://github.com/CDCgov/zoe/compare/v0.0.1...v0.0.2
[0.0.1]: https://github.com/CDCgov/zoe/releases/tag/v0.0.1

<!-- Links -->
[keep a changelog]: https://keepachangelog.com/en/1.0.0/
[semantic versioning]: https://semver.org/spec/v2.0.0.html
[sam phmm]: https://tr.soe.ucsc.edu/research/technical-reports/UCSC-CRL-96-22
