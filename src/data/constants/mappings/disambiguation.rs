//! Functionality for analyzing ambiguous IUPAC bases.

use crate::{data::err::impl_err_conv, iter_utils::ProcessResultsExt};
use std::{error::Error, fmt::Display, ops::BitOr};

/// A look-up table for disambiguating or merging IUPAC nucleotides.
///
/// See the [IUPAC definitions](https://www.bioinformatics.org/sms/iupac.html)
/// for more details.
pub struct DnaDisambiguation;

impl DnaDisambiguation {
    /// The look-up table used for disambiguation.
    const TABLE: &[u8; 256] = &IUPAC_DISAMBIGUATION;

    /// The inverse of [`DnaDisambiguation::TABLE`], for converting an encoded
    /// set of possible bases back to an IUPAC residue.
    const INV_TABLE: &[u8; 16] = b".ACMGRSVTWYHKDBN";

    /// Encodes a single base into a four-bit encoding using [`MAYBE_A`],
    /// [`MAYBE_C`], [`MAYBE_G`], and [`MAYBE_T`]. If a non-IUPAC base is
    /// passed, then `None` is returned.
    #[inline]
    fn encode(base: u8) -> Option<u8> {
        let encoded = Self::encode_unchecked(base);
        (encoded > 0).then_some(encoded)
    }

    /// Similar to [`DnaDisambiguation::encode`], but without checking for
    /// validity of the base.
    ///
    /// If a non-IUPAC base is passed, then 0 is returned.
    #[inline]
    fn encode_unchecked(base: u8) -> u8 {
        Self::TABLE[base as usize]
    }

    /// Decodes a single four-bit-encoded base (using [`MAYBE_A`], [`MAYBE_C`],
    /// [`MAYBE_G`], and [`MAYBE_T`]) back to an IUPAC residue. If no bits were
    /// set, then `None` is returned.
    #[inline]
    fn decode(encoded: u8) -> Option<u8> {
        (encoded > 0).then_some(Self::decode_unchecked(encoded))
    }

    /// Similar to [`DnaDisambiguation::decode`], but without checking for a set
    /// bit.
    ///
    /// If 0 is passed, then `.` is returned.
    #[inline]
    fn decode_unchecked(encoded: u8) -> u8 {
        Self::INV_TABLE[encoded as usize]
    }

    /// Returns whether the codon potentially codes for a stop codon under the
    /// standard genetic code (`TAA`, `TAG`, or `TGA`).
    ///
    /// Note that `NNN` returns `true`.
    #[must_use]
    pub fn maybe_std_stop_codon(codon: [u8; 3]) -> bool {
        // Check that first base is possibly `T`, second base is possibly `A` or
        // `G`, third base is possibly `A` or `G`, and either the second or
        // third base is possibly `A`.
        Self::maybe_t(codon[0]) && {
            let encoded1 = Self::encode_unchecked(codon[1]);
            let encoded2 = Self::encode_unchecked(codon[2]);
            (encoded1 & (MAYBE_A | MAYBE_G) > 0)
                && (encoded2 & (MAYBE_A | MAYBE_G) > 0)
                && ((encoded1 | encoded2) & MAYBE_A > 0)
        }
    }

    /// Merges an iterator of IUPAC bases into the appropriate IUPAC symbol that
    /// can represent all of them.
    ///
    /// ## Example
    ///
    /// ```
    /// # use zoe::data::mappings::{DnaDisambiguation, DnaMergeError};
    /// // Y = C or T, H = A or C or T
    /// let bases = b"AcY".into_iter().cloned();
    /// assert_eq!(DnaDisambiguation::merge(bases), Ok(b'H'));
    ///
    /// // N can be any base, so merging produces N
    /// let bases = b"AN".into_iter().cloned();
    /// assert_eq!(DnaDisambiguation::merge(bases), Ok(b'N'));
    ///
    /// // E is not valid IUPAC
    /// let bases = b"ABCDEF".into_iter().cloned();
    /// assert_eq!(DnaDisambiguation::merge(bases), Err(DnaMergeError::NonIupacBase(b'E')));
    /// ```
    ///
    /// ## Errors
    ///
    /// [`DnaMergeError`] is returned if any bases are non-IUPAC or if the
    /// iterator is empty.
    pub fn merge(bases: impl IntoIterator<Item = u8>) -> Result<u8, DnaMergeError> {
        // Note that round trips are lossy unless only canonical bases are used.
        // For example, ACY -> H -> ACT

        let encoded = bases
            .into_iter()
            .map(|base| Self::encode(base).ok_or(base))
            .process_results(|iter| iter.fold(0, BitOr::bitor));

        let encoded = match encoded {
            Ok(encoded) => encoded,
            Err(bad_base) => return Err(DnaMergeError::NonIupacBase(bad_base)),
        };

        match Self::decode(encoded) {
            Some(base) => Ok(base),
            None => Err(DnaMergeError::EmptyIter),
        }
    }

    /// Similar to [`DnaDisambiguation::merge`], but without checking for the
    /// validity of the IUPAC bases or the size of the iterator.
    ///
    /// Non-IUPAC bases are ignored, and if no valid IUPAC bases are present in
    /// the iterator, then `.` is returned.
    pub fn merge_unchecked(bases: impl IntoIterator<Item = u8>) -> u8 {
        let encoded = bases.into_iter().map(Self::encode_unchecked).fold(0, BitOr::bitor);
        Self::decode_unchecked(encoded)
    }

    /// Returns whether the `base` potentially represents `A`.
    #[must_use]
    pub fn maybe_a(base: u8) -> bool {
        Self::encode_unchecked(base) & MAYBE_A > 0
    }

    /// Returns whether the `base` potentially represents `C`.
    #[must_use]
    pub fn maybe_c(base: u8) -> bool {
        Self::encode_unchecked(base) & MAYBE_C > 0
    }

    /// Returns whether the `base` potentially represents `G`.
    #[must_use]
    pub fn maybe_g(base: u8) -> bool {
        Self::encode_unchecked(base) & MAYBE_G > 0
    }

    /// Returns whether the `base` potentially represents `T`.
    #[must_use]
    pub fn maybe_t(base: u8) -> bool {
        Self::encode_unchecked(base) & MAYBE_T > 0
    }

    /// Returns whether the `base` potentially represents `A` or `C`.
    #[must_use]
    pub fn maybe_ac(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_A | MAYBE_C) > 0
    }

    /// Returns whether the `base` potentially represents `A` or `G`.
    #[must_use]
    pub fn maybe_ag(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_A | MAYBE_G) > 0
    }

    /// Returns whether the `base` potentially represents `A` or `T`.
    #[must_use]
    pub fn maybe_at(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_A | MAYBE_T) > 0
    }

    /// Returns whether the `base` potentially represents `C` or `G`.
    #[must_use]
    pub fn maybe_cg(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_C | MAYBE_G) > 0
    }

    /// Returns whether the `base` potentially represents `C` or `T`.
    #[must_use]
    pub fn maybe_ct(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_C | MAYBE_T) > 0
    }

    /// Returns whether the `base` potentially represents `G` or `T`.
    #[must_use]
    pub fn maybe_gt(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_G | MAYBE_T) > 0
    }

    /// Returns whether the `base` potentially represents `A`, `C`, or `G`.
    #[must_use]
    pub fn maybe_acg(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_A | MAYBE_C | MAYBE_G) > 0
    }

    /// Returns whether the `base` potentially represents `A`, `C`, or `T`.
    #[must_use]
    pub fn maybe_act(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_A | MAYBE_C | MAYBE_T) > 0
    }

    /// Returns whether the `base` potentially represents `A`, `G`, or `T`.
    #[must_use]
    pub fn maybe_agt(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_A | MAYBE_G | MAYBE_T) > 0
    }

    /// Returns whether the `base` potentially represents `A`, `G`, or `T`.
    #[must_use]
    pub fn maybe_cgt(base: u8) -> bool {
        Self::encode_unchecked(base) & (MAYBE_C | MAYBE_G | MAYBE_T) > 0
    }

    /// Returns whether the `base` is valid IUPAC, and hence represents either
    /// `A`, `C`, `G`, or `T`.
    #[must_use]
    pub fn maybe_acgt(base: u8) -> bool {
        Self::encode_unchecked(base) > 0
    }
}

/// The bit used to represent an IUPAC code potentially representing `A`.
const MAYBE_A: u8 = 0b0001;
/// The bit used to represent an IUPAC code potentially representing `C`.
const MAYBE_C: u8 = 0b0010;
/// The bit used to represent an IUPAC code potentially representing `G`.
const MAYBE_G: u8 = 0b0100;
/// The bit used to represent an IUPAC code potentially representing `T`.
const MAYBE_T: u8 = 0b1000;

/// The look-up table used in [`DnaDisambiguation`], where each index represents
/// a byte and each value has bits set to indicate which bases it might
/// represent.
const IUPAC_DISAMBIGUATION: [u8; 256] = {
    /// A helper function for constructing [`IUPAC_DISAMBIGUATION`], which sets
    /// the value for the uppercase and lowercase `byte`.
    const fn fill(byte: u8, to: &[u8], out: &mut [u8; 256]) {
        let lower = byte.to_ascii_lowercase();
        let upper = byte.to_ascii_uppercase();

        let mut to_encoded = 0;
        let mut i = 0;
        while i < to.len() {
            let bit = match to[i] {
                b'A' => MAYBE_A,
                b'C' => MAYBE_C,
                b'G' => MAYBE_G,
                b'T' => MAYBE_T,
                _ => panic!("Invalid byte found"),
            };
            to_encoded |= bit;
            i += 1;
        }

        out[lower as usize] = to_encoded;
        out[upper as usize] = to_encoded;
    }

    let mut out = [0; 256];

    fill(b'A', b"A", &mut out);
    fill(b'C', b"C", &mut out);
    fill(b'G', b"G", &mut out);
    fill(b'T', b"T", &mut out);
    fill(b'U', b"T", &mut out);
    fill(b'R', b"AG", &mut out);
    fill(b'Y', b"CT", &mut out);
    fill(b'S', b"GC", &mut out);
    fill(b'W', b"AT", &mut out);
    fill(b'K', b"GT", &mut out);
    fill(b'M', b"AC", &mut out);
    fill(b'B', b"CGT", &mut out);
    fill(b'D', b"AGT", &mut out);
    fill(b'H', b"ACT", &mut out);
    fill(b'V', b"ACG", &mut out);
    fill(b'N', b"ACGT", &mut out);

    out
};

/// An error that can occur when merging DNA bases in
/// [`DnaDisambiguation::merge`].
#[derive(Copy, Clone, Eq, PartialEq, Hash, Debug)]
pub enum DnaMergeError {
    /// The iterator of bases to merge was empty.
    EmptyIter,
    /// A non-IUPAC base was found.
    NonIupacBase(u8),
}

impl Display for DnaMergeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            DnaMergeError::EmptyIter => write!(f, "The iterator of bases was empty"),
            DnaMergeError::NonIupacBase(bad_base) => write!(f, "A non-IUPAC base was found: {}", bad_base as char),
        }
    }
}

impl Error for DnaMergeError {}
impl_err_conv!(DnaMergeError);
