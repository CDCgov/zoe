//! Structs and types for CIGAR strings.

use crate::{
    DEFAULT_SIMD_LANES,
    alignment::{AlignOp, AlignmentStates},
    data::CheckSequence,
};
use core::fmt::NumBuffer;
use std::str::FromStr;

#[cfg(test)]
mod test;

mod error;
mod iter;
mod views;

pub use error::*;
pub use iter::*;
pub use views::*;

/// A [CIGAR string] of increment-operation pairs used in sequence alignment.
///
/// [`Cigar`] internally stores an unvalidated vector of bytes, which makes it
/// efficient for reading and displaying. An empty or missing CIGAR string is
/// stored as an empty vector, but is displayed as `*` (and can be parsed from
/// `*`).
///
/// Some algorithms in *Zoe* assume that a CIGAR string meets certain
/// assumptions, in which case these are documented. Otherwise, a CIGAR string
/// may contain arbitrary data, such as through [`from_vec_unchecked`].
///
/// For an alternative data type which stores the increment-operation pairs
/// directly (and hence has more data quality guarantees), see
/// [`AlignmentStates`].
///
/// [CIGAR string]:
///     https://en.wikipedia.org/wiki/Sequence_alignment#CIGAR_Format
/// [`from_vec_unchecked`]: Cigar::from_vec_unchecked
#[derive(Clone, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct Cigar(Vec<u8>);

/// The number of bytes in a [`usize`]. This varies based on the target
/// architecture.
#[cfg(target_pointer_width = "16")]
const USIZE_WIDTH: usize = 5;
/// The number of bytes in a [`usize`]. This varies based on the target
/// architecture.
#[cfg(target_pointer_width = "32")]
const USIZE_WIDTH: usize = 10;
/// The number of bytes in a [`usize`]. This varies based on the target
/// architecture.
#[cfg(target_pointer_width = "64")]
const USIZE_WIDTH: usize = 20;

impl Cigar {
    /// Retrieves the underlying byte string from the CIGAR string.
    #[inline]
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        self.0.as_slice()
    }

    /// Creates a CIGAR string from a Vec of bytes without checking for
    /// validity.
    ///
    /// If `*` is passed, this is replaced with [`Cigar::new`].
    #[inline]
    #[must_use]
    pub fn from_vec_unchecked(v: Vec<u8>) -> Self {
        if v == b"*" { Cigar::new() } else { Cigar(v) }
    }

    /// Creates a CIGAR string from a slice of bytes without checking for
    /// validity.
    ///
    /// If `*` is passed, this is replaced with [`Cigar::new`].
    #[inline]
    #[must_use]
    pub fn from_slice_unchecked<T: AsRef<[u8]>>(v: T) -> Self {
        Cigar::from_vec_unchecked(v.as_ref().to_vec())
    }

    /// Creates a CIGAR string from an iterator of ciglets without checking for
    /// validity.
    pub fn from_ciglets_unchecked<I>(ciglets: I) -> Self
    where
        I: IntoIterator<Item = Ciglet>, {
        let mut cigar = Vec::new();

        for ciglet in ciglets {
            cigar.push_formatted_ciglet(ciglet);
        }

        Cigar(cigar)
    }

    /// Creates a new empty CIGAR string.
    #[inline]
    #[must_use]
    pub const fn new() -> Self {
        Cigar(Vec::new())
    }

    /// Returns an iterator over the contained [`Ciglet`] values.
    #[inline]
    #[must_use]
    pub fn iter(&self) -> CigletIteratorChecked<'_> {
        CigletIteratorChecked::new(&self.0)
    }

    /// Returns an iterator over the contained [`Ciglet`] values, truncating on
    /// the first error.
    #[inline]
    #[must_use]
    pub fn iter_unchecked(&self) -> CigletIterator<'_> {
        CigletIterator::new(&self.0)
    }

    /// Returns an iterator over the opcodes in the CIGAR string, with each
    /// repeated the number of times specified in the CIGAR string.
    #[inline]
    pub fn expanded_cigar_iter(&self) -> impl Iterator<Item = AlignOp> {
        self.iter_unchecked()
            .flat_map(|Ciglet { inc, op }| std::iter::repeat_n(op, inc))
    }

    /// Validates that a CIGAR only contains valid increment-operation pairs.
    ///
    /// Specifically, the assumptions that are checked are:
    ///
    /// - The CIGAR operations must be among `M, I, D, N, S, H, P, X, =`
    /// - Every operation in the CIGAR string must have a preceding increment
    /// - Every increment must be followed by an operation
    /// - The increment for each operation must be non-zero and less than
    ///   [`usize::MAX`]
    ///
    /// This does not confirm that adjacent operations are distinct.
    #[inline]
    #[must_use]
    pub fn is_valid(&self) -> bool {
        Self::check_for_err(&self.0).is_ok()
    }

    /// Checks for errors in the CIGAR string, returning the particular
    /// [`CigarError`] if one is present.
    ///
    /// See the documentation for [`CigletIteratorChecked`] for a list of the
    /// assumptions that are checked.
    fn check_for_err(bytes: &[u8]) -> Result<(), CigarError> {
        if bytes == b"*" || bytes.is_empty() {
            return Ok(());
        }
        for ciglet in CigletIteratorChecked::new(bytes) {
            ciglet?;
        }
        Ok(())
    }
}

impl Default for Cigar {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl std::fmt::Display for Cigar {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        if self.0.is_empty() || self.0 == b"*" {
            write!(f, "*")
        } else if self.0.is_ascii() {
            // SAFETY: we just checked it is ASCII and ASCII is valid UTF8.
            f.write_str(unsafe { std::str::from_utf8_unchecked(&self.0) })
        } else {
            f.write_str(&String::from_utf8_lossy(&self.0))
        }
    }
}

impl std::fmt::Debug for Cigar {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // We don't want Debug to lose information in the case of non-graphic
        // ASCII
        if self.0.is_graphic_simd::<{ DEFAULT_SIMD_LANES }>() {
            write!(f, "Cigar({})", str::from_utf8(&self.0).unwrap())
        } else {
            // Use ? instead of #? to keep it on a single line
            write!(f, "Cigar({:?})", self.0)
        }
    }
}

impl From<Cigar> for Vec<u8> {
    #[inline]
    fn from(value: Cigar) -> Self {
        value.0
    }
}

impl TryFrom<String> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(s: String) -> Result<Self, Self::Error> {
        Cigar::try_from(s.into_bytes())
    }
}

impl TryFrom<&String> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(s: &String) -> Result<Self, Self::Error> {
        Cigar::try_from(s.as_bytes())
    }
}

impl TryFrom<&mut String> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(s: &mut String) -> Result<Self, Self::Error> {
        Cigar::try_from(s.as_bytes())
    }
}

impl TryFrom<Vec<u8>> for Cigar {
    type Error = CigarError;

    fn try_from(bytes: Vec<u8>) -> Result<Self, Self::Error> {
        Self::check_for_err(&bytes)?;
        Ok(Cigar::from_vec_unchecked(bytes))
    }
}

impl TryFrom<&Vec<u8>> for Cigar {
    type Error = CigarError;

    fn try_from(v: &Vec<u8>) -> Result<Self, Self::Error> {
        Cigar::try_from(v.clone())
    }
}

impl TryFrom<&mut Vec<u8>> for Cigar {
    type Error = CigarError;

    fn try_from(v: &mut Vec<u8>) -> Result<Self, Self::Error> {
        Cigar::try_from(v.clone())
    }
}

impl<const N: usize> TryFrom<[u8; N]> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(v: [u8; N]) -> Result<Self, Self::Error> {
        Cigar::try_from(v.to_vec())
    }
}

impl TryFrom<&[u8]> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(v: &[u8]) -> Result<Self, Self::Error> {
        Cigar::try_from(v.to_owned())
    }
}

impl TryFrom<&mut [u8]> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(v: &mut [u8]) -> Result<Self, Self::Error> {
        Cigar::try_from(v.to_vec())
    }
}

impl<const N: usize> TryFrom<&[u8; N]> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(v: &[u8; N]) -> Result<Self, Self::Error> {
        Cigar::try_from(v.to_vec())
    }
}

impl<const N: usize> TryFrom<&mut [u8; N]> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(v: &mut [u8; N]) -> Result<Self, Self::Error> {
        Cigar::try_from(v.to_vec())
    }
}

impl FromStr for Cigar {
    type Err = CigarError;

    #[inline]
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Cigar::try_from(s.as_bytes())
    }
}

impl TryFrom<&str> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(s: &str) -> Result<Self, Self::Error> {
        Cigar::try_from(s.as_bytes())
    }
}

impl TryFrom<&mut str> for Cigar {
    type Error = CigarError;

    #[inline]
    fn try_from(s: &mut str) -> Result<Self, Self::Error> {
        Cigar::try_from(s.as_bytes())
    }
}

/// An extension trait for `Vec<u8>` allowing a ciglet to be formatted into the
/// buffer.
pub(crate) trait FormatCigletForCigarVec {
    /// Extends the buffer with the formatted `ciglet`.
    fn push_formatted_ciglet(&mut self, ciglet: Ciglet);
}

impl FormatCigletForCigarVec for Vec<u8> {
    #[inline]
    fn push_formatted_ciglet(&mut self, ciglet: Ciglet) {
        let mut buff = NumBuffer::new();
        self.extend_from_slice(ciglet.inc.format_into(&mut buff).as_bytes());
        self.push(ciglet.op as u8);
    }
}

/// A single increment-opcode pair.
///
/// This is yielded when iterating over a [`Cigar`] string. One can also collect
/// an iterator of [`Ciglet`]s into a `Result<Cigar, CigarError>`.
#[derive(Copy, Clone, PartialEq, Eq, Hash)]
pub struct Ciglet {
    /// Increment or repetition count.
    pub inc: usize,
    /// Alignment operation code.
    pub op:  AlignOp,
}

impl PartialEq<AlignmentStates> for Cigar {
    #[inline]
    fn eq(&self, other: &AlignmentStates) -> bool {
        other.eq(self)
    }
}

impl std::fmt::Display for Ciglet {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}{}", self.inc, self.op)
    }
}

impl std::fmt::Debug for Ciglet {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "({},{})", self.inc, self.op)
    }
}

impl FromIterator<Ciglet> for Result<Cigar, CigarError> {
    /// Converts an iterator of [`Ciglet`]s into a [`Cigar`] string, and checks
    /// that the result is valid.
    #[inline]
    fn from_iter<T: IntoIterator<Item = Ciglet>>(data: T) -> Self {
        let mut byte_string = Vec::new();

        for ciglet in data {
            if ciglet.inc == 0 {
                return Err(CigarError::IncZero);
            }

            byte_string.push_formatted_ciglet(ciglet);
        }

        Ok(Cigar(byte_string))
    }
}

/// A trait allowing the length of the query or reference in an alignment to be
/// re-computed for CIGAR-like data.
///
/// This is implemented for anything that can be converted into an iterator of
/// [`Ciglet`] values via the trait [`ToCigletIterator`].
pub trait CigarLengths {
    /// Sums lengths for operations `M`, `D`, `N`, `X`, and `=`, which is the
    /// length of the reference that is included in the alignment.
    #[must_use]
    fn ref_residues_consumed(&self) -> usize;

    /// Sums lengths for operations `M`, `I`, `S`, `X`, `=`, which is the length
    /// of the query that is included in the alignment.
    #[must_use]
    fn query_residues_consumed(&self) -> usize;

    /// A checked version of [`ref_residues_consumed`], returning `None` on
    /// overflow.
    ///
    /// [`ref_residues_consumed`]: CigarLengths::ref_residues_consumed
    #[must_use]
    fn ref_residues_consumed_checked(&self) -> Option<usize>;

    /// A checked version of [`query_residues_consumed`], returning `None` on
    /// overflow.
    ///
    /// [`query_residues_consumed`]: CigarLengths::query_residues_consumed
    #[must_use]
    fn query_residues_consumed_checked(&self) -> Option<usize>;
}

impl<T> CigarLengths for T
where
    T: ToCigletIterator,
{
    #[inline]
    fn ref_residues_consumed(&self) -> usize {
        self.to_ciglet_iterator()
            .filter_map(|ciglet| ciglet.op.consumes_ref().then_some(ciglet.inc))
            .sum()
    }

    #[inline]
    fn query_residues_consumed(&self) -> usize {
        self.to_ciglet_iterator()
            .filter_map(|ciglet| ciglet.op.consumes_query().then_some(ciglet.inc))
            .sum()
    }

    #[inline]
    fn ref_residues_consumed_checked(&self) -> Option<usize> {
        self.to_ciglet_iterator()
            .filter_map(|ciglet| ciglet.op.consumes_ref().then_some(ciglet.inc))
            .try_fold(0, usize::checked_add)
    }

    #[inline]
    fn query_residues_consumed_checked(&self) -> Option<usize> {
        self.to_ciglet_iterator()
            .filter_map(|ciglet| ciglet.op.consumes_query().then_some(ciglet.inc))
            .try_fold(0, usize::checked_add)
    }
}

#[deprecated(since = "0.0.38", note = "Use CigarLengths instead")]
pub trait LenInAlignment: CigarLengths {
    /// See [`CigarLengths::ref_residues_consumed`]
    #[must_use]
    #[deprecated(since = "0.0.38", note = "Use CigarLengths::ref_residues_consumed instead")]
    fn ref_len_in_alignment(&self) -> usize;

    /// See [`CigarLengths::query_residues_consumed`]
    #[must_use]
    #[deprecated(since = "0.0.38", note = "Use CigarLengths::query_residues_consumed instead")]
    fn query_len_in_alignment(&self) -> usize;

    /// See [`CigarLengths::ref_residues_consumed_checked`]
    #[must_use]
    #[deprecated(since = "0.0.38", note = "Use CigarLengths::ref_residues_consumed_checked instead")]
    fn ref_len_in_alignment_checked(&self) -> Option<usize>;

    /// See [`CigarLengths::query_residues_consumed_checked`]
    #[must_use]
    #[deprecated(since = "0.0.38", note = "Use CigarLengths::query_residues_consumed_checked instead")]
    fn query_len_in_alignment_checked(&self) -> Option<usize>;
}

#[allow(deprecated)]
impl<T: CigarLengths> LenInAlignment for T {
    fn ref_len_in_alignment(&self) -> usize {
        self.ref_residues_consumed()
    }

    fn query_len_in_alignment(&self) -> usize {
        self.query_residues_consumed()
    }

    fn ref_len_in_alignment_checked(&self) -> Option<usize> {
        self.ref_residues_consumed_checked()
    }

    fn query_len_in_alignment_checked(&self) -> Option<usize> {
        self.query_residues_consumed_checked()
    }
}

/// A trait enabling inspection of a CIGAR string (or similar struct) for
/// certain conditions.
pub trait InspectCigar {
    /// Returns whether the alignment contains any insertions (`I`) or deletions
    /// (`D`).
    #[must_use]
    fn has_indels(&self) -> bool;
}

impl<T> InspectCigar for T
where
    T: ToCigletIterator,
{
    #[inline]
    fn has_indels(&self) -> bool {
        self.to_ciglet_iterator().any(|c| matches!(c.op, AlignOp::I | AlignOp::D))
    }
}
