use crate::{
    data::mappings::DNA_COUNT_PROFILE_MAP,
    math::{FromSameSignedness, Uint},
};
use std::{
    ops::{Add, AddAssign},
    simd::{SimdElement, num::SimdUint, prelude::*},
};

/// Nucleotide count statistics for A, C, G, T/U, N, - (or gaps), other valid
/// IUPAC codes, and invalid codes.
///
/// The weight is also added per value and can be any unsigned integer, but
/// frequently PHRED scores are used. Ensure the integer width is sufficient to
/// avoid overflow / wrapping behavior for your use case.
///
/// A value of 0 across the counts is interpreted as containing no data.
#[derive(Copy, Clone, Eq, PartialEq, Hash, Debug)]
pub struct NucleotideCountWeight<T: Uint> {
    counts:  [T; 8],
    weights: [T; 8],
}

pub struct CountWeight<T>(pub T, pub T);

impl<T> NucleotideCountWeight<T>
where
    T: Uint,
{
    /// Creates a new [`NucleotideCountWeight`] object with counts and weights initialized to 0.
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        NucleotideCountWeight {
            counts:  [T::ZERO; 8],
            weights: [T::ZERO; 8],
        }
    }

    /// Check if no data has been computed for this count (all zero).
    pub fn is_empty(&self) -> bool {
        self.counts == [T::ZERO; 8]
    }

    /// Gets the count and weight of the base A.
    #[inline]
    #[must_use]
    pub fn a(&self) -> CountWeight<T> {
        CountWeight(self.counts[0], self.weights[0])
    }

    /// Gets the count and weight of the base C.
    #[inline]
    #[must_use]
    pub fn c(&self) -> CountWeight<T> {
        CountWeight(self.counts[1], self.weights[1])
    }

    /// Gets the count and weight of the base G.
    #[inline]
    #[must_use]
    pub fn g(&self) -> CountWeight<T> {
        CountWeight(self.counts[2], self.weights[2])
    }

    /// Gets the count and weight of the bases T and U.
    #[inline]
    #[must_use]
    pub fn t(&self) -> CountWeight<T> {
        CountWeight(self.counts[3], self.weights[3])
    }

    /// Gets the count and weight of the base N.
    #[inline]
    #[must_use]
    pub fn n(&self) -> CountWeight<T> {
        CountWeight(self.counts[4], self.weights[4])
    }

    /// Gets the count and weight of gaps.
    #[inline]
    #[must_use]
    pub fn gap(&self) -> CountWeight<T> {
        CountWeight(self.counts[5], self.weights[5])
    }

    /// Gets the count and weight of other characters which are valid IUPAC.
    #[inline]
    #[must_use]
    pub fn other(&self) -> CountWeight<T> {
        CountWeight(self.counts[6], self.weights[6])
    }

    /// Gets the count and weight of characters which are not valid IUPAC.
    #[inline]
    #[must_use]
    pub fn invalid(&self) -> CountWeight<T> {
        CountWeight(self.counts[7], self.weights[7])
    }

    /// Gets the [`CountWeight`] for the mapped base, ignoring case.
    #[inline]
    #[must_use]
    pub fn get(&self, base: u8) -> CountWeight<T> {
        let idx = DNA_COUNT_PROFILE_MAP[base] as usize;
        CountWeight(self.counts[idx], self.weights[idx])
    }

    /// Gets the total count of the bases A, C, G, and T/U (excludes weights).
    #[inline]
    #[must_use]
    pub fn total_acgt(&self) -> T
    where
        T: Add<Output = T>, {
        self.counts[..4].iter().fold(T::ZERO, |acc, &v| acc + v)
    }

    /// Gets the total count of the bases A, C, G, T/U, and N (excludes weights).
    #[inline]
    #[must_use]
    pub fn total_acgtn(&self) -> T
    where
        T: Add<Output = T>, {
        self.counts[..5].iter().fold(T::ZERO, |acc, &v| acc + v)
    }

    /// Gets the total count of the bases A, C, G, T/U, and N, as well as gaps
    /// (excludes weights).
    #[inline]
    #[must_use]
    pub fn total_acgtn_gap(&self) -> T
    where
        T: Add<Output = T>, {
        self.counts[..6].iter().fold(T::ZERO, |acc, &v| acc + v)
    }

    /// Gets the total count of valid IUPAC codes, including regular gaps
    /// (excludes weights).
    #[inline]
    #[must_use]
    pub fn total_valid(&self) -> T
    where
        T: Add<Output = T>, {
        self.counts[..7].iter().fold(T::ZERO, |acc, &v| acc + v)
    }

    /// The most frequent allele for A, C, G, T, and N. In case of ties, the
    /// weight is used and then the total order `A > C > G > T > N`.
    #[inline]
    #[must_use]
    #[allow(clippy::needless_range_loop)]
    pub fn plurality_acgtn(&self) -> u8 {
        let mut max_count = self.counts[0];
        let mut max_idx = 0;
        for i in 1..5 {
            if self.counts[i] > max_count || (self.counts[i] == max_count && self.weights[i] > self.weights[max_idx]) {
                max_count = self.counts[i];
                max_idx = i;
            }
        }
        b"ACGTN"[max_idx]
    }

    /// Adds the other IUPAC counts and weights to N.
    #[inline]
    pub fn set_other_iupac_as_n(&mut self) {
        self.counts[4] += self.counts[6];
        self.weights[4] += self.weights[6];

        self.counts[6] = T::ZERO;
        self.weights[6] = T::ZERO;
    }

    /// Iterate on `ACGTN` bases, [`CountWeight`]
    #[inline]
    pub fn acgtn_iter(&self) -> impl ExactSizeIterator<Item = (u8, CountWeight<T>)> + DoubleEndedIterator {
        b"ACGTN"
            .iter()
            .copied()
            .enumerate()
            .map(|(idx, b)| (b, CountWeight(self.counts[idx], self.weights[idx])))
    }

    /// Iterate on `ACGTN-` bases, and [`CountWeight`]
    #[inline]
    pub fn acgtn_gap_iter(&self) -> impl ExactSizeIterator<Item = (u8, CountWeight<T>)> + DoubleEndedIterator {
        b"ACGTN-"
            .iter()
            .copied()
            .enumerate()
            .map(|(idx, b)| (b, CountWeight(self.counts[idx], self.weights[idx])))
    }
}

impl<T: Uint> Default for NucleotideCountWeight<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> NucleotideCountWeight<T>
where
    T: Uint + SimdElement,
    Simd<T, 8>: SimdUint<Scalar = T>,
{
    /// Gets the total count of all characters processed (excludes weights).
    #[inline]
    #[must_use]
    pub fn total_any(&self) -> T {
        Simd::from_array(self.counts).reduce_sum()
    }
}

impl<T> AddAssign for NucleotideCountWeight<T>
where
    T: Uint + SimdElement,
    Simd<T, 8>: Add<Output = Simd<T, 8>>,
{
    #[inline]
    fn add_assign(&mut self, other: Self) {
        self.counts = (Simd::from_array(self.counts) + Simd::from_array(other.counts)).to_array();
        self.weights = (Simd::from_array(self.weights) + Simd::from_array(other.weights)).to_array();
    }
}

impl<T> Add for NucleotideCountWeight<T>
where
    T: Uint + SimdElement,
    Simd<T, 8>: Add<Output = Simd<T, 8>>,
{
    type Output = Self;

    #[inline]
    fn add(mut self, other: Self) -> Self {
        self += other;
        self
    }
}

impl<T> NucleotideCountWeight<T>
where
    T: Uint + AddAssign,
{
    #[inline]
    pub fn count_base_add_weight<U>(&mut self, base: u8, weight: U)
    where
        T: FromSameSignedness<U>, {
        let index = DNA_COUNT_PROFILE_MAP[base] as usize;
        self.counts[index] += T::ONE;
        self.weights[index] += weight.into();
    }
}
