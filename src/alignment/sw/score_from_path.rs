use crate::{
    alignment::{AlignOp, Alignment, ScoreParams},
    data::{cigar::Ciglet, err::impl_err_conv},
};
use std::{
    error::Error,
    fmt::{Debug, Display},
};

impl<T> Alignment<T> {
    /// Re-computes the score for a local alignment. The score field of the
    /// alignment is not utilized (and could be any type, such as `()`).
    ///
    /// The full reference and query corresponding to the alignment must be
    /// passed.
    ///
    /// ## Errors
    ///
    /// See [`RescoreSwError`].
    ///
    /// ## Panics
    ///
    /// See [here](Alignment#validity-and-panics).
    ///
    /// ## Validity
    ///
    /// No repeating adjacent states should be present in the
    /// [`AlignmentStates`] in the [`Alignment`].
    ///
    /// [`AlignmentStates`]: crate::alignment::AlignmentStates
    pub fn rescore_sw<const S: usize>(
        &self, reference: &[u8], query: &[u8], params: &ScoreParams<i8, S>,
    ) -> Result<u32, RescoreSwError> {
        if query.len() != self.query_len {
            return Err(RescoreSwError::QueryLen {
                expected: self.query_len,
                actual:   query.len(),
            });
        }
        if reference.len() != self.ref_len {
            return Err(RescoreSwError::RefLen {
                expected: self.ref_len,
                actual:   reference.len(),
            });
        }

        let ScoreParams {
            matrix,
            gap_open,
            gap_extend,
        } = params;
        let [gap_open, gap_extend] = [*gap_open, *gap_extend].map(i32::from);
        let matrix = matrix.as_ref();

        let mut score = 0;
        let mut r = self.ref_range.start;
        let mut q = self.query_range.start;

        for Ciglet { inc, op } in &self.states {
            match op {
                AlignOp::M | AlignOp::Eq | AlignOp::X => {
                    for _ in 0..inc {
                        score += i32::from(matrix.get_weight(reference[r], query[q]));
                        q += 1;
                        r += 1;
                    }
                }
                AlignOp::I => {
                    score += gap_open + gap_extend * (inc - 1) as i32;
                    q += inc;
                }
                AlignOp::D => {
                    score += gap_open + gap_extend * (inc - 1) as i32;
                    r += inc;
                }
                AlignOp::N => r += inc,
                AlignOp::S | AlignOp::H | AlignOp::P => {}
            }
        }

        // score is i32, so this cast solely could fail due to it being negative
        match u32::try_from(score) {
            Ok(score) => Ok(score),
            Err(_) => Err(RescoreSwError::NegativeScore { score }),
        }
    }
}

/// An error type for [`Alignment::rescore_sw`].
#[derive(Eq, PartialEq)]
pub enum RescoreSwError {
    /// The length of the passed query was incorrect.
    QueryLen { expected: usize, actual: usize },
    /// The length of the passed reference was incorrect.
    RefLen { expected: usize, actual: usize },
    /// A negative score was obtained during rescoring.
    NegativeScore { score: i32 },
}

impl Display for RescoreSwError {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match *self {
            RescoreSwError::QueryLen { expected, actual } => write!(
                f,
                "The alignment was for a query of length {expected}, but a query of length {actual} was passed"
            ),
            RescoreSwError::RefLen { expected, actual } => write!(
                f,
                "The alignment was for a reference of length {expected}, but a reference of length {actual} was passed"
            ),
            RescoreSwError::NegativeScore { score } => write!(f, "The alignment produced a negative score: {score}"),
        }
    }
}

impl Debug for RescoreSwError {
    #[inline]
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{self}")
    }
}

impl Error for RescoreSwError {}

impl_err_conv!(RescoreSwError);
