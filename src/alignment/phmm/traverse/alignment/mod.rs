//! Visitors for traversing pHMMs based on an alignment.

use crate::alignment::{
    AlignOp, Alignment, CigletOpIter, PeekOp,
    phmm::{
        PhmmNumber,
        indexing::{AlnIndex, AlnIndexable, Begin, DpIndex, End, FirstResidue, GetCore, GetModule, SeqIndex},
        modules::{SemiLocalModule, SemiLocalParams},
        state::PhmmState,
    },
};

mod domain;
mod error;
mod global;
mod local;
mod semilocal;

pub use domain::*;
pub use error::*;
pub use global::*;
pub use local::*;
pub use semilocal::*;

/// A version of [`CigletOpIter`] that converts to [`PhmmState`], skipping
/// clipping and erroring for `N` or `P`.
struct StatesFromOpIter<'a>(CigletOpIter<'a>);

impl<'a> StatesFromOpIter<'a> {
    /// Constructs a new [`StatesFromOpIter`] from the states in an alignment.
    fn new<T>(alignment: &'a Alignment<T>) -> Self {
        StatesFromOpIter(CigletOpIter::new(&alignment.states))
    }

    /// A helper function for converting a single `op`. `Some(Ok(_))` represents
    /// a valid pHMM state. `Some(Err(_))` represents `N` or `P`. `None`
    /// represents clipping.
    fn get_state(op: AlignOp) -> Option<Result<PhmmState, InvalidTraverseOpError>> {
        match op {
            AlignOp::M | AlignOp::Eq | AlignOp::X => Some(Ok(PhmmState::Match)),
            AlignOp::I => Some(Ok(PhmmState::Insert)),
            AlignOp::D => Some(Ok(PhmmState::Delete)),
            AlignOp::N => Some(Err(InvalidTraverseOpError::N)),
            AlignOp::P => Some(Err(InvalidTraverseOpError::P)),
            AlignOp::S | AlignOp::H => None,
        }
    }

    /// Return the next item of the [`StatesFromOpIter`] if present without
    /// advancing the iterator.
    fn peek_state(&mut self) -> Result<Option<PhmmState>, InvalidTraverseOpError> {
        loop {
            let Some(op) = self.0.peek_op() else { return Ok(None) };

            match Self::get_state(op) {
                Some(res) => return res.map(Some),
                None => {
                    // Skip clipping
                    self.0.next();
                }
            }
        }
    }
}

impl Iterator for StatesFromOpIter<'_> {
    type Item = Result<PhmmState, InvalidTraverseOpError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.0.by_ref().find_map(Self::get_state)
    }

    fn fold<B, F>(mut self, init: B, f: F) -> B
    where
        Self: Sized,
        F: FnMut(B, Self::Item) -> B, {
        self.0.by_ref().filter_map(Self::get_state).fold(init, f)
    }

    fn try_fold<B, F, R>(&mut self, init: B, f: F) -> R
    where
        Self: Sized,
        F: FnMut(B, Self::Item) -> R,
        R: std::ops::Try<Output = B>, {
        self.0.by_ref().filter_map(Self::get_state).try_fold(init, f)
    }
}

/// The shared implementation for entering the core pHMM.
///
/// If the reference range starts at 0, then this poses ambiguity with
/// whether the begin state was passed through.
///
/// If no states in the pHMM are matched against, this also poses ambiguity.
/// Either the alignment enters the begin state and then immediately exits,
/// or it enters the end state and then immediately exits.
///
/// Both ambiguities are resolved by picking the path with the least score.
///
/// ## Errors
///
/// [`EnterCoreError::BadOp`] is returned if the next operation is `N` or
/// `P`. [`EnterCoreError::MissingMatch`] is returned if the start of the
/// alignment within the pHMM is not the BEGIN or END layer and the next
/// state is not a match.
fn enter_core<P, T, const S: usize>(
    score: T, states_iter: &mut StatesFromOpIter, ref_start: usize, module: &SemiLocalModule<T>, phmm: &P,
) -> Result<DpIndex, EnterCoreError>
where
    T: PhmmNumber,
    P: GetModule<End: SemiLocalParams<T>> + AlnIndexable + GetCore<T, S>, {
    let next_state = states_iter.peek_state()?;

    let Some(next_state) = next_state else {
        // Handle an empty alignment
        let score_through_begin = score + module.score(Begin) + phmm.end().semilocal_params().score(Begin);
        let score_through_end = score + module.score(End) + phmm.end().semilocal_params().score(End);

        let idx = if score_through_begin <= score_through_end {
            Begin.to_dp_index()
        } else {
            End.to_dp_index(phmm)
        };

        return Ok(idx);
    };

    // Handle case with no ambiguity (entering after first match state).
    if ref_start > 0 {
        // If we are not entering End, we are entering match state with
        // emission, so we must consume an `M`
        if next_state != PhmmState::Match {
            return Err(EnterCoreError::MissingMatch(next_state));
        }

        // Advance states_iter instead of just peeking
        states_iter.next();

        return Ok(SeqIndex(ref_start).to_dp_index());
    }

    match next_state {
        PhmmState::Match => {
            let begin_to_first_match_param = phmm.core().begin_transition[(PhmmState::Match, PhmmState::Match)];

            let skip_begin_score = score + module.score(FirstResidue);
            let through_begin_score = score + module.score(Begin) + begin_to_first_match_param;

            let layer = if through_begin_score <= skip_begin_score {
                Begin.to_dp_index()
            } else {
                states_iter.next();
                FirstResidue.to_dp_index()
            };

            Ok(layer)
        }
        PhmmState::Insert | PhmmState::Delete => Ok(Begin.to_dp_index()),
    }
}

/// An error encountered while selecting where to enter a semilocal core pHMM.
enum EnterCoreError {
    BadOp(InvalidTraverseOpError),
    MissingMatch(PhmmState),
}

impl From<InvalidTraverseOpError> for EnterCoreError {
    fn from(value: InvalidTraverseOpError) -> Self {
        Self::BadOp(value)
    }
}
