use crate::{
    alignment::{
        Alignment,
        phmm::{
            PhmmNumber, SemiLocalPhmm,
            components::{EmissionParams, TransitionParams},
            indexing::{AlnIndexable, DpIndex},
            modules::SemiLocalModule,
            state::{PhmmState, PhmmStateOrModule},
            traverse::{
                EndInsert, EndInsertExit, SemiLocalVisitor,
                alignment::{EnterCoreError, SemiLocalTraverseFromAlignError, StatesFromOpIter, enter_core},
            },
        },
    },
    data::ByteIndexMap,
};
use std::ops::RangeInclusive;

/// A semilocal pHMM visitor, following the path given by an alignment.
///
/// Any ambiguities in the path are resolved by picking the one with the least
/// score.
///
/// ## Panics
///
/// The methods in the [`SemiLocalVisitor`] implementation may panic if the
/// [`Alignment`] contains inconsistent state. See
/// [here](Alignment#validity-and-panics) for more details.
pub struct SemiLocalAlignmentVisitor<'a, T> {
    /// The current score observed so far.
    score:       T,
    /// An iterator over the pHMM states stored in the CIGAR string. This is
    /// advanced when transitioning between states.
    states_iter: StatesFromOpIter<'a>,
    /// The index in the query that is to be emitted next.
    query_idx:   usize,
    /// The aligned-against query sequence corresponding to the core pHMM.
    query:       &'a [u8],
    /// The starting 0-based index of the alignment within reference
    /// coordinates, used to infer when the pHMM is entered.
    ref_start:   usize,
}

impl<'a, T> SemiLocalAlignmentVisitor<'a, T>
where
    T: PhmmNumber + 'static,
{
    /// Initializes a new [`SemiLocalAlignmentVisitor`] from the given query and
    /// [`Alignment`].
    ///
    /// ## Errors
    ///
    /// - [`BadAlignMode`] if the ranges in the `alignment` do not correspond to
    ///   a semilocal alignment
    /// - [`ModelLenMismatch`] if the length of the pHMM and the reference
    ///   length in `alignment` disagree
    /// - [`QueryLenMismatch`] if the length of `query` and the query length in
    ///   `alignment` disagree
    ///
    /// [`BadAlignMode`]: SemiLocalTraverseFromAlignError::BadAlignMode
    /// [`ModelLenMismatch`]: SemiLocalTraverseFromAlignError::ModelLenMismatch
    /// [`QueryLenMismatch`]: SemiLocalTraverseFromAlignError::QueryLenMismatch
    pub fn new<C, const S: usize>(
        alignment: &'a Alignment<C>, phmm: &SemiLocalPhmm<T, S>, query: &'a [u8],
    ) -> Result<Self, SemiLocalTraverseFromAlignError> {
        alignment.validate_semilocal()?;

        if alignment.ref_len != phmm.seq_len() {
            return Err(SemiLocalTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len:   phmm.seq_len(),
                expected_ref_len: alignment.ref_len,
            });
        }

        if alignment.query_len != query.len() {
            return Err(SemiLocalTraverseFromAlignError::QueryLenMismatch {
                actual_query_len:   query.len(),
                expected_query_len: alignment.query_len,
            });
        }

        Ok(Self {
            score: T::ZERO,
            states_iter: StatesFromOpIter::new(alignment),
            query_idx: alignment.query_range.start,
            query,
            ref_start: alignment.ref_range.start,
        })
    }
}

impl<T, const S: usize> SemiLocalVisitor<T, S> for SemiLocalAlignmentVisitor<'_, T>
where
    T: PhmmNumber,
{
    type Output = T;
    type Error = SemiLocalTraverseFromAlignError;

    /// Selects the index of the residue that is emitted at a match or insert
    /// state in the pHMM.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn choose_emission(
        &mut self, _layer: DpIndex, _state: PhmmState, params: &EmissionParams<T, S>, map: &ByteIndexMap<S>,
        _phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<usize, SemiLocalTraverseFromAlignError> {
        let idx = map.to_index(self.query[self.query_idx]);
        self.query_idx += 1;
        self.score += params[idx];
        Ok(idx)
    }

    /// Selects the transition within the core pHMM to take (what the next
    /// [`PhmmState`] to enter should be) when in an insert or delete state.
    ///
    /// When in a match state, [`choose_core_transition_or_exit`] is called
    /// instead. When in the [`LastResidue`] layer, [`choose_end_or_insert`] is
    /// called instead.
    ///
    /// ## Errors
    ///
    /// - [`InvalidEarlyExit`] if there is not another operation to consume
    /// - [`BadOp`] if the next operation is `N` or `P`
    ///
    /// [`InvalidEarlyExit`]: SemiLocalTraverseFromAlignError::InvalidEarlyExit
    /// [`BadOp`]: SemiLocalTraverseFromAlignError::BadOp
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`choose_core_transition_or_exit`]:
    ///     SemiLocalVisitor::choose_core_transition_or_exit
    /// [`choose_end_or_insert`]: SemiLocalVisitor::choose_end_or_insert
    fn choose_core_transition(
        &mut self, layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<PhmmState, SemiLocalTraverseFromAlignError> {
        let Some(next_state) = self.states_iter.next().transpose()? else {
            return Err(SemiLocalTraverseFromAlignError::InvalidEarlyExit {
                ref_len: phmm.seq_len(),
                layer,
                state: exiting,
            });
        };

        self.score += params[(exiting, next_state)];
        Ok(next_state)
    }

    /// Selects whether the traversal should enter the [`End`] state from the
    /// insert or delete states in the [`LastResidue`] layer, or whether the
    /// final insert state should be entered.
    ///
    /// When in the match state of the [`LastResidue`] layer,
    /// [`choose_end_insert_or_exit`] is called instead.
    ///
    /// ## Errors
    ///
    /// [`BadOp`] is returned if the next operation is `N` or `P`.
    ///
    /// [`BadOp`]: SemiLocalTraverseFromAlignError::BadOp
    /// [`End`]: crate::alignment::phmm::indexing::End
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`choose_end_insert_or_exit`]:
    ///     SemiLocalVisitor::choose_end_insert_or_exit
    fn choose_end_or_insert(
        &mut self, _layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, _phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<EndInsert, SemiLocalTraverseFromAlignError> {
        let Some(next_state) = self.states_iter.next().transpose()? else {
            self.score += params[(exiting, PhmmState::Match)];
            return Ok(EndInsert::End);
        };

        assert!(
            next_state == PhmmState::Insert,
            "Alignment requirements invalidated: the wrong number of reference-consuming operations was found"
        );

        self.score += params[(exiting, PhmmState::Insert)];
        Ok(EndInsert::Insert)
    }

    /// Selects the transition within the core pHMM to take (what the next
    /// [`PhmmState`] to enter should be), or whether to exit from the pHMM
    /// early.
    ///
    /// This is only called when in a match state.
    ///
    /// The score is updated with the transition, including transitions out of
    /// the core pHMM.
    ///
    /// ## Errors
    ///
    /// [`BadOp`] is returned if the next operation is `N` or `P`.
    ///
    /// [`BadOp`]: SemiLocalTraverseFromAlignError::BadOp
    fn choose_core_transition_or_exit(
        &mut self, _layer: DpIndex, params: &TransitionParams<T>, _exit_param: T, _phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<PhmmStateOrModule, SemiLocalTraverseFromAlignError> {
        let Some(next_state) = self.states_iter.next().transpose()? else {
            return Ok(PhmmStateOrModule::Module);
        };

        self.score += params[(PhmmState::Match, next_state)];
        Ok(next_state.into())
    }

    /// From the match state in the [`LastResidue`] layer, selects whether the
    /// traversal should enter the [`End`] state, enter the final insert state,
    /// or exit early from the pHMM.
    ///
    /// The score is updated with the transition, including transitions out of
    /// the core pHMM.
    ///
    /// ## Errors
    ///
    /// [`BadOp`] is returned if the next operation is `N` or `P`.
    ///
    /// [`BadOp`]: SemiLocalTraverseFromAlignError::BadOp
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`End`]: crate::alignment::phmm::indexing::End
    fn choose_end_insert_or_exit(
        &mut self, _layer: DpIndex, params: &TransitionParams<T>, exit_param: T, exit_from_end_param: T,
        _phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<EndInsertExit, SemiLocalTraverseFromAlignError> {
        if let Some(next_state) = self.states_iter.next().transpose()? {
            assert!(
                next_state == PhmmState::Insert,
                "Alignment requirements invalidated: the wrong number of reference-consuming operations was found"
            );

            self.score += params[(PhmmState::Match, PhmmState::Insert)];
            return Ok(EndInsertExit::Insert);
        }

        let score_with_exit = self.score + exit_param;
        let score_through_end = self.score + params[(PhmmState::Match, PhmmState::Match)] + exit_from_end_param;

        if score_through_end <= score_with_exit {
            self.score += params[(PhmmState::Match, PhmmState::Match)];
            Ok(EndInsertExit::End)
        } else {
            Ok(EndInsertExit::Exit)
        }
    }

    /// Selects the layer of the pHMM to enter from the [`SemiLocalModule`] at
    /// the start of the pHMM.
    ///
    /// ## Errors
    ///
    /// - [`MissingMatchOp`] if the start of the alignment within the pHMM is
    ///   not the BEGIN or END layer (so a match state is entered), and the next
    ///   state is not a match
    /// - [`BadOp`] if the next operation is `N` or `P`
    ///
    /// [`BadOp`]: SemiLocalTraverseFromAlignError::BadOp
    /// [`MissingMatchOp`]: SemiLocalTraverseFromAlignError::MissingMatchOp
    fn enter_core(
        &mut self, module: &SemiLocalModule<T>, phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<DpIndex, SemiLocalTraverseFromAlignError> {
        let index = enter_core(self.score, &mut self.states_iter, self.ref_start, module, phmm);

        let index = match index {
            Ok(index) => index,
            Err(EnterCoreError::BadOp(err)) => return Err(err.into()),
            Err(EnterCoreError::MissingMatch(state)) => {
                return Err(SemiLocalTraverseFromAlignError::MissingMatchOp {
                    ref_coord: self.ref_start,
                    state,
                });
            }
        };

        // Update the score for transitions into the core pHMM. If the index is
        // out of bounds, do not update, and let traverse panic as normal
        if let Some(score) = module.get_score(index) {
            self.score += score;
        }

        Ok(index)
    }

    /// Performs any behavior necessary given that the traversal is exiting the
    /// END state into the [`SemiLocalModule`] at the end of the pHMM.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn exit_core_from_end(
        &mut self, _layer: DpIndex, _exit_param: T, _phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<(), SemiLocalTraverseFromAlignError> {
        Ok(())
    }

    /// Performs any actions upon exiting the core pHMM.
    ///
    /// This is provided as a hook for actions that must be performed upon
    /// exiting the core pHMM. It will be called directly after
    /// [`choose_core_transition_or_exit`] returns
    /// [`PhmmStateOrModule::Module`], [`choose_end_insert_or_exit`] returns
    /// [`EndInsertExit::Exit`], or [`exit_core_from_end`] is called.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    ///
    /// [`choose_core_transition_or_exit`]:
    ///     SemiLocalVisitor::choose_core_transition_or_exit
    /// [`choose_end_insert_or_exit`]:
    ///     SemiLocalVisitor::choose_end_insert_or_exit
    /// [`exit_core_from_end`]: SemiLocalVisitor::exit_core_from_end
    fn exit_core(
        &mut self, _layer_idx: DpIndex, exit_param: T, _phmm: &SemiLocalPhmm<T, S>,
    ) -> Result<(), SemiLocalTraverseFromAlignError> {
        self.score += exit_param;
        Ok(())
    }

    /// Returns the final score.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn finalize(
        self, _phmm: &SemiLocalPhmm<T, S>, _aligned_layers: RangeInclusive<DpIndex>,
    ) -> Result<T, SemiLocalTraverseFromAlignError> {
        Ok(self.score)
    }
}
