use crate::{
    alignment::{
        Alignment,
        phmm::{
            LocalPhmm, PhmmNumber,
            components::{EmissionParams, TransitionParams},
            indexing::{AlnIndex, AlnIndexable, Begin, DpIndex, End, GetMapping, GetModule, SeqIndex},
            modules::{DomainModule, SemiLocalModule},
            state::{PhmmState, PhmmStateOrModule},
            traverse::{
                EndInsert, EndInsertExit, LocalVisitor, ModuleLocation, ScoreLocal,
                alignment::{EnterCoreError, LocalTraverseFromAlignError, StatesFromOpIter, enter_core},
            },
        },
    },
    data::ByteIndexMap,
};
use std::ops::{Range, RangeInclusive};

/// A local pHMM visitor, following the path given by an alignment.
///
/// Any ambiguities in the path are resolved by picking the one with the least
/// score.
///
/// ## Panics
///
/// The methods in the [`LocalVisitor`] implementation may panic if the
/// [`Alignment`] contains inconsistent state. See
/// [here](Alignment#validity-and-panics) for more details.
pub struct LocalAlignmentVisitor<'a, T> {
    /// The current score observed so far.
    score:          T,
    /// An iterator over the pHMM states stored in the CIGAR string. This is
    /// advanced when transitioning between states.
    states_iter:    StatesFromOpIter<'a>,
    /// The index in the query that is to be emitted next.
    query_idx:      usize,
    /// The aligned-against query sequence corresponding to the core pHMM.
    query:          &'a [u8],
    /// The starting 0-based index of the alignment within reference
    /// coordinates, used to infer when the pHMM is entered.
    ref_start:      usize,
    /// The residues remaining which must be emit from the module at the
    /// beginning of the pHMM.
    begin_residues: &'a [u8],
    /// The residues remaining which must be emit from the module at the end of
    /// the pHMM.
    end_residues:   &'a [u8],
    /// Any pre-computed information if the alignment is empty (all soft
    /// clipping).
    empty_info:     Option<EmptyInfo>,
}

/// Stored information for [`LocalAlignmentVisitor`] when the provided
/// [`Alignment`] was empty.
struct EmptyInfo {
    /// Whether the optimal path passes through the begin state (`true`) or the
    /// end state (`false`).
    through_begin: bool,
}

impl<'a, T> LocalAlignmentVisitor<'a, T>
where
    T: PhmmNumber,
{
    /// Initializes a new [`LocalAlignmentVisitor`] from the given query and
    /// alignment.
    ///
    /// ## Errors
    ///
    /// - [`ModelLenMismatch`] if the length of the pHMM and the reference
    ///   length in `alignment` disagree
    /// - [`QueryLenMismatch`] if the length of `query` and the query length in
    ///   `alignment` disagree
    /// - [`BadOp`] if both ranges of the alignment are empty and an operation
    ///   in it is `N` or `P`
    ///
    /// [`ModelLenMismatch`]: LocalTraverseFromAlignError::ModelLenMismatch
    /// [`QueryLenMismatch`]: LocalTraverseFromAlignError::QueryLenMismatch
    /// [`BadOp`]: LocalTraverseFromAlignError::BadOp
    pub fn new<C, const S: usize>(
        alignment: &'a Alignment<C>, phmm: &LocalPhmm<T, S>, query: &'a [u8],
    ) -> Result<Self, LocalTraverseFromAlignError> {
        if alignment.ref_len != phmm.seq_len() {
            return Err(LocalTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len:   phmm.seq_len(),
                expected_ref_len: alignment.ref_len,
            });
        }

        if alignment.query_len != query.len() {
            return Err(LocalTraverseFromAlignError::QueryLenMismatch {
                actual_query_len:   query.len(),
                expected_query_len: alignment.query_len,
            });
        }

        let (begin_residues, end_residues, empty_info) =
            if alignment.query_range.is_empty() && alignment.ref_range.is_empty() {
                if let Some(invalid_op_err) = StatesFromOpIter::new(alignment).find_map(Result::err) {
                    return Err(invalid_op_err.into());
                }

                // In case all the possible scorings yield INFINITY, by default we
                // pick to put all emissions in the module at the beginning.
                let mut best_begin_residues: &[u8] = query;
                let mut best_end_residues: &[u8] = b"";
                let mut best_through_begin = true;
                let mut best_score = T::INFINITY;

                for begin_residues_len in 0..=query.len() {
                    let (begin_residues, end_residues) = query.split_at(begin_residues_len);

                    let score_through_begin = {
                        let begin_score = phmm.begin_score(begin_residues, Begin);
                        let end_score = phmm.end_score(end_residues, Begin);
                        begin_score + end_score
                    };

                    let score_through_end = {
                        let begin_score = phmm.begin_score(begin_residues, End);
                        let end_score = phmm.end_score(end_residues, End);
                        begin_score + end_score
                    };

                    if score_through_begin < best_score {
                        best_begin_residues = begin_residues;
                        best_end_residues = end_residues;
                        best_through_begin = true;
                        best_score = score_through_begin;
                    }

                    if score_through_end < best_score {
                        best_begin_residues = begin_residues;
                        best_end_residues = end_residues;
                        best_through_begin = false;
                        best_score = score_through_end;
                    }
                }

                let empty_info = EmptyInfo {
                    through_begin: best_through_begin,
                };

                (best_begin_residues, best_end_residues, Some(empty_info))
            } else {
                let skipped_start = alignment.unaligned_query_start();
                let skipped_end = alignment.unaligned_query_end();

                let begin_residues = &query[..skipped_start];
                let end_residues = &query[query.len() - skipped_end..];

                (begin_residues, end_residues, None)
            };

        Ok(Self {
            score: T::ZERO,
            states_iter: StatesFromOpIter::new(alignment),
            query_idx: alignment.query_range.start,
            query,
            ref_start: alignment.ref_range.start,
            begin_residues,
            end_residues,
            empty_info,
        })
    }

    /// Computes the score for the end module of the pHMM by adding the score
    /// for the domain portion to the `exit_param` (for the semilocal portion).
    /// This ensures the order of floating point operations is correct.
    fn compute_end_module_score<const S: usize>(&self, exit_param: T, phmm: &LocalPhmm<T, S>) -> T {
        let domain_score = phmm.end().domain_params.end_score(self.end_residues, phmm.mapping());
        domain_score + exit_param
    }
}

impl<T, const S: usize> LocalVisitor<T, S> for LocalAlignmentVisitor<'_, T>
where
    T: PhmmNumber,
{
    type Output = T;
    type Error = LocalTraverseFromAlignError;

    /// Selects the index of the residue that is emitted at a match or insert
    /// state in the pHMM.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn choose_emission(
        &mut self, _layer: DpIndex, _state: PhmmState, params: &EmissionParams<T, S>, map: &ByteIndexMap<S>,
        _phmm: &LocalPhmm<T, S>,
    ) -> Result<usize, LocalTraverseFromAlignError> {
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
    /// [`InvalidEarlyExit`]: LocalTraverseFromAlignError::InvalidEarlyExit
    /// [`BadOp`]: LocalTraverseFromAlignError::BadOp
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`choose_core_transition_or_exit`]:
    ///     LocalVisitor::choose_core_transition_or_exit
    /// [`choose_end_or_insert`]: LocalVisitor::choose_end_or_insert
    fn choose_core_transition(
        &mut self, layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, phmm: &LocalPhmm<T, S>,
    ) -> Result<PhmmState, LocalTraverseFromAlignError> {
        let Some(next_state) = self.states_iter.next().transpose()? else {
            return Err(LocalTraverseFromAlignError::InvalidEarlyExit {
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
    /// [`End`]: crate::alignment::phmm::indexing::End
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`choose_end_insert_or_exit`]: LocalVisitor::choose_end_insert_or_exit
    /// [`BadOp`]: LocalTraverseFromAlignError::BadOp
    fn choose_end_or_insert(
        &mut self, _layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, _phmm: &LocalPhmm<T, S>,
    ) -> Result<EndInsert, LocalTraverseFromAlignError> {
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
    /// ## Errors
    ///
    /// [`BadOp`] is returned if the next operation is `N` or `P`.
    ///
    /// [`BadOp`]: LocalTraverseFromAlignError::BadOp
    fn choose_core_transition_or_exit(
        &mut self, _layer: DpIndex, params: &TransitionParams<T>, _exit_param: T, _phmm: &LocalPhmm<T, S>,
    ) -> Result<PhmmStateOrModule, LocalTraverseFromAlignError> {
        if self.empty_info.is_some() {
            Ok(PhmmStateOrModule::Module)
        } else {
            let Some(next_state) = self.states_iter.next().transpose()? else {
                return Ok(PhmmStateOrModule::Module);
            };

            self.score += params[(PhmmState::Match, next_state)];
            Ok(next_state.into())
        }
    }

    /// From the match state in the [`LastResidue`] layer, selects whether the
    /// traversal should enter the [`End`] state, enter the final insert state,
    /// or exit early from the pHMM.
    ///
    /// ## Errors
    ///
    /// [`BadOp`] is returned if the next operation is `N` or `P`.
    ///
    /// [`BadOp`]: LocalTraverseFromAlignError::BadOp
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`End`]: crate::alignment::phmm::indexing::End
    fn choose_end_insert_or_exit(
        &mut self, _layer: DpIndex, params: &TransitionParams<T>, exit_param: T, exit_from_end_param: T,
        phmm: &LocalPhmm<T, S>,
    ) -> Result<EndInsertExit, LocalTraverseFromAlignError> {
        if self.empty_info.is_some() {
            return Ok(EndInsertExit::Exit);
        }

        if let Some(next_state) = self.states_iter.next().transpose()? {
            assert!(
                next_state == PhmmState::Insert,
                "Alignment requirements invalidated: the wrong number of reference-consuming operations was found"
            );

            self.score += params[(PhmmState::Match, PhmmState::Insert)];
            return Ok(EndInsertExit::Insert);
        }

        let score_with_exit = self.score + self.compute_end_module_score(exit_param, phmm);
        let score_through_end = self.score
            + params[(PhmmState::Match, PhmmState::Match)]
            + self.compute_end_module_score(exit_from_end_param, phmm);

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
    /// The `score` for the entire [`LocalModule`] at the start of the pHMM is
    /// added in this method.
    ///
    /// ## Errors
    ///
    /// - [`MissingMatchOp`] if the start of the alignment within the pHMM is
    ///   not the BEGIN or END layer and the next state is not a match
    /// - [`BadOp`] if the next operation is `N` or `P`
    ///
    /// [`BadOp`]: LocalTraverseFromAlignError::BadOp
    /// [`MissingMatchOp`]: LocalTraverseFromAlignError::MissingMatchOp
    /// [`LocalModule`]: crate::alignment::phmm::modules::LocalModule
    fn enter_core(
        &mut self, module: &SemiLocalModule<T>, phmm: &LocalPhmm<T, S>,
    ) -> Result<DpIndex, LocalTraverseFromAlignError> {
        let layer = if let Some(empty_info) = &self.empty_info {
            if empty_info.through_begin {
                Begin.to_dp_index()
            } else {
                End.to_dp_index(phmm)
            }
        } else {
            let index = enter_core(self.score, &mut self.states_iter, self.ref_start, module, phmm);

            match index {
                Ok(layer) => layer,
                Err(EnterCoreError::BadOp(err)) => return Err(err.into()),
                Err(EnterCoreError::MissingMatch(state)) => {
                    return Err(LocalTraverseFromAlignError::MissingMatchOp {
                        ref_coord: self.ref_start,
                        state,
                    });
                }
            }
        };

        // If out of bounds, do not update and let traverse panic as normal
        if let Some(score) = phmm.begin().semilocal_params.get_score(layer) {
            self.score += score;
        }

        Ok(layer)
    }

    /// Performs any behavior necessary given that the traversal is exiting the
    /// END state into the [`LocalModule`] at the end of the pHMM.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    ///
    /// [`LocalModule`]: crate::alignment::phmm::modules::LocalModule
    fn exit_core_from_end(
        &mut self, _layer: DpIndex, _exit_param: T, _phmm: &LocalPhmm<T, S>,
    ) -> Result<(), LocalTraverseFromAlignError> {
        Ok(())
    }

    /// Selects the index of the residue that is emitted within either
    /// [`LocalModule`].
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    ///
    /// ## Panics
    ///
    /// This will panic if there are no more residues corresponding to the
    /// specified module. This is not reachable in traversal code, but manually
    /// calling these methods in an improper order could make it reachable.
    ///
    /// [`LocalModule`]: crate::alignment::phmm::modules::LocalModule
    fn choose_local_emission(
        &mut self, _params: &EmissionParams<T, S>, mapping: &ByteIndexMap<S>, loc: ModuleLocation, _phmm: &LocalPhmm<T, S>,
    ) -> Result<usize, LocalTraverseFromAlignError> {
        let byte = match loc {
            ModuleLocation::Begin => self.begin_residues.split_off_first().unwrap(),
            ModuleLocation::End => self.end_residues.split_off_first().unwrap(),
        };

        Ok(mapping.to_index(*byte))
    }

    /// Selects whether to enter the insert state within either [`LocalModule`].
    ///
    /// If `true` is returned, then the insert state is entered. If `false` is
    /// returned, traversal continues to the end of the [`LocalModule`].
    ///
    /// If this is called for the module at the start of the pHMM, then the
    /// parameter for the domain module is stored to `domain_start_param`. If
    /// this is called for the module at the end of the pHMM, then both
    /// `exit_param` and the parameter for the domain module are accumulated
    /// into the score.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    ///
    /// [`LocalModule`]: crate::alignment::phmm::modules::LocalModule
    fn enter_module_insert(
        &mut self, _module: &DomainModule<T, S>, loc: ModuleLocation, phmm: &LocalPhmm<T, S>,
    ) -> Result<bool, LocalTraverseFromAlignError> {
        match loc {
            ModuleLocation::Begin => {
                self.score += phmm.begin_domain_score(self.begin_residues);
                Ok(!self.begin_residues.is_empty())
            }
            ModuleLocation::End => Ok(!self.end_residues.is_empty()),
        }
    }

    /// Selects whether to exit the insert state within either [`LocalModule`].
    ///
    /// If `true` is returned, then the insert state is exited and traversal
    /// continues to the end of the [`LocalModule`]. If `false` is returned,
    /// then traversal stays within the insert state.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    ///
    /// [`LocalModule`]: crate::alignment::phmm::modules::LocalModule
    fn exit_module_insert(
        &mut self, _module: &DomainModule<T, S>, loc: ModuleLocation, _phmm: &LocalPhmm<T, S>,
    ) -> Result<bool, LocalTraverseFromAlignError> {
        match loc {
            ModuleLocation::Begin => Ok(self.begin_residues.is_empty()),
            ModuleLocation::End => Ok(self.end_residues.is_empty()),
        }
    }

    /// A hook called when the end of a [`DomainModule`] is reached.
    ///
    /// This is called directly after [`exit_module_insert`] returns `true` or
    /// [`enter_module_insert`] returns `false`.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    ///
    /// [`exit_module_insert`]: LocalVisitor::exit_module_insert
    /// [`enter_module_insert`]: LocalVisitor::enter_module_insert
    fn exiting_domain_module(
        &mut self, _module: &DomainModule<T, S>, _loc: ModuleLocation, _phmm: &LocalPhmm<T, S>,
    ) -> Result<(), Self::Error> {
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
    ///     LocalVisitor::choose_core_transition_or_exit
    /// [`choose_end_insert_or_exit`]: LocalVisitor::choose_end_insert_or_exit
    /// [`exit_core_from_end`]: LocalVisitor::exit_core_from_end
    fn exit_core(
        &mut self, _layer_idx: DpIndex, exit_param: T, phmm: &LocalPhmm<T, S>,
    ) -> Result<(), LocalTraverseFromAlignError> {
        self.score += self.compute_end_module_score(exit_param, phmm);
        Ok(())
    }

    /// Returns the final score.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn finalize(
        self, _phmm: &LocalPhmm<T, S>, _aligned_layers: RangeInclusive<DpIndex>, _aligned_seq: Range<SeqIndex>,
    ) -> Result<T, LocalTraverseFromAlignError> {
        Ok(self.score)
    }
}
