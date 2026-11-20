use crate::{
    alignment::{
        Alignment,
        phmm::{
            DomainPhmm, PhmmNumber,
            components::{EmissionParams, TransitionParams},
            indexing::{AlnIndexable, DpIndex, SeqIndex},
            modules::DomainModule,
            state::PhmmState,
            traverse::{
                DomainVisitor, EndInsert, ModuleLocation, ScoreDomain,
                alignment::{DomainTraverseFromAlignError, StatesFromOpIter},
            },
        },
    },
    data::ByteIndexMap,
};
use std::ops::Range;

/// A domain pHMM visitor, following the path given by an alignment.
///
/// ## Panics
///
/// The methods in the [`DomainVisitor`] implementation may panic if the
/// [`Alignment`] contains inconsistent state. See
/// [here](Alignment#validity-and-panics) for more details.
pub struct DomainAlignmentVisitor<'a, T> {
    /// The current score observed so far.
    score:          T,
    /// An iterator over the pHMM states stored in the CIGAR string. This is
    /// advanced when transitioning between states.
    states_iter:    StatesFromOpIter<'a>,
    /// The index in the query that is to be emitted next.
    query_idx:      usize,
    /// The aligned-against query sequence corresponding to the core pHMM.
    query:          &'a [u8],
    /// The residues remaining which must be emit from the module at the
    /// beginning of the pHMM.
    begin_residues: &'a [u8],
    /// The residues remaining which must be emit from the module at the end of
    /// the pHMM.
    end_residues:   &'a [u8],
}

impl<'a, T> DomainAlignmentVisitor<'a, T>
where
    T: PhmmNumber + 'static,
{
    /// Initializes a new [`DomainAlignmentVisitor`] from the given query and
    /// [`Alignment`].
    ///
    /// ## Errors
    ///
    /// - [`BadAlignMode`] if the ranges in the `alignment` do not correspond to
    ///   a domain alignment
    /// - [`ModelLenMismatch`] if the length of the pHMM and the reference
    ///   length in `alignment` disagree
    /// - [`QueryLenMismatch`] if the length of `query` and the query length in
    ///   `alignment` disagree
    ///
    /// [`BadAlignMode`]: DomainTraverseFromAlignError::BadAlignMode
    /// [`ModelLenMismatch`]: DomainTraverseFromAlignError::ModelLenMismatch
    /// [`QueryLenMismatch`]: DomainTraverseFromAlignError::QueryLenMismatch
    pub fn new<C, const S: usize>(
        alignment: &'a Alignment<C>, phmm: &DomainPhmm<T, S>, query: &'a [u8],
    ) -> Result<Self, DomainTraverseFromAlignError> {
        alignment.validate_domain()?;

        if alignment.ref_len != phmm.seq_len() {
            return Err(DomainTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len:   phmm.seq_len(),
                expected_ref_len: alignment.ref_len,
            });
        }

        if alignment.query_len != query.len() {
            return Err(DomainTraverseFromAlignError::QueryLenMismatch {
                actual_query_len:   query.len(),
                expected_query_len: alignment.query_len,
            });
        }

        let skipped_start = alignment.unaligned_query_start();
        let skipped_end = alignment.unaligned_query_end();

        let begin_residues = &query[..skipped_start];
        let end_residues = &query[query.len() - skipped_end..];

        Ok(Self {
            score: T::ZERO,
            states_iter: StatesFromOpIter::new(alignment),
            query_idx: alignment.query_range.start,
            query,
            begin_residues,
            end_residues,
        })
    }
}

impl<T, const S: usize> DomainVisitor<T, S> for DomainAlignmentVisitor<'_, T>
where
    T: PhmmNumber,
{
    type Output = T;
    type Error = DomainTraverseFromAlignError;

    /// Selects the index of the residue that is emitted at a match or insert
    /// state in the core pHMM.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn choose_emission(
        &mut self, _layer: DpIndex, _state: PhmmState, params: &EmissionParams<T, S>, map: &ByteIndexMap<S>,
        _phmm: &DomainPhmm<T, S>,
    ) -> Result<usize, DomainTraverseFromAlignError> {
        let idx = map.to_index(self.query[self.query_idx]);
        self.query_idx += 1;
        self.score += params[idx];
        Ok(idx)
    }

    /// Selects the transition within the pHMM to take (what the next
    /// [`PhmmState`] to enter should be).
    ///
    /// When in the [`LastResidue`] layer, [`choose_end_or_insert`] is called
    /// instead.
    ///
    /// ## Errors
    ///
    /// [`BadOp`] is returned if the next operation is `N` or `P`.
    ///
    /// [`BadOp`]: DomainTraverseFromAlignError::BadOp
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`choose_end_or_insert`]: DomainVisitor::choose_end_or_insert
    fn choose_core_transition(
        &mut self, _layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, _phmm: &DomainPhmm<T, S>,
    ) -> Result<PhmmState, DomainTraverseFromAlignError> {
        let next_state = self.states_iter.next().expect("Alignment requirements invalidated: the alignment ran out of states before domain pHMM traversal reached the end")?;
        self.score += params[(exiting, next_state)];
        Ok(next_state)
    }

    /// Selects whether the traversal should enter the [`End`] state from any of
    /// the states in the [`LastResidue`] layer, or whether the final insert
    /// state should be entered.
    ///
    /// ## Errors
    ///
    /// [`BadOp`] is returned if the next operation is `N` or `P`.
    ///
    /// [`BadOp`]: DomainTraverseFromAlignError::BadOp
    /// [`End`]: crate::alignment::phmm::indexing::End
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    fn choose_end_or_insert(
        &mut self, _layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, _phmm: &DomainPhmm<T, S>,
    ) -> Result<EndInsert, DomainTraverseFromAlignError> {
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

    /// Selects the index of the residue that is emitted within either
    /// [`DomainModule`].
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
    fn choose_domain_emission(
        &mut self, _params: &EmissionParams<T, S>, mapping: &ByteIndexMap<S>, loc: ModuleLocation, _phmm: &DomainPhmm<T, S>,
    ) -> Result<usize, DomainTraverseFromAlignError> {
        // This function does not update the score, since that was done
        // pre-emptively in enter_module_insert
        let byte = match loc {
            ModuleLocation::Begin => self.begin_residues.split_off_first().unwrap(),
            ModuleLocation::End => self.end_residues.split_off_first().unwrap(),
        };

        Ok(mapping.to_index(*byte))
    }

    /// Selects whether to enter the insert state within either
    /// [`DomainModule`].
    ///
    /// If `true` is returned, then the insert state is entered. If `false` is
    /// returned, traversal continues to the end of the [`DomainModule`].
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn enter_module_insert(
        &mut self, _module: &DomainModule<T, S>, loc: ModuleLocation, phmm: &DomainPhmm<T, S>,
    ) -> Result<bool, DomainTraverseFromAlignError> {
        // This function pre-emptively updates the score all at once for the
        // domain module. This is to ensure the order of floating point
        // operations is correct.
        match loc {
            ModuleLocation::Begin => {
                self.score += phmm.begin_score(self.begin_residues);
                Ok(!self.begin_residues.is_empty())
            }
            ModuleLocation::End => {
                self.score += phmm.end_score(self.end_residues);
                Ok(!self.end_residues.is_empty())
            }
        }
    }

    /// Selects whether to exit the insert state within either [`DomainModule`].
    ///
    /// If `true` is returned, then the insert state is exited and traversal
    /// continues to the end of the [`DomainModule`]. If `false` is returned,
    /// then traversal stays within the insert state.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn exit_module_insert(
        &mut self, _module: &DomainModule<T, S>, loc: ModuleLocation, _phmm: &DomainPhmm<T, S>,
    ) -> Result<bool, DomainTraverseFromAlignError> {
        // This function does not update the score, since that was done
        // pre-emptively in enter_module_insert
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
    /// [`exit_module_insert`]: DomainVisitor::exit_module_insert
    /// [`enter_module_insert`]: DomainVisitor::enter_module_insert
    fn exiting_module(
        &mut self, _module: &DomainModule<T, S>, _loc: ModuleLocation, _phmm: &DomainPhmm<T, S>,
    ) -> Result<(), Self::Error> {
        Ok(())
    }

    /// Returns the final score.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn finalize(self, _phmm: &DomainPhmm<T, S>, _aligned_seq: Range<SeqIndex>) -> Result<T, DomainTraverseFromAlignError> {
        Ok(self.score)
    }
}
