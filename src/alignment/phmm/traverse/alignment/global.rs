use crate::{
    alignment::{
        Alignment,
        phmm::{
            GlobalPhmm, PhmmNumber,
            components::{EmissionParams, TransitionParams},
            indexing::{AlnIndexable, DpIndex},
            state::PhmmState,
            traverse::{
                EndInsert, GlobalVisitor,
                alignment::{GlobalTraverseFromAlignError, StatesFromOpIter},
            },
        },
    },
    data::ByteIndexMap,
};

/// A global pHMM visitor, following the path given by an alignment.
///
/// ## Panics
///
/// The methods in the [`GlobalVisitor`] implementation may panic if the
/// [`Alignment`] contains inconsistent state. See
/// [here](Alignment#validity-and-panics) for more details.
pub struct GlobalAlignmentVisitor<'a, T> {
    /// The current score observed so far.
    score:       T,
    /// An iterator over the pHMM states stored in the CIGAR string. This is
    /// advanced when transitioning between states.
    states_iter: StatesFromOpIter<'a>,
    /// The index in the query that is to be emitted next.
    query_idx:   usize,
    /// The aligned-against query sequence corresponding to the core pHMM.
    query:       &'a [u8],
}

impl<'a, T> GlobalAlignmentVisitor<'a, T>
where
    T: PhmmNumber,
{
    /// Initializes a new [`GlobalAlignmentVisitor`] from the given query and
    /// [`Alignment`].
    ///
    /// ## Errors
    ///
    /// - [`BadAlignMode`] if the ranges in the `alignment` do not correspond to
    ///   a global alignment
    /// - [`ModelLenMismatch`] if the length of the pHMM and the reference
    ///   length in `alignment` disagree
    /// - [`QueryLenMismatch`] if the length of `query` and the query length in
    ///   `alignment` disagree
    ///
    /// [`BadAlignMode`]: GlobalTraverseFromAlignError::BadAlignMode
    /// [`ModelLenMismatch`]: GlobalTraverseFromAlignError::ModelLenMismatch
    /// [`QueryLenMismatch`]: GlobalTraverseFromAlignError::QueryLenMismatch
    pub fn new<C, const S: usize>(
        alignment: &'a Alignment<C>, phmm: &GlobalPhmm<T, S>, query: &'a [u8],
    ) -> Result<Self, GlobalTraverseFromAlignError> {
        alignment.validate_global()?;

        if alignment.ref_len != phmm.seq_len() {
            return Err(GlobalTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len:   phmm.seq_len(),
                expected_ref_len: alignment.ref_len,
            });
        }

        if alignment.query_len != query.len() {
            return Err(GlobalTraverseFromAlignError::QueryLenMismatch {
                actual_query_len:   query.len(),
                expected_query_len: alignment.query_len,
            });
        }

        Ok(Self {
            score: T::ZERO,
            states_iter: StatesFromOpIter::new(alignment),
            query_idx: alignment.query_range.start,
            query,
        })
    }
}

impl<T, const S: usize> GlobalVisitor<T, S> for GlobalAlignmentVisitor<'_, T>
where
    T: PhmmNumber,
{
    type Output = T;
    type Error = GlobalTraverseFromAlignError;

    /// Selects the index of the residue that is emitted at a match or insert
    /// state in the pHMM.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn choose_emission(
        &mut self, _layer: DpIndex, _state: PhmmState, params: &EmissionParams<T, S>, map: &ByteIndexMap<S>,
        _phmm: &GlobalPhmm<T, S>,
    ) -> Result<usize, GlobalTraverseFromAlignError> {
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
    /// [`BadOp`]: GlobalTraverseFromAlignError::BadOp
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    /// [`choose_end_or_insert`]: GlobalVisitor::choose_end_or_insert
    fn choose_core_transition(
        &mut self, _layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, _phmm: &GlobalPhmm<T, S>,
    ) -> Result<PhmmState, GlobalTraverseFromAlignError> {
        let next_state = self.states_iter.next().expect("Alignment requirements invalidated: the alignment ran out of states before global pHMM traversal reached the end")?;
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
    /// [`BadOp`]: GlobalTraverseFromAlignError::BadOp
    /// [`End`]: crate::alignment::phmm::indexing::End
    /// [`LastResidue`]: crate::alignment::phmm::indexing::LastResidue
    fn choose_end_or_insert(
        &mut self, _layer: DpIndex, exiting: PhmmState, params: &TransitionParams<T>, _phmm: &GlobalPhmm<T, S>,
    ) -> Result<EndInsert, GlobalTraverseFromAlignError> {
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

    /// Returns the final score.
    ///
    /// ## Errors
    ///
    /// This implementation is infallible.
    fn finalize(self, _phmm: &GlobalPhmm<T, S>) -> Result<T, GlobalTraverseFromAlignError> {
        Ok(self.score)
    }
}
