//! The implementation of the Viterbi algorithm for [`DomainPhmm`].

use crate::alignment::{
    AlignOp, Alignment, AlignmentStates,
    phmm::{
        DomainPhmm, PhmmNumber,
        components::TransitionParams,
        indexing::{AlnIndex, AlnIndexRange, AlnIndexable, DpIndex, GetMapping, GetModule, IndexRangeInner, LastResidue},
        modules::PrecomputedDomainModule,
        state::{
            PhmmBacktrackFlags,
            PhmmState::{self, Delete, Insert, Match},
            PhmmTracebackState, best_state,
        },
        viterbi::{ViterbiError, ViterbiTraceback, update_delete, update_insert},
    },
};
use std::ops::Bound::{Excluded, Included};

/// A tracker for the best score for the domain Viterbi algorithm.
struct DomainBestScore<T> {
    /// The best score found at the end of the model
    score:     T,
    /// The last query index consumed by the [`CorePhmm`]
    ///
    /// [`CorePhmm`]: crate::alignment::phmm::components::CorePhmm
    query_idx: DpIndex,
    /// The state from which the END state was reached
    state:     PhmmState,
}

impl<T: PhmmNumber> DomainBestScore<T> {
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn update_last_layer(
        &mut self, source_transition: &TransitionParams<T>, mut match_val: T, mut delete_val: T, mut insert_val: T,
        query_idx: impl AlnIndex, seq: &[u8], end: &PrecomputedDomainModule<T>,
    ) {
        use crate::alignment::phmm::state::PhmmState::*;

        match_val += source_transition[(Match, Match)];
        delete_val += source_transition[(Delete, Match)];
        insert_val += source_transition[(Insert, Match)];

        let (state, mut score) = best_state(match_val, delete_val, insert_val);
        score += end.score(query_idx);

        if score < self.score {
            self.score = score;
            self.query_idx = query_idx.to_dp_index(seq);
            self.state = state;
        }
    }
}

impl<T: PhmmNumber> Default for DomainBestScore<T> {
    #[inline]
    fn default() -> Self {
        Self {
            score:     T::INFINITY,
            query_idx: DpIndex(0),
            state:     PhmmState::Match,
        }
    }
}

impl<T: PhmmNumber, const S: usize> DomainPhmm<'_, T, S> {
    /// Computes the best scoring domain alignment along with its score via the
    /// Viterbi algorithm.
    ///
    /// ## Errors
    ///
    /// [`NoAlignmentFound`] is returned if no alignment with nonzero
    /// probability is found.
    ///
    /// [`NoAlignmentFound`]: ViterbiError::NoAlignmentFound
    #[allow(clippy::too_many_lines)]
    pub fn viterbi<Q: AsRef<[u8]>>(&self, seq: Q) -> Result<Alignment<T>, ViterbiError> {
        let seq = seq.as_ref();

        let begin_mod = self.begin().precompute_begin_mod(seq, self.mapping());
        let end_mod = self.end().precompute_end_mod(seq, self.mapping());

        if begin_mod.seq_len() != seq.len() || end_mod.seq_len() != seq.len() {
            // Validity: the precomputed domain modules will have the same
            // length as the sequence by definition
            unreachable!("The domain module had an incompatible length");
        }

        let query_dim = seq.len() + 1;
        let phmm_dim = self.core.layers.len() + 1;

        let mut v_m = vec![T::INFINITY; query_dim];
        for (i, value) in v_m.iter_mut().enumerate() {
            *value = begin_mod.score(DpIndex(i));
        }
        let mut v_i = vec![T::INFINITY; query_dim];
        let mut v_d = vec![T::INFINITY; query_dim];

        let mut j = 0;

        let mut traceback = ViterbiTraceback::new(PhmmBacktrackFlags::new(), query_dim, phmm_dim);

        let mut best_score: DomainBestScore<T> = DomainBestScore::default();

        let mut source_transition = &self.core.begin_transition;
        let mut source_insert = &self.core.begin_emission_insert;

        for target in &self.core.layers {
            let mut cur_m = v_m[0];

            let start = query_dim * j;
            let (traceback_curr_row, traceback_next_row) =
                traceback.data[start..start + 2 * query_dim].split_at_mut(query_dim);

            let traceback_curr_row = &mut traceback_curr_row[0..query_dim];
            let traceback_next_row = &mut traceback_next_row[0..query_dim];

            for (i, x_idx) in seq.iter().map(|x| self.mapping().to_index(*x)).enumerate() {
                let match_val = cur_m;
                let delete_val = v_d[i];
                let insert_val = v_i[i];

                let (state_m, match_score) = {
                    let (state, best) = best_state(
                        match_val + source_transition[(Match, Match)],
                        delete_val + source_transition[(Delete, Match)],
                        insert_val + source_transition[(Insert, Match)],
                    );
                    (state, best + target.emission_match[x_idx])
                };
                traceback_next_row[i + 1].set_match(state_m);
                cur_m = std::mem::replace(&mut v_m[i + 1], match_score);

                let (state_i, insert_score) =
                    update_insert(source_transition, source_insert, x_idx, match_val, delete_val, insert_val);
                traceback_curr_row[i + 1].set_insert(state_i);
                v_i[i + 1] = insert_score;

                let (state_d, delete_score) = update_delete(source_transition, match_val, delete_val, insert_val);
                traceback_next_row[i].set_delete(state_d);
                v_d[i] = delete_score;
            }

            let i = seq.len();

            let (state_d, delete_score) = update_delete(source_transition, cur_m, v_d[i], v_i[i]);
            traceback_next_row[i].set_delete(state_d);
            v_d[i] = delete_score;

            j += 1;
            // No version of alignment can enter a match state after BEGIN
            // without consuming a base
            v_m[0] = T::INFINITY;

            source_transition = &target.transition;
            source_insert = &target.emission_insert;
        }

        // Calculate last column of insertion table and previous states for END
        // state
        let start = query_dim * j;
        let traceback_curr_row = &mut traceback.data[start..start + query_dim];
        for (i, x_idx) in seq.iter().map(|x| self.mapping().to_index(*x)).enumerate() {
            best_score.update_last_layer(source_transition, v_m[i], v_d[i], v_i[i], DpIndex(i), seq, &end_mod);

            let (state_i, insert_score) = update_insert(source_transition, source_insert, x_idx, v_m[i], v_d[i], v_i[i]);
            traceback_curr_row[i + 1].set_insert(state_i);
            v_i[i + 1] = insert_score;
        }

        let i = seq.len();
        best_score.update_last_layer(source_transition, v_m[i], v_d[i], v_i[i], LastResidue, seq, &end_mod);

        // This is a necessary check, otherwise the traceback may panic
        if best_score.score.is_impossible() {
            return Err(ViterbiError::NoAlignmentFound);
        }

        let DomainBestScore {
            score,
            query_idx: DpIndex(end_i),
            state,
        } = best_score;
        let end_j = LastResidue.to_dp_index(self).0;

        let mut state = PhmmTracebackState::from(state);
        let mut i = end_i;
        let mut j = end_j;

        let mut states = AlignmentStates::new();
        states.soft_clip(seq.len() - i);

        // Continue traceback until BEGIN state is reached
        while j > 0 || !state.is_match() {
            let next_state = traceback.get(i, j).get_prev_state(state);

            if state.is_match() {
                states.add_state(AlignOp::M);
                i -= 1;
                j -= 1;
            } else if state.is_delete() {
                states.add_state(AlignOp::D);
                j -= 1;
            } else {
                states.add_state(AlignOp::I);
                i -= 1;
            }

            state = next_state;
        }

        states.soft_clip(i);

        states.make_reverse();

        // start is excluded since we subtracted 1 at the end of the loop, but
        // end is included because that was where we started
        let start_j = Excluded(DpIndex(j));
        let end_j = Included(DpIndex(end_j));
        let start_i = Excluded(DpIndex(i));
        let end_i = Included(DpIndex(end_i));

        Ok(Alignment {
            score,
            ref_range: (start_j, end_j).saturating_to_seq_range(self).into_inner(),
            query_range: (start_i, end_i).saturating_to_seq_range(&seq).into_inner(),
            states,
            ref_len: self.seq_len(),
            query_len: seq.len(),
        })
    }
}
