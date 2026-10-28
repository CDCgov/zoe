//! The implementation of the Viterbi algorithm for [`LocalPhmm`].

use crate::alignment::{
    AlignOp, Alignment, AlignmentStates,
    phmm::{
        InvalidModelError, LocalPhmm, PhmmNumber,
        components::TransitionParams,
        indexing::{
            AlnIndex, AlnIndexRange, AlnIndexable, Begin, DpIndex, End, GetMapping, GetModule, IndexRangeInner, LastResidue,
            PhmmLen,
        },
        modules::PrecomputedLocalModule,
        state::{
            PhmmBacktrackFlags,
            PhmmState::{self, Delete, Insert, Match},
            PhmmStateOrModule, PhmmTracebackState, best_state_or_enter,
        },
        viterbi::{ExitLocation, ViterbiError, ViterbiTraceback, update_delete, update_insert},
    },
};
use std::ops::Bound::{Excluded, Included};

/// A tracker for the best score for the local Viterbi algorithm.
struct LocalBestScore<T> {
    /// The best score found at the end of the model
    score:     T,
    /// The last query index consumed by the [`CorePhmm`]
    ///
    /// [`CorePhmm`]: crate::alignment::phmm::components::CorePhmm
    query_idx: DpIndex,
    /// The location from which the alignment exits the [`CorePhmm`]
    ///
    /// [`CorePhmm`]: crate::alignment::phmm::components::CorePhmm
    loc:       ExitLocation,
}

impl<T: PhmmNumber> LocalBestScore<T> {
    #[inline]
    fn update(
        &mut self, match_val: T, query_idx: impl AlnIndex, phmm_idx: impl AlnIndex, seq: &[u8],
        end: &PrecomputedLocalModule<T>,
    ) {
        let Some(end_score) = end.get_score(query_idx, phmm_idx) else {
            return;
        };

        let score = match_val + end_score;
        if score < self.score {
            self.score = score;
            self.query_idx = query_idx.to_dp_index(seq);
            self.loc = match phmm_idx.to_seq_index(end) {
                Some(loc) => ExitLocation::Match(loc),
                None => ExitLocation::Begin,
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn update_last_layer(
        &mut self, source_transition: &TransitionParams<T>, mut match_val: T, mut delete_val: T, mut insert_val: T,
        query_idx: impl AlnIndex, seq: &[u8], begin: &PrecomputedLocalModule<T>, end: &PrecomputedLocalModule<T>,
    ) {
        use crate::alignment::phmm::state::PhmmState::*;

        // Option 1: Early exit from this layer
        self.update(match_val, query_idx, LastResidue, seq, end);

        // Option 2: Go through END state
        match_val += source_transition[(Match, Match)];
        delete_val += source_transition[(Delete, Match)];
        insert_val += source_transition[(Insert, Match)];
        let enter_val = begin.score(query_idx, End);

        let (state, mut score) = best_state_or_enter(match_val, delete_val, insert_val, enter_val);
        score += end.score(query_idx, End);

        if score < self.score {
            self.score = score;
            self.query_idx = query_idx.to_dp_index(seq);
            self.loc = ExitLocation::End(state);
        }
    }
}

impl<T: PhmmNumber> Default for LocalBestScore<T> {
    #[inline]
    fn default() -> Self {
        Self {
            score:     T::INFINITY,
            query_idx: DpIndex(0),
            loc:       ExitLocation::End(PhmmStateOrModule::Match),
        }
    }
}

impl<T: PhmmNumber, const S: usize> LocalPhmm<'_, T, S> {
    /// Computes the best scoring local alignment along with its score via the
    /// Viterbi algorithm.
    ///
    /// ## Errors
    ///
    /// - [`IncompatibleModule`] if the length of the module at the beginning or
    ///   end of the pHMM is not the same as the model length
    /// - [`NoAlignmentFound`] if no alignment with nonzero probability is found
    ///
    /// [`IncompatibleModule`]: InvalidModelError::IncompatibleModule
    /// [`NoAlignmentFound`]: ViterbiError::NoAlignmentFound
    #[allow(clippy::too_many_lines)]
    pub fn viterbi<Q: AsRef<[u8]>>(&self, seq: Q) -> Result<Alignment<T>, ViterbiError> {
        let seq = seq.as_ref();

        let begin_mod = self.begin().precompute_begin_mod(seq, self.mapping());
        let end_mod = self.end().precompute_end_mod(seq, self.mapping());

        // Check for compatibility between the pHMM and the start/end modules
        if begin_mod.num_pseudomatch() != self.num_pseudomatch()
            || end_mod.num_pseudomatch() != self.num_pseudomatch()
            || begin_mod.domain_params.seq_len() != seq.len()
            || end_mod.domain_params.seq_len() != seq.len()
        {
            return Err(InvalidModelError::IncompatibleModule.into());
        }

        let query_dim = seq.len() + 1;
        let phmm_dim = self.core.layers.len() + 1;

        let mut v_m = vec![T::INFINITY; query_dim];
        for (i, value) in v_m.iter_mut().enumerate() {
            *value = begin_mod.score(DpIndex(i), Begin);
        }
        let mut v_i = vec![T::INFINITY; query_dim];
        let mut v_d = vec![T::INFINITY; query_dim];

        let mut j = 0;

        let mut traceback = ViterbiTraceback::new(PhmmBacktrackFlags::new(), query_dim, phmm_dim);

        let mut best_score: LocalBestScore<T> = LocalBestScore::default();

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

                best_score.update(match_val, DpIndex(i), DpIndex(j), seq, &end_mod);

                let (state_m, match_score) = {
                    let i = DpIndex(i);
                    let j = DpIndex(j);

                    // We are updating the match score of the layer after j
                    // after consuming one more base after i. To reach this cell
                    // via entering, one must consume all bases up to i in the
                    // begin module, then the (i+1)st is consumed in this match
                    // state.
                    let next_layer_idx = j + 1;

                    let (state, best) = best_state_or_enter(
                        match_val + source_transition[(Match, Match)],
                        delete_val + source_transition[(Delete, Match)],
                        insert_val + source_transition[(Insert, Match)],
                        begin_mod.score_unchecked(i, next_layer_idx),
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
            best_score.update(cur_m, LastResidue, DpIndex(j), seq, &end_mod);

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
            best_score.update_last_layer(
                source_transition,
                v_m[i],
                v_d[i],
                v_i[i],
                DpIndex(i),
                seq,
                &begin_mod,
                &end_mod,
            );

            let (state_i, insert_score) = update_insert(source_transition, source_insert, x_idx, v_m[i], v_d[i], v_i[i]);
            traceback_curr_row[i + 1].set_insert(state_i);
            v_i[i + 1] = insert_score;
        }

        let i = seq.len();
        best_score.update_last_layer(
            source_transition,
            v_m[i],
            v_d[i],
            v_i[i],
            LastResidue,
            seq,
            &begin_mod,
            &end_mod,
        );

        // This is a necessary check, otherwise the traceback may panic
        if best_score.score.is_impossible() {
            return Err(ViterbiError::NoAlignmentFound);
        }

        let LocalBestScore {
            score,
            query_idx: DpIndex(end_i),
            loc,
        } = best_score;
        let (state, end_j) = match loc {
            ExitLocation::Begin => {
                let mut states = AlignmentStates::new();
                states.soft_clip(seq.len());
                return Ok(Alignment {
                    score,
                    ref_range: 0..0,
                    query_range: 0..0,
                    states,
                    ref_len: self.seq_len(),
                    query_len: seq.len(),
                });
            }
            ExitLocation::Match(j) => (Match, j.to_dp_index().0),
            ExitLocation::End(state) => {
                let Some(state) = PhmmState::get_from(state) else {
                    let mut states = AlignmentStates::new();
                    states.soft_clip(seq.len());
                    return Ok(Alignment {
                        score,
                        ref_range: (End..End).saturating_to_seq_range(self).into_inner(),
                        query_range: 0..0,
                        states,
                        ref_len: self.seq_len(),
                        query_len: seq.len(),
                    });
                };
                (state, LastResidue.to_dp_index(self).0)
            }
        };

        let mut state = PhmmTracebackState::from(state);
        let mut i = end_i;
        let mut j = end_j;

        let mut states = AlignmentStates::new();
        states.soft_clip(seq.len() - i);

        // Continue traceback until BEGIN state is reached, or until Enter is
        // encountered (see break statement)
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

            if next_state.is_enter() {
                break;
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
