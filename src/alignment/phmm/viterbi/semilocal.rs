//! The implementation of the Viterbi algorithm for [`SemiLocalPhmm`].

use crate::alignment::{
    AlignOp, Alignment, AlignmentStates,
    phmm::{
        InvalidModelError, PhmmNumber, SemiLocalPhmm,
        components::TransitionParams,
        indexing::{
            AlnIndex, AlnIndexRange, AlnIndexable, Begin, DpIndex, End, GetMapping, GetModule, IndexRangeInner, LastResidue,
            PhmmLen,
        },
        state::{
            PhmmBacktrackFlags,
            PhmmState::{self, Delete, Insert, Match},
            PhmmStateOrModule, PhmmTracebackState, best_state, best_state_or_enter,
        },
        viterbi::{ExitLocation, ViterbiError, ViterbiTraceback, update_delete, update_insert},
    },
};
use std::ops::Bound::{Excluded, Included};

/// A tracker for the best score for the semilocal Viterbi algorithm.
struct SemiLocalBestScore<T> {
    /// The best score found at the end of the model
    score: T,
    /// The location from which the alignment exits the [`CorePhmm`]
    ///
    /// [`CorePhmm`]: crate::alignment::phmm::components::CorePhmm
    loc:   ExitLocation,
}

impl<T: PhmmNumber> SemiLocalBestScore<T> {
    #[inline]
    fn update_seq_end<const S: usize>(&mut self, match_val: T, phmm_idx: impl AlnIndex, phmm: &SemiLocalPhmm<T, S>) {
        let Some(end_score) = phmm.end().get_score(phmm_idx) else {
            return;
        };

        let score = match_val + end_score;
        if score < self.score {
            self.score = score;
            self.loc = match phmm_idx.to_seq_index(phmm) {
                Some(loc) => ExitLocation::Match(loc),
                None => ExitLocation::Begin,
            }
        }
    }

    #[inline]
    fn update_seq_end_last_layer<const S: usize>(
        &mut self, source_transition: &TransitionParams<T>, mut match_val: T, mut delete_val: T, mut insert_val: T,
        phmm: &SemiLocalPhmm<T, S>, seq: &[u8],
    ) {
        use crate::alignment::phmm::state::PhmmState::*;

        // Option 1: Early exit from this layer
        self.update_seq_end(match_val, LastResidue, phmm);

        // Option 2: Go through END state
        match_val += source_transition[(Match, Match)];
        delete_val += source_transition[(Delete, Match)];
        insert_val += source_transition[(Insert, Match)];

        let (state, mut score) = if seq.is_empty() {
            let enter_val = phmm.begin().score(End);
            best_state_or_enter(match_val, delete_val, insert_val, enter_val)
        } else {
            let (state, score) = best_state(match_val, delete_val, insert_val);
            (PhmmStateOrModule::from(state), score)
        };

        score += phmm.end().score(End);

        if score < self.score {
            self.score = score;
            self.loc = ExitLocation::End(state);
        }
    }
}

impl<T: PhmmNumber> Default for SemiLocalBestScore<T> {
    #[inline]
    fn default() -> Self {
        Self {
            score: T::INFINITY,
            loc:   ExitLocation::End(PhmmStateOrModule::Match),
        }
    }
}

impl<T: PhmmNumber, const S: usize> SemiLocalPhmm<'_, T, S> {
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

        // Check for compatibility between the pHMM and the start/end modules
        if self.begin().num_pseudomatch() != self.num_pseudomatch() || self.end().num_pseudomatch() != self.num_pseudomatch()
        {
            return Err(InvalidModelError::IncompatibleModule.into());
        }

        let query_dim = seq.len() + 1;
        let phmm_dim = self.core.layers.len() + 1;

        let mut v_m = vec![T::INFINITY; query_dim];
        v_m[0] = self.begin().score(Begin);
        let mut v_i = vec![T::INFINITY; query_dim];
        let mut v_d = vec![T::INFINITY; query_dim];

        let mut j = 0;

        let mut traceback = ViterbiTraceback::new(PhmmBacktrackFlags::new(), query_dim, phmm_dim);

        let mut best_score = SemiLocalBestScore::default();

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
                    // We are updating the match score of the layer after j after consuming
                    // one more base after i. To reach this cell via entering, one must
                    // consume all bases up to i in the begin module, then the (i+1)st is
                    // consumed in this match state. The emission parameter is added within
                    // `update_match`.
                    if i == Begin.to_dp_index().0 {
                        let next_layer_idx = DpIndex(j) + 1;

                        let (state, best) = best_state_or_enter(
                            match_val + source_transition[(Match, Match)],
                            delete_val + source_transition[(Delete, Match)],
                            insert_val + source_transition[(Insert, Match)],
                            self.begin().score_unchecked(next_layer_idx),
                        );
                        (state, best + target.emission_match[x_idx])
                    } else {
                        let (state, best) = best_state(
                            match_val + source_transition[(Match, Match)],
                            delete_val + source_transition[(Delete, Match)],
                            insert_val + source_transition[(Insert, Match)],
                        );
                        (PhmmStateOrModule::from(state), best + target.emission_match[x_idx])
                    }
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
            best_score.update_seq_end(cur_m, DpIndex(j), self);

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
            let (state_i, insert_score) = update_insert(source_transition, source_insert, x_idx, v_m[i], v_d[i], v_i[i]);
            traceback_curr_row[i + 1].set_insert(state_i);
            v_i[i + 1] = insert_score;
        }

        let i = seq.len();
        best_score.update_seq_end_last_layer(source_transition, v_m[i], v_d[i], v_i[i], self, seq);

        // This is a necessary check, otherwise the traceback may panic
        if best_score.score.is_impossible() {
            return Err(ViterbiError::NoAlignmentFound);
        }

        let SemiLocalBestScore { score, loc } = best_score;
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
            ExitLocation::End(ptr) => {
                let Some(ptr) = PhmmState::get_from(ptr) else {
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
                (ptr, LastResidue.to_dp_index(self).0)
            }
        };
        let end_i = seq.len();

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
