//! Implementations of the forward algorithm on pHMMs for sequence alignment.

use crate::alignment::phmm::{
    PhmmNumber,
    components::{EmissionParams, TransitionParams},
    state::PhmmState::{Delete, Insert, Match},
    sum_probs,
};

mod global;

/// Given the current `vals` for delete/match/insert and the next `layer`,
/// calculate the parameter for the next insert state and the state.
#[inline]
#[must_use]
fn update_insert<T: PhmmNumber, const S: usize>(
    source_transition: &TransitionParams<T>, source_insert: &EmissionParams<T, S>, x_idx: usize, match_val: T,
    delete_val: T, insert_val: T,
) -> T {
    sum_probs([
        match_val + source_transition[(Match, Insert)],
        delete_val + source_transition[(Delete, Insert)],
        insert_val + source_transition[(Insert, Insert)],
    ]) + source_insert[x_idx]
}

/// Given the current `vals` for delete/match/insert and the next `layer`,
/// calculate the parameter for the next delete state.
#[inline]
#[must_use]
fn update_delete<T: PhmmNumber>(source_transition: &TransitionParams<T>, match_val: T, delete_val: T, insert_val: T) -> T {
    sum_probs([
        match_val + source_transition[(Match, Delete)],
        delete_val + source_transition[(Delete, Delete)],
        insert_val + source_transition[(Insert, Delete)],
    ])
}
