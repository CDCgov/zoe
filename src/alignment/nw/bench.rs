extern crate test;
use super::*;
use crate::{alignment::unwrap_params, data::WeightMatrix};
use std::sync::LazyLock;
use test::Bencher;

static R1: &[u8] = include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/KJ907623.1.txt"));
static R2: &[u8] = include_bytes!(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/KJ907631.1.txt"));

static WEIGHTS: WeightMatrix<i8, 5> = WeightMatrix::new_dna_matrix(2, -5, Some(b'N'));
const PARAMS: ScoreParams<i8, 5> = unwrap_params(ScoreParams::new_borrowed(&WEIGHTS, -10, -1));
static R1_PROFILE: LazyLock<ScalarProfile<5>> = LazyLock::new(|| ScalarProfile::new(R1, &PARAMS));

#[bench]
fn nw_align_scalar(b: &mut Bencher) {
    b.iter(|| std::hint::black_box(nw_scalar_align(std::hint::black_box(R2), std::hint::black_box(&R1_PROFILE))));
}

#[bench]
fn nw_score_scalar(b: &mut Bencher) {
    b.iter(|| std::hint::black_box(nw_scalar_score(std::hint::black_box(R2), std::hint::black_box(&R1_PROFILE))));
}
