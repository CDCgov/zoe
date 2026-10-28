//! Implementations of [`NearlyEqual`] for comparing pHMMs within a given
//! floating point tolerance.

use crate::{
    alignment::phmm::{
        GlobalPhmm,
        at_least_two::VecAtLeast2,
        components::{CorePhmm, EmissionParams, LayerParams, TransitionParams},
        indexing::{GetCore, GetMapping},
        non_empty_vec::NonEmptyVec,
    },
    math::{NearlyEqual, NearlyEqualMethod},
};

impl<T, A: NearlyEqual<T>> NearlyEqual<T> for NonEmptyVec<A> {
    fn nearly_equal<M: NearlyEqualMethod<T>>(&self, b: &Self, strategy: &M) -> (bool, Option<(T, T)>) {
        self.as_slice().nearly_equal(&b.as_slice(), strategy)
    }
}

impl<T, A: NearlyEqual<T>> NearlyEqual<T> for VecAtLeast2<A> {
    fn nearly_equal<M: NearlyEqualMethod<T>>(&self, b: &Self, strategy: &M) -> (bool, Option<(T, T)>) {
        self.as_slice().nearly_equal(&b.as_slice(), strategy)
    }
}

impl<T: NearlyEqual<T>> NearlyEqual<T> for TransitionParams<T> {
    fn nearly_equal<M: NearlyEqualMethod<T>>(&self, b: &Self, strategy: &M) -> (bool, Option<(T, T)>) {
        self.0.nearly_equal(&b.0, strategy)
    }
}

impl<T: NearlyEqual<T>, const S: usize> NearlyEqual<T> for EmissionParams<T, S> {
    fn nearly_equal<M: NearlyEqualMethod<T>>(&self, b: &Self, strategy: &M) -> (bool, Option<(T, T)>) {
        self.as_array().nearly_equal(b.as_array(), strategy)
    }
}

impl<T: NearlyEqual<T>, const S: usize> NearlyEqual<T> for LayerParams<T, S> {
    fn nearly_equal<M: NearlyEqualMethod<T>>(&self, b: &Self, strategy: &M) -> (bool, Option<(T, T)>) {
        let (eq, vals) = self.transition.nearly_equal(&b.transition, strategy);
        if !eq {
            return (false, vals);
        }
        let (eq, vals) = self.emission_match.nearly_equal(&b.emission_match, strategy);
        if !eq {
            return (false, vals);
        }
        let (eq, vals) = self.emission_insert.nearly_equal(&b.emission_insert, strategy);
        if eq { (true, None) } else { (false, vals) }
    }
}

impl<T: NearlyEqual<T>, const S: usize> NearlyEqual<T> for CorePhmm<T, S> {
    fn nearly_equal<M: NearlyEqualMethod<T>>(&self, b: &Self, strategy: &M) -> (bool, Option<(T, T)>) {
        let (eq, vals) = self.layers.nearly_equal(&b.layers, strategy);
        if !eq {
            return (false, vals);
        }
        let (eq, vals) = self.begin_emission_insert.nearly_equal(&b.begin_emission_insert, strategy);
        if !eq {
            return (false, vals);
        }
        let (eq, vals) = self.begin_transition.nearly_equal(&b.begin_transition, strategy);
        if eq { (true, None) } else { (false, vals) }
    }
}

impl<T: NearlyEqual<T>, const S: usize> NearlyEqual<T> for GlobalPhmm<'_, T, S> {
    fn nearly_equal<M: NearlyEqualMethod<T>>(&self, b: &Self, strategy: &M) -> (bool, Option<(T, T)>) {
        if self.mapping() == b.mapping() {
            self.core().nearly_equal(b.core(), strategy)
        } else {
            (false, None)
        }
    }
}
