use crate::{
    alignment::phmm::{
        components::{CorePhmm, EmissionParams, TransitionParams},
        indexing::{AlnIndex, Begin, End, FirstResidue, LastResidue},
        modules::SemiLocalModule,
    },
    data::ByteIndexMap,
    private::Sealed,
};

/// A trait providing read-only access to the modules at the beginning and end
/// of a pHMM.
pub trait GetModule: Sealed {
    /// The type of the module at the beginning of the pHMM.
    type Begin;
    /// The type of the module at the end of the pHMM.
    type End;

    /// Returns a reference to the module at the start of the pHMM.
    #[must_use]
    fn begin(&self) -> &Self::Begin;

    /// Returns a reference to the module at the end of the pHMM.
    #[must_use]
    fn end(&self) -> &Self::End;
}

// This is a separate trait from GetLayer in order to prevent core from being
// called on a CorePhmm, which is an easy way to have infinite recursion in an
// implementation.

/// A trait providing read-only access to the [`CorePhmm`] within a larger pHMM.
pub trait GetCore<T, const S: usize>: Sealed {
    /// Returns a reference to the [`CorePhmm`] holding the core parameters.
    #[must_use]
    fn core(&self) -> &CorePhmm<T, S>;
}

/// A trait providing a getter for the parameters within a pHMM by layer.
pub trait GetParams<T, const S: usize> {
    /// Returns the [`EmissionParams`] for the match state at the specified
    /// layer of the pHMM.
    ///
    /// If this is the layer corresponding to [`Begin`] or [`End`], or it is out
    /// of bounds, then `None` is returned.
    fn get_match_emission(&self, phmm_idx: impl AlnIndex) -> Option<&EmissionParams<T, S>>;

    /// Returns the [`EmissionParams`] for the insert state at the specified
    /// layer of the pHMM.
    ///
    /// If this is the layer corresponding to [`End`] or it is out of bounds,
    /// then `None` is returned.
    fn get_insert_emission(&self, phmm_idx: impl AlnIndex) -> Option<&EmissionParams<T, S>>;

    /// Returns the [`TransitionParams`] for transitioning from the specified
    /// layer to the next layer.
    ///
    /// If this is the layer corresponding to [`End`] or it is out of bounds,
    /// then `None` is returned.
    fn get_transition_params(&self, phmm_idx: impl AlnIndex) -> Option<&TransitionParams<T>>;
}

/// A trait providing access to the underlying alphabet of a pHMM.
///
/// ## Parameters
///
/// - '`a`: The lifetime of the alphabet. This can be `'static` for compile-time
///   alphabets.
/// - `S`: The size of the alphabet.
pub trait GetMapping<'a, const S: usize>: Sealed {
    /// Returns a reference to the underlying alphabet of the pHMM.
    #[must_use]
    fn mapping(&self) -> &'a ByteIndexMap<S>;
}

/// A trait unifying [`Begin`], [`FirstResidue`], [`LastResidue`], and [`End`],
/// which are parameters in a [`SemiLocalModule`] which are guaranteed to exist.
pub trait InfallibleSemilocalModIdx: Copy {
    /// Returns the score for entering/exiting the given layer.
    fn score<T: Copy>(self, module: &SemiLocalModule<T>) -> T;
}

impl InfallibleSemilocalModIdx for Begin {
    #[inline]
    fn score<T: Copy>(self, module: &SemiLocalModule<T>) -> T {
        *module.0.first()
    }
}

impl InfallibleSemilocalModIdx for FirstResidue {
    #[inline]
    fn score<T: Copy>(self, module: &SemiLocalModule<T>) -> T {
        *module.0.second()
    }
}

impl InfallibleSemilocalModIdx for LastResidue {
    #[inline]
    fn score<T: Copy>(self, module: &SemiLocalModule<T>) -> T {
        *module.0.second_back()
    }
}

impl InfallibleSemilocalModIdx for End {
    #[inline]
    fn score<T: Copy>(self, module: &SemiLocalModule<T>) -> T {
        *module.0.last()
    }
}
