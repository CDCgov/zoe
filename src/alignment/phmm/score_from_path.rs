//! Functions for calculating the score of a given alignment in a pHMM.

use crate::alignment::{
    Alignment,
    phmm::{
        DomainPhmm, GlobalPhmm, LocalPhmm, PhmmNumber, SemiLocalPhmm,
        traverse::alignment::{
            DomainAlignmentVisitor, DomainTraverseFromAlignError, GlobalAlignmentVisitor, GlobalTraverseFromAlignError,
            LocalAlignmentVisitor, LocalTraverseFromAlignError, SemiLocalAlignmentVisitor, SemiLocalTraverseFromAlignError,
        },
    },
};

impl<C> Alignment<C> {
    /// Re-computes the score for a particular alignment under the global
    /// [`viterbi`] algorithm. The score field of the alignment is not utilized
    /// (and could be any type, such as `()`).
    ///
    /// This is designed to give the exact same score as [`viterbi`] when the
    /// best `alignment` is passed, performing all arithmetic operations in the
    /// same order so as not to change the floating point error.
    ///
    /// ## Errors
    ///
    /// See [`GlobalTraverseFromAlignError`].
    ///
    /// [`viterbi`]: GlobalPhmm::viterbi
    pub fn rescore_global_viterbi<T, const S: usize>(
        &self, phmm: &GlobalPhmm<T, S>, seq: impl AsRef<[u8]>,
    ) -> Result<T, GlobalTraverseFromAlignError>
    where
        T: PhmmNumber, {
        phmm.traverse(GlobalAlignmentVisitor::new(self, phmm, seq.as_ref())?)
    }

    /// Re-computes the score for a particular alignment under the local
    /// [`viterbi`] algorithm. The score field of the alignment is not utilized
    /// (and could be any type, such as `()`).
    ///
    /// This is designed to give the exact same score as [`viterbi`] when the
    /// best `alignment` is passed, performing all arithmetic operations in the
    /// same order so as not to change the floating point error.
    ///
    /// ## Errors
    ///
    /// See [`LocalTraverseFromAlignError`].
    ///
    /// [`viterbi`]: LocalPhmm::viterbi
    pub fn rescore_local_viterbi<T, const S: usize>(
        &self, phmm: &LocalPhmm<T, S>, seq: impl AsRef<[u8]>,
    ) -> Result<T, LocalTraverseFromAlignError>
    where
        T: PhmmNumber + 'static, {
        phmm.traverse(LocalAlignmentVisitor::new(self, phmm, seq.as_ref())?)
    }

    /// Re-computes the score for a particular alignment under the domain
    /// [`viterbi`] algorithm. The score field of the alignment is not utilized
    /// (and could be any type, such as `()`).
    ///
    /// This is designed to give the exact same score as [`viterbi`] when the
    /// best `alignment` is passed, performing all arithmetic operations in the
    /// same order so as not to change the floating point error.
    ///
    /// ## Errors
    ///
    /// See [`DomainTraverseFromAlignError`].
    ///
    /// [`viterbi`]: DomainPhmm::viterbi
    pub fn rescore_domain_viterbi<T, const S: usize>(
        &self, phmm: &DomainPhmm<T, S>, seq: impl AsRef<[u8]>,
    ) -> Result<T, DomainTraverseFromAlignError>
    where
        T: PhmmNumber + 'static, {
        phmm.traverse(DomainAlignmentVisitor::new(self, phmm, seq.as_ref())?)
    }

    /// Re-computes the score for a particular alignment under the semilocal
    /// [`viterbi`] algorithm. The score field of the alignment is not utilized
    /// (and could be any type, such as `()`).
    ///
    /// This is designed to give the exact same score as [`viterbi`] when the
    /// best `alignment` is passed, performing all arithmetic operations in the
    /// same order so as not to change the floating point error.
    ///
    /// ## Errors
    ///
    /// See [`SemiLocalTraverseFromAlignError`].
    ///
    /// [`viterbi`]: SemiLocalPhmm::viterbi
    pub fn rescore_semilocal_viterbi<T, const S: usize>(
        &self, phmm: &SemiLocalPhmm<T, S>, seq: impl AsRef<[u8]>,
    ) -> Result<T, SemiLocalTraverseFromAlignError>
    where
        T: PhmmNumber + 'static, {
        phmm.traverse(SemiLocalAlignmentVisitor::new(self, phmm, seq.as_ref())?)
    }
}
