//! Errors for alignment pHMM visitors.

use crate::{
    alignment::{
        NonDomainAlignmentError, NonGlobalAlignmentError, NonSemiLocalAlignmentError,
        phmm::{indexing::DpIndex, state::PhmmState},
    },
    data::err::impl_err_conv,
};
use std::{error::Error, fmt::Display};

/// The possible errors when using an alignment to traverse a [`GlobalPhmm`].
///
/// [`GlobalPhmm`]: crate::alignment::phmm::GlobalPhmm
#[derive(Clone, Eq, PartialEq, Debug)]
pub enum GlobalTraverseFromAlignError {
    /// An invalid operation appeared in the alignment, specifically `N` or `P`.
    BadOp(InvalidTraverseOpError),
    /// A non-global alignment was used.
    BadAlignMode(NonGlobalAlignmentError),
    /// The length of the passed pHMM disagrees with the reference length in the
    /// alignment.
    ModelLenMismatch {
        /// The length of the pHMM.
        actual_ref_len:   usize,
        /// The length as reported in the alignment.
        expected_ref_len: usize,
    },
    /// The length of the passed query disagrees with the query length in the
    /// alignment.
    QueryLenMismatch {
        /// The length of the passed query.
        actual_query_len:   usize,
        /// The length as reported in the alignment.
        expected_query_len: usize,
    },
}

/// The possible errors when using an alignment to traverse a [`SemiLocalPhmm`].
///
/// [`SemiLocalPhmm`]: crate::alignment::phmm::SemiLocalPhmm
#[derive(Clone, Eq, PartialEq, Debug)]
pub enum SemiLocalTraverseFromAlignError {
    /// An invalid operation appeared in the alignment, specifically `N` or `P`.
    BadOp(InvalidTraverseOpError),
    /// A non-semilocal alignment was used.
    BadAlignMode(NonSemiLocalAlignmentError),
    /// The length of the passed pHMM disagrees with the reference length in the
    /// alignment.
    ModelLenMismatch {
        /// The length of the pHMM.
        actual_ref_len:   usize,
        /// The length as reported in the alignment.
        expected_ref_len: usize,
    },
    /// The length of the passed query disagrees with the query length in the
    /// alignment.
    QueryLenMismatch {
        /// The length of the passed query.
        actual_query_len:   usize,
        /// The length as reported in the alignment.
        expected_query_len: usize,
    },
    /// Due to a semilocal transition into a layer other than the BEGIN or END
    /// layer of the core pHMM, a match operation in the alignment was expected,
    /// but it was not found.
    MissingMatchOp {
        /// The reference index into which traversal entered.
        ref_coord: usize,
        /// The pHMM state corresponding to the next alignment operation, which
        /// was expected to be [`PhmmState::Match`].
        state:     PhmmState,
    },
    /// The alignment ended while within an insert or delete state, rather than
    /// a match state as expected.
    InvalidEarlyExit {
        /// The length of the reference corresponding to the pHMM.
        ref_len: usize,
        /// The layer from which an early exit was attempted.
        layer:   DpIndex,
        /// The state from which an early exit was attempted, which was expected
        /// to be [`PhmmState::Match`].
        state:   PhmmState,
    },
}

/// The possible errors when using an alignment to traverse a [`DomainPhmm`].
///
/// [`DomainPhmm`]: crate::alignment::phmm::DomainPhmm
#[derive(Clone, Eq, PartialEq, Debug)]
pub enum DomainTraverseFromAlignError {
    /// An invalid operation appeared in the alignment, specifically `N` or `P`.
    BadOp(InvalidTraverseOpError),
    /// A non-domain alignment was used.
    BadAlignMode(NonDomainAlignmentError),
    /// The length of the passed pHMM disagrees with the reference length in the
    /// alignment.
    ModelLenMismatch {
        /// The length of the pHMM.
        actual_ref_len:   usize,
        /// The length as reported in the alignment.
        expected_ref_len: usize,
    },
    /// The length of the passed query disagrees with the query length in the
    /// alignment.
    QueryLenMismatch {
        /// The length of the passed query.
        actual_query_len:   usize,
        /// The length as reported in the alignment.
        expected_query_len: usize,
    },
}

/// The possible errors when using an alignment to traverse a [`LocalPhmm`].
///
/// [`LocalPhmm`]: crate::alignment::phmm::LocalPhmm
#[derive(Clone, Eq, PartialEq, Debug)]
pub enum LocalTraverseFromAlignError {
    /// An invalid operation appeared in the alignment, specifically `N` or `P`.
    BadOp(InvalidTraverseOpError),
    /// The length of the passed pHMM disagrees with the reference length in the
    /// alignment.
    ModelLenMismatch {
        /// The length of the pHMM.
        actual_ref_len:   usize,
        /// The length as reported in the alignment.
        expected_ref_len: usize,
    },
    /// The length of the passed query disagrees with the query length in the
    /// alignment.
    QueryLenMismatch {
        /// The length of the passed query.
        actual_query_len:   usize,
        /// The length as reported in the alignment.
        expected_query_len: usize,
    },
    /// Due to a semilocal transition into a layer other than the BEGIN or END
    /// layer of the core pHMM, a match operation in the alignment was expected,
    /// but it was not found.
    MissingMatchOp {
        /// The reference index into which traversal entered.
        ref_coord: usize,
        /// The pHMM state corresponding to the next alignment operation, which
        /// was expected to be [`PhmmState::Match`].
        state:     PhmmState,
    },
    /// The alignment ended within an insert or delete state or attempted to
    /// exit early from one of these states, rather than a match state as
    /// expected.
    InvalidEarlyExit {
        /// The length of the reference corresponding to the pHMM.
        ref_len: usize,
        /// The layer from which an early exit was attempted.
        layer:   DpIndex,
        /// The state from which an early exit was attempted, which was expected
        /// to be [`PhmmState::Match`].
        state:   PhmmState,
    },
}

impl From<NonGlobalAlignmentError> for GlobalTraverseFromAlignError {
    fn from(value: NonGlobalAlignmentError) -> Self {
        GlobalTraverseFromAlignError::BadAlignMode(value)
    }
}

impl From<NonSemiLocalAlignmentError> for SemiLocalTraverseFromAlignError {
    fn from(value: NonSemiLocalAlignmentError) -> Self {
        SemiLocalTraverseFromAlignError::BadAlignMode(value)
    }
}

impl From<NonDomainAlignmentError> for DomainTraverseFromAlignError {
    fn from(value: NonDomainAlignmentError) -> Self {
        DomainTraverseFromAlignError::BadAlignMode(value)
    }
}

impl Display for GlobalTraverseFromAlignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            GlobalTraverseFromAlignError::BadOp(err) => write!(f, "{err}"),
            GlobalTraverseFromAlignError::BadAlignMode(_) => write!(f, "The alignment did not represent a global alignment"),
            GlobalTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len,
                expected_ref_len,
            } => write!(
                f,
                "The length of the reference as implied by the pHMM is {actual_ref_len}, but the alignment implies the length should be {expected_ref_len}"
            ),
            GlobalTraverseFromAlignError::QueryLenMismatch {
                actual_query_len,
                expected_query_len,
            } => write!(
                f,
                "The length of the query is {actual_query_len}, but the alignment implies the length should be {expected_query_len}"
            ),
        }
    }
}

impl Display for SemiLocalTraverseFromAlignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            SemiLocalTraverseFromAlignError::BadOp(err) => write!(f, "{err}"),
            SemiLocalTraverseFromAlignError::BadAlignMode(_) => {
                write!(f, "The alignment did not represent a semilocal alignment")
            }
            SemiLocalTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len,
                expected_ref_len,
            } => write!(
                f,
                "The length of the reference as implied by the pHMM is {actual_ref_len}, but the alignment implies the length should be {expected_ref_len}"
            ),
            SemiLocalTraverseFromAlignError::QueryLenMismatch {
                actual_query_len,
                expected_query_len,
            } => write!(
                f,
                "The length of the query is {actual_query_len}, but the alignment implies the length should be {expected_query_len}"
            ),
            SemiLocalTraverseFromAlignError::MissingMatchOp { ref_coord, state } => write!(
                f,
                "Expected a Match state at the beginning since alignment begins after the reference start (at index {ref_coord}), but found {state}"
            ),
            SemiLocalTraverseFromAlignError::InvalidEarlyExit { ref_len, layer, state } => {
                let ref_coord = layer.to_seq_index().map_or(0, |x| x.0);
                write!(
                    f,
                    "The alignment ends in the {state} state at reference coordinate {ref_coord} (out of a total reference length of {ref_len}), but an early exit is only permitted from a match state"
                )
            }
        }
    }
}

impl Display for DomainTraverseFromAlignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            DomainTraverseFromAlignError::BadOp(err) => write!(f, "{err}"),
            DomainTraverseFromAlignError::BadAlignMode(_) => {
                write!(f, "The alignment did not represent a domain alignment")
            }
            DomainTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len,
                expected_ref_len,
            } => write!(
                f,
                "The length of the reference as implied by the pHMM is {actual_ref_len}, but the alignment implies the length should be {expected_ref_len}"
            ),
            DomainTraverseFromAlignError::QueryLenMismatch {
                actual_query_len,
                expected_query_len,
            } => write!(
                f,
                "The length of the query is {actual_query_len}, but the alignment implies the length should be {expected_query_len}"
            ),
        }
    }
}

impl Display for LocalTraverseFromAlignError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match *self {
            LocalTraverseFromAlignError::BadOp(err) => write!(f, "{err}"),
            LocalTraverseFromAlignError::ModelLenMismatch {
                actual_ref_len,
                expected_ref_len,
            } => write!(
                f,
                "The length of the reference as implied by the pHMM is {actual_ref_len}, but the alignment implies the length should be {expected_ref_len}"
            ),
            LocalTraverseFromAlignError::QueryLenMismatch {
                actual_query_len,
                expected_query_len,
            } => write!(
                f,
                "The length of the query is {actual_query_len}, but the alignment implies the length should be {expected_query_len}"
            ),
            LocalTraverseFromAlignError::MissingMatchOp { ref_coord, state } => write!(
                f,
                "Expected a Match state at the beginning since alignment begins after the reference start (at index {ref_coord}), but found {state}"
            ),
            LocalTraverseFromAlignError::InvalidEarlyExit { ref_len, layer, state } => {
                let ref_coord = layer.to_seq_index().map_or(0, |x| x.0);
                write!(
                    f,
                    "The alignment ends in the {state} state at reference coordinate {ref_coord} (out of a total reference length of {ref_len}), but an early exit is only permitted from a match state"
                )
            }
        }
    }
}

impl Error for GlobalTraverseFromAlignError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            GlobalTraverseFromAlignError::BadAlignMode(err) => Some(err),
            _ => None,
        }
    }
}

impl Error for SemiLocalTraverseFromAlignError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            SemiLocalTraverseFromAlignError::BadAlignMode(err) => Some(err),
            _ => None,
        }
    }
}

impl Error for DomainTraverseFromAlignError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            DomainTraverseFromAlignError::BadAlignMode(err) => Some(err),
            _ => None,
        }
    }
}

impl Error for LocalTraverseFromAlignError {}

impl_err_conv!(GlobalTraverseFromAlignError);
impl_err_conv!(SemiLocalTraverseFromAlignError);
impl_err_conv!(DomainTraverseFromAlignError);
impl_err_conv!(LocalTraverseFromAlignError);

/// An error representing an invalid operation in [`AlignmentStates`] that a
/// pHMM cannot represent.
///
/// Clipping operations are not included, since they are ignored during
/// traversal code. Clipping is instead inferred through the ranges in
/// [`Alignment`].
///
/// Similar to [`AlignOp`], the integers used to represent each variant
/// correspond to the ASCII code for the character.
///
/// [`AlignmentStates`]: crate::alignment::AlignmentStates
/// [`Alignment`]: crate::alignment::Alignment
/// [`AlignOp`]: crate::alignment::AlignOp
#[repr(u8)]
#[derive(Copy, Clone, Eq, PartialEq, Hash, Debug)]
pub enum InvalidTraverseOpError {
    /// An `N` operation was found in the alignment.
    N = b'N',
    /// A `P` operation was found in the alignment.
    P = b'P',
}

impl Display for InvalidTraverseOpError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Found an invalid operation in the CIGAR string: {}", (*self as u8) as char)
    }
}

impl Error for InvalidTraverseOpError {}
impl_err_conv!(InvalidTraverseOpError);

impl From<InvalidTraverseOpError> for GlobalTraverseFromAlignError {
    fn from(value: InvalidTraverseOpError) -> Self {
        Self::BadOp(value)
    }
}

impl From<InvalidTraverseOpError> for LocalTraverseFromAlignError {
    fn from(value: InvalidTraverseOpError) -> Self {
        Self::BadOp(value)
    }
}

impl From<InvalidTraverseOpError> for SemiLocalTraverseFromAlignError {
    fn from(value: InvalidTraverseOpError) -> Self {
        Self::BadOp(value)
    }
}

impl From<InvalidTraverseOpError> for DomainTraverseFromAlignError {
    fn from(value: InvalidTraverseOpError) -> Self {
        Self::BadOp(value)
    }
}
