//! A module for record types that are structures of other more primitive
//! types. Examples include [`Fasta`], [`FastQ`], and [`SamData`].
//!
//! [`Fasta`]: crate::data::records::fasta::Fasta
//! [`FastQ`]: crate::data::records::fastq::FastQ
//! [`SamData`]: crate::data::records::sam::SamData

pub mod bam;
pub mod fasta;
pub mod fastq;
pub mod sam;

mod annotations;
mod error;
mod getter_traits;
mod reader_utils;

pub use annotations::*;
pub use error::*;
pub use getter_traits::*;
