use crate::data::{
    cigar::ToCigletIterator,
    sam::{Flag, GetSamFields, ToOptFieldsIterator},
};

/// A trait for generic record types accepted by [`encode_record`].
///
/// Specifically, this must implement [`GetSamFields`] with the following
/// guarantees:
///
/// - [`Qname`], [`Rname`], and [`Rnext`] implement `AsRef<str>`, such as
///   [`String`] or [`str`]
/// - [`GetSamFields::Flag`] is *Zoe*'s [`Flag`] type
/// - [`Pos`] and [`Pnext`] are `usize`, [`Tlen`] is `i32`, and [`Mapq`] is `u8`
/// - [`GetSamFields::Cigar`] implements [`ToCigletIterator`], such as
///   [`Cigar`], [`CigarView`], or [`AlignmentStates`]
/// - [`Seq`] implements `AsRef<[u8]>`, such as [`Nucleotides`],
///   [`NucleotidesView`], `Vec<u8>`, or `[u8]`
/// - [`Qual`] implements `AsRef<[u8]>`, such as [`QualityScores`],
///   [`QualityScoresView`], `Vec<u8>`, or `[u8]`
/// - [`OptFields`] implements [`ToOptFieldsIterator`], such as [`SamOptRaw`],
///   [`SamOptRawView`], or `[SamOptField]`
///
/// These associated type requirements apply even if the corresponding getters
/// return `None`. Missing RNEXT, PNEXT, and TLEN values are encoded as `-1`,
/// `-1`, and `0`, respectively. See [`BamWriter`] for the validation applied
/// to mate information.
///
/// [`encode_record`]: crate::data::records::bam::encoder::encode_record
/// [`BamWriter`]: crate::data::records::bam::writer::BamWriter
/// [`Qname`]: GetSamFields::Qname
/// [`Rname`]: GetSamFields::Rname
/// [`Pos`]: GetSamFields::Pos
/// [`Mapq`]: GetSamFields::Mapq
/// [`Rnext`]: GetSamFields::Rnext
/// [`Pnext`]: GetSamFields::Pnext
/// [`Tlen`]: GetSamFields::Tlen
/// [`Cigar`]: crate::data::types::cigar::Cigar
/// [`CigarView`]: crate::data::types::cigar::CigarView
/// [`AlignmentStates`]: crate::alignment::AlignmentStates
/// [`Seq`]: GetSamFields::Seq
/// [`Nucleotides`]: crate::data::types::nucleotides::Nucleotides
/// [`NucleotidesView`]: crate::data::types::nucleotides::NucleotidesView
/// [`Qual`]: GetSamFields::Qual
/// [`QualityScores`]: crate::data::types::phred::QualityScores
/// [`QualityScoresView`]: crate::data::types::phred::QualityScoresView
/// [`OptFields`]: GetSamFields::OptFields
/// [`SamOptRaw`]: crate::data::records::sam::SamOptRaw
/// [`SamOptRawView`]: crate::data::records::sam::SamOptRawView
pub trait EncodeBamFields:
    GetSamFields<
        Qname: AsRef<str>,
        Flag = Flag,
        Rname: AsRef<str>,
        Pos = usize,
        Mapq = u8,
        Cigar: ToCigletIterator,
        Rnext: AsRef<str>,
        Pnext = usize,
        Tlen = i32,
        Seq: AsRef<[u8]>,
        Qual: AsRef<[u8]>,
        OptFields: ToOptFieldsIterator,
    > {
}

impl<T> EncodeBamFields for T
where
    T: GetSamFields<Flag = Flag, Pos = usize, Mapq = u8, Pnext = usize, Tlen = i32>,
    T::Qname: AsRef<str>,
    T::Rname: AsRef<str>,
    T::Rnext: AsRef<str>,
    T::Cigar: ToCigletIterator,
    T::Seq: AsRef<[u8]>,
    T::Qual: AsRef<[u8]>,
    T::OptFields: ToOptFieldsIterator,
{
}
