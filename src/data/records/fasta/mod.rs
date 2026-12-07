//! A module for reading and manipulating
//! [FASTA](https://en.wikipedia.org/wiki/FASTA_format) files.

use crate::data::{
    amino_acids::AminoAcidsView,
    id_types::FastaIDs,
    nucleotides::{NucleotidesView, ToDNA, Translate, reverse_complement},
    types::{amino_acids::AminoAcids, nucleotides::Nucleotides},
    views::{AssocViewMutType, AssocViewType},
};

mod error;
mod reader;
mod std_traits;
mod view_traits;

pub use error::*;
pub use reader::*;

#[cfg(test)]
mod test;

/// A type alias for [`Fasta`], allowing more backwards compatibility with older
/// FASTA types.
pub type FastaSeq = Fasta;

/// A type alias for [`Fasta<Nucleotides>`], allowing more backwards
/// compatibility with older FASTA types.
pub type FastaNT = Fasta<Nucleotides>;

/// A type alias for [`Fasta<AminoAcids>`], allowing more backwards
/// compatibility with older FASTA types.
pub type FastaAA = Fasta<AminoAcids>;

/// A [FASTA](https://en.wikipedia.org/wiki/FASTA_format) record containing a
/// header and a sequence.
///
/// ## Parameters
///
/// By default, [`Fasta`] holds `Vec<u8>` data, but it can also hold
/// [`Nucleotides`] or [`AminoAcids`] by specifying this for `S`.
#[derive(Clone, Eq, PartialEq, Hash, Debug, Default)]
pub struct Fasta<S = Vec<u8>> {
    /// The contents of the header line of the FASTA record, excluding the `>`.
    pub header:   String,
    /// The sequence contained in the FASTA record.
    pub sequence: S,
}

/// The corresponding immutable view type for [`Fasta`].
///
/// See [Views](crate::data#views) for more details.
///
/// ## Parameters
///
/// By default, [`FastaView`] holds arbitrary `&[u8]` data, but it can also hold
/// [`NucleotidesView`] or [`AminoAcidsView`]. To specify these, set `S` to
/// [`Nucleotides`] or [`AminoAcids`] (the owned data type).
///
/// [`NucleotidesView`]: crate::data::types::nucleotides::NucleotidesView
/// [`AminoAcidsView`]: crate::data::types::amino_acids::AminoAcidsView
#[derive(Eq, PartialEq, Hash, Debug, Default)]
pub struct FastaView<'a, S = Vec<u8>>
where
    S: AssocViewType, {
    /// The contents of the header line of the FASTA record, excluding the `>`.
    pub header:   &'a str,
    /// The sequence contained in the FASTA record.
    pub sequence: S::View<'a>,
}

/// The corresponding mutable view type for [`Fasta`].
///
/// See [Views](crate::data#views) for more details.
///
/// ## Parameters
///
/// By default, [`FastaView`] holds arbitrary `&mut [u8]` data, but it can also
/// hold [`NucleotidesViewMut`] or [`AminoAcidsViewMut`]. To specify these, set
/// `S` to [`Nucleotides`] or [`AminoAcids`] (the owned data type).
///
/// [`NucleotidesViewMut`]: crate::data::types::nucleotides::NucleotidesViewMut
/// [`AminoAcidsViewMut`]: crate::data::types::amino_acids::AminoAcidsViewMut
/// [`as_view_mut`]: crate::data::views::AsViewMut::as_view_mut
#[derive(Eq, PartialEq, Hash, Debug)]
pub struct FastaViewMut<'a, S = Vec<u8>>
where
    S: AssocViewMutType, {
    /// The contents of the header line of the FASTA record, excluding the `>`.
    pub header:   &'a mut String,
    /// The sequence contained in the FASTA record.
    pub sequence: S::ViewMut<'a>,
}

impl Fasta<Vec<u8>> {
    /// Creates a new [`Fasta`] empty object with sequence type `Vec<u8>`.
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self {
            header:   String::new(),
            sequence: Vec::<u8>::new(),
        }
    }
}

impl Fasta<Nucleotides> {
    /// Creates a new [`Fasta`] empty object with sequence type [`Nucleotides`].
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self {
            header:   String::new(),
            sequence: Nucleotides::new(),
        }
    }
}

impl Fasta<AminoAcids> {
    /// Creates a new [`Fasta`] empty object with sequence type [`AminoAcids`].
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self {
            header:   String::new(),
            sequence: AminoAcids::new(),
        }
    }
}

impl FastaView<'_, Vec<u8>> {
    /// Creates a new [`FastaView`] empty object with sequence type `&[u8]`.
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self {
            header:   "",
            sequence: &[],
        }
    }
}

impl FastaView<'_, Nucleotides> {
    /// Creates a new [`FastaView`] empty object with sequence type
    /// [`NucleotidesView`].
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self {
            header:   "",
            sequence: NucleotidesView::new(),
        }
    }
}

impl FastaView<'_, AminoAcids> {
    /// Creates a new [`FastaView`] empty object with sequence type
    /// [`AminoAcidsView`].
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self {
            header:   "",
            sequence: AminoAcidsView::new(),
        }
    }
}

impl<S> Fasta<S> {
    /// Transforms the header in a [`Fasta`] record using a closure `f`.
    #[inline]
    #[must_use]
    pub fn map_header<F>(self, f: F) -> Self
    where
        F: FnOnce(String) -> String, {
        Self {
            header:   f(self.header),
            sequence: self.sequence,
        }
    }

    /// Transforms the sequence in a [`Fasta`] record using a closure `f`.
    ///
    /// This may change the type of the sequence.
    #[inline]
    #[must_use]
    pub fn map_sequence<U, F>(self, f: F) -> Fasta<U>
    where
        F: FnOnce(S) -> U, {
        Fasta {
            header:   self.header,
            sequence: f(self.sequence),
        }
    }
}

impl Fasta<Vec<u8>> {
    /// Recodes to uppercase IUPAC DNA with corrected gaps, otherwise mapping to
    /// `N`. Returns the sequence as [`Nucleotides`].
    #[inline]
    #[must_use]
    pub fn recode_to_dna(self) -> Fasta<Nucleotides> {
        self.map_sequence(ToDNA::recode_to_dna)
    }

    /// Filters and recodes to uppercase IUPAC DNA with corrected gaps. Returns
    /// the sequence as [`Nucleotides`].
    #[inline]
    #[must_use]
    pub fn filter_to_dna(self) -> Fasta<Nucleotides> {
        self.map_sequence(ToDNA::filter_to_dna)
    }

    /// Filters and recodes to uppercase IUPAC DNA without gaps. Returns
    /// the sequence as [`Nucleotides`].
    #[inline]
    #[must_use]
    pub fn filter_to_dna_unaligned(self) -> Fasta<Nucleotides> {
        self.map_sequence(ToDNA::filter_to_dna_unaligned)
    }

    /// Converts the sequence type to [`Nucleotides`] without any checking.
    #[inline]
    #[must_use]
    pub fn into_dna(self) -> Fasta<Nucleotides> {
        self.map_sequence(Into::into)
    }

    /// Converts the sequence type to [`AminoAcids`] without any checking.
    #[inline]
    #[must_use]
    pub fn into_aa(self) -> Fasta<AminoAcids> {
        self.map_sequence(Into::into)
    }

    /// Interprets the sequence as DNA, then translates it to [`AminoAcids`].
    ///
    /// ## Limitations
    ///
    /// This uses a new buffer for the sequence.
    #[must_use]
    pub fn translate(self) -> Fasta<AminoAcids> {
        self.map_sequence(|x| Translate::translate(&Nucleotides::from(x)))
    }

    /// Reverse complements the sequence stored in the struct using a new
    /// buffer.
    pub fn reverse_complement(&mut self) {
        self.sequence = reverse_complement(&self.sequence);
    }

    /// For an annotated `FASTA` with format `id{annotation}` returns a tuple
    /// of the id and annotated taxon.
    #[inline]
    #[must_use]
    pub fn get_id_taxon(&self) -> Option<(&str, &str)> {
        self.header.get_id_taxon()
    }
}

impl Fasta<Nucleotides> {
    /// Computes the reverse complement of the sequence in-place.
    #[inline]
    pub fn make_reverse_complement(&mut self) {
        self.sequence.make_reverse_complement();
    }

    /// Translates the DNA sequence to [`AminoAcids`].
    ///
    /// ## Limitations
    ///
    /// This uses a new buffer for the sequence.
    #[must_use]
    pub fn translate(self) -> Fasta<AminoAcids> {
        self.map_sequence(|x| Translate::translate(&x))
    }

    /// Reverse complements the sequence stored in the struct using a new buffer.
    #[inline]
    pub fn reverse_complement(&mut self) {
        self.sequence.make_reverse_complement();
    }

    /// For an annotated FASTA file with format `id{annotation}` returns a tuple
    /// of the id and annotated taxon.
    #[inline]
    #[must_use]
    pub fn get_id_taxon(&self) -> Option<(&str, &str)> {
        self.header.get_id_taxon()
    }
}

impl Fasta<AminoAcids> {
    /// For an annotated `FASTA` with format `id{annotation}` returns a tuple
    /// of the id and annotated taxon.
    #[inline]
    #[must_use]
    pub fn get_id_taxon(&self) -> Option<(&str, &str)> {
        self.header.get_id_taxon()
    }
}

impl From<Fasta<Vec<u8>>> for Fasta<Nucleotides> {
    #[inline]
    fn from(record: Fasta<Vec<u8>>) -> Self {
        Fasta {
            header:   record.header,
            sequence: record.sequence.into(),
        }
    }
}
