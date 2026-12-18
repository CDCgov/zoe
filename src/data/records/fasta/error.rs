use crate::data::err::impl_err_conv;
use std::{error::Error, fmt::Display};

/// An error for [`FastaReader`], holding either an IO error
/// or an error for a malformed record.
/// 
/// [`FastaReader`]: crate::data::records::fasta::FastaReader
#[derive(Debug)]
pub enum FastaReaderError {
    /// An IO error from the underlying reader.
    Io(std::io::Error),
    /// The header in the record was empty.
    MissingHeader,
    /// The sequence in the record was empty.
    MissingSequence(String),
    /// No `>` symbol was found.
    MissingHeaderSymbol,
    /// The `>` symbol was found inside the header.
    HeaderSymbolInHeader(String),
    /// The `>` symbol was found inside the sequence.
    HeaderSymbolInSequence(String),
}

impl Display for FastaReaderError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FastaReaderError::Io(err) => err.fmt(f),
            FastaReaderError::MissingHeader => f.write_str("Missing FASTA header!"),
            FastaReaderError::MissingSequence(header) => write!(f, "Missing FASTA sequence! See header: {header}"),
            FastaReaderError::MissingHeaderSymbol => f.write_str("Missing '>' symbol at header line beginning!"),
            FastaReaderError::HeaderSymbolInHeader(header) => write!(
                f,
                "No instances of '>' can occur within the header, other than at the start of the line. See header: {header}"
            ),
            FastaReaderError::HeaderSymbolInSequence(header) => {
                write!(f, "No instance of '>' can occur in the sequence! See header: {header}")
            }
        }
    }
}

impl Error for FastaReaderError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            // Skip the IO error, since FastaReaderError acts as a transparent
            // wrapper around it
            FastaReaderError::Io(error) => error.source(),
            _ => None,
        }
    }
}

impl_err_conv!(FastaReaderError);

impl From<std::io::Error> for FastaReaderError {
    fn from(value: std::io::Error) -> Self {
        Self::Io(value)
    }
}
