use crate::data::err::impl_err_conv;
use std::{error::Error, fmt::Display};

/// An error for [`FastaReader`], holding either an IO error or an error for a
/// malformed record.
///
/// IO errors are generally considered irrecoverable, but the others can be
/// manually handled. To read and return single lines from the file, use
/// [`FastaReader::read_raw_line`]. For example, after failing to validate a
/// header due to [`FastaReaderError::HeaderSymbolInHeader`], one can call
/// [`FastaReader::read_raw_line`] once to get the sequence line and then
/// manually form a record.
///
/// [`FastaReader`]: crate::data::fasta::FastaReader
/// [`FastaReader::read_raw_line`]:
///     crate::data::fasta::FastaReader::read_raw_line
#[derive(Debug)]
pub enum FastaReaderError {
    /// An IO error from the underlying reader.
    Io(std::io::Error),
    /// The header in the record was empty.
    MissingHeader,
    /// The sequence in the record was empty. The corresponding header is stored
    /// in the error.
    MissingSequence { header: String },
    /// No `>` symbol was found. The next line is consumed and stored in the
    /// error.
    MissingHeaderSymbol { line: Vec<u8> },
    /// The `>` symbol was found inside the header. The bad header is stored in
    /// the error.
    HeaderSymbolInHeader { header: String },
    /// The `>` symbol was found inside the sequence. The bad sequence and
    /// corresponding header are stored in the error.
    HeaderSymbolInSequence { header: String, sequence: Vec<u8> },
}

impl Display for FastaReaderError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FastaReaderError::Io(err) => err.fmt(f),
            FastaReaderError::MissingHeader => f.write_str("Missing FASTA header!"),
            FastaReaderError::MissingSequence { header } => write!(f, "Missing FASTA sequence! See header: {header}"),
            FastaReaderError::MissingHeaderSymbol { .. } => f.write_str("Missing '>' symbol at header line beginning!"),
            FastaReaderError::HeaderSymbolInHeader { header } => write!(
                f,
                "No instances of '>' can occur within the header, other than at the start of the line. See header: {header}"
            ),
            FastaReaderError::HeaderSymbolInSequence { header, .. } => {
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
