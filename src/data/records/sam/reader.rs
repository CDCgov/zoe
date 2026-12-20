//! Code for reading SAM files.

use crate::{
    data::{
        err::ResultWithErrorContext,
        records::OpenReaderError,
        sam::{ParseSamFields, SamData},
    },
    unwrap_or_return_some_err,
};
use std::{
    fmt::Display,
    fs::File,
    io::{BufRead, BufReader, Read},
    marker::PhantomData,
    path::Path,
};

/// A type alias to allow for easier migration.
pub type SAMReader<R> = SamReader<R>;

/// Enum for holding either a SAM header or data record.
#[derive(Clone, Eq, PartialEq, Hash, Debug)]
pub enum SamRow<T = SamData> {
    Header(String),
    Data(T),
}

impl<T> SamRow<T> {
    /// If the row has the variant [`Header`], returns `Some` containing the
    /// line. Otherwise return `None`.
    ///
    /// [`Header`]: SamRow::Header
    #[inline]
    #[must_use]
    pub fn header(self) -> Option<String> {
        match self {
            SamRow::Header(header) => Some(header),
            SamRow::Data(_) => None,
        }
    }

    /// If the row has the variant [`Data`], returns `Some` containing the
    /// record. Otherwise return `None`.
    ///
    /// [`Data`]: SamRow::Data
    #[inline]
    #[must_use]
    pub fn data(self) -> Option<T> {
        match self {
            SamRow::Header(_) => None,
            SamRow::Data(data) => Some(data),
        }
    }
}

impl Display for SamRow {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            SamRow::Data(d) => write!(f, "{d}"),
            SamRow::Header(h) => write!(f, "{h}"),
        }
    }
}

/// An iterator for buffered reading of a SAM file.
///
/// ## Parameters
///
/// - `R`: The type of the underlying reader
/// - `T`: The record type being parsed into, by default [`SamData`]
#[derive(Debug)]
pub struct SamReader<R, T = SamData>
where
    R: Read,
    T: ParseSamFields, {
    sam_reader: BufReader<R>,
    record:     PhantomData<T>,
}

impl<R: Read> SamReader<R> {
    /// Creates an iterator over SAM data, wrapping the input in a buffered
    /// reader.
    ///
    /// Unlike [`from_readable`], this does not read any data initially. It also
    /// allows for empty input, in which case the resulting iterator is empty.
    ///
    /// [`from_readable`]: SAMReader::from_readable
    pub fn new(inner: R) -> Self {
        SamReader {
            sam_reader: BufReader::new(inner),
            record:     PhantomData,
        }
    }

    /// Creates an iterator over SAM data from a type implementing [`Read`],
    /// wrapping the input in a buffered reader.
    ///
    /// ## Errors
    ///
    /// Will return `Err` if the input data is empty or an IO error occurs.
    pub fn from_readable(read: R) -> Result<Self, OpenReaderError> {
        SamReader::from_bufreader(BufReader::new(read))
    }

    /// Creates an iterator over SAM data from a [`BufReader`].
    ///
    /// ## Errors
    ///
    /// Will return `Err` if the input data is empty or an IO error occurs.
    pub fn from_bufreader(mut reader: BufReader<R>) -> Result<Self, OpenReaderError> {
        if reader.fill_buf()?.is_empty() {
            return Err(OpenReaderError::EmptyFile {
                data: Some("SAM"),
                path: None,
            });
        }

        Ok(SamReader {
            sam_reader: reader,
            record:     PhantomData,
        })
    }

    /// Changes the yielded record type to be `T` instead of [`SamData`].
    pub fn with_record_type<T: ParseSamFields>(self) -> SamReader<R, T> {
        SamReader {
            sam_reader: self.sam_reader,
            record:     PhantomData,
        }
    }
}

impl<R: Read, T: ParseSamFields> Iterator for SamReader<R, T> {
    type Item = std::io::Result<SamRow<T>>;

    fn next(&mut self) -> Option<Self::Item> {
        let line = unwrap_or_return_some_err!(self.sam_reader.by_ref().lines().next()?);

        if line.starts_with('@') {
            Some(Ok(SamRow::Header(line)))
        } else {
            Some(T::parse(&line).map(SamRow::Data))
        }
    }
}

impl SamReader<File> {
    /// Creates an iterator over the SAM data contained in a path, using a
    /// buffered reader.
    ///
    /// ## Errors
    ///
    /// Will return `Err` if the path does not exist, if there are insufficient
    /// permissions to read from it, or if it contains no data. The path is
    /// included in the error message.
    pub fn from_path<P>(path: P) -> Result<Self, OpenReaderError>
    where
        P: AsRef<Path>, {
        let path = path.as_ref();
        let file = File::open(path)
            .with_path_context("Failed to open path", path)
            .map_err(std::io::Error::from)?;

        Self::from_readable(file).map_err(|err| err.with_path_context(path))
    }
}

#[cfg(feature = "dev-sam-reader-stages")]
impl<R: Read, T: ParseSamFields> SamReader<R, T> {
    /// Returns an iterator over just the header lines of the SAM file, stopping
    /// at the first data record.
    ///
    /// If the iterator is not fully consumed, then the full header will not be
    /// read. If the header lines are not needed, use [`skip_header`] instead.
    ///
    /// [`skip_header`]: SamReader::skip_header
    pub fn read_header(&mut self) -> SamHeaderReader<'_, R> {
        SamHeaderReader {
            reader: Some(&mut self.sam_reader),
        }
    }

    /// Skips any header lines at the beginning of the iterator, stopping at the
    /// first data record.
    ///
    /// If the header lines must be read, use [`read_header`] instead.
    /// [`read_header`] also validates that the lines are valid UTF-8, but this
    /// method does not.
    ///
    /// ## Errors
    ///
    /// Any IO errors while reading the file are propagated.
    ///
    /// [`read_header`]: SamReader::read_header
    pub fn skip_header(&mut self) -> std::io::Result<()> {
        use crate::data::records::reader_utils::BufReadExtension;

        loop {
            let buffer = self.sam_reader.retrying_fill_buf()?;

            if buffer.starts_with(b"@") {
                self.sam_reader.skip_until(b'\n')?;
            } else {
                // Buffer is empty or does not start with '@'
                return Ok(());
            }
        }
    }

    /// Returns an iterator over the data records of the SAM file, erroring if
    /// any header lines are encountered.
    ///
    /// This should typically be called after handling the header with
    /// [`read_header`] or [`skip_header`].
    ///
    /// [`read_header`]: SamReader::read_header
    /// [`skip_header`]: SamReader::skip_header
    pub fn read_data(self) -> SamDataReader<R, T> {
        SamDataReader {
            sam_reader: self.sam_reader,
            record:     self.record,
        }
    }
}

/// An iterator over the header lines of a SAM file, stopping when the first
/// data record is encountered.
#[cfg(feature = "dev-sam-reader-stages")]
pub struct SamHeaderReader<'a, R: Read> {
    reader: Option<&'a mut BufReader<R>>,
}

#[cfg(feature = "dev-sam-reader-stages")]
impl<R: Read> Iterator for SamHeaderReader<'_, R> {
    type Item = std::io::Result<String>;

    fn next(&mut self) -> Option<Self::Item> {
        use crate::data::records::reader_utils::BufReadExtension;

        let reader = self.reader.as_mut()?;
        let buffer = match reader.retrying_fill_buf() {
            Ok(buffer) => buffer,
            Err(err) => {
                self.reader = None;
                return Some(Err(err));
            }
        };

        if buffer.starts_with(b"@") {
            // This will always return Some
            reader.lines().next()
        } else {
            self.reader = None;
            None
        }
    }
}

/// An iterator over the data records of a SAM file, erroring if a header line
/// is encountered.
#[cfg(feature = "dev-sam-reader-stages")]
pub struct SamDataReader<R, T = SamData>
where
    R: Read,
    T: ParseSamFields, {
    sam_reader: BufReader<R>,
    record:     PhantomData<T>,
}

#[cfg(feature = "dev-sam-reader-stages")]
impl<R: Read, T: ParseSamFields> Iterator for SamDataReader<R, T> {
    type Item = std::io::Result<T>;

    fn next(&mut self) -> Option<Self::Item> {
        let line = unwrap_or_return_some_err!(self.sam_reader.by_ref().lines().next()?);

        if line.starts_with('@') {
            Some(Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "Found an unexpected SAM header line starting with '@'",
            )))
        } else {
            Some(T::parse(&line))
        }
    }
}
