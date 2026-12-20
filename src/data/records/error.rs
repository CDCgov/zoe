//! Shared error types for all record readers.

use crate::data::err::{WithErrorContext, impl_err_conv};
use std::{
    error::Error,
    fmt::Display,
    path::{Path, PathBuf},
};

/// An error type for opening a record reader.
#[derive(Debug)]
pub enum OpenReaderError {
    /// An IO error, such as a missing file or insufficient permissions.
    Io(std::io::Error),
    /// The file did not contain any data of the specified type.
    EmptyFile {
        /// The type of data expected. If `None`, no assumptions on the data
        /// format were made.
        data: Option<&'static str>,
        /// The path being opened, if available.
        path: Option<PathBuf>,
    },
}

impl OpenReaderError {
    /// Adds path context to the [`OpenReaderError`], either by adding context
    /// to [`Self::Io`] or populating/overwriting the field in
    /// [`Self::EmptyFile`].
    pub(crate) fn with_path_context(self, path: &Path) -> Self {
        match self {
            OpenReaderError::Io(err) => {
                OpenReaderError::Io(err.with_path_context("Failed to read data at path", path).into())
            }
            OpenReaderError::EmptyFile { data, .. } => OpenReaderError::EmptyFile {
                data,
                path: Some(path.to_path_buf()),
            },
        }
    }
}

impl Display for OpenReaderError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            OpenReaderError::Io(error) => error.fmt(f),
            OpenReaderError::EmptyFile { data: None, path: None } => write!(f, "No data was found"),
            OpenReaderError::EmptyFile {
                data: Some(data),
                path: None,
            } => write!(f, "No {data} data was found"),
            OpenReaderError::EmptyFile {
                data: None,
                path: Some(path),
            } => write!(f, "No data was found at: '{path}'", path = path.display()),
            OpenReaderError::EmptyFile {
                data: Some(data),
                path: Some(path),
            } => {
                write!(f, "No {data} data was found at: '{path}'", path = path.display())
            }
        }
    }
}

impl Error for OpenReaderError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            // The IO error itself is shown in Display
            OpenReaderError::Io(err) => err.source(),
            OpenReaderError::EmptyFile { .. } => None,
        }
    }
}

impl_err_conv!(OpenReaderError);

impl From<std::io::Error> for OpenReaderError {
    fn from(value: std::io::Error) -> Self {
        Self::Io(value)
    }
}
