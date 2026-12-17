//! Shared private utilities for implementing record readers.

use crate::search::ByteSubstring;
use std::io::{BufRead, BufReader, ErrorKind, Read};

/// A wrapper around [`BufReader`] that stops yielding bytes permanently after
/// EOF (i.e., it fuses after the inner [`BufReader`] stops yielding bytes).
#[derive(Debug)]
pub struct FusedBufReader<R> {
    /// The inner [`BufReader`], set to `None` after EOF is reached.
    inner: Option<BufReader<R>>,
}

impl<R: Read> FusedBufReader<R> {
    /// Creates a new [`FusedBufReader`] around something implementing [`Read`].
    #[allow(dead_code)]
    pub fn new(readable: R) -> Self {
        Self::from_bufreader(BufReader::new(readable))
    }

    /// Creates a new [`FusedBufReader`] from an existing [`BufReader`].
    #[allow(dead_code)]
    pub fn from_bufreader(bufreader: BufReader<R>) -> Self {
        FusedBufReader { inner: Some(bufreader) }
    }

    /// Returns whether the [`BufReader`] has reached EOF and will therefore
    /// read no more bytes.
    #[allow(dead_code)]
    pub fn is_at_eof(&self) -> bool {
        self.inner.is_none()
    }
}

impl<R: Read> Read for FusedBufReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let Some(inner) = &mut self.inner else {
            return Ok(0);
        };

        let bytes = inner.read(buf)?;
        if bytes == 0 && !buf.is_empty() {
            self.inner = None;
        }
        Ok(bytes)
    }

    fn read_to_end(&mut self, buf: &mut Vec<u8>) -> std::io::Result<usize> {
        let Some(inner) = &mut self.inner else {
            return Ok(0);
        };

        let bytes = inner.read_to_end(buf)?;
        self.inner = None;
        Ok(bytes)
    }

    fn read_to_string(&mut self, buf: &mut String) -> std::io::Result<usize> {
        let Some(inner) = &mut self.inner else {
            return Ok(0);
        };

        let bytes = inner.read_to_string(buf)?;
        self.inner = None;
        Ok(bytes)
    }
}

impl<R: Read> BufRead for FusedBufReader<R> {
    #[inline]
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        let Some(inner) = &mut self.inner else {
            return Ok(&[]);
        };

        let out = inner.fill_buf()?;
        if out.is_empty() {
            self.inner = None;
            Ok(&[])
        } else {
            Ok(out)
        }
    }

    #[inline]
    fn consume(&mut self, amount: usize) {
        if let Some(inner) = &mut self.inner {
            inner.consume(amount);
        }
    }
}

/// An extension trait for [`BufRead`] offering a retrying version of
/// [`BufRead::fill_buf`].
pub trait BufReadExtension: BufRead {
    /// A version of [`BufRead::fill_buf`] that retries upon
    /// [`ErrorKind::Interrupted`].
    ///
    /// Many higher-level [`BufRead`] methods retry on this error like
    /// [`BufRead::read_until`], so this method allows implementing similar
    /// higher-level functionality.
    fn retrying_fill_buf(&mut self) -> std::io::Result<&[u8]> {
        loop {
            match self.fill_buf() {
                Ok(buf) => return Ok(buf),
                Err(err) if err.kind() == ErrorKind::Interrupted => {}
                Err(err) => return Err(err),
            }
        }
    }

    /// Reads a line of text directly into an owned vector. The trailing line
    /// break (`\n` or `\r\n`) is automatically removed.
    ///
    /// When the line fits within the buffer, this performs a single exact-size
    /// allocation. Otherwise, `capacity` is provided to enable the initialized
    /// `Vec` to start with a given capacity. Note that the capacity should be
    /// one greater than the expected length in order to support temporarily
    /// holding `\r` before it is removed.
    #[inline]
    fn read_line_owned(&mut self, capacity: usize) -> std::io::Result<Vec<u8>> {
        let mut filled = self.retrying_fill_buf()?;

        // If the line is entirely within the buffer, then use to_vec for
        // exact-size allocation
        let mut line = if let Some(i) = filled.find_byte(b'\n') {
            let line = filled[..i].to_vec();
            self.consume(i + 1);
            line
        } else {
            let mut line = Vec::with_capacity(capacity.max(filled.len()));

            loop {
                if filled.is_empty() {
                    return Ok(line);
                }
                line.extend_from_slice(filled);
                let used = filled.len();
                self.consume(used);

                filled = self.retrying_fill_buf()?;

                if let Some(i) = filled.find_byte(b'\n') {
                    line.extend_from_slice(&filled[..i]);
                    self.consume(i + 1);
                    break line;
                }
            }
        };

        if let Some(b'\r') = line.last() {
            line.pop();
        }
        Ok(line)
    }

}

impl<R: BufRead> BufReadExtension for R {}
