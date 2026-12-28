//! Traits and iterators for parsing annotations from record headers.

use crate::{
    data::records::{HeaderMutable, HeaderReadable},
    search::ToStrRangeSearch,
};
use std::ops::Bound;

/// Returns an iterator of the annotations present within the passed header,
/// from left to right. Annotations are text surrounded by braces `{}`.
///
/// Empty annotations are included as empty strings. Text not enclosed in braces
/// between annotations is excluded.
///
/// ## Errors
///
/// The opening braces and closing braces must correspond to each other and not
/// be nested.
pub fn get_annotations(header: &str) -> std::io::Result<AnnotationIter<'_>> {
    split_annotations(header).map(|v| v.1)
}

/// Splits a passed header into the ID (before the first annotation) and an
/// iterator of the annotations, from left to right. Annotations are text
/// surrounded by braces `{}`.
///
/// Empty annotations are included as empty strings. Text not enclosed in braces
/// between annotations is excluded. If there are no annotations, the entire
/// header is returned as the ID.
///
/// ## Errors
///
/// The opening braces and closing braces must correspond to each other and not
/// be nested.
pub fn split_annotations(header: &str) -> std::io::Result<(&str, AnnotationIter<'_>)> {
    // Find leftmost brace (beginning of annotations)
    let Some(leftmost_brace_idx) = header.find(['}', '{']) else {
        // No annotation is present: return empty iterator
        return Ok((header, AnnotationIter { inner: None }));
    };

    // Confirm the leftmost brace is {, or error
    if header[leftmost_brace_idx..].starts_with('}') {
        return Err(std::io::Error::other(
            "Found a closing brace before an opening brace within the header",
        ));
    }

    // Find rightmost brace (end of annotations)
    let Some(rightmost_brace_idx) = header.rfind(['}', '{']) else {
        return Err(std::io::Error::other(
            "Found an opening brace with no closing brace in the header",
        ));
    };

    // Confirm the rightmost brace is }, or error
    if header[rightmost_brace_idx..].starts_with('{') {
        return Err(std::io::Error::other(
            "Found an opening brace with no closing brace in the header",
        ));
    }

    // Extract annotations
    let annotations = &header[(Bound::Excluded(leftmost_brace_idx), Bound::Excluded(rightmost_brace_idx))];

    // Extract ID
    let id = &header[..leftmost_brace_idx];

    Ok((
        id,
        AnnotationIter {
            inner: Some(annotations),
        },
    ))
}

/// Truncates a passed header to exclude the annotations, returning an iterator
/// of the annotations from left to right. Annotations are text surrounded by
/// braces `{}`.
///
/// Empty annotations are included as empty strings. Text not enclosed in braces
/// between annotations is excluded. If there are no annotations, no truncation
/// occurs.
///
/// ## Limitations
///
/// This requires an allocation for each annotation. Consider using
/// [`split_annotations`] if references are sufficient.
///
/// ## Errors
///
/// The opening braces and closing braces must correspond to each other and not
/// be nested. Assuming the leftmost brace is opening and the rightmost brace is
/// closing, any other errors appear when using the iterator. The header is
/// truncated even if the iterator returns an error.
pub fn split_off_annotations(header: &mut String) -> std::io::Result<AnnotationIntoIter> {
    // Find leftmost brace (beginning of annotations)
    let Some(leftmost_brace_idx) = header.find(['}', '{']) else {
        // No annotation is present: No mutation and return empty iterator
        return Ok(AnnotationIntoIter { inner: None });
    };

    // Confirm the leftmost brace is {, or error
    if header[leftmost_brace_idx..].starts_with('}') {
        return Err(std::io::Error::other(
            "Found a closing brace before an opening brace within the header",
        ));
    }

    // Find rightmost brace (end of annotations)
    let Some(rightmost_brace_idx) = header.rfind(['}', '{']) else {
        return Err(std::io::Error::other(
            "Found an opening brace with no closing brace in the header",
        ));
    };

    // Confirm the rightmost brace is }, or error
    if header[rightmost_brace_idx..].starts_with('{') {
        return Err(std::io::Error::other(
            "Found an opening brace with no closing brace in the header",
        ));
    }

    // Extract annotations
    let annotations = header[(Bound::Excluded(leftmost_brace_idx), Bound::Excluded(rightmost_brace_idx))].to_string();

    // Truncate header to before leftmost brace
    header.truncate(leftmost_brace_idx);

    Ok(AnnotationIntoIter {
        inner: Some(annotations),
    })
}

/// A trait providing access to annotations within a header, as well as the ID
/// for the header (the text appearing before the first annotation).
pub trait GetAnnotation: HeaderReadable {
    /// Returns an iterator of the annotations present within the header, from
    /// left to right. Annotations are text surrounded by braces `{}`.
    ///
    /// See the standalone [`get_annotations`] function for more details.
    ///
    /// ## Errors
    ///
    /// The opening braces and closing braces must correspond to each other and
    /// not be nested.
    fn get_annotations(&self) -> std::io::Result<AnnotationIter<'_>> {
        get_annotations(self.header())
    }

    /// Splits a header into the ID (before the first annotation) and an
    /// iterator of the annotations, from left to right. Annotations are text
    /// surrounded by braces `{}`.
    ///
    /// See the standalone [`split_annotations`] function for more details.
    ///
    /// ## Errors
    ///
    /// The opening braces and closing braces must correspond to each other and
    /// not be nested.
    fn split_annotations(&self) -> std::io::Result<(&str, AnnotationIter<'_>)> {
        split_annotations(self.header())
    }
}

impl<T: HeaderReadable> GetAnnotation for T {}

/// A trait providing access to annotations within a header, with the ability to
/// mutate the underlying header to include only the ID appearing before the
/// first annotation.
pub trait GetAnnotationOwned: HeaderMutable {
    /// Truncates a header to exclude the annotations, returning an iterator of
    /// the annotations from left to right. Annotations are text surrounded by
    /// braces `{}`.
    ///
    /// See the standalone [`split_off_annotations`] function for more details.
    ///
    /// ## Errors
    ///
    /// The opening braces and closing braces must correspond to each other and
    /// not be nested. Assuming the leftmost brace is opening and the rightmost
    /// brace is closing, any other errors appear when using the iterator. The
    /// header is truncated even if the iterator returns an error.
    fn split_off_annotations(&mut self) -> std::io::Result<AnnotationIntoIter> {
        split_off_annotations(self.header_mut())
    }
}

impl<T: HeaderMutable> GetAnnotationOwned for T {}

/// An iterator over annotations within a header, as string slices.
///
/// This is constructed by [`get_annotations`] and [`split_annotations`].
pub struct AnnotationIter<'a> {
    /// The slice of the header being processed, excluding the leftmost opening
    /// brace and the rightmost closing brace.
    ///
    /// This is `None` is there are no more annotations. This is `Some("")` if
    /// there is one final annotation which happens to be empty.
    inner: Option<&'a str>,
}

impl<'a> AnnotationIter<'a> {
    /// A helper function for [`AnnotationIter::next`] that returns a [`Result`]
    /// rather than an [`Option`], to allow for a more readable implementation.
    fn next_helper(&mut self) -> std::io::Result<Option<&'a str>> {
        // Take the inner string (clearing the field to None) or abort. This
        // ensures errors abort the iterator
        let Some(inner) = std::mem::take(&mut self.inner) else {
            return Ok(None);
        };

        let Some(closing_brace_idx) = inner.find(['}', '{']) else {
            // Happy path: a single annotation and only one set of braces. This
            // will abort the iterator since self.inner is now None
            return Ok(Some(inner));
        };

        // Confirm the brace is }, or error
        if inner[closing_brace_idx..].starts_with('{') {
            return Err(std::io::Error::other(
                "Found a second opening brace before a closing brace was found in the header",
            ));
        }

        let Some(opening_brace_idx) = inner.str_search_in(closing_brace_idx + 1..).find(['}', '{']) else {
            return Err(std::io::Error::other(
                "Found a closing brace without a preceding opening brace in the header",
            ));
        };

        // Confirm the brace is {, or error
        if inner[opening_brace_idx..].starts_with('}') {
            return Err(std::io::Error::other(
                "Found a closing brace without a preceding opening brace in the header",
            ));
        }

        // Reset inner so that the iterator continues
        self.inner = Some(&inner[opening_brace_idx + 1..]);

        Ok(Some(&inner[..closing_brace_idx]))
    }
}

impl<'a> Iterator for AnnotationIter<'a> {
    type Item = std::io::Result<&'a str>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_helper().transpose()
    }
}

/// An iterator over annotations within a header, as owned strings.
///
/// This is constructed by [`split_off_annotations`].
pub struct AnnotationIntoIter {
    /// The slice of the header being processed, excluding the leftmost opening
    /// brace and the rightmost closing brace.
    ///
    /// This is `None` is there are no more annotations. This is `Some("")` if
    /// there is one final annotation which happens to be empty. The opening and
    /// closing braces are excluded for efficiency, especially when there is
    /// only a single annotation. Otherwise, two allocations would likely be
    /// needed (one for the String with the braces, and one without which gets
    /// yielded).
    inner: Option<String>,
}

impl AnnotationIntoIter {
    /// A helper function for [`AnnotationIntoIter::next`] that returns a
    /// [`Result`] rather than an [`Option`], to allow for a more readable
    /// implementation.
    fn next_helper(&mut self) -> std::io::Result<Option<String>> {
        // Take the inner string (clearing the field to None) or abort. This
        // ensures errors abort the iterator
        let Some(mut inner) = std::mem::take(&mut self.inner) else {
            return Ok(None);
        };

        let Some(closing_brace_idx) = inner.find(['}', '{']) else {
            // Happy path: a single annotation and only one set of braces. The
            // bare minimum number of allocations are performed. This will abort
            // the iterator since self.inner is now None
            return Ok(Some(inner));
        };

        // Confirm the brace is }, or error
        if inner[closing_brace_idx..].starts_with('{') {
            return Err(std::io::Error::other(
                "Found a second opening brace before a closing brace was found in the header",
            ));
        }

        let Some(opening_brace_idx) = inner.str_search_in(closing_brace_idx + 1..).find(['}', '{']) else {
            return Err(std::io::Error::other(
                "Found a closing brace without a preceding opening brace in the header",
            ));
        };

        // Confirm the brace is {, or error
        if inner[opening_brace_idx..].starts_with('}') {
            return Err(std::io::Error::other(
                "Found a closing brace without a preceding opening brace in the header",
            ));
        }

        let annotation = inner[..closing_brace_idx].to_string();

        // Reset inner so that the iterator continues. Use drain to avoid
        // another allocation
        inner.drain(..=opening_brace_idx);
        self.inner = Some(inner);

        Ok(Some(annotation))
    }
}

impl Iterator for AnnotationIntoIter {
    type Item = std::io::Result<String>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_helper().transpose()
    }
}
