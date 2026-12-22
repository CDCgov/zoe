//! Encoding logic for individual BAM fields.

use crate::{
    DEFAULT_SIMD_LANES,
    data::{
        ByteIndexMap,
        bam::{
            BamHeaderInfo,
            encoder::{MAX_CIGAR_INC, MAX_SAM_POS},
            error::{BamEncodingError, BamRecordError, NumberSizeTarget},
        },
        cigar::ToCigletIterator,
        phred::{QScoreInt, QualityScoresView},
        sam::{OptArray, SamOptField, SamOptValue, ToOptFieldsIterator, is_missing_sam_field},
        validation::CheckSequence,
    },
    iter_utils::ProcessResultsExt,
    search::ByteSubstring,
};
use std::collections::{HashMap, HashSet, hash_map::Entry};

/// Converts 1-based POS or PNEXT to BAM's zero-based position.
pub(super) fn encode_pos(pos: Option<usize>, field: &'static str) -> Result<i32, BamRecordError> {
    match pos.unwrap_or(0) {
        0 => Ok(-1),
        pos @ 1..=MAX_SAM_POS => Ok(i32::try_from(pos - 1).expect("range validated")),
        _ => Err(BamEncodingError::SizeOverflow {
            field,
            target: NumberSizeTarget::MaxInclusive(MAX_SAM_POS as u64),
        }
        .into()),
    }
}

/// Encodes a SAM `QNAME` as BAM's NUL-terminated read name field.
pub(super) fn encode_read_name(qname: Option<&str>) -> Result<Vec<u8>, BamRecordError> {
    let qname = qname.unwrap_or("*");

    let qname_bytes = qname.as_bytes();
    if qname_bytes.is_empty()
        || !qname_bytes.is_graphic_simd::<{ DEFAULT_SIMD_LANES }>()
        || qname_bytes.find_byte(b'@').is_some()
    {
        return Err(BamEncodingError::other("QNAME must match SAM/BAM [!-?A-~]{1,254}").into());
    }
    let total_len = qname.len().checked_add(1).ok_or(BamEncodingError::SizeOverflow {
        field:  "QNAME length",
        target: NumberSizeTarget::MaxInclusive(usize::MAX as u64),
    })?;
    if total_len > u8::MAX as usize {
        return Err(BamEncodingError::other(format!("QNAME is too long for BAM ({total_len} bytes including NUL)")).into());
    }

    let mut out = Vec::with_capacity(total_len);
    out.extend_from_slice(qname.as_bytes());
    out.push(0);
    Ok(out)
}

/// Encodes the SEQ field in BAM's packed 4-bit representation.
///
/// A missing sequence (`*` or empty) should be passed as `None`, and is encoded
/// as an empty byte vector. Bases are packed two per byte, with the first base
/// in the high nibble and the second base in the low nibble. The BAM alphabet
/// `=ACMGRSVTWYHKDBN` is used; `U` is encoded as `T`, and any other byte is
/// encoded as `N`. Treating `U` as `T` is an intentional *Zoe* choice that
/// deviates from the SAM/BAM spec; the spec's BAM sequence alphabet does not
/// include a `U` code.
pub(super) fn encode_seq(seq: Option<&[u8]>) -> Vec<u8> {
    /// Sequence byte index map: `=ACMGRSVTWYHKDBN` are mapped to `[0, 15]`. `N`
    /// is used as a catch-all for all other characters, and `U` is encoded as
    /// `T` as an intentional deviation from the BAM sequence alphabet. `=` is
    /// called a base code in the specs.
    const SEQ_MAP: ByteIndexMap<16> =
        ByteIndexMap::new_ignoring_case(*b"=ACMGRSVTWYHKDBN", b'N').add_synonym_ignore_case(b'U', b'T');

    let Some(seq) = seq else {
        return Vec::new();
    };

    let mut out = Vec::with_capacity(seq.len().div_ceil(2));
    let mut iter = seq.iter().copied();
    while let Some(base_hi) = iter.next() {
        let hi = SEQ_MAP[base_hi] << 4;
        let lo = iter.next().map_or(0, |b| SEQ_MAP[b]);
        out.push(hi | lo);
    }
    out
}

/// Encodes [`QualityScoresView`] as BAM quality bytes.
///
/// Missing quality scores and nucleotides (`*` or empty) should be passed as
/// `None`. Missing quality scores become `0xFF` repeated once per sequence
/// base. BAM stores raw Phred scores, so the ASCII `+33` offset is removed.
pub(super) fn encode_qual(qual: Option<&[u8]>, seq: Option<&[u8]>) -> Result<Vec<u8>, BamRecordError> {
    let Some(qual) = qual else {
        let len = seq.map_or(0, <[u8]>::len);
        return Ok(vec![0xFF; len]);
    };

    let Some(seq) = seq else {
        return Err(BamEncodingError::other("QUAL must be missing when SEQ is missing").into());
    };

    if seq.len() != qual.len() {
        return Err(BamEncodingError::other(format!(
            "QUAL length ({qual_len}) does not match SEQ length ({seq_len})",
            qual_len = qual.len(),
            seq_len = seq.len(),
        ))
        .into());
    }

    let qual_view = QualityScoresView::try_from(qual)
        .map_err(|source| BamEncodingError::other_with_source("Quality scores cannot be encoded as BAM", source))?;

    Ok(qual_view.iter().map(|&byte| QScoreInt::from(byte).as_u8()).collect())
}

/// A struct holding the number of residues consumed by a CIGAR string in the
/// query and in the reference.
pub(super) struct CigarSpans {
    /// The number of residues consumed by the CIGAR string in the query.
    pub(super) query_span: usize,
    /// The number of residues consumed by the CIGAR string in the reference.
    pub(super) ref_span:   u32,
}

/// Encodes parsed a CIGAR string as BAM CIGAR words, as well as returning the
/// query and reference span.
///
/// Each word stores a 28-bit operation length and a 4-bit operation code. If
/// `ciglets` is `None`, then an empty vector is returned with the spans as
/// `None`.
pub(super) fn encode_cigar<C: ToCigletIterator + ?Sized>(
    ciglets: Option<&C>,
) -> Result<(Vec<u32>, Option<CigarSpans>), BamRecordError> {
    /// CIGAR byte index map: `MIDNSHP=X` maps to `012345678`. Invalid
    /// operations are not possible, so a catch-all of M is used
    const CIGAR_MAP: ByteIndexMap<9> = ByteIndexMap::new(*b"MIDNSHP=X", b'M');

    let Some(ciglets) = ciglets else {
        return Ok((Vec::new(), None));
    };

    let mut query_inc: usize = 0;
    let mut ref_inc: u32 = 0;

    let encoded = ciglets
        .to_ciglet_iterator_checked()
        .map(|ciglet| {
            let ciglet = ciglet.map_err(|source| BamRecordError::InvalidCigar { source })?;

            let cig_inc = u32::try_from(ciglet.inc).map_err(|_| BamEncodingError::SizeOverflow {
                field:  "CIGAR increment length",
                target: NumberSizeTarget::MaxInclusive(u64::from(u32::MAX)),
            })?;

            if ciglet.op.consumes_query() {
                query_inc = query_inc
                    .checked_add(ciglet.inc)
                    .ok_or_else(|| BamEncodingError::SizeOverflow {
                        field:  "query-consuming CIGAR length",
                        target: NumberSizeTarget::MaxInclusive(usize::MAX as u64),
                    })?;
            }

            if ciglet.op.consumes_ref() {
                ref_inc = ref_inc.checked_add(cig_inc).ok_or_else(|| BamEncodingError::SizeOverflow {
                    field:  "reference-consuming CIGAR length",
                    target: NumberSizeTarget::MaxInclusive(u64::from(u32::MAX)),
                })?;
            }

            let mapped_op = CIGAR_MAP[ciglet.op as u8];

            if cig_inc > MAX_CIGAR_INC {
                return Err(BamEncodingError::SizeOverflow {
                    field:  "CIGAR increment length",
                    target: NumberSizeTarget::MaxExclusive(1 << 28),
                }
                .into());
            }

            Ok(cig_inc << 4 | u32::from(mapped_op))
        })
        .collect::<Result<_, BamRecordError>>()?;

    Ok((
        encoded,
        Some(CigarSpans {
            query_span: query_inc,
            ref_span:   ref_inc,
        }),
    ))
}

/// Resolves RNEXT to a BAM reference ID, using `ref_id` for `=`.
pub(super) fn encode_rnext(header: &BamHeaderInfo, rnext: Option<&str>, ref_id: i32) -> Result<i32, BamRecordError> {
    match rnext.filter(|&name| !is_missing_sam_field(name)) {
        None => Ok(-1),
        Some("=") if ref_id >= 0 => Ok(ref_id),
        Some("=") => Err(BamEncodingError::other("RNEXT '=' requires an available RNAME").into()),
        Some(name) => Ok(header.get_ref_id(Some(name)).map_err(|source| {
            BamEncodingError::other_with_source(format!("RNEXT reference {name} cannot be encoded"), source)
        })?),
    }
}

/// Validates the SAM TLEN range for BAM encoding.
pub(super) fn encode_tlen(tlen: Option<i32>) -> Result<i32, BamRecordError> {
    let tlen = tlen.unwrap_or(0);

    if tlen.unsigned_abs() > i32::MAX as u32 {
        return Err(BamEncodingError::SizeOverflow {
            field:  "absolute value of SAM TLEN",
            target: NumberSizeTarget::MaxInclusive(i32::MAX as u64),
        }
        .into());
    }

    Ok(tlen)
}

/// Encodes SAM optional fields in BAM aux-field format.
///
/// When `cg_field` is present, the encoded output is extended with a `CG:B:I`
/// field containing the full CIGAR for records that overflow BAM's inline
/// `n_cigar_op` limit. The `CG` tag is reserved for long CIGARs.
///
/// This function is optimized for the case where duplicate tags are not
/// present, which is expected for a well-formed BAM file. If a duplicate tag is
/// detected, the encoding restarts with the more-expensive
/// [`encode_aux_fields_duplicates`] which must allocate all the values for the
/// tags at once.
pub(super) fn encode_aux_fields(
    opt_fields: Option<impl ToOptFieldsIterator>, cg_field: Option<&[u32]>,
) -> Result<Vec<u8>, BamRecordError> {
    let mut seen_tags = HashSet::new();
    let mut out = Vec::new();

    if let Some(opt_fields) = opt_fields {
        for field in opt_fields.to_field_iter() {
            let field = field
                .map_err(|err| BamEncodingError::other_with_source("SAM optional field cannot be encoded as BAM", err))?;
            let field = field.as_ref();

            if &field.tag == b"CG" {
                return Err(
                    BamEncodingError::other("Auxiliary tag CG is reserved for encoder-generated long-CIGAR data").into(),
                );
            }

            let is_unique_tag = seen_tags.insert(field.tag);
            if !is_unique_tag {
                return encode_aux_fields_duplicates(&opt_fields, cg_field);
            }

            encode_single_aux(field, &mut out)?;
        }
    }

    if let Some(cigar) = cg_field {
        out.extend_from_slice(b"CG");
        out.push(b'B');
        out.push(b'I');
        out.extend_from_slice(
            &u32::try_from(cigar.len())
                .map_err(|_| BamEncodingError::SizeOverflow {
                    field:  "CG array",
                    target: NumberSizeTarget::MaxInclusive(u64::from(u32::MAX)),
                })?
                .to_le_bytes(),
        );
        for cig in cigar {
            out.extend_from_slice(&cig.to_le_bytes());
        }
    }

    Ok(out)
}

fn encode_aux_fields_duplicates(
    opt_fields: &impl ToOptFieldsIterator, cg_field: Option<&[u32]>,
) -> Result<Vec<u8>, BamRecordError> {
    // Collect, which involves a potentially unnecessary clone, hence why
    // this is a fallback and not the default behavior
    let mut aux_fields = opt_fields
        .to_field_iter()
        .process_results(|iter| iter.map(|f| f.as_ref().clone()).collect::<Vec<_>>())
        .map_err(|err| BamEncodingError::other_with_source("SAM optional field cannot be encoded as BAM", err))?;

    let mut out = Vec::new();

    let mut first_idx_by_tag: HashMap<[u8; 2], usize> = HashMap::with_capacity(aux_fields.len());

    for (idx, field) in aux_fields.iter().enumerate() {
        if &field.tag == b"CG" {
            return Err(
                BamEncodingError::other("Auxiliary tag CG is reserved for encoder-generated long-CIGAR data").into(),
            );
        }

        match first_idx_by_tag.entry(field.tag) {
            Entry::Occupied(entry) => {
                let field_idx = *entry.get();
                if aux_fields[field_idx].value != field.value {
                    return Err(BamEncodingError::other(format!(
                        "Conflicting duplicate auxiliary tag {}{}",
                        field.tag[0] as char, field.tag[1] as char
                    ))
                    .into());
                }
            }
            Entry::Vacant(entry) => {
                entry.insert(idx);
            }
        }
    }

    let mut idx = 0;

    aux_fields.retain(|field| {
        let keep = first_idx_by_tag[&field.tag] == idx;
        idx += 1;
        keep
    });

    for field in aux_fields {
        encode_single_aux(&field, &mut out)?;
    }

    if let Some(cigar) = cg_field {
        out.extend_from_slice(b"CG");
        out.push(b'B');
        out.push(b'I');
        out.extend_from_slice(
            &u32::try_from(cigar.len())
                .map_err(|_| BamEncodingError::SizeOverflow {
                    field:  "CG array",
                    target: NumberSizeTarget::MaxInclusive(u64::from(u32::MAX)),
                })?
                .to_le_bytes(),
        );
        for cig in cigar {
            out.extend_from_slice(&cig.to_le_bytes());
        }
    }

    Ok(out)
}

/// Encodes one parsed SAM optional field in BAM aux-field format and appends it
/// to `out`.
fn encode_single_aux(field: &SamOptField, out: &mut Vec<u8>) -> Result<(), BamRecordError> {
    let tag = field.tag;
    out.extend_from_slice(&tag);

    match &field.value {
        SamOptValue::Char(c) => {
            out.push(b'A');
            out.push(*c);
        }
        SamOptValue::Int(i) => {
            encode_bam_aux_int(*i, out)?;
        }
        SamOptValue::Float(f) => {
            out.push(b'f');
            out.extend_from_slice(&f.to_le_bytes());
        }
        SamOptValue::String(s) => {
            out.push(b'Z');
            out.extend_from_slice(s.as_bytes());
            out.push(0);
        }
        SamOptValue::Hex(h) => {
            out.push(b'H');
            out.extend_from_slice(h.as_bytes());
            out.push(0);
        }
        SamOptValue::Array(array) => {
            encode_bam_aux_array(array, out)?;
        }
    }
    Ok(())
}

/// Encodes an integer auxiliary value using the narrowest BAM integer type
/// that can represent it.
///
/// Non-negative values are encoded as unsigned `C`, `S`, or `I` fields.
/// Negative values are encoded as signed `c`, `s`, or `i` fields.
fn encode_bam_aux_int(value: i64, out: &mut Vec<u8>) -> Result<(), BamRecordError> {
    if value < 0 {
        if let Ok(value) = i8::try_from(value) {
            out.push(b'c');
            out.push(value.cast_unsigned());
        } else if let Ok(value) = i16::try_from(value) {
            out.push(b's');
            out.extend_from_slice(&value.to_le_bytes());
        } else if let Ok(value) = i32::try_from(value) {
            out.push(b'i');
            out.extend_from_slice(&value.to_le_bytes());
        } else {
            return Err(BamEncodingError::other(format!(
                "Integer optional field value {value} is outside BAM's encodable range"
            ))
            .into());
        }
    } else {
        if let Ok(value) = u8::try_from(value) {
            out.push(b'C');
            out.push(value);
        } else if let Ok(value) = u16::try_from(value) {
            out.push(b'S');
            out.extend_from_slice(&value.to_le_bytes());
        } else if let Ok(value) = u32::try_from(value) {
            out.push(b'I');
            out.extend_from_slice(&value.to_le_bytes());
        } else {
            return Err(BamEncodingError::other(format!(
                "Integer optional field value {value} is outside BAM's encodable range"
            ))
            .into());
        }
    }

    Ok(())
}

/// Encodes an array of auxiliary values.
fn encode_bam_aux_array(array: &OptArray, out: &mut Vec<u8>) -> Result<(), BamRecordError> {
    out.push(b'B');
    match array {
        OptArray::I8(values) => write_opt_array(out, b'c', values, values.iter().map(|v| v.cast_unsigned()))?,
        OptArray::U8(values) => write_opt_array(out, b'C', values, values.iter().copied())?,
        OptArray::I16(values) => write_opt_array(out, b's', values, values.iter().flat_map(|v| v.to_le_bytes()))?,
        OptArray::U16(values) => write_opt_array(out, b'S', values, values.iter().flat_map(|v| v.to_le_bytes()))?,
        OptArray::I32(values) => write_opt_array(out, b'i', values, values.iter().flat_map(|v| v.to_le_bytes()))?,
        OptArray::U32(values) => write_opt_array(out, b'I', values, values.iter().flat_map(|v| v.to_le_bytes()))?,
        OptArray::F32(values) => write_opt_array(out, b'f', values, values.iter().flat_map(|v| v.to_le_bytes()))?,
    }

    Ok(())
}

/// A helper function for [`encode_bam_aux_array`] that pushes the subtype,
/// length, and encoded `bytes` to `out`.
fn write_opt_array<V>(
    out: &mut Vec<u8>, subtype: u8, values: &[V], bytes: impl IntoIterator<Item = u8>,
) -> Result<(), BamRecordError> {
    out.push(subtype);
    out.extend_from_slice(
        &u32::try_from(values.len())
            .map_err(|_| BamEncodingError::SizeOverflow {
                field:  "'B' field array",
                target: NumberSizeTarget::MaxInclusive(u64::from(u32::MAX)),
            })?
            .to_le_bytes(),
    );

    out.extend(bytes);

    Ok(())
}
