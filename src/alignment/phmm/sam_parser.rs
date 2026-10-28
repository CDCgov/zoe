//! Parsers and writers for pHMMs in the
//! [SAM](https://tr.soe.ucsc.edu/sites/default/files/technical-reports/UCSC-CRL-96-22.pdf)
//! format.

use crate::{
    alignment::phmm::{
        GlobalPhmm, PhmmNumber,
        components::{CorePhmm, EmissionParams, LayerParams, TransitionParams},
        indexing::{AlnIndexable, GetMapping},
        state::PhmmState::{self, *},
    },
    data::mappings::{AA_UNAMBIG_PROFILE_MAP, ByteIndexMap, DNA_UNAMBIG_PROFILE_MAP},
    unwrap_or_return_some_err,
};
use std::{
    fs::File,
    io::{BufRead, BufReader, BufWriter, ErrorKind, Lines, Read, Write},
    marker::PhantomData,
    path::Path,
};

/// A struct providing methods for parsing a [`GlobalPhmm`] from a SAM (sequence
/// alignment and modeling system) model file, using `f32` to represent all
/// model parameters.
pub struct SamHmmParser;

impl SamHmmParser {
    /// Parses a DNA pHMM from SAM model specifications in a type implementing
    /// [`Read`].
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the data are propagated
    /// - The data must meet the SAM model specifications
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `dna`
    /// - No negative indices are allowed in layer names
    pub fn dna_hmm_from_readable<R: Read>(read: R) -> std::io::Result<GlobalPhmm<'static, f32, 4>> {
        SupportedConfig::parse_sam_model(read)
    }

    /// Parses a DNA pHMM from a SAM model file.
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the file are propagated
    /// - The data must meet the SAM model specifications
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `dna`
    /// - No negative indices are allowed in layer names
    pub fn dna_hmm_from_path(path: impl AsRef<Path>) -> std::io::Result<GlobalPhmm<'static, f32, 4>> {
        SupportedConfig::parse_sam_model(File::open(path)?)
    }

    /// Parses a protein pHMM from SAM model specifications in a type
    /// implementing [`Read`].
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the data are propagated
    /// - The data must meet the SAM model specifications
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `protein`
    /// - No negative indices are allowed in layer names
    pub fn protein_hmm_from_readable<R: Read>(read: R) -> std::io::Result<GlobalPhmm<'static, f32, 20>> {
        SupportedConfig::parse_sam_model(read)
    }

    /// Parses a protein pHMM from a SAM model file.
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the file are propagated
    /// - The data must meet the SAM model specifications
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `protein`
    /// - No negative indices are allowed in layer names
    pub fn protein_hmm_from_path(path: impl AsRef<Path>) -> std::io::Result<GlobalPhmm<'static, f32, 20>> {
        SupportedConfig::parse_sam_model(File::open(path)?)
    }
}

/// A struct providing methods for parsing a [`GlobalPhmm`] from a SAM (sequence
/// alignment and modeling system) model file, using type `T` to represent all
/// model parameters.
#[cfg(feature = "alignment-diagnostics")]
pub struct GenericSamHmmParser<T>(PhantomData<T>);

#[cfg(feature = "alignment-diagnostics")]
impl<T: PhmmNumber> GenericSamHmmParser<T> {
    /// Parses a DNA pHMM from SAM model specifications in a type implementing
    /// [`Read`].
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the file are propagated
    /// - The data must meet the SAM model specifications
    /// - All parameters must be in `0..=1`
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `dna`
    /// - No negative indices are allowed in layer names
    pub fn dna_hmm_from_readable<R: Read>(read: R) -> std::io::Result<GlobalPhmm<'static, T, 4>> {
        SupportedConfig::parse_sam_model(read)
    }

    /// Parses a DNA pHMM from a SAM model file.
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the file are propagated
    /// - The data must meet the SAM model specifications
    /// - All parameters must be in `0..=1`
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `dna`
    /// - No negative indices are allowed in layer names
    pub fn dna_hmm_from_path(path: impl AsRef<Path>) -> std::io::Result<GlobalPhmm<'static, T, 4>> {
        SupportedConfig::parse_sam_model(File::open(path)?)
    }

    /// Parses a protein pHMM from SAM model specifications in a type
    /// implementing [`Read`].
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the file are propagated
    /// - The data must meet the SAM model specifications
    /// - All parameters must be in `0..=1`
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `protein`
    /// - No negative indices are allowed in layer names
    pub fn protein_hmm_from_readable<R: Read>(read: R) -> std::io::Result<GlobalPhmm<'static, T, 20>> {
        SupportedConfig::parse_sam_model(read)
    }

    /// Parses a protein pHMM from a SAM model file.
    ///
    /// ## Errors
    ///
    /// - Any IO errors from reading the file are propagated
    /// - The data must meet the SAM model specifications
    /// - All parameters must be in `0..=1`
    /// - The data must be a model (not a regularizer or null model)
    /// - The specified alphabet must be `protein`
    /// - No negative indices are allowed in layer names
    pub fn protein_hmm_from_path(path: impl AsRef<Path>) -> std::io::Result<GlobalPhmm<'static, T, 20>> {
        SupportedConfig::parse_sam_model(File::open(path)?)
    }
}

/// A struct providing methods for writing a [`GlobalPhmm`] to a SAM (sequence
/// alignment and modeling system) model file.
pub struct SamHmmWriter;

impl SamHmmWriter {
    /// Write a DNA pHMM to a SAM model file.
    ///
    /// ## Errors
    ///
    /// - IO errors (when creating file or writing to it)
    /// - The mapping of the pHMM must correspond to DNA
    #[inline]
    pub fn write_dna_model<T: PhmmNumber>(path: impl AsRef<Path>, model: &GlobalPhmm<T, 4>) -> std::io::Result<()> {
        SupportedConfig::write_sam_model_file(path, model, 6)
    }

    /// Write a protein pHMM to a SAM model file.
    ///
    /// ## Errors
    ///
    /// - IO errors (when creating file or writing to it)
    /// - The mapping of the pHMM must correspond to amino acids
    #[inline]
    pub fn write_protein_model<T: PhmmNumber>(path: impl AsRef<Path>, model: &GlobalPhmm<T, 20>) -> std::io::Result<()> {
        SupportedConfig::write_sam_model_file(path, model, 6)
    }

    /// Write a DNA pHMM to a SAM model file with a user-configured precision
    /// (number of decimal places).
    ///
    /// ## Errors
    ///
    /// - IO errors (when creating file or writing to it)
    /// - The mapping of the pHMM must correspond to DNA
    #[cfg(feature = "dev-write-phmm-precision")]
    pub fn write_dna_model_with_precision<T: PhmmNumber>(
        path: impl AsRef<Path>, model: &GlobalPhmm<T, 4>, precision: usize,
    ) -> std::io::Result<()> {
        SupportedConfig::write_sam_model_file(path, model, precision)
    }

    /// Write a protein pHMM to a SAM model file with a user-configured
    /// precision (number of decimal places).
    ///
    /// ## Errors
    ///
    /// - IO errors (when creating file or writing to it)
    /// - The mapping of the pHMM must correspond to amino acids
    #[cfg(feature = "dev-write-phmm-precision")]
    pub fn write_protein_model_with_precision<T: PhmmNumber>(
        path: impl AsRef<Path>, model: &GlobalPhmm<T, 20>, precision: usize,
    ) -> std::io::Result<()> {
        SupportedConfig::write_sam_model_file(path, model, precision)
    }
}

/// A list of the pHMM transition probabilities to copy to the previous layer
/// when parsing.
const PARAMS_TO_COPY_PARSING: [(PhmmState, PhmmState); 6] = [
    (Delete, Delete),
    (Delete, Match),
    (Match, Delete),
    (Match, Match),
    (Insert, Delete),
    (Insert, Match),
];

/// A zero-size struct through which supported parser configurations can be
/// specified (via implementing the [`SamHmmConfig`] trait).
struct SupportedConfig;

/// A trait providing the ability to handle different alphabets in SAM files.
trait SamHmmConfig<const S: usize, const L: usize> {
    /// Parses the alphabet line to the appropriate [`ByteIndexMap`]. The input
    /// is the content in the alphabet line of the model file, converted to
    /// uppercase with the "alphabet" prefix and any leading/trailing whitespace
    /// removed.
    fn parse_mapping(mapping: &str) -> std::io::Result<&'static ByteIndexMap<S>>;

    /// Converts a [`ByteIndexMap`] to the appropriate alphabet name for the SAM
    /// file.
    fn unparse_mapping(mapping: &ByteIndexMap<S>) -> std::io::Result<&'static str>;

    /// Given a flat array of `L=2*S+9` parameters, converts them into
    /// [`LayerParams`].
    fn group_params<T: PhmmNumber>(params: [T; L]) -> LayerParams<T, S>;

    /// The inverse of `group_params`, taking a layer and flattening it to SAM
    /// parameters.
    fn ungroup_params<T: PhmmNumber>(params: &LayerParams<T, S>) -> [T; L];

    /// Parse a SAM model file representing a pHMM.
    ///
    /// ## Errors
    ///
    /// - The file must meet the specifications for a SAM model file
    /// - The file must be a model file (not a regularizer or null model)
    /// - The specified alphabet must be compatible with the selected `S` and
    ///   `L`
    /// - No negative indices are allowed in layer names
    /// - At least three layers must be present in the model
    fn parse_sam_model<R, T>(read: R) -> std::io::Result<GlobalPhmm<'static, T, S>>
    where
        R: Read,
        T: PhmmNumber,
        SupportedConfig: SamHmmConfig<S, L>, {
        let mut lines = LineIterator::from_readable(read);

        // Read initial line
        validate_model_line(&mut lines)?;

        // Extract and read alphabet line
        let mapping = Self::parse_alphabet_line(&mut lines)?;

        // Read all model layers
        let mut layers = LayerIter::new(&mut lines)?;

        let Some(LayerParams {
            transition: mut begin_transition,
            emission_insert: begin_emission_insert,
            ..
        }) = layers.next().transpose()?
        else {
            return Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "At least three layers must be specified in the SAM model file",
            ));
        };

        // There is no Delete state in Begin layer, so do not allow transitions
        // out of this
        begin_transition[(Delete, Delete)] = T::INFINITY;
        begin_transition[(Delete, Match)] = T::INFINITY;
        begin_transition[(Delete, Insert)] = T::INFINITY;

        let mut layers = layers.collect::<Result<Vec<_>, _>>()?;

        let [.., last_layer] = layers.as_mut_slice() else {
            return Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "At least three layers must be specified in the SAM model file",
            ));
        };

        // There is no Delete state in the End layer, so do not allow
        // transitions into this
        last_layer.transition[(Delete, Delete)] = T::INFINITY;
        last_layer.transition[(Insert, Delete)] = T::INFINITY;
        last_layer.transition[(Match, Delete)] = T::INFINITY;

        // Validity: We already verified `layers` has at least two entries
        Ok(GlobalPhmm {
            mapping,
            core: CorePhmm::new_unchecked(begin_transition, begin_emission_insert, layers),
        })
    }

    /// Write a global pHMM to a file, following the SAM format.
    ///
    /// No comment lines are included.
    ///
    /// ## Errors
    ///
    /// - IO errors (when creating file or writing to it)
    /// - The mapping of the pHMM must correspond to DNA or amino acids
    fn write_sam_model_file<T: PhmmNumber, P>(path: P, model: &GlobalPhmm<T, S>, precision: usize) -> std::io::Result<()>
    where
        P: AsRef<Path>,
        SupportedConfig: SamHmmConfig<S, L>, {
        if model.seq_len() < 1 {
            return Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "The pHMM must correspond to a reference of length at least 1!",
            ));
        }

        let alphabet = Self::unparse_mapping(model.mapping())?;

        let mut writer = BufWriter::new(File::create(path.as_ref())?);

        writeln!(writer, "MODEL")?;
        writeln!(writer, "alphabet {alphabet}")?;

        let mut current_layer = LayerParams::default();
        current_layer.transition[(Match, Insert)] = model.core.begin_transition[(Match, Insert)];
        current_layer.transition[(Insert, Insert)] = model.core.begin_transition[(Insert, Insert)];
        current_layer.emission_insert = model.core.begin_emission_insert.clone();

        write!(writer, "0 ")?;
        print_params(&mut writer, Self::ungroup_params(&current_layer), precision)?;

        current_layer.transition[(Match, Match)] = model.core.begin_transition[(Match, Match)];
        current_layer.transition[(Match, Delete)] = model.core.begin_transition[(Match, Delete)];
        current_layer.transition[(Insert, Match)] = model.core.begin_transition[(Insert, Match)];
        current_layer.transition[(Insert, Delete)] = model.core.begin_transition[(Insert, Delete)];

        for (i, layer) in (1..).zip(&model.core.layers) {
            current_layer.transition[(Match, Insert)] = layer.transition[(Match, Insert)];
            current_layer.transition[(Delete, Insert)] = layer.transition[(Delete, Insert)];
            current_layer.transition[(Insert, Insert)] = layer.transition[(Insert, Insert)];
            current_layer.emission_insert = layer.emission_insert.clone();
            current_layer.emission_match = layer.emission_match.clone();

            write!(writer, "{i} ")?;
            print_params(&mut writer, Self::ungroup_params(&current_layer), precision)?;

            current_layer = layer.clone();
        }

        write!(writer, "END ")?;

        // Clear the parameters that were taken from layer in the above loop, so
        // that they are 0 (and do not appear duplicated in the file output)
        current_layer.transition[(Match, Insert)] = T::INFINITY;
        current_layer.transition[(Delete, Insert)] = T::INFINITY;
        current_layer.transition[(Insert, Insert)] = T::INFINITY;
        current_layer.emission_insert = EmissionParams::default();
        current_layer.emission_match = EmissionParams::default();

        print_params(&mut writer, Self::ungroup_params(&current_layer), precision)?;
        writeln!(writer)?;
        writeln!(writer, "ENDMODEL")?;
        writer.flush()
    }

    /// Parse the alphabet line of the model. This consumes one line of the file
    fn parse_alphabet_line<R: Read>(lines: &mut LineIterator<R>) -> std::io::Result<&'static ByteIndexMap<S>> {
        let line = lines
            .next()
            .ok_or(std::io::Error::new(
                ErrorKind::InvalidData,
                "Could not locate alphabet line in file",
            ))??
            .to_ascii_uppercase();

        let mut tokens = line.split_whitespace();

        let field = tokens.next().unwrap_or("");
        if !field.eq_ignore_ascii_case("ALPHABET") {
            return Err(std::io::Error::new(ErrorKind::InvalidData, "Expected alphabet line"));
        }

        let Some(mut alphabet) = tokens.next() else {
            return Err(std::io::Error::new(ErrorKind::InvalidData, "Alphabet was missing"));
        };
        alphabet = alphabet.trim();

        Self::parse_mapping(alphabet)
    }

    /// Parses the parameters for a pHMM layer from a set of tokens
    /// (`rest_of_line`) followed by as many lines from `lines` as needed. There
    /// are assumed to be `L=2*S+9` parameters, representing the 9 transition
    /// probabilities, `S` match emission probabilities, and `S` insert emission
    /// probabilities.
    ///
    /// ## Errors
    ///
    /// - `rest_of_line` and `lines` must contain sufficiently many tokens to
    ///   fill a full set of parameters
    /// - All parameters must parse successfully, and there should be no extra
    ///   parameters on any line (see [`fill_params_from_iter`])
    ///
    /// [`fill_params_from_iter`]:
    ///     crate::alignment::phmm::sam_parser::SamHmmConfig::fill_params_from_iter
    fn parse_layer_params<'a, R: Read, T: PhmmNumber>(
        mut rest_of_line: impl Iterator<Item = &'a str>, lines: &mut LineIterator<R>,
    ) -> std::io::Result<LayerParams<T, S>> {
        let mut params = [T::ZERO; L];

        let mut i = Self::fill_params_from_iter::<T>(rest_of_line.by_ref(), &mut params, 0)?;

        if i == L {
            return Ok(Self::group_params(params));
        }

        for line in lines {
            let line = line?;
            let mut split = line.split_whitespace();
            i = Self::fill_params_from_iter::<T>(split.by_ref(), &mut params, i)?;
            if i == L {
                break;
            }
        }

        if i < params.len() {
            return Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "The file ended before a full set of parameters was parsed",
            ));
        }

        Ok(Self::group_params(params))
    }

    /// Uses the parameters in `iter` to fill spots in `params`, starting with
    /// `i` and continuing until the end of `params` or `iter`. Returns the
    /// index of the next spot to fill (or `params.len()` if it is full).
    ///
    /// ## Errors
    ///
    /// - The parameters must successfully parse (see [`parse_param`])
    /// - If `params` gets filled, then `iter` must not contain any more
    ///   elements
    fn fill_params_from_iter<'a, T: PhmmNumber>(
        iter: &mut impl Iterator<Item = &'a str>, params: &mut [T], mut i: usize,
    ) -> std::io::Result<usize> {
        for param in iter.take(L - i) {
            params[i] = parse_param(param)?;
            i += 1;
        }
        if iter.next().is_some() {
            return Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "Layers of the model must be separated by line breaks",
            ));
        }
        Ok(i)
    }
}

impl SamHmmConfig<4, 17> for SupportedConfig {
    #[inline]
    fn parse_mapping(mapping: &str) -> std::io::Result<&'static ByteIndexMap<4>> {
        match mapping {
            "DNA" => Ok(&DNA_UNAMBIG_PROFILE_MAP),
            "PROTEIN" => Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "A protein alphabet was found, but a DNA alphabet was expected",
            )),
            _ => Err(std::io::Error::new(ErrorKind::InvalidData, "Unsupported alphabet specified")),
        }
    }

    #[inline]
    fn unparse_mapping(mapping: &ByteIndexMap<4>) -> std::io::Result<&'static str> {
        if mapping == &DNA_UNAMBIG_PROFILE_MAP {
            return Ok("DNA");
        }
        Err(std::io::Error::new(
            ErrorKind::InvalidData,
            "The mapping is unsupported by SAM!",
        ))
    }

    #[inline]
    fn group_params<T: PhmmNumber>(params: [T; 17]) -> LayerParams<T, 4> {
        // SAM stores the transition probabilities as
        // [[d->d, m->d, i->d]
        //  [d->m, m->m, i->m]
        //  [d->i, m->i, i->i]]
        let transition = TransitionParams([
            [params[4], params[3], params[5]],
            [params[1], params[0], params[2]],
            [params[7], params[6], params[8]],
        ]);

        let emission_match = EmissionParams::from_array([params[9], params[11], params[10], params[12]]);
        let emission_insert = EmissionParams::from_array([params[13], params[15], params[14], params[16]]);

        LayerParams {
            transition,
            emission_match,
            emission_insert,
        }
    }

    #[inline]
    fn ungroup_params<T: PhmmNumber>(params: &LayerParams<T, 4>) -> [T; 17] {
        [
            params.transition[(Delete, Delete)],
            params.transition[(Match, Delete)],
            params.transition[(Insert, Delete)],
            params.transition[(Delete, Match)],
            params.transition[(Match, Match)],
            params.transition[(Insert, Match)],
            params.transition[(Delete, Insert)],
            params.transition[(Match, Insert)],
            params.transition[(Insert, Insert)],
            params.emission_match[0],
            params.emission_match[2],
            params.emission_match[1],
            params.emission_match[3],
            params.emission_insert[0],
            params.emission_insert[2],
            params.emission_insert[1],
            params.emission_insert[3],
        ]
    }
}

impl SamHmmConfig<20, 49> for SupportedConfig {
    #[inline]
    fn parse_mapping(mapping: &str) -> std::io::Result<&'static ByteIndexMap<20>> {
        match mapping {
            "DNA" => Err(std::io::Error::new(
                ErrorKind::InvalidData,
                "A DNA alphabet was found, but a protein alphabet was expected",
            )),
            "PROTEIN" => Ok(&AA_UNAMBIG_PROFILE_MAP),
            _ => Err(std::io::Error::new(ErrorKind::InvalidData, "Unsupported alphabet specified")),
        }
    }

    #[inline]
    fn unparse_mapping(mapping: &ByteIndexMap<20>) -> std::io::Result<&'static str> {
        if mapping == &AA_UNAMBIG_PROFILE_MAP {
            return Ok("PROTEIN");
        }
        Err(std::io::Error::new(
            ErrorKind::InvalidData,
            "The mapping is unsupported by SAM!",
        ))
    }

    #[inline]
    fn group_params<T: PhmmNumber>(params: [T; 49]) -> LayerParams<T, 20> {
        let (transition, rest) = params.split_at(9);

        // SAM stores the transition probabilities as
        // [[d->d, m->d, i->d]
        //  [d->m, m->m, i->m]
        //  [d->i, m->i, i->i]]
        let transition = TransitionParams([
            [transition[4], transition[3], transition[5]],
            [transition[1], transition[0], transition[2]],
            [transition[7], transition[6], transition[8]],
        ]);
        let (emission_match, emission_insert) = rest.split_at(20);

        let emission_match = EmissionParams::from_array(emission_match.try_into().unwrap());
        let emission_insert = EmissionParams::from_array(emission_insert.try_into().unwrap());

        LayerParams {
            transition,
            emission_match,
            emission_insert,
        }
    }

    #[inline]
    fn ungroup_params<T: PhmmNumber>(params: &LayerParams<T, 20>) -> [T; 49] {
        let mut out = [T::ZERO; 49];
        out[0..9].copy_from_slice(&[
            params.transition[(Delete, Delete)],
            params.transition[(Match, Delete)],
            params.transition[(Insert, Delete)],
            params.transition[(Delete, Match)],
            params.transition[(Match, Match)],
            params.transition[(Insert, Match)],
            params.transition[(Delete, Insert)],
            params.transition[(Match, Insert)],
            params.transition[(Insert, Insert)],
        ]);
        out[9..29].copy_from_slice(params.emission_match.as_slice());
        out[29..49].copy_from_slice(params.emission_insert.as_slice());
        out
    }
}

/// Parse a layer name. BEGIN returns 0, END returns None, otherwise it is
/// parsed as a usize and returned.
///
/// ## Errors
///
/// - Negatively-numbered nodes are not supported
/// - Any layer name other than BEGIN or END must successfully parse to a usize
fn parse_layer_name(token: &str) -> std::io::Result<Option<usize>> {
    if token.eq_ignore_ascii_case("BEGIN") {
        Ok(Some(0))
    } else if token.eq_ignore_ascii_case("END") {
        Ok(None)
    } else if token.starts_with('-') {
        Err(std::io::Error::new(
            ErrorKind::InvalidData,
            "Negatively-numbered nodes in models are not supported. Consider using a prior version of SAM's hmmconvert to convert the model",
        ))
    } else if let Ok(layer) = token.parse::<usize>() {
        Ok(Some(layer))
    } else {
        Err(std::io::Error::new(ErrorKind::InvalidData, "Could not parse the layer name"))
    }
}

/// Extracts and validates the "MODEL" line of the file
#[inline]
fn validate_model_line<R: Read>(lines: &mut LineIterator<R>) -> std::io::Result<()> {
    let line = lines.next().ok_or(std::io::Error::new(
        ErrorKind::InvalidData,
        "Could not locate initial line in file",
    ))??;

    let token = line.split_whitespace().next().unwrap_or("");

    match token {
        "MODEL" => Ok(()),
        "REGULARIZER" => Err(std::io::Error::new(
            ErrorKind::InvalidData,
            "REGULARIZER is not supported by this parser",
        )),
        "NULLMODEL" => Err(std::io::Error::new(
            ErrorKind::InvalidData,
            "NULLMODEL is not supported by this parser",
        )),
        _ => Err(std::io::Error::new(
            ErrorKind::InvalidData,
            "Could not locate initial line in file",
        )),
    }
}

/// Parse a parameter from a string, and convert it to its negative natural
/// logarithm. A parameter that is 0 is converted to $\infty$.
///
/// ## Errors
///
/// The parameter must be a valid `f64` in `0..=1`.
#[inline]
fn parse_param<T: PhmmNumber>(prob: &str) -> std::io::Result<T> {
    let prob = prob.parse::<f64>().map_err(|_| {
        std::io::Error::new(
            ErrorKind::InvalidData,
            format!("When parsing the model parameters, the value {prob} could not be parsed as a float"),
        )
    })?;

    if !(0.0..=1.0).contains(&prob) {
        return Err(std::io::Error::new(
            ErrorKind::InvalidData,
            format!("All parameters must be in 0..=1, but found: {prob}"),
        ));
    }

    Ok(T::from_prob(prob))
}

/// An iterator over the layers in a SAM pHMM file, rearranged to be compatible
/// with Zoe.
struct LayerIter<'a, R: Read, T, const S: usize, const L: usize> {
    /// The underlying raw layers of the SAM pHMM file
    raw_layers: RawLayerIter<'a, R, T, S, L>,
    /// The previous layer that was parsed, but not yet yielded
    prev_layer: LayerParams<T, S>,
}

impl<'a, R: Read, T: PhmmNumber, const S: usize, const L: usize> LayerIter<'a, R, T, S, L>
where
    SupportedConfig: SamHmmConfig<S, L>,
{
    /// Creates a new iterator over the layers in a SAM pHMM file, rearranged to
    /// be compatible with Zoe.
    ///
    /// ## Errors
    ///
    /// - IO errors
    /// - At least one model layer must be present
    fn new(lines: &'a mut LineIterator<R>) -> std::io::Result<Self> {
        let mut raw_layers = RawLayerIter::new(lines);
        let prev_layer = raw_layers
            .next()
            .ok_or(std::io::Error::new(ErrorKind::InvalidData, "No model layers found!"))??;
        Ok(Self { raw_layers, prev_layer })
    }
}

impl<R: Read, T: PhmmNumber, const S: usize, const L: usize> Iterator for LayerIter<'_, R, T, S, L>
where
    SupportedConfig: SamHmmConfig<S, L>,
{
    type Item = std::io::Result<LayerParams<T, S>>;

    fn next(&mut self) -> Option<Self::Item> {
        let next_layer = unwrap_or_return_some_err!(self.raw_layers.next()?);

        for param in PARAMS_TO_COPY_PARSING {
            self.prev_layer.transition[param] = next_layer.transition[param];
        }

        Some(Ok(std::mem::replace(&mut self.prev_layer, next_layer)))
    }
}

/// An iterator over the "raw" layers in a SAM pHMM file. These are the layers
/// as grouped in the model file, which is a different grouping than how
/// [`GlobalPhmm`] represents them.
struct RawLayerIter<'a, R: Read, T, const S: usize, const L: usize> {
    /// The underlying iterator of lines in the file
    lines:          &'a mut LineIterator<R>,
    /// The next layer number expected by the model. This is `None` when
    /// ENDMODEL has been parsed
    expected_layer: Option<usize>,
    phantom:        PhantomData<T>,
}

impl<'a, R: Read, T, const S: usize, const L: usize> RawLayerIter<'a, R, T, S, L> {
    /// Creates a new [`RawLayerIter`] from an iterator of the lines in the
    /// file.
    fn new(lines: &'a mut LineIterator<R>) -> Self {
        Self {
            lines,
            expected_layer: Some(0),
            phantom: PhantomData,
        }
    }
}

impl<R: Read, T: PhmmNumber, const S: usize, const L: usize> Iterator for RawLayerIter<'_, R, T, S, L>
where
    SupportedConfig: SamHmmConfig<S, L>,
{
    type Item = std::io::Result<LayerParams<T, S>>;

    fn next(&mut self) -> Option<Self::Item> {
        // Get the next expected layer, which is `None` only if we have already
        // parsed ENDMODEL
        let expected_layer = self.expected_layer?;

        let layer = loop {
            // Get line containing layer number/name
            let Some(line) = unwrap_or_return_some_err!(self.lines.next().transpose()) else {
                return Some(Err(std::io::Error::new(ErrorKind::InvalidData, "File ended before ENDMODEL")));
            };

            // Get token corresponding to layer name/number
            let mut tokens = line.split_whitespace();
            let token = tokens.next().unwrap_or("");

            if token.eq_ignore_ascii_case("ENDMODEL") {
                self.expected_layer = None;
                return None;
            }

            if token.eq_ignore_ascii_case("FREQAVE") {
                unwrap_or_return_some_err!(SupportedConfig::parse_layer_params::<R, T>(tokens, self.lines));
                continue;
            }

            // Parse the layer name/number
            if let Some(layer_number) = unwrap_or_return_some_err!(parse_layer_name(token)) {
                if layer_number != expected_layer {
                    return Some(Err(std::io::Error::new(
                        ErrorKind::InvalidData,
                        format!("Found model node {layer_number}, expected model node {expected_layer}"),
                    )));
                }

                self.expected_layer = Some(expected_layer + 1);
            } else {
                // Reached END, so we expect no more layers
                self.expected_layer = None;
            }

            // Parse the layer
            let layer = unwrap_or_return_some_err!(SupportedConfig::parse_layer_params(tokens, self.lines));

            break layer;
        };

        // If this was the END layer, ensure we also parse ENDMODEL
        if self.expected_layer.is_none() {
            if let Some(line) = self.lines.next()
                && let Some(token) = unwrap_or_return_some_err!(line).split_whitespace().next()
            {
                if !token.eq_ignore_ascii_case("ENDMODEL") {
                    return Some(Err(std::io::Error::new(
                        ErrorKind::InvalidData,
                        format!("Unexpected token {token} found between END layer and ENDMODEL"),
                    )));
                }
            } else {
                return Some(Err(std::io::Error::new(ErrorKind::InvalidData, "Failed to find ENDMODEL")));
            }
        }

        Some(Ok(layer))
    }
}

/// An iterator over the lines in a SAM file, skipping empty lines, lines
/// containing only whitespace, and comment lines.
struct LineIterator<R: Read> {
    lines: Lines<BufReader<R>>,
}

impl<R: Read> LineIterator<R> {
    /// Creates a new [`LineIterator`] object from a type implementing [`Read`],
    /// wrapping the input in a [`BufReader`].
    fn from_readable(read: R) -> Self {
        Self {
            lines: BufReader::new(read).lines(),
        }
    }
}

impl<R: Read> Iterator for LineIterator<R> {
    type Item = std::io::Result<String>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let line = match self.lines.next()? {
                Ok(line) => line,
                Err(e) => return Some(Err(e)),
            };

            let line = line.trim().to_string();

            if !line.is_empty() && !line.starts_with('%') {
                return Some(Ok(line));
            }
        }
    }
}

/// Print the parameters for a layer to a single line, space-separated, and add
/// a newline.
#[inline]
fn print_params<T: PhmmNumber, const N: usize>(
    writer: &mut impl Write, params: [T; N], precision: usize,
) -> std::io::Result<()> {
    let mut params = params.into_iter().map(PhmmNumber::to_prob::<f32>);
    let Some(param) = params.next() else { return Ok(()) };
    write!(writer, "{param:.precision$}")?;
    for param in params {
        write!(writer, " {param:.precision$}")?;
    }
    writeln!(writer)
}
