#[cfg(feature = "dev-nucleotide-count-weight")]
mod nucleotide_count_weight;
mod nucleotide_counts;

#[cfg(feature = "dev-nucleotide-count-weight")]
pub use nucleotide_count_weight::*;
pub use nucleotide_counts::*;

#[cfg(test)]
mod test;
