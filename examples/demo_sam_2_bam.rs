use zoe::data::{
    bam::{
        BamHeaderInfo,
        error::BamError,
        writer::{BamWriter, BlockCompressor},
    },
    err::ErrorWithContext,
    sam::{SamDataSort, SamReader, SamRow},
};

fn main() -> Result<(), ErrorWithContext> {
    let sam_path = "examples/example.sam";
    let bam_path = "examples/example.bam";
    let bai_path = "examples/example.bai";

    // Collect and coordinate sort the SAM records
    let sam_reader = SamReader::from_path(sam_path)?;
    let mut sam_headers = Vec::new();
    let mut sam_records = Vec::new();
    for line in sam_reader {
        match line? {
            SamRow::Header(header) => sam_headers.push(header),
            SamRow::Data(record) => sam_records.push(record),
        }
    }
    let coordinate_header = sam_records.coordinate_sort(&sam_headers);

    let mut bam_header = BamHeaderInfo::default();
    // The first header line is `"@HD\tVN:1.6\tSO:coordinate"` which indicates
    // the records have been coordinate sorted.
    bam_header.push_header_line(coordinate_header).map_err(BamError::header)?;
    for header_line in sam_headers.iter().filter(|&header| !header.starts_with("@HD\t")) {
        bam_header.push_header_line(header_line)?;
    }

    // Create the `BamWriter` with a custom compression backend and BAI enabled.
    let mut bam_writer = BamWriter::configure(&bam_header)
        .with_compressor(CustomCompressor)
        .with_bai(bai_path)
        .open_path(bam_path)?;
    for record in &sam_records {
        bam_writer.write_record(record)?;
    }

    bam_writer.finish()?;

    Ok(())
}

struct CustomCompressor;

impl BlockCompressor for CustomCompressor {
    /// Define your custom function to compress `input` into `output` as a
    /// complete raw-DEFLATE stream.
    ///
    /// On success, return `Some(len)` where `len` is the number of bytes in
    /// `output` that make up the encoded stream. Returning `None` requests the
    /// stored-DEFLATE fallback path.
    ///
    /// This example mimics the existing [`NoCompression`] option.
    fn compress(&mut self, _input: &[u8], _output: &mut Vec<u8>) -> std::io::Result<Option<usize>> {
        // Placeholder currently defaults to stored-DEFLATE
        Ok(None)
    }
}
