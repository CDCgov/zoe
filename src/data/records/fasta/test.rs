use super::*;
use std::io::{BufReader, Cursor};

#[test]
fn single_seq() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\nA"));

    let record1 = reader.next().unwrap().unwrap();
    assert_eq!(record1.header, "seq1");
    assert_eq!(record1.sequence, b"A");

    assert!(reader.next().is_none());
}

#[test]
fn sequence_whitespace() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\nATG C   \n>seq2\r\n\n  AC G\r\n T"));

    let record1 = reader.next().unwrap().unwrap();
    assert_eq!(record1.header, "seq1");
    assert_eq!(record1.sequence, b"ATG C   ");

    let record2 = reader.next().unwrap().unwrap();
    assert_eq!(record2.header, "seq2");
    assert_eq!(record2.sequence, b"  AC G T");

    assert!(reader.next().is_none());
}

#[test]
fn empty_file() {
    let mut reader = FastaReader::new(Cursor::new(""));
    assert!(reader.next().is_none());

    let res = FastaReader::from_readable(Cursor::new(""));
    assert_eq!(res.unwrap_err().to_string(), "No FASTA data was found");
}

#[test]
fn whitespace_only() {
    let mut reader = FastaReader::new(Cursor::new("   \r\n \r\t\n   \t"));
    assert!(reader.next().is_none());

    let mut reader = FastaReader::from_readable(Cursor::new("   \r\n \r\t\n   \t")).unwrap();
    assert!(reader.next().is_none());
}

// This test has no corresponding second-record version, since the line with the
// missing header would be interpretted as a continuation of the sequence
#[test]
fn missing_header() {
    let mut reader = FastaReader::new(Cursor::new("ATGC"));

    let res = reader.next().unwrap();
    let err = res.unwrap_err();
    let FastaReaderError::MissingHeaderSymbol { line } = &err else {
        panic!("Wrong error: {err}")
    };
    assert_eq!(line, b"ATGC");
    assert_eq!(err.to_string(), "Missing '>' symbol at header line beginning!");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn missing_header_leading_whitespace() {
    let mut reader = FastaReader::new(Cursor::new("  ATGC"));

    let res = reader.next().unwrap();
    let err = res.unwrap_err();
    let FastaReaderError::MissingHeaderSymbol { line } = &err else {
        panic!("Wrong error: {err}")
    };
    assert_eq!(line, b"  ATGC");
    assert_eq!(err.to_string(), "Missing '>' symbol at header line beginning!");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn empty_header_first_record() {
    let mut reader = FastaReader::new(Cursor::new(">\nATGC"));

    let res1 = reader.next().unwrap();
    let err1 = res1.unwrap_err();
    assert!(matches!(err1, FastaReaderError::MissingHeader));
    assert_eq!(err1.to_string(), "Missing FASTA header!");

    let res2 = reader.next().unwrap();
    let err2 = res2.unwrap_err();
    let FastaReaderError::MissingHeaderSymbol { line } = &err2 else {
        panic!("Wrong error: {err2}")
    };
    assert_eq!(line, b"ATGC");
    assert_eq!(err2.to_string(), "Missing '>' symbol at header line beginning!");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn empty_header_second_record() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\r\nGADGSDHS\r\n\r\nFDSHJF\n>\r\nGATY"));

    let res1 = reader.next().unwrap();
    let record1 = res1.unwrap();
    assert_eq!(record1.header, "seq1");
    assert_eq!(record1.sequence, b"GADGSDHSFDSHJF");

    let res2 = reader.next().unwrap();
    let err = res2.unwrap_err();
    assert!(matches!(err, FastaReaderError::MissingHeader));
    assert_eq!(err.to_string(), "Missing FASTA header!");

    let seq2 = reader.read_raw_line().unwrap();
    assert_eq!(seq2, b"GATY");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn empty_sequence_first_record() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\n"));

    let res = reader.next().unwrap();
    let err = res.unwrap_err();
    let FastaReaderError::MissingSequence { header } = &err else {
        panic!("Wrong error: {err}")
    };
    assert_eq!(header, "seq1");
    assert_eq!(err.to_string(), "Missing FASTA sequence! See header: seq1");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn empty_sequence_second_record() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\nGCAT\n>seq2\n"));

    let res1 = reader.next().unwrap();
    let record1 = res1.unwrap();
    assert_eq!(record1.header, "seq1");
    assert_eq!(record1.sequence, b"GCAT");

    let res2 = reader.next().unwrap();
    let err2 = res2.unwrap_err();
    let FastaReaderError::MissingSequence { header } = &err2 else {
        panic!("Wrong error: {err2}")
    };
    assert_eq!(header, "seq2");
    assert_eq!(err2.to_string(), "Missing FASTA sequence! See header: seq2");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn invalid_char_header_first_record() {
    let mut reader = FastaReader::new(Cursor::new(">seq1>seq2\r\nGADGSDHS\n>seq2\nGAT"));

    let res1 = reader.next().unwrap();
    let err1 = res1.unwrap_err();
    let FastaReaderError::HeaderSymbolInHeader { header } = &err1 else {
        panic!("Wrong error: {err1}");
    };
    assert_eq!(header, "seq1>seq2");
    assert_eq!(
        err1.to_string(),
        "No instances of '>' can occur within the header, other than at the start of the line. See header: seq1>seq2"
    );

    let seq1 = reader.read_raw_line().unwrap();
    assert_eq!(seq1, b"GADGSDHS");

    let res2 = reader.next().unwrap();
    let record2 = res2.unwrap();
    assert_eq!(record2.header, "seq2");
    assert_eq!(record2.sequence, b"GAT");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn invalid_char_header_second_record_with_more() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\r\nGADGSDHS\n>seq2>seq3\nGAT"));

    let res1 = reader.next().unwrap();
    let record1 = res1.unwrap();
    assert_eq!(record1.header, "seq1");
    assert_eq!(record1.sequence, b"GADGSDHS");

    let res2 = reader.next().unwrap();
    let err2 = res2.unwrap_err();
    let FastaReaderError::HeaderSymbolInHeader { header } = &err2 else {
        panic!("Wrong error: {err2}");
    };
    assert_eq!(header, "seq2>seq3");
    assert_eq!(
        err2.to_string(),
        "No instances of '>' can occur within the header, other than at the start of the line. See header: seq2>seq3"
    );

    let seq2 = reader.read_raw_line().unwrap();
    assert_eq!(seq2, b"GAT");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn invalid_char_header_second_record_with_eof() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\nGCAT\n>seq2>invalid"));

    let res1 = reader.next().unwrap();
    let record1 = res1.unwrap();
    assert_eq!(record1.header, "seq1");
    assert_eq!(record1.sequence, b"GCAT");

    let res2 = reader.next().unwrap();
    let err2 = res2.unwrap_err();
    let FastaReaderError::HeaderSymbolInHeader { header } = &err2 else {
        panic!("Wrong error: {err2}");
    };
    assert_eq!(header, "seq2>invalid");
    assert_eq!(
        err2.to_string(),
        "No instances of '>' can occur within the header, other than at the start of the line. See header: seq2>invalid"
    );

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn invalid_char_sequence_first_record_with_more() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\r\nGADGSDHS>CAT\r\nAC>\n>seq2\nGAT"));

    let res1 = reader.next().unwrap();
    let err1 = res1.unwrap_err();
    let FastaReaderError::HeaderSymbolInSequence { header, sequence } = &err1 else {
        panic!("Wrong error: {err1}");
    };
    assert_eq!(header, "seq1");
    assert_eq!(sequence, b"GADGSDHS>CATAC>");
    assert_eq!(
        err1.to_string(),
        "No instance of '>' can occur in the sequence! See header: seq1"
    );

    let res2 = reader.next().unwrap();
    let record2 = res2.unwrap();
    assert_eq!(record2.header, "seq2");
    assert_eq!(record2.sequence, b"GAT");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn invalid_char_sequence_first_record_with_eof() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\r\nGADGSDHS>CAT\r\nAC>"));

    let res = reader.next().unwrap();
    let err = res.unwrap_err();
    let FastaReaderError::HeaderSymbolInSequence { header, sequence } = &err else {
        panic!("Wrong error: {err}");
    };
    assert_eq!(header, "seq1");
    assert_eq!(sequence, b"GADGSDHS>CATAC>");
    assert_eq!(
        err.to_string(),
        "No instance of '>' can occur in the sequence! See header: seq1"
    );

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn invalid_char_sequence_first_record_capacity1() {
    let input = ">seq1\r\nAA\r\nCC>bad\r\nGG\n>seq2\nTT";
    // A one-byte buffer exercises detection of the `\n>` boundary when it is
    // split across calls to `fill_buf`.
    let inner = BufReader::with_capacity(1, Cursor::new(input));
    let mut reader = FastaReader::from_bufreader(inner).unwrap();

    let res1 = reader.next().unwrap();
    let err1 = res1.unwrap_err();
    let FastaReaderError::HeaderSymbolInSequence { header, sequence } = &err1 else {
        panic!("Wrong error: {err1}");
    };
    assert_eq!(header, "seq1");
    assert_eq!(sequence, b"AACC>badGG");
    assert_eq!(
        err1.to_string(),
        "No instance of '>' can occur in the sequence! See header: seq1"
    );

    let res2 = reader.next().unwrap();
    let record2 = res2.unwrap();
    assert_eq!(record2.header, "seq2");
    assert_eq!(record2.sequence, b"TT");

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}

#[test]
fn invalid_char_sequence_second_record() {
    let mut reader = FastaReader::new(Cursor::new(">seq1\r\nGADGSDHS\n>seq2\nGAT>CAT"));

    let res1 = reader.next().unwrap();
    let record1 = res1.unwrap();
    assert_eq!(record1.header, "seq1");
    assert_eq!(record1.sequence, b"GADGSDHS");

    let res2 = reader.next().unwrap();
    let err2 = res2.unwrap_err();
    let FastaReaderError::HeaderSymbolInSequence { header, sequence } = &err2 else {
        panic!("Wrong error: {err2}");
    };
    assert_eq!(header, "seq2");
    assert_eq!(sequence, b"GAT>CAT");
    assert_eq!(
        err2.to_string(),
        "No instance of '>' can occur in the sequence! See header: seq2"
    );

    // Ensure iterator terminates
    for _ in 0..100 {
        assert!(reader.next().is_none());
    }
}
