//! IO for `mdax`
//!
//! Input is read with the `mmft` FASTA/FASTQ reader: plain, gzip, BGZF or
//! zstd, sniffed from the content rather than the file name.
use anyhow::{Result, bail};
use std::path::Path;

pub use mmft::Reader;

/// Open a FASTA or FASTQ file (plain, gzip, BGZF or zstd).
///
/// Records give `head` (the whole header line, as written back to the
/// output) and `bases()` (the sequence without line breaks).
///
/// `-` (stdin) is refused: mdax reads its input more than once (pass 1,
/// pass 2 and the k-mer count), and a second read of stdin would find it
/// empty and silently write nothing.
pub fn open_fasta_reader<P: AsRef<Path>>(path: P) -> Result<Reader> {
    let path = path.as_ref();
    if path.as_os_str() == "-" {
        bail!("reading from stdin ('-') is not supported: mdax reads its input file more than once");
    }
    mmft::open(path)
}
