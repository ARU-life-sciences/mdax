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
/// Compressed input (gzip, BGZF) is decoded on `threads` threads, so pass
/// mdax's own thread count; plain files are memory-mapped.
///
/// `-` (stdin) is refused: mdax reads its input more than once (pass 1,
/// pass 2 and the k-mer count), and a second read of stdin would find it
/// empty and silently write nothing.
pub fn open_fasta_reader<P: AsRef<Path>>(path: P, threads: usize) -> Result<Reader> {
    let path = path.as_ref();
    if path.as_os_str() == "-" {
        bail!("reading from stdin ('-') is not supported: mdax reads its input file more than once");
    }
    // mmft refuses these too, but suggests piping them in, which mdax can't take.
    let mut head = [0u8; 6];
    if let Ok(mut f) = std::fs::File::open(path) {
        use std::io::Read;
        let n = f.read(&mut head).unwrap_or(0);
        let fmt = match &head[..n] {
            [b'B', b'Z', b'h', ..] => Some(("bzip2", "bzip2")),
            [0xFD, b'7', b'z', b'X', b'Z', 0x00] => Some(("xz", "xz")),
            _ => None,
        };
        if let Some((name, tool)) = fmt {
            bail!(
                "{name} input is not supported: decompress it to a file first (`{tool} -dc {} > reads.fa`) \
                 or recompress it with gzip, bgzip or zstd; mdax reads its input more than once, so not from stdin",
                path.display()
            );
        }
    }
    mmft::open_with_threads(path, threads.max(1))
}
