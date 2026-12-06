//! Input handling of the mdax and irx binaries (FASTA/FASTQ reading is done by
//! the `mmft` crate since v0.2.1; it replaced needletail).
//!
//! Each variant of the 57-read HiFi fixture must give byte-identical output to
//! the plain file; inputs are generated under CARGO_TARGET_TMPDIR, nothing is
//! committed. `-t 1` keeps the output order deterministic.
//!
//! The full old-vs-new comparison (52 cases, real libraries) is dev/golden/.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

const FIXTURE: &str = "data/chris_artefacts.fasta";

fn work(name: &str) -> PathBuf {
    let d = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("input_formats").join(name);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn fixture() -> Vec<u8> {
    fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join(FIXTURE)).unwrap()
}

/// Runs mdax on `input`, writing out.fa / rep.tsv next to it.
fn mdax(input: &Path) -> Output {
    let d = input.parent().unwrap();
    Command::new(env!("CARGO_BIN_EXE_mdax"))
        .arg(input)
        .args(["-t", "1", "-o"])
        .arg(d.join("out.fa"))
        .arg("-r")
        .arg(d.join("rep.tsv"))
        .output()
        .unwrap()
}

/// (out.fa, rep.tsv) of a successful run.
fn outputs(input: &Path) -> (Vec<u8>, Vec<u8>) {
    let o = mdax(input);
    assert!(o.status.success(), "mdax failed on {}: {}", input.display(), String::from_utf8_lossy(&o.stderr));
    let d = input.parent().unwrap();
    (fs::read(d.join("out.fa")).unwrap(), fs::read(d.join("rep.tsv")).unwrap())
}

/// The plain fixture's outputs, in its own dir per caller (tests run in parallel).
fn plain(tag: &str) -> (Vec<u8>, Vec<u8>) {
    let d = work(&format!("plain_{tag}"));
    let p = d.join("in.fa");
    fs::write(&p, fixture()).unwrap();
    let r = outputs(&p);
    assert_eq!(r.0.iter().filter(|&&b| b == b'>').count(), 57, "fixture should give 57 output reads");
    r
}

/// Rewrites every sequence line with `f` (headers kept).
fn map_seq_lines(f: impl Fn(&str) -> String) -> Vec<u8> {
    let text = String::from_utf8(fixture()).unwrap();
    let mut out = String::new();
    for line in text.lines() {
        if line.starts_with('>') {
            out.push_str(line);
            out.push('\n');
        } else {
            out.push_str(&f(line));
        }
    }
    out.into_bytes()
}

#[test]
fn gzip_matches_plain() {
    let d = work("gzip");
    let p = d.join("in.fa.gz");
    let mut gz = flate2::write::GzEncoder::new(fs::File::create(&p).unwrap(), flate2::Compression::default());
    gz.write_all(&fixture()).unwrap();
    gz.finish().unwrap();
    assert_eq!(outputs(&p), plain("gzip"));
}

#[test]
fn wrapped_crlf_matches_plain() {
    let d = work("wrapped_crlf");
    let p = d.join("in.fa");
    // every line (headers too) ends in CRLF; sequences wrapped at 60
    let mut data = String::new();
    for line in String::from_utf8(fixture()).unwrap().lines() {
        if line.starts_with('>') {
            data.push_str(line);
            data.push_str("\r\n");
        } else {
            for c in line.as_bytes().chunks(60) {
                data.push_str(std::str::from_utf8(c).unwrap());
                data.push_str("\r\n");
            }
        }
    }
    fs::write(&p, data).unwrap();
    assert_eq!(outputs(&p), plain("crlf"));
}

/// Regression: a space inside a sequence line made the needletail build panic
/// ("worker thread panicked"); spaces aren't bases and are skipped now.
#[test]
fn regress_spaces_in_sequence_no_panic() {
    let d = work("spaces");
    let p = d.join("in.fa");
    fs::write(&p, map_seq_lines(|s| format!("{} {}\n", &s[..40], &s[40..]))).unwrap();
    assert_eq!(outputs(&p), plain("spaces"));
}

#[test]
fn empty_input_gives_empty_output() {
    let d = work("empty");
    let p = d.join("in.fa");
    fs::write(&p, b"").unwrap();
    let o = mdax(&p);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(String::from_utf8_lossy(&o.stderr).contains("of 0 input reads"));
    assert_eq!(fs::read(d.join("out.fa")).unwrap(), b"");
}

/// mdax reads its input more than once, so stdin must be refused, not read
/// once and then found empty (which would silently write nothing).
#[test]
fn mdax_refuses_stdin() {
    let d = work("stdin");
    let o = Command::new(env!("CARGO_BIN_EXE_mdax"))
        .args(["-", "-t", "1", "-o"])
        .arg(d.join("out.fa"))
        .stdin(Stdio::null())
        .output()
        .unwrap();
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("stdin"));
}

#[test]
fn bzip2_refused_with_hint() {
    let d = work("bzip2");
    let p = d.join("in.fa.bz2");
    fs::write(&p, b"BZh91AY&SY\x00\x01\x02\x03").unwrap();
    let o = mdax(&p);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("bzip2"), "{}", String::from_utf8_lossy(&o.stderr));
}

/// irx reads its input once, so it takes stdin, with the same output.
#[test]
fn irx_reads_stdin() {
    let d = work("irx_stdin");
    let p = d.join("in.fa");
    fs::write(&p, fixture()).unwrap();
    let irx = || {
        let mut c = Command::new(env!("CARGO_BIN_EXE_irx"));
        c.args(["--threads", "1"]);
        c
    };
    let from_file = irx().arg(&p).output().unwrap();
    let from_stdin = irx().arg("-").stdin(fs::File::open(&p).unwrap()).output().unwrap();
    assert!(from_file.status.success() && from_stdin.status.success());
    assert!(from_file.stdout.len() > 500, "irx should report IRs on the fixture");
    assert_eq!(from_file.stdout, from_stdin.stdout);
}
