# dev/golden: old-vs-new output checks for mdax and irx

A byte-identical regression harness for changes that must not alter output (built for the needletail →
mmft reader swap, December 2026). The scripts live here; corpus and run outputs go elsewhere (Lustre).

```bash
W=/lustre/.../mmft_swap                       # any work dir
./make_corpus.sh $W/corpus                    # ~31 inputs from data/ and irx_tests/ (~30 MB)
# freeze the reference and the new build as dirs holding mdax and irx
mkdir -p $W/bin/ref && cp /path/to/old/{mdax,irx} $W/bin/ref/
cargo build --release && mkdir -p $W/bin/new && cp ../../target/release/{mdax,irx} $W/bin/new/
export CORPUS=$W/corpus GOLDEN_WORK=$W/work
./run.sh $W/bin/ref $W/work/base_q q 8        # baseline; run twice and compare.py the two: must be 0 differences
./check.sh $W/bin/new q                        # "52 cases compared, N differences", exit 1 if any
```

`cases.txt` (52 cases): every input format and compression, wrapped/CRLF/lowercase/IUPAC/no final
newline/blank lines/duplicate IDs/empty records/tabs in headers/spaces in sequence, FASTQ, 1 and 4 threads,
each mode, `--qc-only`, the report on stdout, the ONT fixtures, irx with each output (`-b -f --gff --html`),
and bad inputs and arguments (empty, header-only, truncated gzip, not FASTA, binary, missing file,
directory, stdin, bad `--mode`). Exit codes and stderr are compared too.

`compare.py` normalises only: panic locations and thread ids; the machine's core count in `[INIT]`; the
per-worker `[PASS1/2 WORKER DONE]` lines (how batches are split between workers varies run to run; the totals
are on `[SUPPORT]`/`[SUMMARY]` and in the report); irx's own binary path in the GFF header. mdax writes
records and report rows in the order workers finish, so `out.fa` and `rep.tsv` are compared as sorted sets.

`real_sweep.sh` (one LSF job per input) runs both builds on a full read library or assembly: equality via
order-independent digests (`digest.py`) of the corrected reads and report rows, then timing (ref, new, new,
ref, output to /dev/null) on the same node.

## Result: needletail → mmft (branch mmft-reader)

Golden: 35 of 52 cases byte-identical, i.e. every valid input. The 17 that differ are intended:

| cases | v0.2.0 (needletail) | mmft |
|---|---|---|
| a16 spaces inside sequence lines | panics ("worker thread panicked") | skips the spaces; output = plain file |
| b01 b02 i10 bzip2 / xz input | read | refused: "bzip2 input is not supported; decompress with `bzip2 -dc`" |
| e1 e2 i8 empty or header-only file | error | empty output (header-only: one empty record), exit 0 |
| e3–e7 i9 bad input | error | error, clearer message (names the missing file; "Is a directory") |
| e8 i11 stdin `-` | "No such file" | mdax: refused with reason (reads input twice); irx: reads stdin |
| h1 h3 `--help` | | input formats described |
