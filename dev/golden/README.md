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

Full size (`real_sweep.sh`, 8 threads, ref = v0.2.0, new = d1bdb3f; times are ref, ref / new, new on one node):

| input | output | ref s | new s | peak RSS ref → new |
|---|---|---|---|---|
| nrCaeEleg92 HiFi FASTA, BGZF, 1.39 M reads | reads + 604,647 report rows identical | 296, 252 | 231, 210 | 0.5 → 1.5 GB |
| celegans_wga ONT FASTQ, gzip, 1.31 M reads | reads + 364,835 rows identical | 1213, 1226 | 1133, 1092 | 1.0 → 1.4 GB |
| aphelenchoides ONT FASTQ, gzip, 1.05 M reads | reads + 247,492 rows identical | 1082, 868 | 997, 779 | 0.8 → 1.6 GB |
| irx WBcel235 (100 Mb, gz) | byte-identical | 19.3, 15.7 | 14.9, 14.4 | 0.2 → 0.3 GB |
| irx ilVanAtal1 (~400 Mb, gz) | byte-identical | 45.6, 44.7 | 43.3, 44.2 | 0.3 → 0.3 GB |

stderr differed only in the per-worker `[PASS1] jobs=…` progress lines, which the normaliser now drops.

## mmft 0.9.0 + reader queue 2 batches/thread (min 32) vs main (mmft 0.6.2, queue 512)

Golden: 52/52 identical apart from the relabelled `[INIT] ... reader queue` line and mdax's own bzip2/xz
message. Full size, 8 threads (main, main / branch, branch, one node per library; corrected reads and report
rows identical, and identical to v0.2.0):

| input | main s | branch s | peak RSS main → branch |
|---|---|---|---|
| nrCaeEleg92 HiFi BGZF | 172, 165 | 165, 165 | 1.52, 1.50 → 0.56, 0.55 GB |
| celegans_wga ONT gzip | 939, 1427 | 1223, 1544 | 1.35, 1.52 → 0.63, 0.62 GB (times unreadable: node load rose during the job) |
| aphelenchoides ONT gzip | 945, 920 | 957, 964 | 1.62, 1.40 → 0.66, 0.61 GB |
