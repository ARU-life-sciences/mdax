#!/bin/bash
# make_corpus.sh DIR: build the golden-test inputs from the repo's data/ and irx_tests/ files.
# Nothing here is committed except this script; the corpus is about 40 MB.
set -euo pipefail
D=$1; R=$(cd "$(dirname "$0")/../.." && pwd); mkdir -p "$D"; cd "$D"
H=$R/data/chris_artefacts.fasta          # 57 real MDA HiFi reads, one-line FASTA
cp "$H" hifi.fa
gzip -c hifi.fa > hifi.fa.gz
mmft seq -w 0 hifi.fa -o hifi.bgzf.fa.gz         # BGZF
zstd -q -c hifi.fa > hifi.fa.zst
bzip2 -c hifi.fa > hifi.fa.bz2                   # needletail read these; mmft does not
xz -c hifi.fa > hifi.fa.xz
mmft wrap -w 60 hifi.fa > hifi_w60.fa
sed 's/$/\r/' hifi_w60.fa > hifi_w60_crlf.fa
awk '/^>/{print; next}{print tolower($0)}' hifi_w60.fa > hifi_lower.fa
head -c -1 hifi_w60.fa > hifi_nofinalnl.fa
awk '/^>/ && NR>1{print ""}{print}' hifi_w60.fa > hifi_blanklines.fa
awk 'BEGIN{srand(7)} /^>/{print; next}{s=$0; for(i=1;i<=length(s);i+=97){c=substr("NNNNRYKMSWN",int(rand()*11)+1,1); s=substr(s,1,i-1) c substr(s,i+1)} print s}' hifi.fa > hifi_iupac.fa
cat hifi.fa hifi.fa > hifi_dupids.fa
printf '>empty_record\n\n' | cat - hifi.fa > hifi_emptyrec.fa
awk '/^>/{print; next}{print substr($0,1,40) " " substr($0,41)}' hifi.fa > hifi_spaces.fa   # spaces inside sequence lines
sed '1s/  / \t/' hifi.fa > hifi_tabhead.fa
cp "$R/data/chris_artefacts_raw.fastq" hifi.fq
gzip -c hifi.fq > hifi.fq.gz
cp "$R/data/ci_truth/celegans_wga.fa.gz" ont_wga.fa.gz      # 500 public MDA ONT reads
cp "$R/data/ci_truth/aphelenchoides.fa.gz" ont_aph.fa.gz
cp "$R/data/test_foldback.fasta" synth_foldback.fa
cp "$R/data/test_reads.fa" synth_concat.fa
: > empty.fa
printf '>only_header\n' > header_only.fa
head -c 3000 hifi.fa.gz > truncated.fa.gz
printf 'hello world\nthis is not fasta\n' > not_fasta.txt
head -c 4096 /dev/urandom > junk.bin 2>/dev/null || true
mkdir -p a_directory
cp "$R/irx_tests/irx_truth.fa" asm.fa              # 125 contigs with planted IRs
gzip -c asm.fa > asm.fa.gz
mmft flatten asm.fa > asm_flat.fa                 # irx_truth.fa is wrapped at 80; this is one line per contig
