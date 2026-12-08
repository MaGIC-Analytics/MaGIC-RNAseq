# FASTQ_PREPROCESS test fixtures

Small fixtures for `classify_strandedness.nf.test` and `main.nf.test`, plus the zero-read FASTQs
that tasks 10 and 12 also read in place. Public data or hand-written; every file is under 10 kB.

Commit pin of nf-core/test-datasets used below (the pin nf-core/rnaseq 3.28.0 uses):

```bash
T=https://raw.githubusercontent.com/nf-core/test-datasets/626c8fab639062eade4b10747e919341cbf9b41a
```

## Real Salmon 2.11.0 output

`salmon_2.11.0_reverse.json` and `salmon_2.11.0_forward.json` are the `lib_format_counts.json`
files written by Salmon 2.11.0 (`community.wave.seqera.io/library/salmon:2.11.0--989e01c80144b039`,
the image of the installed `salmon/quant` module) with `--skipQuant` and **no** `--libType`, for
GEO GSE110004 run SRR6357072 (paired-end, reverse-stranded), reads as given and with the mates
swapped. Index: the upstream transcriptome, no decoys. Made on 2026-12-08:

```bash
curl -sfLO "$T/reference/transcriptome.fasta"
curl -sfL  "$T/reference/genes.gtf.gz" | gunzip -c > genes.gtf
curl -sfLO "$T/testdata/GSE110004/SRR6357072_1.fastq.gz"
curl -sfLO "$T/testdata/GSE110004/SRR6357072_2.fastq.gz"
IMG=community.wave.seqera.io/library/salmon:2.11.0--989e01c80144b039
RUN="docker run --rm --network host -u $(id -u):$(id -g) -v $PWD:$PWD -w $PWD $IMG"
$RUN salmon index -t transcriptome.fasta -i idx
$RUN salmon quant --geneMap genes.gtf --index idx -1 SRR6357072_1.fastq.gz -2 SRR6357072_2.fastq.gz --skipQuant -o rev
$RUN salmon quant --geneMap genes.gtf --index idx -1 SRR6357072_2.fastq.gz -2 SRR6357072_1.fastq.gz --skipQuant -o fwd
```

The value of `read_files` (input file names) was then replaced by the string `"neutralised"`;
nothing else was changed. `num_assigned_fragments` is 41456 in both; `strand_mapping_bias` is
0.1182 (as given, reverse) and 0.8818 (mates swapped, forward).

## Hand-written JSON and text

Only the keys under test (`num_assigned_fragments`, `strand_mapping_bias`; per-format counts where
a test proves they are ignored):

| File | Content | Expected class (0.8 / 0.1 unless stated) |
|---|---|---|
| `bias_0.0.json` | n 1000, bias 0.0 | reverse (a present zero is a value) |
| `bias_1.0.json` | n 1000, bias 1.0 | forward |
| `bias_0.5.json` | n 1000, bias 0.5 | unstranded |
| `bias_0.7.json` | n 1000, bias 0.7 | undetermined (70 / 30) |
| `bias_0.75.json` | n 1000, bias 0.75 | forward with thresholds 0.75 / 0.25 (inclusive) |
| `bias_0.625.json` | n 1000, bias 0.625 | unstranded with thresholds 0.75 / 0.25 (inclusive) |
| `missing_bias.json` | n 1000, no bias, `ISR` 1000 | undetermined |
| `null_bias.json` | n 1000, bias `null`, `ISR` 1000 | undetermined |
| `missing_count.json` | bias 0.0, no n | undetermined |
| `zero_count.json` | n 0, bias 0.0 | undetermined |
| `per_format_ignored.json` | n 1000, bias 0.0, `ISF` 999999, `ISR` 0 | reverse |
| `empty.json` | zero bytes (what the `salmon/quant` stub writes) | undetermined |
| `not_json.txt` | one line of text | undetermined |

## Zero-read FASTQs

Both are single-end, gzipped with `gzip -n` (stable bytes), with neutral read IDs `read1`,
`read2`, ...

`zero_after_trim.fastq.gz`: the first 20 records of SRR6357073_1 with every read and quality
string cut to 10 nt, below fastp's default `--length_required 15`, so fastp's default filters
remove every read. **Contract:** tasks 10 and 12 read this file in place under this name; keep
it single-end and reduced to zero reads by fastp's default filters.

```bash
curl -sfL "$T/testdata/GSE110004/SRR6357073_1.fastq.gz" | zcat | head -n 80 \
  | awk 'NR % 4 == 1 { print "@read" (NR + 3) / 4; next } NR % 4 == 3 { print "+"; next } { print substr($0, 1, 10) }' \
  | gzip -n > zero_after_trim.fastq.gz
```

`zero_after_bbsplit.fastq.gz`: 200 reads of 100 nt (quality `I`) cut every 145 bp from the
sarscov2 genome that task 08's `magic-testdata/rnaseq/pipeline/bbsplit_fasta_list.txt` lists as a
non-primary BBSplit reference. The reads pass fastp, and BBSplit assigns all of them away from the
primary genome (yeast chromosome I), so its primary output holds no record (test B14).

```bash
curl -sfL "$T/reference/GCA_009858895.3_ASM985889v3_genomic.200409.fna" \
  | awk '!/^>/ { printf "%s", toupper($0) } END { print "" }' \
  | awk '{ q = ""; for (j = 0; j < 100; j++) q = q "I";
           for (i = 0; i < 200; i++) print "@read" (i + 1) "\n" substr($0, i * 145 + 1, 100) "\n+\n" q }' \
  | gzip -n > zero_after_bbsplit.fastq.gz
```
