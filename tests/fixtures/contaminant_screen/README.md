# Contaminant-screen test fixtures

Small FASTQ fixtures for the `contaminant_screen` subworkflow tests, and the provenance of the
Kraken2 positive-control samplesheet in `magic-testdata`.

Commit pins of nf-core/test-datasets (as in `magic-testdata/rnaseq/pipeline/README.md`):

- `C = 626c8fab639062eade4b10747e919341cbf9b41a` (rnaseq data, yeast GSE110004 reads)
- `K = eb0cbf73c3f103f8aeda9878ba200e92b4d045d8` (modules data, sarscov2 reads and Kraken2 + Bracken database)

The local subworkflow tests of `bam_processing_qc`, `bigwig` and `contaminant_screen` read further
public fixtures from the `modules` branch pinned to `b875f9779b20a29b824bc4c28c6f6bde6635f110`
(the yeast BAM, genome, BED12 and GTF fixtures do not exist at `K`).

## Files

| File | Content | Derivation |
|---|---|---|
| `few_reads_1.fastq.gz` | The first 5 records of the public sarscov2 `test_1.fastq.gz`. They classify at rank `S` (5 reads), below Bracken's threshold of 10. | see below |
| `empty_1.fastq.gz` | A gzip stream of zero bytes: a valid `.gz` file without any FASTQ record. | see below |

```bash
K=eb0cbf73c3f103f8aeda9878ba200e92b4d045d8
curl -sfL -o test_1.fastq.gz https://raw.githubusercontent.com/nf-core/test-datasets/$K/data/genomics/sarscov2/illumina/fastq/test_1.fastq.gz
zcat test_1.fastq.gz | head -n 20 | gzip -n > few_reads_1.fastq.gz
printf '' | gzip -n > empty_1.fastq.gz
```

## `magic-testdata/rnaseq/pipeline/samplesheet_kraken_positive.csv`

The yeast test reads classify against nothing in the sarscov2 Kraken2 test database, so without a
positive control Bracken never runs in a pipeline test. The sheet has two samples:

- `PRJ001_KPOS`: two paired rows that `cat/fastq` merges into one sample. Row 1 is the yeast pair
  `C/testdata/GSE110004/SRR6357076_{1,2}.fastq.gz` (upstream `RAP1_IAA_30M_REP1`), so every BAM
  QC tool has aligned reads. Row 2 is the sarscov2 pair
  `K/data/genomics/sarscov2/illumina/fastq/test_{1,2}.fastq.gz` (100 read pairs, up to 150 nt).
  The sarscov2 reads do not map to yeast chromosome I, so they reach Kraken2 on the default
  `unmapped` input, classify at rank `S` and make Bracken run. Both rows are `reverse`.
- `PRJ001_S02`: the yeast pair `C/testdata/GSE110004/SRR6357072_{1,2}.fastq.gz` (upstream
  `WT_REP2`), `reverse`: the negative control (Kraken2 only, no Bracken).

Neither ID is in `metadata.csv`, so every run on this sheet loads `tests/bamqc_multiqc_no_de.config`
(`params.metadata = null`, `params.contrasts = null`).
