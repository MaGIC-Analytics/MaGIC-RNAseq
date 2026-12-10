# KRAKEN_SCREEN_TABLE module test fixtures

Public data only: the magic-rnaseq Kraken positive control
(`magic-testdata/rnaseq/pipeline/samplesheet_kraken_positive.csv`: yeast reads of
nf-core/test-datasets plus, for `PRJ001_KPOS`, the sarscov2 test reads) screened against the
sarscov2 Kraken2 + Bracken test database of nf-core/test-datasets. Opaque sample IDs.

| Path | Content |
|---|---|
| `kraken2/PRJ001_KPOS.kraken2.report.txt` | Kraken2 report: 3608 unclassified, 98 classified read pairs (rank S: Severe acute respiratory syndrome-related coronavirus) |
| `kraken2/PRJ001_S02.kraken2.report.txt` | Kraken2 report with the unclassified line only (3978 read pairs, nothing classified) |
| `bracken/PRJ001_KPOS.tsv` | Bracken abundance table (rank S) |
| `star/PRJ001_KPOS.Log.final.out`, `star/PRJ001_S02.Log.final.out` | STAR final logs (library size; the unmapped pool) |
| `fastp/PRJ001_KPOS.fastp.json`, `fastp/PRJ001_S02.fastp.json` | fastp JSON reduced to `summary`, `filtering_result` and `read1_after_filtering` / `read2_after_filtering` `total_reads` and `total_bases` (the trimmed pool and library) |

Derivation (task 11c): a run of the pipeline on the positive-control samplesheet,

```bash
nfx nextflow run . -profile test,docker -c tests/bamqc_multiqc_no_de.config \
    --input "$MAGIC_TESTDATA_BASE/rnaseq/pipeline/samplesheet_kraken_positive.csv" \
    --save_bam --save_qc_files --outdir <out>
```

then the files copied from `<out>/kraken2/`, `<out>/bracken/` and `<out>/star/`, and each
`<out>/fastp/<id>.fastp.json` reduced with Python's `json` module to the keys above.
