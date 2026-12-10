# SALMON_QC module test fixtures

| Path | Content | Derivation |
|---|---|---|
| `yeast/PRJ001_S01/`, `yeast/PRJ001_S03/` | `quant.sf` and `aux_info/meta_info.json` of two samples of the magic-rnaseq test profile (public yeast chromosome I data, nf-core/test-datasets; S01 paired-end, S03 single-end). Read with the shared GTF `magic-testdata/rnaseq/pipeline/reference/genes.chrI.gtf.gz`, which holds no rRNA gene. | Copied from `primary/salmon/<id>/` of a default `-profile test,docker` run of the pipeline (task 11c, Salmon 2.11.0) |
| `synthetic/` | Two synthetic samples (`PRJ042_R01` paired-end, 1000 assigned reads, 5 % nuclear rRNA, 10 % Mt rRNA, insert size 180.4567; `PRJ042_R02` single-end, 400 reads, 0.25 % nuclear rRNA, prior fragment length) with versioned transcript IDs, and four GTFs: `gencode.gtf` (`gene_type`, versioned IDs, gene, transcript and two exon lines per transcript), `ensembl.gtf` (`gene_biotype`, IDs without versions), `no_gene_type.gtf` (no gene-type attribute), `other_ids.gtf` (gene types, but no transcript of `quant.sf`) | `make_fixtures.py` (standard library only, deterministic; rewrites `synthetic/`) |

```bash
WS=/path/to/workspace
F="$WS/magic-rnaseq/modules/local/salmon_qc/tests/fixtures"
docker run --rm -u "$(id -u):$(id -g)" -v "$WS:$WS" -w "$F" \
    community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41 python make_fixtures.py
```
