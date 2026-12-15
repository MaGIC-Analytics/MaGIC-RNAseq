# SUMMARY_JSON module-local test fixtures

**Everything here is synthetic, except `pipeline/`.** These files cover test cases of
`modules/local/summary_json/tests/main.nf.test` (magic-rnaseq) that the shared fixtures in
`magic-testdata/rnaseq/de/fixtures/` do not hold. Sample
IDs are opaque (`PRJ042_S01`, `PRJ044_S01`, `PRJ045_S0001`); no real data, names or paths
(`/home/user/secret.txt` and `http://host/x` are hostile test strings, not real locations).

## Derivation

Every file except this README and the script is written by `make_fixtures.py` (standard library
only, deterministic) from two shared fixtures: `fixtures/multiqc_data/multiqc_data.json` and
`fixtures/bundles_synthetic/ok/PRJ042.deseq2/manifest.json` of `magic-testdata`:

```bash
WS=/path/to/workspace
PY_IMG=community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41
F="$WS/magic-rnaseq/modules/local/summary_json/tests/fixtures"
docker run --rm -u "$(id -u):$(id -g)" -v "$WS:$WS" -w "$F" "$PY_IMG" python make_fixtures.py "$WS/magic-testdata"
```

The script deletes and rewrites `multiqc/`, `sample_status/` and `bundles/`.

**Kraken screening table.** `SUMMARY_JSON` reads the Kraken
block from the screening table that the pipeline's `KRAKEN_SCREEN_TABLE` module gives MultiQC
(`report_saved_raw_data.multiqc_kraken_screening_table`, one row per screened sample). The shared
main fixture has no such table, so the script derives one (`screen_rows`) for `main_screen/` and
the fixtures built from it: rows from the fixture's own `multiqc_kraken` counts (rank `S`, top
five) and `multiqc_star` counts; `reads_screened` = `U` + `R`; `library_reads` = STAR
`total_reads`; `screened_pool_reads` = `total_reads` - `uniquely_mapped` - `multimapped`
(absent when a count is missing, as for `PRJ042_S05`); `pct_screened` = reads / `reads_screened`
x 100; `pct_library` = `pct_screened` x pool / library; four decimals. `PRJ042_S03` has no `U`
line (Bracken-style): it gets the Kraken2 unclassified count 125000 and `counts_from` `Bracken`.
`PRJ042_S06` has no row.

## Contents

| Path | Derived from | Content | Test |
|---|---|---|---|
| `multiqc/main_screen/` | main fixture | the main fixture plus the screening table described above; expected Kraken blocks: S01 1000000 screened, 71.3 % unclassified, Homo sapiens 12.4 % screened / 0.97 % library; S02 82.0 %, the `<img` taxon second (replaced by `name_1`); S03 625000, 20.0 %, Homo sapiens 64.0 / 32.0; S04 65.0 %, Homo sapiens 21.0 / 2.31; S05 90.0 %, `pct_library` null; S06 `no_data` | most happy paths, dropped samples, Bracken-style sample |
| `multiqc/bbsplit/` | `main_screen` | `main_screen` plus a BBSplit table as the pipeline's `BBSPLIT_TABLE` gives MultiQC (`report_saved_raw_data.multiqc_bbsplit_kept_table`): `PRJ042_S01` pairs, 30000000 in, 21500000 kept (500000 of them ambiguous), 8000000 to other genomes only, 500000 unassigned (1.67 %), `human` 8500000 (28.3333 %), `sarscov2` 0; `PRJ042_S02` 1000000 in, 0 kept, all `human`; `PRJ042_S03` a genome named `<img src=x onerror=alert(1)>` (replaced by `name_2`) and an unassigned count that breaks the read balance (12345 instead of 10000), so the summary's three balance fields are null; `PRJ042_S04` reads (single-end) and 21 genomes `g01`..`g21` (cap 20); `PRJ042_S05` no `bbsplit_reads_in`, so no shares and no unassigned count; the other rows carry `bbsplit_reads_ambiguous`, `bbsplit_reads_other_only`, `bbsplit_reads_unassigned` and `bbsplit_pct_unassigned` with `reads_in = kept + other_only + unassigned`; `PRJ042_S06` no row (`no_data`) | BBSplit block |
| `multiqc/none_quantified/` | new | FastQC and fastp general statistics of `PRJ042_S07` and `PRJ042_S08` only, and MultiQC's failed-samples table; no STAR, Picard or Kraken data (used with `sample_status/two_stages/`) | no sample quantified |
| `multiqc/thresholds/` | new | `PRJ044_S01`..`S06`, STAR and Salmon general statistics only; values above, equal to, between, equal to the warn value and just below the warn value of the test thresholds (70/60 %, 20000000/10000000 reads, 75/65 %) | thresholds, two tiers |
| `multiqc/custom_sections/` | `main_screen` | general-statistics sections and raw tables renamed (`aln_custom_anchor`, `quant_custom_anchor`, `custom_multiqc_star`, ...; `multiqc_kraken` keeps its name); plus a raw `multiqc_general_stats` table shaped like MultiQC 1.35's (module-prefixed keys such as `star-uniquely_mapped_percent`, `picard_mark_duplicates-PERCENT_DUPLICATION` times 100, FastQC mate rows `<id>_1` / `<id>_2`), which must add no sample and no value; the screening table is renamed `custom_multiqc_kraken_screening_table` (found by its `reads_screened` key, not its name) | lookup across sections |
| `multiqc/list_shape/` | `main_screen` | `report_general_stats_data` as a list of per-section dicts (older MultiQC) | lookup across sections |
| `multiqc/star_missing/` | main fixture | `PRJ042_S01` without `multimapped` anywhere; `PRJ042_S02` without `uniquely_mapped`; `PRJ042_S03` `multimapped` `NaN`; `PRJ042_S04` both counts only in the raw `multiqc_star` table; `PRJ042_S05` without any STAR key | one STAR count missing; missing metrics |
| `multiqc/nonfinite/` | `main_screen` | `NaN` (`PRJ042_S01` unique %, `PRJ042_S01` `top1_pct_library`), `Infinity` (`PRJ042_S02` Salmon %, which SUMMARY_JSON does not read), the string `"0.5"` (`PRJ042_S03` duplication), the string `"1000000"` (`PRJ042_S02` `reads_screened`), `true` (`PRJ042_S04` `pct_unclassified` and `unclassified_pct`), `-Infinity` (`PRJ042_S06` `multimapped`) | non-finite and mistyped values |
| `multiqc/hostile_taxa/` | main fixture | species replaced so that `<script>alert(1)</script>`, a name with a newline and quotes, a 200-character name, `/home/user/secret.txt`, `http://host/x` and the legitimate `[Clostridium] scindens (strain A:1/2+)` occur, at most five species per sample; the screening table is derived from these counts, so the hostile names reach it | hostile taxon names |
| `multiqc/bad_ids/` | main fixture | three extra STAR rows with sample keys `PRJ042 S09` (space), `PRJ042/S10` (slash) and a 65-character key | failing sample IDs |
| `multiqc/many_samples/` | new | 1001 samples `PRJ045_S0001`..`S1001`, STAR general statistics only (compact JSON) | list caps |
| `multiqc/no_json/` | new | a directory without `multiqc_data.json` | structural failure |
| `sample_status/two_stages/` | new | `PRJ042_S07` `trimming`, `PRJ042_S08` `filtering` | dropped samples, both stages |
| `sample_status/s02_filtering/` | new | `PRJ042_S02` `filtering` (has Kraken data in the main fixture) | dropped at filtering, still screened |
| `sample_status/bad_header/` | new | header `sample step reason` | malformed sample_status |
| `sample_status/bad_reason/` | new | `reason` `low_quality` | malformed sample_status |
| `bundles/deseq2_edge/PRJ042.deseq2/` | ok `deseq2` metrics | manifest only: every boxed warning code plus two others, in this order: `samples_missing_from_matrix:3`, `design_unfittable_after_drop`, `low_replication:treatedA_vs_control`, `contrast_skipped_low_replicates:treatedB_vs_control`, `contrast_skipped_unfittable_design:batch_effect`, `dispersion_fit_fallback`, `vst_small_matrix_fallback`, `vst_log2_fallback`, `apeglm_fallback_ashr:treatedA_vs_control`; then two malformed warnings (`Bad Code`, `code:bad id;x`); `replicate_correlation` `bad group` 0.5, `control` 0.95, `treatedA` 0.85, `treatedB` n 1 null, `treatedC` n 0 null, `treatedD` n 3 null (C-locale order) | DE warnings and replication, edge cases (**invalid by design**: the two malformed warnings break the manifest schema) |
| `bundles/deseq2_edge_no_bad_group/PRJ042.deseq2/` | the above | the same without the `bad group` entry | the same (invalid by design: malformed warnings) |
| `bundles/deseq2_many_groups/PRJ042.deseq2/` | ok `deseq2` contrasts | 51 valid groups `g01`..`g51`; `g51` holds the lowest value 0.5 | many groups (valid) |
| `bundles/deseq2_many_contrasts/PRJ042.deseq2/` | new | 201 tested contrasts `c001_vs_control`..`c201_vs_control` | list caps (**invalid by design**: more than 200 contrasts) |
| `bundles/deseq2_no_genes/PRJ042.deseq2/` | new | `empty` / `no_genes_pass_filter`, no contrasts, three groups with null correlation | empty with the second reason (valid) |
| `bundles/not_json/PRJ042.deseq2/` | new | a truncated `manifest.json` | structural failure (invalid by design) |
| `bundles/pathway_hostile/PRJ042.pathway/` | new | `top_pathways` with the hostile gene-set names of the taxon test (newline and quotes, 200 characters, path, URL, `<script>`) and the legitimate bracketed name | hostile gene-set names (valid) |
| `bundles/pathway_vocab/PRJ042.pathway/` | new | `db` `Bad-DB` and `my_sets_v2`, `method` `fisher`, `direction` `all` | vocabulary (**invalid by design**: method and direction break the manifest schema) |
| `bundles/second_pathway/PRJ042b.pathway/` | new | a second, valid `pathway` manifest under another directory name | structural failure: two pathway bundles |

The bundles hold `manifest.json` only (`artifacts: []`): `SUMMARY_JSON` never opens another
bundle file. Valid ones pass magic-modules' `python3 tests/schemas/validate_manifest.py`
(checked when the fixtures were written; the validator is not part of magic-rnaseq).

## `pipeline/` (real data, not written by the script)

`pipeline/kraken_positive/multiqc_data.json` is real MultiQC 1.35 output of the pipeline's Kraken
positive control (public data: `magic-testdata/rnaseq/pipeline/samplesheet_kraken_positive.csv`
against the sarscov2 Kraken2 + Bracken test database), reduced to what SUMMARY_JSON reads:
`config_version`, the general-statistics sections `star`, `picard` and `kraken`, and the raw
tables `multiqc_star`, `multiqc_picard_dups`, `multiqc_kraken` and
`multiqc_kraken_screening_table` (no paths). `PRJ001_KPOS`: Bracken ran, 3706 read pairs screened,
97.36 % unclassified, Severe acute respiratory syndrome-related coronavirus 2.64 % of the screened
reads and 0.20 % of the library; `PRJ001_S02`: 3978 screened, nothing classified. Derivation:

```bash
nfx nextflow run . -profile test,docker -c tests/bamqc_multiqc_no_de.config \
    --input "$MAGIC_TESTDATA_BASE/rnaseq/pipeline/samplesheet_kraken_positive.csv" --outdir <out>
python3 - <out>/multiqc/multiqc_data/multiqc_data.json pipeline/kraken_positive/multiqc_data.json <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
gen = {k: v for k, v in d["report_general_stats_data"].items() if k in ("star", "picard", "kraken")}
raw = {k: v for k, v in d["report_saved_raw_data"].items()
       if k in ("multiqc_star", "multiqc_picard_dups", "multiqc_kraken", "multiqc_kraken_screening_table")}
out = {"config_version": d.get("config_version"), "report_general_stats_data": gen, "report_saved_raw_data": raw}
open(sys.argv[2], "w").write(json.dumps(out, indent=2, sort_keys=True) + "\n")
PY
```
