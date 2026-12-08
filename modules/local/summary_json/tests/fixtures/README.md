# SUMMARY_JSON module-local test fixtures

**Everything here is synthetic.** These files cover test cases of
`modules/local/summary_json/tests/main.nf.test` (magic-rnaseq) that the shared fixtures in
`magic-testdata/rnaseq/de/fixtures/` do not hold (PLAN.md 14.1 item 9, 14.11 item 17). Sample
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

## Contents

| Path | Derived from | Content | Test |
|---|---|---|---|
| `multiqc/thresholds/` | new | `PRJ044_S01`..`S06`, STAR and Salmon general statistics only; values above, equal to, between, equal to the warn value and just below the warn value of the test thresholds (70/60 %, 20000000/10000000 reads, 75/65 %) | thresholds, two tiers |
| `multiqc/custom_sections/` | main fixture | general-statistics sections and raw tables renamed (`aln_custom_anchor`, `quant_custom_anchor`, `custom_multiqc_star`, ...; `multiqc_kraken` keeps its name); plus a raw `multiqc_general_stats` table shaped like MultiQC 1.35's (module-prefixed keys such as `star-uniquely_mapped_percent`, `picard_mark_duplicates-PERCENT_DUPLICATION` times 100, FastQC mate rows `<id>_1` / `<id>_2`), which must add no sample and no value | lookup across sections |
| `multiqc/list_shape/` | main fixture | `report_general_stats_data` as a list of per-section dicts (older MultiQC) | lookup across sections |
| `multiqc/star_missing/` | main fixture | `PRJ042_S01` without `multimapped` anywhere; `PRJ042_S02` without `uniquely_mapped`; `PRJ042_S03` `multimapped` `NaN`; `PRJ042_S04` both counts only in the raw `multiqc_star` table; `PRJ042_S05` without any STAR key | one STAR count missing; missing metrics |
| `multiqc/nonfinite/` | main fixture | `NaN` (`PRJ042_S01` unique %), `Infinity` (`PRJ042_S02` Salmon %), the string `"0.5"` (`PRJ042_S03` duplication), `true` (`PRJ042_S04` `pct_unclassified`), `-Infinity` (`PRJ042_S06` `multimapped`) | non-finite and mistyped values |
| `multiqc/hostile_taxa/` | main fixture | species replaced so that `<script>alert(1)</script>`, a name with a newline and quotes, a 200-character name, `/home/user/secret.txt`, `http://host/x` and the legitimate `[Clostridium] scindens (strain A:1/2+)` occur, at most five species per sample | hostile taxon names |
| `multiqc/bad_ids/` | main fixture | three extra STAR rows with sample keys `PRJ042 S09` (space), `PRJ042/S10` (slash) and a 65-character key | failing sample IDs |
| `multiqc/many_samples/` | new | 1001 samples `PRJ045_S0001`..`S1001`, STAR general statistics only (compact JSON) | list caps |
| `multiqc/no_json/` | new | a directory without `multiqc_data.json` | structural failure |
| `sample_status/two_stages/` | new | `PRJ042_S07` `trimming`, `PRJ042_S08` `filtering` | dropped samples, both stages |
| `sample_status/s02_filtering/` | new | `PRJ042_S02` `filtering` (has Kraken data in the main fixture) | dropped at filtering, still screened |
| `sample_status/bad_header/` | new | header `sample step reason` | malformed sample_status |
| `sample_status/bad_reason/` | new | `reason` `low_quality` | malformed sample_status |
| `bundles/deseq2_edge/PRJ042.deseq2/` | ok `deseq2` metrics | manifest only: every boxed warning code in PLAN.md 14.11 item 13 order plus `vst_small_matrix_fallback` and `apeglm_fallback_ashr:treatedA_vs_control`, then two malformed warnings (`Bad Code`, `code:bad id;x`); `replicate_correlation` `bad group` 0.5, `control` 0.95, `treatedA` 0.85, `treatedB` n 1 null, `treatedC` n 0 null, `treatedD` n 3 null (C-locale order) | DE warnings and replication, edge cases (**invalid by design**: the two malformed warnings break the manifest schema) |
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
(checked by task 07 before the move; the validator is not part of magic-rnaseq).
