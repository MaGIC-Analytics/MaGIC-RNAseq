#!/usr/bin/env python3
"""Write the module-local SUMMARY_JSON test fixtures (all synthetic; see README.md).

Usage: python make_fixtures.py MAGIC_TESTDATA_BASE

Reads the shared main MultiQC fixture and the shared ok/ deseq2 manifest from the magic-testdata
checkout given as the argument, and writes every fixture below this script's directory.
Deterministic: same input, same bytes. Standard library only.
"""

import copy
import json
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def write_json(path, data, allow_nan=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, allow_nan=allow_nan) + "\n", encoding="utf-8")


def write_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def manifest(module, status="ok", reason=None, metrics=None, warnings=None, analysis_id="PRJ042"):
    return {
        "schema_version": "1.0",
        "module": module,
        "analysis_id": analysis_id,
        "status": status,
        "status_reason": reason,
        "params": {},
        "artifacts": [],
        "metrics": metrics if metrics is not None else {},
        "warnings": warnings if warnings is not None else [],
    }


# The Kraken screening table (KRAKEN_SCREEN_TABLE custom content, PLAN.md 14.16 item 17) as
# MultiQC 1.35 stores it: report_saved_raw_data["multiqc_kraken_screening_table"], one row per
# screened sample. Rows are derived from a fixture's multiqc_kraken counts (rank S) and multiqc_star
# counts: reads_screened = unclassified + root; library_reads = STAR total_reads; screened pool =
# total_reads - uniquely_mapped - multimapped (absent when a count is missing); a sample without a
# U line (the Bracken-style PRJ042_S03) gets the Kraken2 unclassified count 125000 and counts from
# Bracken. Values are rounded to four decimals, as the module writes them.
SCREEN_TABLE = "multiqc_kraken_screening_table"
BRACKEN_UNCLASSIFIED = 125000


def screen_rows(mqc):
    kraken = mqc["report_saved_raw_data"]["multiqc_kraken"]
    star = mqc["report_saved_raw_data"]["multiqc_star"]
    rows = {}
    for sample in sorted(kraken):
        counts = kraken[sample]
        unclassified = counts.get("U", {}).get("unclassified")
        bracken = unclassified is None
        if bracken:
            unclassified = BRACKEN_UNCLASSIFIED
        screened = unclassified + counts["R"]["root"]
        st = star.get(sample, {})
        library = st.get("total_reads")
        pool = None
        if library is not None and st.get("uniquely_mapped") is not None and st.get("multimapped") is not None:
            pool = library - st["uniquely_mapped"] - st["multimapped"]
        row = {"reads_screened": screened, "unclassified_pct": round(100.0 * unclassified / screened, 4)}
        if pool is not None:
            row["screened_pool_reads"] = int(pool)
        if library is not None:
            row["library_reads"] = int(library)
        row["counts_from"] = "Bracken" if bracken else "Kraken2"
        row["rank"] = "S"
        taxa = sorted(counts.get("S", {}).items(), key=lambda item: (-item[1], item[0]))
        for i, (name, reads) in enumerate(taxa[:5], start=1):
            share = 100.0 * reads / screened
            row["top%d_name" % i] = name
            row["top%d_reads" % i] = reads
            row["top%d_pct_screened" % i] = round(share, 4)
            if pool is not None and library:
                row["top%d_pct_library" % i] = round(share * pool / library, 4)
        rows[sample] = row
    return rows


def with_screen(mqc):
    out = copy.deepcopy(mqc)
    out["report_saved_raw_data"][SCREEN_TABLE] = screen_rows(out)
    return out


def main():
    base = Path(sys.argv[1])
    de = base / "rnaseq" / "de" / "fixtures"
    main_mqc = json.loads((de / "multiqc_data" / "multiqc_data.json").read_text(encoding="utf-8"))
    ok_deseq2 = json.loads((de / "bundles_synthetic" / "ok" / "PRJ042.deseq2" / "manifest.json").read_text(encoding="utf-8"))

    for sub in ("multiqc", "sample_status", "bundles"):
        shutil.rmtree(HERE / sub, ignore_errors=True)

    gen = "report_general_stats_data"
    raw = "report_saved_raw_data"

    # -- the main fixture plus the Kraken screening table -------------------------------------------
    main_screen = with_screen(main_mqc)
    write_json(HERE / "multiqc" / "main_screen" / "multiqc_data.json", main_screen)

    # -- thresholds: two-tier flags with values at, above, between and just below the limits ----
    rows = {
        #            uniq %   uniquely_mapped  multimapped  salmon %
        "PRJ044_S01": (75.0, 20000000.0, 5000000.0, 80.0),   # all pass
        "PRJ044_S02": (70.0, 19000000.0, 1000000.0, 75.0),   # all equal to the pass value
        "PRJ044_S03": (65.0, 14000000.0, 1000000.0, 70.0),   # all between: warn
        "PRJ044_S04": (60.0, 9000000.0, 1000000.0, 65.0),    # all equal to the warn value
        "PRJ044_S05": (59.99, 20000000.0, 5000000.0, 80.0),  # alignment just below warn: fail
        "PRJ044_S06": (75.0, 9999998.0, 1.0, 64.99),         # depth and salmon just below warn: fail
    }
    thresholds = {gen: {"star": {}, "salmon": {}}}
    for sample, (pct, um, mm, salmon) in rows.items():
        thresholds[gen]["star"][sample] = {"uniquely_mapped_percent": pct, "uniquely_mapped": um, "multimapped": mm}
        thresholds[gen]["salmon"][sample] = {"percent_mapped": salmon}
    write_json(HERE / "multiqc" / "thresholds" / "multiqc_data.json", thresholds)

    # -- custom section names (general statistics and raw tables; multiqc_kraken keeps its name) --
    renames = {"fastqc_raw": "reads_before", "fastp": "trim_custom", "fastqc_trimmed": "reads_after",
               "star": "aln_custom_anchor", "salmon": "quant_custom_anchor", "samtools": "bam_stats",
               "picard": "dup_custom_anchor", "qualimap": "rna_qc", "kraken": "contaminant_custom_anchor"}
    custom = copy.deepcopy(main_screen)
    custom[gen] = {renames[k]: v for k, v in main_screen[gen].items()}
    custom[raw] = {("multiqc_kraken" if k == "multiqc_kraken" else "custom_" + k): v for k, v in main_screen[raw].items()}
    # MultiQC 1.35 also saves a raw multiqc_general_stats table whose keys carry a module prefix
    # (picard_mark_duplicates-PERCENT_DUPLICATION already times 100) and whose rows include FastQC
    # mates <id>_1/<id>_2 (task 10's magic-rnaseq/tests/reference/multiqc_general_stats_keys.json).
    # Prefixed keys are not the metric keys, so this table adds no sample and no value.
    stats = {}
    for section, rows in main_mqc[gen].items():
        for sample, metrics in rows.items():
            for key, value in metrics.items():
                prefixed = ("picard_mark_duplicates" if section == "picard" else section) + "-" + key
                if key == "PERCENT_DUPLICATION":
                    value = value * 100
                stats.setdefault(sample, {})[prefixed] = value
            if section.startswith("fastqc"):
                for mate in ("_1", "_2"):
                    stats.setdefault(sample + mate, {})[section + "-percent_gc"] = 48.0
    custom[raw]["multiqc_general_stats"] = stats
    write_json(HERE / "multiqc" / "custom_sections" / "multiqc_data.json", custom)

    # -- list shape of report_general_stats_data (older MultiQC) ------------------------------------
    listed = copy.deepcopy(main_screen)
    listed[gen] = [v for v in main_screen[gen].values()]
    write_json(HERE / "multiqc" / "list_shape" / "multiqc_data.json", listed)

    # -- STAR counts missing ------------------------------------------------------------------------
    star = copy.deepcopy(main_mqc)
    for table in (star[gen]["star"], star[raw]["multiqc_star"]):
        for key in ("multimapped", "multimapped_percent", "mapped", "mapped_percent"):
            table["PRJ042_S01"].pop(key, None)                       # S01: no multimapped anywhere
        table["PRJ042_S02"].pop("uniquely_mapped", None)             # S02: no uniquely_mapped anywhere
        table["PRJ042_S03"]["multimapped"] = float("nan")            # S03: multimapped NaN everywhere
        table.pop("PRJ042_S05", None)                                # S05: no STAR key at all
    for key in ("uniquely_mapped", "multimapped"):
        star[gen]["star"]["PRJ042_S04"].pop(key)                     # S04: counts in the raw table only
    write_json(HERE / "multiqc" / "star_missing" / "multiqc_data.json", star, allow_nan=True)

    # -- non-finite and mistyped metric values ------------------------------------------------------
    nonfinite = copy.deepcopy(main_screen)
    for table in (nonfinite[gen]["star"], nonfinite[raw]["multiqc_star"]):
        table["PRJ042_S01"]["uniquely_mapped_percent"] = float("nan")
        table["PRJ042_S06"]["multimapped"] = float("-inf")
    for table in (nonfinite[gen]["salmon"], nonfinite[raw]["multiqc_salmon"]):
        table["PRJ042_S02"]["percent_mapped"] = float("inf")
    for table in (nonfinite[gen]["picard"], nonfinite[raw]["multiqc_picard_dups"]):
        table["PRJ042_S03"]["PERCENT_DUPLICATION"] = "0.5"
    nonfinite[gen]["kraken"]["PRJ042_S04"]["pct_unclassified"] = True
    nonfinite[raw][SCREEN_TABLE]["PRJ042_S04"]["unclassified_pct"] = True
    nonfinite[raw][SCREEN_TABLE]["PRJ042_S01"]["top1_pct_library"] = float("nan")
    nonfinite[raw][SCREEN_TABLE]["PRJ042_S02"]["reads_screened"] = "1000000"
    write_json(HERE / "multiqc" / "nonfinite" / "multiqc_data.json", nonfinite, allow_nan=True)

    # -- hostile taxon names, at most five species per sample so the cap hides none -----------------
    hostile = copy.deepcopy(main_mqc)
    kr = hostile[raw]["multiqc_kraken"]
    kr["PRJ042_S01"]["S"] = {"Homo sapiens": 124000, "<script>alert(1)</script>": 40000,
                             "Cutibacterium acnes": 25000, "Staphylococcus epidermidis": 12000}
    kr["PRJ042_S03"]["S"] = {"Homo sapiens": 400000, 'line one\nsay "two" and \'three\'': 50000}
    kr["PRJ042_S04"]["S"] = {"Homo sapiens": 210000, "A" + "b" * 199: 60000,
                             "[Clostridium] scindens (strain A:1/2+)": 30000}
    kr["PRJ042_S05"]["S"] = {"Homo sapiens": 70000, "/home/user/secret.txt": 12000, "http://host/x": 8000}
    hostile[raw][SCREEN_TABLE] = screen_rows(hostile)
    write_json(HERE / "multiqc" / "hostile_taxa" / "multiqc_data.json", hostile)

    # -- the main fixture plus the Kraken screening table and a BBSplit table (PLAN.md 14.17 item 1)
    # BBSPLIT_TABLE custom content as MultiQC stores it: report_saved_raw_data
    # ["multiqc_bbsplit_kept_table"], counts in pairs (paired-end) or reads (single-end):
    # S01 pairs, 2 genomes; S02 everything assigned elsewhere; S03 a hostile genome name;
    # S04 reads (single-end) and 21 genomes (cap 20); S05 no reads_in (log not parsed), so no
    # shares; S06 no row (no_data).
    bbsplit = copy.deepcopy(main_screen)
    genomes2 = [("human", 9000000, 30.0), ("sarscov2", 0, 0.0)]

    def bbsplit_row(reads_in, kept, unit, genomes, ambiguous=0, other_only=0, unassigned=None):
        # reads_in = kept + other_only + unassigned (BBSPLIT_TABLE's read balance, PLAN.md 14.17 item 16)
        row = {}
        if reads_in is not None:
            row["bbsplit_reads_in"] = reads_in
        row["bbsplit_reads_kept"] = kept
        if reads_in:
            row["bbsplit_pct_kept"] = round(100.0 * kept / reads_in, 4)
        row["bbsplit_reads_ambiguous"] = ambiguous
        row["bbsplit_reads_other_only"] = other_only
        if reads_in is not None:
            row["bbsplit_reads_unassigned"] = reads_in - kept - other_only if unassigned is None else unassigned
        if reads_in:
            row["bbsplit_pct_unassigned"] = round(100.0 * (reads_in - kept - other_only) / reads_in, 4)
        row["bbsplit_unit"] = unit
        for i, (name, reads, share) in enumerate(genomes, start=1):
            row["genome" + str(i) + "_name"] = name
            row["genome" + str(i) + "_reads"] = reads
            if reads_in:
                row["genome" + str(i) + "_pct"] = share
        return row

    bbsplit[raw]["multiqc_bbsplit_kept_table"] = {
        "PRJ042_S01": bbsplit_row(30000000, 21500000, "pairs", [("human", 8500000, 28.3333), ("sarscov2", 0, 0.0)],
                                  ambiguous=500000, other_only=8000000),
        "PRJ042_S02": bbsplit_row(1000000, 0, "pairs", [("human", 1000000, 100.0), ("sarscov2", 0, 0.0)], other_only=1000000),
        "PRJ042_S03": bbsplit_row(8000000, 6000000, "pairs", [("<img src=x onerror=alert(1)>", 2000000, 25.0), ("sarscov2", 0, 0.0)],
                                  other_only=1990000, unassigned=12345),
        "PRJ042_S04": bbsplit_row(12000000, 11000000, "reads", [("g" + str(i).zfill(2), i, round(100.0 * i / 12000000, 4)) for i in range(1, 22)], other_only=231),
        "PRJ042_S05": bbsplit_row(None, 5000000, "pairs", genomes2, ambiguous=100000, other_only=8900000),
    }
    write_json(HERE / "multiqc" / "bbsplit" / "multiqc_data.json", bbsplit)

    # -- no sample quantified (PLAN.md 14.17 item 3): FastQC and fastp rows of the two samples of
    # sample_status/two_stages only, and MultiQC's failed-samples table; no STAR, Picard or Kraken
    none = {
        gen: {"fastqc_raw": {"PRJ042_S07": {"total_sequences": 20.0}, "PRJ042_S08": {"total_sequences": 200.0}},
              "fastp": {"PRJ042_S07": {"filtering_result_passed_filter_reads": 0.0},
                        "PRJ042_S08": {"filtering_result_passed_filter_reads": 200.0}}},
        raw: {"multiqc_failed_samples_table": {"PRJ042_S07": {"stage": "trimming", "reason": "no_reads"},
                                               "PRJ042_S08": {"stage": "filtering", "reason": "no_reads"}}},
    }
    write_json(HERE / "multiqc" / "none_quantified" / "multiqc_data.json", none)

    # -- sample IDs that fail the ID pattern --------------------------------------------------------
    bad = copy.deepcopy(main_mqc)
    for sample in ("PRJ042 S09", "PRJ042/S10", "P" * 65):
        bad[gen]["star"][sample] = {"uniquely_mapped_percent": 90.0, "uniquely_mapped": 31000000.0, "multimapped": 1000000.0}
    write_json(HERE / "multiqc" / "bad_ids" / "multiqc_data.json", bad)

    # -- 1001 samples (list cap of samples[]) -------------------------------------------------------
    many = {gen: {"star": {}}}
    for i in range(1, 1002):
        many[gen]["star"]["PRJ045_S%04d" % i] = {"uniquely_mapped_percent": 90.0, "uniquely_mapped": 31000000.0, "multimapped": 1000000.0}
    path = HERE / "multiqc" / "many_samples" / "multiqc_data.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(many, separators=(",", ":")) + "\n", encoding="utf-8")

    # -- a directory without multiqc_data.json ------------------------------------------------------
    write_text(HERE / "multiqc" / "no_json" / "not_multiqc.txt", "This directory holds no multiqc_data.json.\n")

    # -- sample_status variants ---------------------------------------------------------------------
    header = "sample\tstage\treason\n"
    write_text(HERE / "sample_status" / "two_stages" / "failed_samples.tsv",
               header + "PRJ042_S07\ttrimming\tno_reads\nPRJ042_S08\tfiltering\tno_reads\n")
    write_text(HERE / "sample_status" / "s02_filtering" / "failed_samples.tsv",
               header + "PRJ042_S02\tfiltering\tno_reads\n")
    write_text(HERE / "sample_status" / "bad_header" / "failed_samples.tsv",
               "sample\tstep\treason\nPRJ042_S07\ttrimming\tno_reads\n")
    write_text(HERE / "sample_status" / "bad_reason" / "failed_samples.tsv",
               header + "PRJ042_S07\ttrimming\tlow_quality\n")

    # -- deseq2 manifests (manifest-only bundles: SUMMARY_JSON reads nothing else) ------------------
    every_code = [
        "samples_missing_from_matrix:3",
        "design_unfittable_after_drop",
        "low_replication:treatedA_vs_control",
        "contrast_skipped_low_replicates:treatedB_vs_control",
        "contrast_skipped_unfittable_design:batch_effect",
        "dispersion_fit_fallback",
        "vst_small_matrix_fallback",
        "vst_log2_fallback",
        "apeglm_fallback_ashr:treatedA_vs_control",
    ]
    tested = [c for c in ok_deseq2["metrics"]["contrasts"] if c["contrast_id"] == "treatedA_vs_control"]
    groups = [
        {"group": "bad group", "n": 2, "min_spearman": 0.5},
        {"group": "control", "n": 3, "min_spearman": 0.95},
        {"group": "treatedA", "n": 3, "min_spearman": 0.85},
        {"group": "treatedB", "n": 1, "min_spearman": None},
        {"group": "treatedC", "n": 0, "min_spearman": None},
        {"group": "treatedD", "n": 3, "min_spearman": None},
    ]
    edge_warnings = every_code + ["Bad Code", "code:bad id;x"]
    write_json(HERE / "bundles" / "deseq2_edge" / "PRJ042.deseq2" / "manifest.json",
               manifest("deseq2", metrics={"n_samples": 6, "n_genes": 30, "contrasts": tested,
                                           "replicate_correlation": groups}, warnings=edge_warnings))
    write_json(HERE / "bundles" / "deseq2_edge_no_bad_group" / "PRJ042.deseq2" / "manifest.json",
               manifest("deseq2", metrics={"n_samples": 6, "n_genes": 30, "contrasts": tested,
                                           "replicate_correlation": groups[1:]}, warnings=edge_warnings))

    many_groups = [{"group": "g%02d" % i, "n": 2, "min_spearman": 0.95} for i in range(1, 51)]
    many_groups.append({"group": "g51", "n": 2, "min_spearman": 0.5})
    write_json(HERE / "bundles" / "deseq2_many_groups" / "PRJ042.deseq2" / "manifest.json",
               manifest("deseq2", metrics={"n_samples": 6, "n_genes": 30, "contrasts": ok_deseq2["metrics"]["contrasts"],
                                           "replicate_correlation": many_groups}))

    many_contrasts = [{"contrast_id": "c%03d_vs_control" % i, "n_tested": 30, "n_up": i % 7, "n_down": i % 5,
                       "alpha": 0.05, "lfc_threshold": 1.0} for i in range(1, 202)]
    write_json(HERE / "bundles" / "deseq2_many_contrasts" / "PRJ042.deseq2" / "manifest.json",
               manifest("deseq2", metrics={"n_samples": 6, "n_genes": 30, "contrasts": many_contrasts}))

    write_json(HERE / "bundles" / "deseq2_no_genes" / "PRJ042.deseq2" / "manifest.json",
               manifest("deseq2", status="empty", reason="no_genes_pass_filter",
                        metrics={"n_samples": 6, "n_genes": 30, "contrasts": [],
                                 "replicate_correlation": [{"group": "control", "n": 2, "min_spearman": None},
                                                           {"group": "treatedA", "n": 2, "min_spearman": None},
                                                           {"group": "treatedB", "n": 2, "min_spearman": None}]}))

    write_text(HERE / "bundles" / "not_json" / "PRJ042.deseq2" / "manifest.json", '{"schema_version": "1.0", "module": "deseq2",\n')

    # -- pathway manifests -------------------------------------------------------------------------
    hostile_names = [
        'line one\nsay "two" and \'three\'',
        "C" * 200,
        "/home/user/secret.txt",
        "http://host/x",
        "[Clostridium] scindens (strain A:1/2+)",
    ]
    tp_a = [{"db": "hallmark", "gs_name": name, "method": "gsea", "direction": "up", "nes": 2.0 - i * 0.1,
             "padj": 0.001 * (i + 1)} for i, name in enumerate(hostile_names)]
    tp_b = [{"db": "c2", "gs_name": "<script>alert(1)</script>", "method": "ora", "direction": "down",
             "nes": None, "padj": 0.01}]
    write_json(HERE / "bundles" / "pathway_hostile" / "PRJ042.pathway" / "manifest.json",
               manifest("pathway", metrics={"mapped_fraction": 0.9, "contrasts": [
                   {"contrast_id": "treatedA_vs_control", "top_pathways": tp_a},
                   {"contrast_id": "treatedB_vs_control", "top_pathways": tp_b}]}))

    vocab = [
        {"db": "Bad-DB", "gs_name": "SET_BAD_DB", "method": "gsea", "direction": "up", "nes": 2.0, "padj": 0.001},
        {"db": "my_sets_v2", "gs_name": "SET_CUSTOM_DB", "method": "gsea", "direction": "down", "nes": -1.9, "padj": 0.002},
        {"db": "hallmark", "gs_name": "SET_BAD_METHOD", "method": "fisher", "direction": "up", "nes": None, "padj": 0.003},
        {"db": "hallmark", "gs_name": "SET_BAD_DIRECTION", "method": "ora", "direction": "all", "nes": None, "padj": 0.004},
    ]
    write_json(HERE / "bundles" / "pathway_vocab" / "PRJ042.pathway" / "manifest.json",
               manifest("pathway", metrics={"mapped_fraction": 0.9, "contrasts": [
                   {"contrast_id": "treatedA_vs_control", "top_pathways": vocab}]}))

    write_json(HERE / "bundles" / "second_pathway" / "PRJ042b.pathway" / "manifest.json",
               manifest("pathway", metrics={"mapped_fraction": 0.9, "contrasts": []}))


if __name__ == "__main__":
    main()
