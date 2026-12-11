#!/usr/bin/env python3
# MAGIC_SUMMARY_JSON_TEMPLATE
#
# SUMMARY_JSON: write the sanitized magic_summary.json (PLAN.md 6.10 as amended by 14.9 to 14.13,
# 14.16 items 10 and 17 and 14.17 items 1 and 3; machine-readable format:
# magic-rnaseq/assets/summary.schema.json) from
#   multiqc_data/multiqc_data.json   per-sample QC metrics, looked up by metric key only, the
#                                    Kraken screening table (custom content, found by its
#                                    reads_screened key) and the BBSplit table (custom content,
#                                    found by its bbsplit_reads_kept key)
#   bundles/*/manifest.json          optional; the downstream bundles (only manifests are read)
#   sample_status                    optional; failed_samples.tsv (sample, stage, reason)
# Python standard library only.
#
# Nextflow renders this file as a Groovy template: the only interpolated values are in the block
# below, hex-encoded so that no quote, backslash or newline in them can break the Python source.
# Elsewhere the code uses no dollar sign and no backslash (chr(9) and chr(10) stand for tab and
# newline).

import argparse
import json
import math
import platform
import re
import shlex
import sys
from pathlib import Path

ARGS = bytes.fromhex("${args.toString().bytes.encodeHex()}").decode("utf-8")
PREFIX = bytes.fromhex("${prefix.toString().bytes.encodeHex()}").decode("utf-8")
META_ID = bytes.fromhex("${(meta.id ?: '').toString().bytes.encodeHex()}").decode("utf-8")
SAMPLE_STATUS = bytes.fromhex("${sample_status.toString().bytes.encodeHex()}").decode("utf-8")
PROCESS_NAME = bytes.fromhex("${task.process.toString().bytes.encodeHex()}").decode("utf-8")

TAB = chr(9)
NL = chr(10)

# ------------------------------------------------------------------------------------------
# Fixed vocabularies and patterns (PLAN.md 6.10, 14.9, 14.10, 14.12, 14.13)
# ------------------------------------------------------------------------------------------
ID_RE = re.compile("[A-Za-z0-9_.-]{1,64}")
NAME_RE = re.compile("[]A-Za-z0-9 _.:()[/+-]{1,120}")
VERSION_RE = re.compile("[0-9A-Za-z._+-]{1,32}")
DB_RE = re.compile("[a-z0-9_]{1,64}")
WARNING_RE = re.compile("[a-z][a-z0-9_]{0,63}(:[A-Za-z0-9_.-]{1,64})?")
FLAG_ORDER = ["fail", "warn", "na", "pass"]
KRAKEN_RANKS = ["S", "G", "F", "O", "C", "P", "K", "D"]
MANIFEST_STATUSES = ["ok", "empty", "skipped"]
# no_samples_quantified: differential analysis was requested (--de_requested) and no deseq2
# bundle arrived, because no sample reached quantification (PLAN.md 14.17 item 3)
DE_EMPTY_REASONS = ["no_genes_pass_filter", "no_contrasts_testable", "no_samples_quantified"]
OPTIONAL_MODULES = ["gsva", "wgcna", "string_ppi"]
# The metric keys whose sections define the sample set (PLAN.md 14.9 item 9)
SAMPLE_KEYS = ["uniquely_mapped_percent", "uniquely_mapped", "multimapped",
               "PERCENT_DUPLICATION", "pct_unclassified"]
# The Kraken screening table (KRAKEN_SCREEN_TABLE custom content, PLAN.md 14.16 item 17) is the
# raw table whose rows carry this key
SCREEN_KEY = "reads_screened"
# The BBSplit table (BBSPLIT_TABLE custom content, PLAN.md 14.17 item 1) is the raw table whose
# rows carry this key
BBSPLIT_KEY = "bbsplit_reads_kept"
BBSPLIT_UNITS = ["pairs", "reads"]
CAP_SAMPLES = 1000
CAP_CONTRASTS = 200
CAP_SKIPPED = 200
CAP_WARNINGS = 1000
CAP_GROUPS = 50
CAP_HITS = 5
CAP_PATHWAYS = 5
CAP_GENOMES = 20


class InputError(Exception):
    pass


def fail(message):
    sys.stderr.write("SUMMARY_JSON input error: " + message + NL)
    sys.exit(1)


def is_id(value):
    return isinstance(value, str) and ID_RE.fullmatch(value) is not None


def is_name(value):
    # Character pattern, then the path guard of PLAN.md 14.9 item 5.
    if not isinstance(value, str) or NAME_RE.fullmatch(value) is None:
        return False
    if value.startswith("/") or value.startswith(".") or value.startswith("~"):
        return False
    return ".." not in value and "//" not in value and ":/" not in value


def finite_number(value):
    """An int or float (never bool, never a string) that is finite; otherwise None."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def non_negative_int(value):
    value = finite_number(value)
    if value is None or value < 0 or value != int(value):
        return None
    return int(value)


def flag_for(value, pass_value, warn_value):
    if value is None:
        return "na"
    if value >= pass_value:
        return "pass"
    if value >= warn_value:
        return "warn"
    return "fail"


def worst(flags):
    for flag in FLAG_ORDER:
        if flag in flags:
            return flag
    return "na"


class Names:
    """Replaces failing taxon and gene-set names by name_<n>, n counting from 1 in output order."""

    def __init__(self):
        self.replaced = 0
        self.other = 0   # failing values counted like names but not written as name_<n>

    def clean(self, value):
        if is_name(value):
            return value
        self.replaced += 1
        return "name_" + str(self.replaced)


# ------------------------------------------------------------------------------------------
# Options
# ------------------------------------------------------------------------------------------
class OptionParser(argparse.ArgumentParser):
    def error(self, message):
        fail("ext.args: " + message)


def parse_options(text):
    parser = OptionParser(prog="SUMMARY_JSON", add_help=False, allow_abbrev=False)
    parser.add_argument("--pipeline_name", default="magic-rnaseq")
    parser.add_argument("--pipeline_version", default=None)
    parser.add_argument("--de_requested", action="store_true")
    for name, default in [("uniquely_mapped_pct", "80"), ("aligned_reads", "30000000"),
                          ("replicate_spearman", "0.9")]:
        parser.add_argument("--pass_" + name, default=default)
    for name, default in [("uniquely_mapped_pct", "50"), ("aligned_reads", "5000000"),
                          ("replicate_spearman", "0.8")]:
        parser.add_argument("--warn_" + name, default=default)
    try:
        tokens = shlex.split(text)
    except ValueError as err:
        fail("ext.args cannot be parsed: " + str(err))
    opts = parser.parse_args(tokens)

    def number(option, raw, low, high, integer=False):
        try:
            value = float(raw)
        except (TypeError, ValueError):
            fail("--" + option + " must be a number")
        if not math.isfinite(value):
            fail("--" + option + " must be a finite number")
        if integer:
            if value != int(value):
                fail("--" + option + " must be a whole number of reads")
            value = int(value)
        if low is not None and value < low:
            fail("--" + option + " must be at least " + str(low))
        if high is not None and value > high:
            fail("--" + option + " must be at most " + str(high))
        return value

    limits = {
        "uniquely_mapped_pct": (0, 100, False),
        "aligned_reads": (0, None, True),
        "replicate_spearman": (-1, 1, False),
    }
    thresholds = {}
    for name in ["uniquely_mapped_pct", "aligned_reads", "replicate_spearman"]:
        low, high, integer = limits[name]
        pass_value = number("pass_" + name, getattr(opts, "pass_" + name), low, high, integer)
        warn_value = number("warn_" + name, getattr(opts, "warn_" + name), low, high, integer)
        if not integer:
            pass_value = float(pass_value)
            warn_value = float(warn_value)
        if warn_value > pass_value:
            fail("--warn_" + name + " (" + str(warn_value) + ") is above --pass_" + name
                 + " (" + str(pass_value) + ")")
        thresholds["pass_" + name] = pass_value
        thresholds["warn_" + name] = warn_value
    return opts, thresholds


# ------------------------------------------------------------------------------------------
# MultiQC data
# ------------------------------------------------------------------------------------------
def non_finite_to_none(token):
    return None


def read_multiqc():
    path = Path("multiqc_data") / "multiqc_data.json"
    if not path.is_file():
        fail("multiqc_data/multiqc_data.json not found in the multiqc_data input")
    try:
        data = json.loads(path.read_text(encoding="utf-8"), parse_constant=non_finite_to_none)
    except (ValueError, UnicodeDecodeError) as err:
        fail("multiqc_data/multiqc_data.json is not valid JSON (" + type(err).__name__ + ")")
    if not isinstance(data, dict):
        fail("multiqc_data/multiqc_data.json does not hold a JSON object")
    return data


def metric_tables(data):
    """General-stats sections in sorted name order (or list order), then raw tables in sorted order.

    Each item is a dict {sample: {metric: value}}; anything else is ignored.
    """
    tables = []
    general = data.get("report_general_stats_data")
    if isinstance(general, dict):
        for name in sorted(general):
            tables.append(general[name])
    elif isinstance(general, list):
        tables.extend(general)
    raw = data.get("report_saved_raw_data")
    if isinstance(raw, dict):
        for name in sorted(raw):
            if name != "multiqc_kraken":
                tables.append(raw[name])
    return [t for t in tables if isinstance(t, dict)]


def lookup(tables, sample, key):
    """First accepted value of `key` for `sample` across the tables, in order; None if none."""
    for table in tables:
        row = table.get(sample)
        if isinstance(row, dict) and key in row:
            value = finite_number(row[key])
            if value is not None:
                return value
    return None


def kraken_table(data):
    raw = data.get("report_saved_raw_data")
    if isinstance(raw, dict) and isinstance(raw.get("multiqc_kraken"), dict):
        return raw["multiqc_kraken"]
    return {}


def screen_table(data):
    """{sample: row} of the Kraken screening table, or {} when the MultiQC data holds none.

    The table is found by its row key (reads_screened) among the raw tables, in sorted name
    order, never by its name; the first table that has the key wins.
    """
    raw = data.get("report_saved_raw_data")
    if not isinstance(raw, dict):
        return {}
    for name in sorted(raw):
        table = raw[name]
        if isinstance(table, dict) and any(isinstance(row, dict) and SCREEN_KEY in row for row in table.values()):
            return table
    return {}


def bbsplit_table(data):
    """{sample: row} of the BBSplit table, or {} when the MultiQC data holds none (BBSplit did not run).

    Found like the screening table: by its row key (bbsplit_reads_kept) among the raw tables, in
    sorted name order; the first table that has the key wins.
    """
    raw = data.get("report_saved_raw_data")
    if not isinstance(raw, dict):
        return {}
    for name in sorted(raw):
        table = raw[name]
        if isinstance(table, dict) and any(isinstance(row, dict) and BBSPLIT_KEY in row for row in table.values()):
            return table
    return {}


def bbsplit_block(sample, bbsplit, names):
    """The per-sample bbsplit block (PLAN.md 14.17 items 1 and 14): figures in the unit of the row.

    reads_in = reads_kept + reads_other_only + reads_unassigned holds exactly for the table that
    BBSPLIT_TABLE writes; when a table's counts do not add up, the three balance fields are null."""
    empty = {"status": "not_run", "unit": None, "reads_in": None, "reads_kept": None, "pct_kept": None,
             "reads_ambiguous": None, "reads_other_only": None, "reads_unassigned": None, "pct_unassigned": None,
             "other_genomes": []}
    if not bbsplit:
        return empty
    row = bbsplit.get(sample)
    kept = non_negative_int(row.get(BBSPLIT_KEY)) if isinstance(row, dict) else None
    if kept is None:
        return dict(empty, status="no_data")
    unit = row.get("bbsplit_unit")
    genomes = []
    for i in range(1, CAP_GENOMES + 1):
        key = "genome" + str(i) + "_"
        name = row.get(key + "name")
        if not isinstance(name, str) or not name:
            break
        genomes.append({"name": names.clean(name), "reads_assigned": non_negative_int(row.get(key + "reads")),
                        "pct_assigned": rounded(row.get(key + "pct"))})
    reads_in = non_negative_int(row.get("bbsplit_reads_in"))
    other_only = non_negative_int(row.get("bbsplit_reads_other_only"))
    unassigned = non_negative_int(row.get("bbsplit_reads_unassigned"))
    pct_unassigned = rounded(row.get("bbsplit_pct_unassigned"))
    if reads_in is not None and other_only is not None and unassigned is not None and reads_in != kept + other_only + unassigned:
        # A table whose counts do not add up is not passed on as a read balance
        other_only = unassigned = pct_unassigned = None
    ambiguous = non_negative_int(row.get("bbsplit_reads_ambiguous"))
    if ambiguous is not None and ambiguous > kept:
        ambiguous = None
    return {"status": "ok", "unit": unit if unit in BBSPLIT_UNITS else None,
            "reads_in": reads_in, "reads_kept": kept, "pct_kept": rounded(row.get("bbsplit_pct_kept")),
            "reads_ambiguous": ambiguous, "reads_other_only": other_only, "reads_unassigned": unassigned,
            "pct_unassigned": pct_unassigned, "other_genomes": genomes}


def kraken_present(tables, kraken, screen):
    if kraken or screen:
        return True
    for table in tables:
        for row in table.values():
            if isinstance(row, dict) and "pct_unclassified" in row:
                return True
    return False


def rounded(value):
    value = finite_number(value)
    return None if value is None else round(float(value), 2)


def kraken_block(sample, screen, present, names):
    """The per-sample kraken block from the screening table (PLAN.md 14.16 item 17)."""
    if not present:
        return {"status": "not_run", "reads_screened": None, "unclassified_pct": None, "top_hits": []}
    row = screen.get(sample)
    if not isinstance(row, dict):
        return {"status": "no_data", "reads_screened": None, "unclassified_pct": None, "top_hits": []}
    unclassified = rounded(row.get("unclassified_pct"))
    rank = row.get("rank")
    hits = []
    if rank in KRAKEN_RANKS:
        for i in range(1, CAP_HITS + 1):
            key = "top" + str(i) + "_"
            name = row.get(key + "name")
            if not isinstance(name, str) or not name:
                break
            hits.append({"name": names.clean(name), "rank": rank, "pct_screened": rounded(row.get(key + "pct_screened")),
                         "pct_library": rounded(row.get(key + "pct_library"))})
    if hits or (unclassified is not None and unclassified < 100):
        status = "ok"
    else:
        status = "no_data"
    return {"status": status, "reads_screened": non_negative_int(row.get(SCREEN_KEY)),
            "unclassified_pct": unclassified, "top_hits": hits}


# ------------------------------------------------------------------------------------------
# Sample status (pipeline_info/failed_samples.tsv)
# ------------------------------------------------------------------------------------------
def read_sample_status():
    """Valid dropped sample IDs, and the set of distinct failing IDs."""
    if not SAMPLE_STATUS:
        return [], set()
    path = Path(SAMPLE_STATUS)
    if not path.is_file():
        fail("sample_status input is not a file")
    try:
        lines = path.read_text(encoding="utf-8").split(NL)
    except UnicodeDecodeError:
        fail("sample_status is not UTF-8 text")
    lines = [line[:-1] if line.endswith(chr(13)) else line for line in lines]
    while lines and lines[-1] == "":
        lines.pop()
    if not lines or lines[0].split(TAB) != ["sample", "stage", "reason"]:
        fail("sample_status header must be exactly: sample, stage, reason (tab-separated)")
    dropped, bad = [], set()
    for number, line in enumerate(lines[1:], start=2):
        fields = line.split(TAB)
        if len(fields) != 3:
            fail("sample_status line " + str(number) + " does not have three tab-separated fields")
        sample, stage, reason = fields
        if stage not in ("trimming", "filtering"):
            fail("sample_status line " + str(number) + ": stage must be trimming or filtering")
        if reason != "no_reads":
            fail("sample_status line " + str(number) + ": reason must be no_reads")
        if is_id(sample):
            if sample not in dropped:
                dropped.append(sample)
        else:
            bad.add(sample)
    return dropped, bad


# ------------------------------------------------------------------------------------------
# Bundles (manifests only)
# ------------------------------------------------------------------------------------------
def reject_constant(token):
    raise ValueError("non-finite number " + token)


def read_manifests():
    root = Path("bundles")
    manifests = {}
    if not root.is_dir():
        return manifests
    for bundle in sorted(p for p in root.iterdir() if p.is_dir()):
        label = "bundle " + bundle.name
        path = bundle / "manifest.json"
        if not path.is_file():
            fail(label + ": manifest.json not found")
        try:
            manifest = json.loads(path.read_text(encoding="utf-8"), parse_constant=reject_constant)
        except (ValueError, UnicodeDecodeError):
            fail(label + ": manifest.json is not valid JSON")
        if not isinstance(manifest, dict):
            fail(label + ": manifest.json is not a JSON object")
        version = manifest.get("schema_version")
        if not isinstance(version, str) or not version.startswith("1."):
            fail(label + ": schema_version must start with 1.")
        module = manifest.get("module")
        if not isinstance(module, str) or not module:
            fail(label + ": manifest has no module")
        if "status" not in manifest:
            fail(label + ": manifest has no status")
        if manifest["status"] not in MANIFEST_STATUSES:
            fail(label + ": status must be one of ok, empty, skipped")
        if module in manifests:
            fail(label + ": a second bundle for module " + (module if is_id(module) else "?")
                 + " was staged; each module may appear once")
        manifests[module] = manifest
    return manifests


def metrics_of(manifest):
    metrics = manifest.get("metrics")
    return metrics if isinstance(metrics, dict) else {}


def contrast_entries(manifest):
    entries = metrics_of(manifest).get("contrasts")
    return entries if isinstance(entries, list) else []


def warning_list(manifest):
    warnings = manifest.get("warnings")
    return [w for w in warnings if isinstance(w, str)] if isinstance(warnings, list) else []


def top_pathways(pathway, contrast_id, names):
    if pathway is None:
        return []
    for entry in contrast_entries(pathway):
        if isinstance(entry, dict) and entry.get("contrast_id") == contrast_id:
            items = entry.get("top_pathways")
            if not isinstance(items, list):
                return []
            result = []
            for item in [i for i in items if isinstance(i, dict)][:CAP_PATHWAYS]:
                db = item.get("db")
                method = item.get("method")
                direction = item.get("direction")
                result.append({
                    "db": db if isinstance(db, str) and DB_RE.fullmatch(db) else None,
                    "name": names.clean(item.get("gs_name")),
                    "method": method if method in ("gsea", "ora") else None,
                    "direction": direction if direction in ("up", "down") else None,
                    "nes": finite_number(item.get("nes")),
                    "padj": finite_number(item.get("padj")),
                })
            return result
    return []


def replicate_correlation(deseq2, thresholds):
    empty = {"min_spearman": None, "flag": "na", "groups": []}
    entries = metrics_of(deseq2).get("replicate_correlation")
    if not isinstance(entries, list):
        return empty
    values, groups = [], []
    for entry in entries:
        if not isinstance(entry, dict):
            continue
        rho = entry.get("min_spearman")
        if rho is not None:
            rho = finite_number(rho)
            if rho is None or rho < -1 or rho > 1:
                continue
            values.append(rho)
        n = non_negative_int(entry.get("n"))
        if n is None or not is_id(entry.get("group")):
            continue
        groups.append({"group": entry["group"], "n": n, "min_spearman": rho})
    lowest = min(values) if values else None
    flag = flag_for(lowest, thresholds["pass_replicate_spearman"], thresholds["warn_replicate_spearman"])
    return {"min_spearman": lowest, "flag": flag, "groups": groups[:CAP_GROUPS]}


def de_block(manifests, thresholds, names, omitted, de_requested):
    deseq2 = manifests.get("deseq2")
    if deseq2 is None and de_requested:
        # Requested, but no sample reached quantification, so nothing reached DESeq2
        return {"status": "empty", "status_reason": "no_samples_quantified", "contrasts": [], "skipped_contrasts": [],
                "warnings": [], "replicate_correlation": {"min_spearman": None, "flag": "na", "groups": []}}
    if deseq2 is None or deseq2["status"] == "skipped":
        return {"status": "not_run", "status_reason": None, "contrasts": [], "skipped_contrasts": [],
                "warnings": [], "replicate_correlation": {"min_spearman": None, "flag": "na", "groups": []}}
    status = deseq2["status"]
    reason = None
    if status == "empty":
        reason = deseq2.get("status_reason")
        if reason not in DE_EMPTY_REASONS:
            reason = None
            names.other += 1
    pathway = manifests.get("pathway")
    contrasts = []
    for entry in contrast_entries(deseq2):
        contrast_id = entry.get("contrast_id") if isinstance(entry, dict) else None
        if not is_id(contrast_id):
            omitted["contrast_ids"] += 1
            continue
        if len(contrasts) >= CAP_CONTRASTS:
            continue
        contrasts.append({
            "contrast_id": contrast_id,
            "n_up": non_negative_int(entry.get("n_up")),
            "n_down": non_negative_int(entry.get("n_down")),
            "alpha": finite_number(entry.get("alpha")),
            "lfc_threshold": finite_number(entry.get("lfc_threshold")),
            "top_pathways": [],
        })
    for contrast in contrasts:
        contrast["top_pathways"] = top_pathways(pathway, contrast["contrast_id"], names)
    warnings = warning_list(deseq2)
    skipped = []
    for warning in warnings:
        code, sep, detail = warning.partition(":")
        if not code.startswith("contrast_skipped_") or not sep:
            continue
        if not is_id(detail):
            omitted["contrast_ids"] += 1
            continue
        if detail not in skipped:
            skipped.append(detail)
    return {
        "status": status,
        "status_reason": reason,
        "contrasts": contrasts,
        "skipped_contrasts": skipped[:CAP_SKIPPED],
        "warnings": [w for w in warnings if WARNING_RE.fullmatch(w)][:CAP_WARNINGS],
        "replicate_correlation": replicate_correlation(deseq2, thresholds),
    }


# ------------------------------------------------------------------------------------------
# Self-check against the format (summary.schema.json, PLAN.md 6.10 and 14.9 to 14.13)
# ------------------------------------------------------------------------------------------
TOP_KEYS = ["schema_version", "pipeline", "pipeline_version", "analysis_id", "sample_count", "qc",
            "samples", "de", "optional_modules", "omitted"]
QC_KEYS = ["n_pass", "n_warn", "n_fail", "n_na", "n_dropped", "thresholds"]
THRESHOLD_KEYS = ["pass_uniquely_mapped_pct", "warn_uniquely_mapped_pct", "pass_aligned_reads",
                  "warn_aligned_reads", "pass_replicate_spearman", "warn_replicate_spearman"]
SAMPLE_FIELDS = ["id", "pipeline_status", "qc_status", "flags", "uniquely_mapped_pct", "aligned_reads",
                 "duplication_pct", "bbsplit", "kraken"]
BBSPLIT_FIELDS = ["status", "unit", "reads_in", "reads_kept", "pct_kept", "reads_ambiguous", "reads_other_only",
                  "reads_unassigned", "pct_unassigned", "other_genomes"]
GENOME_KEYS = ["name", "reads_assigned", "pct_assigned"]
FLAG_KEYS = ["alignment", "read_depth"]
KRAKEN_KEYS = ["status", "reads_screened", "unclassified_pct", "top_hits"]
HIT_KEYS = ["name", "rank", "pct_screened", "pct_library"]
DE_KEYS = ["status", "status_reason", "contrasts", "skipped_contrasts", "warnings", "replicate_correlation"]
CONTRAST_KEYS = ["contrast_id", "n_up", "n_down", "alpha", "lfc_threshold", "top_pathways"]
PATHWAY_KEYS = ["db", "name", "method", "direction", "nes", "padj"]


def check(summary):
    problems = []

    def keys(obj, expected, where):
        if not isinstance(obj, dict) or list(obj.keys()) != expected:
            problems.append(where + ": keys differ from the format")
            return False
        return True

    def number_or_null(value, where):
        if value is not None and finite_number(value) is None:
            problems.append(where + ": not a finite number or null")

    def count(value, where, nullable=False):
        if value is None and nullable:
            return
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            problems.append(where + ": not a non-negative integer")

    if not keys(summary, TOP_KEYS, "top level"):
        return problems
    if summary["schema_version"] != "1.0":
        problems.append("schema_version")
    for key in ("pipeline", "analysis_id"):
        if summary[key] is not None and not is_id(summary[key]):
            problems.append(key)
    if summary["pipeline_version"] is not None and not VERSION_RE.fullmatch(summary["pipeline_version"]):
        problems.append("pipeline_version")
    count(summary["sample_count"], "sample_count")
    qc = summary["qc"]
    if keys(qc, QC_KEYS, "qc"):
        for key in QC_KEYS[:5]:
            count(qc[key], "qc." + key)
        if sum(qc[k] for k in QC_KEYS[:4]) != summary["sample_count"]:
            problems.append("qc counters do not sum to sample_count")
        if keys(qc["thresholds"], THRESHOLD_KEYS, "qc.thresholds"):
            for key, value in qc["thresholds"].items():
                number_or_null(value, "qc.thresholds." + key)
    if not isinstance(summary["samples"], list) or len(summary["samples"]) > CAP_SAMPLES:
        problems.append("samples: not a list of at most 1000")
    else:
        for i, sample in enumerate(summary["samples"]):
            where = "samples[" + str(i) + "]"
            if not keys(sample, SAMPLE_FIELDS, where):
                continue
            if not is_id(sample["id"]):
                problems.append(where + ".id")
            if sample["pipeline_status"] not in ("ok", "dropped_no_reads"):
                problems.append(where + ".pipeline_status")
            if sample["qc_status"] not in FLAG_ORDER:
                problems.append(where + ".qc_status")
            if keys(sample["flags"], FLAG_KEYS, where + ".flags"):
                if any(f not in FLAG_ORDER for f in sample["flags"].values()):
                    problems.append(where + ".flags")
            for key in ("uniquely_mapped_pct", "duplication_pct"):
                number_or_null(sample[key], where + "." + key)
            count(sample["aligned_reads"], where + ".aligned_reads", nullable=True)
            bbsplit = sample["bbsplit"]
            if keys(bbsplit, BBSPLIT_FIELDS, where + ".bbsplit"):
                if bbsplit["status"] not in ("ok", "no_data", "not_run"):
                    problems.append(where + ".bbsplit.status")
                if bbsplit["unit"] not in BBSPLIT_UNITS + [None]:
                    problems.append(where + ".bbsplit.unit")
                count(bbsplit["reads_in"], where + ".bbsplit.reads_in", nullable=True)
                count(bbsplit["reads_kept"], where + ".bbsplit.reads_kept", nullable=True)
                number_or_null(bbsplit["pct_kept"], where + ".bbsplit.pct_kept")
                for key in ("reads_ambiguous", "reads_other_only", "reads_unassigned"):
                    count(bbsplit[key], where + ".bbsplit." + key, nullable=True)
                number_or_null(bbsplit["pct_unassigned"], where + ".bbsplit.pct_unassigned")
                parts = [bbsplit[k] for k in ("reads_in", "reads_kept", "reads_other_only", "reads_unassigned")]
                if all(isinstance(v, int) for v in parts) and parts[0] != parts[1] + parts[2] + parts[3]:
                    problems.append(where + ".bbsplit: reads_in differs from reads_kept + reads_other_only + reads_unassigned")
                if bbsplit["status"] != "ok" and (bbsplit["reads_kept"] is not None or bbsplit["other_genomes"]):
                    problems.append(where + ".bbsplit: figures without status ok")
                if not isinstance(bbsplit["other_genomes"], list) or len(bbsplit["other_genomes"]) > CAP_GENOMES:
                    problems.append(where + ".bbsplit.other_genomes")
                else:
                    for genome in bbsplit["other_genomes"]:
                        if keys(genome, GENOME_KEYS, where + ".bbsplit.other_genomes[]"):
                            if not is_name(genome["name"]):
                                problems.append(where + ".bbsplit.other_genomes[].name")
                            count(genome["reads_assigned"], where + ".bbsplit.other_genomes[].reads_assigned", nullable=True)
                            number_or_null(genome["pct_assigned"], where + ".bbsplit.other_genomes[].pct_assigned")
            kraken = sample["kraken"]
            if keys(kraken, KRAKEN_KEYS, where + ".kraken"):
                if kraken["status"] not in ("ok", "no_data", "not_run"):
                    problems.append(where + ".kraken.status")
                count(kraken["reads_screened"], where + ".kraken.reads_screened", nullable=True)
                number_or_null(kraken["unclassified_pct"], where + ".kraken.unclassified_pct")
                if not isinstance(kraken["top_hits"], list) or len(kraken["top_hits"]) > CAP_HITS:
                    problems.append(where + ".kraken.top_hits")
                else:
                    for hit in kraken["top_hits"]:
                        if keys(hit, HIT_KEYS, where + ".kraken.top_hits[]"):
                            if not is_name(hit["name"]) or hit["rank"] not in KRAKEN_RANKS:
                                problems.append(where + ".kraken.top_hits[]")
                            number_or_null(hit["pct_screened"], where + ".kraken.top_hits[].pct_screened")
                            number_or_null(hit["pct_library"], where + ".kraken.top_hits[].pct_library")
    de = summary["de"]
    if keys(de, DE_KEYS, "de"):
        if de["status"] not in ("ok", "empty", "not_run"):
            problems.append("de.status")
        if de["status_reason"] not in DE_EMPTY_REASONS + [None]:
            problems.append("de.status_reason")
        if de["status_reason"] is not None and de["status"] != "empty":
            problems.append("de.status_reason without status empty")
        if len(de["contrasts"]) > CAP_CONTRASTS:
            problems.append("de.contrasts")
        for contrast in de["contrasts"]:
            if keys(contrast, CONTRAST_KEYS, "de.contrasts[]"):
                if not is_id(contrast["contrast_id"]):
                    problems.append("de.contrasts[].contrast_id")
                count(contrast["n_up"], "de.contrasts[].n_up", nullable=True)
                count(contrast["n_down"], "de.contrasts[].n_down", nullable=True)
                number_or_null(contrast["alpha"], "de.contrasts[].alpha")
                number_or_null(contrast["lfc_threshold"], "de.contrasts[].lfc_threshold")
                if len(contrast["top_pathways"]) > CAP_PATHWAYS:
                    problems.append("de.contrasts[].top_pathways")
                for item in contrast["top_pathways"]:
                    if keys(item, PATHWAY_KEYS, "top_pathways[]"):
                        if item["db"] is not None and not DB_RE.fullmatch(item["db"]):
                            problems.append("top_pathways[].db")
                        if not is_name(item["name"]):
                            problems.append("top_pathways[].name")
                        if item["method"] not in ("gsea", "ora", None):
                            problems.append("top_pathways[].method")
                        if item["direction"] not in ("up", "down", None):
                            problems.append("top_pathways[].direction")
                        number_or_null(item["nes"], "top_pathways[].nes")
                        number_or_null(item["padj"], "top_pathways[].padj")
        if len(de["skipped_contrasts"]) > CAP_SKIPPED or not all(is_id(c) for c in de["skipped_contrasts"]):
            problems.append("de.skipped_contrasts")
        if len(de["warnings"]) > CAP_WARNINGS or not all(WARNING_RE.fullmatch(w) for w in de["warnings"]):
            problems.append("de.warnings")
        rc = de["replicate_correlation"]
        if keys(rc, ["min_spearman", "flag", "groups"], "de.replicate_correlation"):
            number_or_null(rc["min_spearman"], "de.replicate_correlation.min_spearman")
            if rc["flag"] not in FLAG_ORDER or len(rc["groups"]) > CAP_GROUPS:
                problems.append("de.replicate_correlation")
            for group in rc["groups"]:
                if keys(group, ["group", "n", "min_spearman"], "de.replicate_correlation.groups[]"):
                    if not is_id(group["group"]):
                        problems.append("de.replicate_correlation.groups[].group")
                    count(group["n"], "de.replicate_correlation.groups[].n")
                    number_or_null(group["min_spearman"], "de.replicate_correlation.groups[].min_spearman")
    if keys(summary["optional_modules"], OPTIONAL_MODULES, "optional_modules"):
        if any(v not in ("ok", "empty", "skipped", "not_run") for v in summary["optional_modules"].values()):
            problems.append("optional_modules")
    if keys(summary["omitted"], ["sample_ids", "contrast_ids", "names_replaced"], "omitted"):
        for key, value in summary["omitted"].items():
            count(value, "omitted." + key)
    return problems


# ------------------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------------------
def main():
    opts, thresholds = parse_options(ARGS)
    data = read_multiqc()
    dropped, bad_status_ids = read_sample_status()
    manifests = read_manifests()

    tables = metric_tables(data)
    kraken = kraken_table(data)
    screen = screen_table(data)
    present = kraken_present(tables, kraken, screen)
    bbsplit = bbsplit_table(data)

    found = set()
    for table in tables:
        if any(isinstance(row, dict) and any(k in row for k in SAMPLE_KEYS) for row in table.values()):
            found.update(table.keys())
    found.update(kraken.keys())
    found.update(screen.keys())
    found.update(bbsplit.keys())
    valid_ids = sorted({s for s in found if is_id(s)} | set(dropped))
    bad_ids = {s for s in found if not is_id(s)} | bad_status_ids
    omitted = {"sample_ids": len(bad_ids), "contrast_ids": 0, "names_replaced": 0}
    names = Names()

    counters = {"pass": 0, "warn": 0, "fail": 0, "na": 0}
    samples = []
    for sample in valid_ids:
        is_dropped = sample in dropped
        if is_dropped:
            unique_pct = aligned = dup_pct = None
        else:
            unique_pct = lookup(tables, sample, "uniquely_mapped_percent")
            unique_pct = None if unique_pct is None else round(float(unique_pct), 2)
            uniquely_mapped = lookup(tables, sample, "uniquely_mapped")
            multimapped = lookup(tables, sample, "multimapped")
            aligned = None
            if uniquely_mapped is not None and multimapped is not None:
                aligned = int(round(uniquely_mapped + multimapped))
            dup_pct = lookup(tables, sample, "PERCENT_DUPLICATION")
            dup_pct = None if dup_pct is None else round(float(dup_pct) * 100.0, 2)
        flags = {
            "alignment": flag_for(unique_pct, thresholds["pass_uniquely_mapped_pct"], thresholds["warn_uniquely_mapped_pct"]),
            "read_depth": flag_for(aligned, thresholds["pass_aligned_reads"], thresholds["warn_aligned_reads"]),
        }
        qc_status = "fail" if is_dropped else worst(flags.values())
        counters[qc_status] += 1
        if len(samples) >= CAP_SAMPLES:
            continue
        samples.append({
            "id": sample,
            "pipeline_status": "dropped_no_reads" if is_dropped else "ok",
            "qc_status": qc_status,
            "flags": flags,
            "uniquely_mapped_pct": unique_pct,
            "aligned_reads": aligned,
            "duplication_pct": dup_pct,
            "bbsplit": bbsplit_block(sample, bbsplit, names),
            "kraken": kraken_block(sample, screen, present, names),
        })

    de = de_block(manifests, thresholds, names, omitted, opts.de_requested)
    omitted["names_replaced"] = names.replaced + names.other

    pipeline = opts.pipeline_name if is_id(opts.pipeline_name) else None
    version = opts.pipeline_version
    if version is None or not VERSION_RE.fullmatch(version):
        version = None

    summary = {
        "schema_version": "1.0",
        "pipeline": pipeline,
        "pipeline_version": version,
        "analysis_id": META_ID if is_id(META_ID) else None,
        "sample_count": len(valid_ids),
        "qc": {
            "n_pass": counters["pass"],
            "n_warn": counters["warn"],
            "n_fail": counters["fail"],
            "n_na": counters["na"],
            "n_dropped": len(dropped),
            "thresholds": {key: thresholds[key] for key in THRESHOLD_KEYS},
        },
        "samples": samples,
        "de": de,
        "optional_modules": {
            key: manifests[key]["status"] if key in manifests else "not_run" for key in OPTIONAL_MODULES
        },
        "omitted": omitted,
    }

    problems = check(summary)
    if problems:
        sys.stderr.write("SUMMARY_JSON internal error: the summary breaks its format: "
                         + "; ".join(problems[:20]) + NL)
        sys.exit(1)

    text = json.dumps(summary, indent=2, ensure_ascii=True, allow_nan=False)
    Path(PREFIX + ".json").write_text(text + NL, encoding="ascii")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write('"' + PROCESS_NAME + '":' + NL)
        handle.write("    python: " + platform.python_version() + NL)

    sys.stdout.write("SUMMARY_JSON: " + str(len(valid_ids)) + " samples, de " + de["status"] + NL)


if __name__ == "__main__":
    main()
