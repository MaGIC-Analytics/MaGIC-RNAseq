#!/usr/bin/env python3
# MAGIC_KRAKEN_SCREEN_TABLE_TEMPLATE
#
# KRAKEN_SCREEN_TABLE: the contaminant screen of all samples as shares of the library, in one task.
# Inputs per sample (file names in the `samples` list, staged under kraken2/, bracken/, star/,
# fastp/): the Kraken2 report (required), the Bracken abundance table (when Bracken ran), STAR's
# Log.final.out (read for kraken_input 'unmapped') and the fastp JSON (read for 'trimmed').
#
#   reads_screened       classified + unclassified reads of the Kraken2 report (read pairs for
#                        paired-end data): what Kraken2 was given
#   unclassified_pct     unclassified / reads_screened x 100, from the Kraken2 report (also when
#                        Bracken ran: Bracken reports have no unclassified count)
#   library_reads        the library the share refers to:
#                          unmapped: STAR "Number of input reads" (the reads that entered alignment)
#                          trimmed:  the screened pool itself (the fastp output the subsample is
#                                    drawn from), so pct_library equals pct_screened and never
#                                    exceeds it when BBSplit or SortMeRNA remove reads later
#   screened_pool_reads  the pool the screened reads were drawn from:
#                          unmapped: the reads screened themselves (every read STAR wrote to its
#                                    unmapped file is screened, no subsample; that file also holds
#                                    pairs with one mate aligned, so STAR's input minus uniquely
#                                    and multi-mapped reads would be slightly too small)
#                          trimmed:  fastp reads after filtering (read1_after_filtering; pairs for
#                                    paired-end data), from which the Kraken subsample is taken
#   top<i>_name, top<i>_reads, top<i>_pct_screened, top<i>_pct_library  (i = 1..5)
#                        the top taxa at `rank`: Bracken's new_est_reads when Bracken ran, else
#                        the Kraken2 clade count at exactly that rank code;
#                        pct_screened = reads / reads_screened x 100;
#                        pct_library = pct_screened x screened_pool_reads / library_reads
#                        (absent when either count is missing)
#
# Option (task.ext.args): --after_bbsplit, set by the pipeline when BBSplit ran. With
# kraken_input 'unmapped' the library (STAR's input) is then what BBSplit kept, and the titles and
# descriptions say so; with 'trimmed' the library is the fastp output, before BBSplit, and the
# option changes nothing.
#
# Outputs, both MultiQC custom content: <prefix>_screening_mqc.json (the table, its own section)
# and <prefix>_library_mqc.json (General Statistics: the top taxon as a share of the library, and
# its name). Python standard library only.
#
# Nextflow renders this file as a Groovy template: the only interpolated values are in the block
# below, hex-encoded. Elsewhere the code uses no dollar sign and no backslash.

import argparse
import json
import math
import platform
import shlex
import sys
from pathlib import Path

ARGS = bytes.fromhex("${args.toString().bytes.encodeHex()}").decode("utf-8")
PREFIX = bytes.fromhex("${prefix.toString().bytes.encodeHex()}").decode("utf-8")
SAMPLES = json.loads(bytes.fromhex("${groovy.json.JsonOutput.toJson(samples).bytes.encodeHex()}").decode("utf-8"))
KRAKEN_INPUT = bytes.fromhex("${kraken_input.toString().bytes.encodeHex()}").decode("utf-8")
RANK = bytes.fromhex("${rank.toString().bytes.encodeHex()}").decode("utf-8")
PROCESS_NAME = bytes.fromhex("${task.process.toString().bytes.encodeHex()}").decode("utf-8")

TAB = chr(9)
NL = chr(10)
QUOTE = chr(34)
TOP_N = 5
RANK_WORDS = {"S": "species", "G": "genus", "F": "family", "O": "order", "C": "class", "P": "phylum",
              "K": "kingdom", "D": "domain"}


def fail(message):
    sys.stderr.write("KRAKEN_SCREEN_TABLE input error: " + message + NL)
    sys.exit(1)


def to_int(text):
    try:
        value = float(text.strip())
    except (ValueError, AttributeError):
        return None
    if not math.isfinite(value) or value < 0 or value != int(value):
        return None
    return int(value)


def read_kraken2(path):
    """(unclassified, classified, [(name, clade count) at RANK]) from a Kraken2 report.

    Columns are tab-separated: percentage, clade reads, direct reads, [two minimizer columns],
    rank code, taxid, name; the rank code is the third column from the end.
    """
    unclassified = 0
    classified = 0
    taxa = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip(NL).split(TAB)
            if len(fields) < 6:
                continue
            clade = to_int(fields[1])
            if clade is None:
                continue
            code = fields[-3].strip()
            taxid = fields[-2].strip()
            name = fields[-1].strip()
            if code == "U":
                unclassified += clade
            elif code == "R" and taxid == "1":
                classified += clade
            elif code == RANK and clade > 0:
                taxa.append((name, clade))
    return unclassified, classified, taxa


def read_bracken(path):
    """[(name, new_est_reads)] of a Bracken abundance table at RANK."""
    taxa = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip(NL).split(TAB)
        if "name" not in header or "new_est_reads" not in header:
            fail("Bracken table " + path.name + " has no name or new_est_reads column")
        name_col = header.index("name")
        reads_col = header.index("new_est_reads")
        level_col = header.index("taxonomy_lvl") if "taxonomy_lvl" in header else None
        for line in handle:
            fields = line.rstrip(NL).split(TAB)
            if len(fields) <= max(name_col, reads_col):
                continue
            if level_col is not None and fields[level_col].strip() != RANK:
                continue
            reads = to_int(fields[reads_col])
            if reads:
                taxa.append((fields[name_col].strip(), reads))
    return taxa


class OptionParser(argparse.ArgumentParser):
    def error(self, message):
        fail("ext.args: " + message)


def parse_options(text):
    parser = OptionParser(prog="KRAKEN_SCREEN_TABLE", add_help=False, allow_abbrev=False)
    parser.add_argument("--after_bbsplit", action="store_true")
    try:
        tokens = shlex.split(text)
    except ValueError as err:
        fail("ext.args cannot be parsed: " + str(err))
    return parser.parse_args(tokens)


def read_star(path):
    """{field: count} of the read counts in STAR's Log.final.out."""
    counts = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            key, bar, value = line.partition("|")
            if bar:
                number = to_int(value)
                if number is not None:
                    counts[key.strip()] = number
    return counts


def read_fastp(path):
    """Reads (pairs for paired-end data) after fastp filtering, or None."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, UnicodeDecodeError):
        return None
    read1 = data.get("read1_after_filtering") if isinstance(data, dict) else None
    if isinstance(read1, dict):
        value = read1.get("total_reads")
        if isinstance(value, int) and not isinstance(value, bool) and value >= 0:
            return value
    return None


def staged(folder, name):
    if not name:
        return None
    path = Path(folder) / name
    if not path.is_file():
        fail(folder + "/" + name + " was not staged")
    return path


def pct(part, whole):
    return round(100.0 * part / whole, 4)


def main():
    opts = parse_options(ARGS)
    if KRAKEN_INPUT not in ("unmapped", "trimmed"):
        fail("kraken_input must be unmapped or trimmed, got " + KRAKEN_INPUT)
    if RANK not in RANK_WORDS:
        fail("rank must be one of " + ", ".join(RANK_WORDS) + ", got " + RANK)
    word = RANK_WORDS[RANK]
    # The library is counted after BBSplit only when it is STAR's input
    after_bbsplit = opts.after_bbsplit and KRAKEN_INPUT == "unmapped"

    table = {}
    library = {}
    for sample in sorted(SAMPLES, key=lambda s: s["id"]):
        sid = sample["id"]
        unclassified, classified, kraken_taxa = read_kraken2(staged("kraken2", sample.get("kraken2")))
        screened = unclassified + classified
        bracken_path = staged("bracken", sample.get("bracken"))
        taxa = read_bracken(bracken_path) if bracken_path else kraken_taxa
        taxa.sort(key=lambda item: (-item[1], item[0]))

        library_reads = None
        pool = None
        if KRAKEN_INPUT == "unmapped":
            star_path = staged("star", sample.get("star"))
            star = read_star(star_path) if star_path else {}
            library_reads = star.get("Number of input reads")
            # Every read in STAR's unmapped file is screened: the pool is what Kraken2 was given
            pool = screened
        else:
            # The subsample is drawn from the fastp output, which is also the library here
            fastp_path = staged("fastp", sample.get("fastp"))
            pool = read_fastp(fastp_path) if fastp_path else None
            library_reads = pool

        row = {"reads_screened": screened}
        if screened > 0:
            row["unclassified_pct"] = pct(unclassified, screened)
        if pool is not None:
            row["screened_pool_reads"] = pool
        if library_reads is not None:
            row["library_reads"] = library_reads
        row["counts_from"] = "Bracken" if bracken_path else "Kraken2"
        row["rank"] = RANK
        for i, (name, reads) in enumerate(taxa[:TOP_N], start=1):
            key = "top" + str(i) + "_"
            row[key + "name"] = name
            row[key + "reads"] = reads
            if screened > 0:
                share = 100.0 * reads / screened
                row[key + "pct_screened"] = round(share, 4)
                if pool is not None and library_reads:
                    row[key + "pct_library"] = round(share * pool / library_reads, 4)
        table[sid] = row
        if taxa:
            library[sid] = {"top_taxon_name": taxa[0][0]}
            if "top1_pct_library" in row:
                library[sid]["top_taxon_pct_library"] = row["top1_pct_library"]

    unit = "Counts are reads, or read pairs for paired-end data."
    if KRAKEN_INPUT == "unmapped":
        screened_text = ("This run screened the reads STAR did not align (--kraken_input unmapped): every read in "
                         "STAR's unmapped output is screened (it also holds pairs with one mate aligned), so the "
                         "screened pool is the number of reads screened, and the library reads are the reads that "
                         "entered alignment (STAR's number of input reads).")
        if after_bbsplit:
            screened_text += (" BBSplit ran before STAR, so the library reads are the reads BBSplit kept for the "
                              "primary genome: the shares of the library are counted after BBSplit.")
    else:
        screened_text = ("This run screened the trimmed reads (--kraken_input trimmed): a random subsample "
                         "(--kraken_subsample_n) of the fastp output, taken before BBSplit and SortMeRNA. The "
                         "screened pool and the library reads are both the number of reads fastp kept, so "
                         "% library equals % screened.")
    description = (screened_text + " % screened = taxon reads / reads screened. % library = % screened x "
                   "screened pool / library reads. Taxa at rank " + RANK + " (" + word + "): Bracken's estimate "
                   "where Bracken ran, else the Kraken2 clade count. % unclassified is taken from the Kraken2 "
                   "report. " + unit)

    headers = {
        "reads_screened": {"title": "Reads screened", "description": "Reads given to Kraken2: classified plus unclassified in the Kraken2 report. " + unit,
                           "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "unclassified_pct": {"title": "% Unclassified", "description": "Share of the screened reads that Kraken2 left unclassified (Kraken2 report)",
                             "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "OrRd"},
        "screened_pool_reads": {"title": "Screened pool", "description": "Reads the screened reads were drawn from (see the section description). " + unit,
                                "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "library_reads": {"title": "Library reads" + (" (after BBSplit)" if after_bbsplit else ""),
                          "description": ("Reads the share of the library refers to: the reads that entered "
                                          "alignment (STAR: Number of input reads" + (", after BBSplit" if after_bbsplit else "")
                                          + ") for --kraken_input unmapped, the reads fastp kept for --kraken_input trimmed. " + unit),
                          "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "counts_from": {"title": "Counts from", "description": "Bracken where Bracken ran for the sample, else Kraken2", "scale": False},
        "rank": {"title": "Rank", "description": "Rank code of the taxa in this table", "scale": False, "hidden": True},
    }
    for i in range(1, TOP_N + 1):
        key = "top" + str(i) + "_"
        label = "Top " + word + " " + str(i)
        headers[key + "name"] = {"title": label, "description": label + " of the sample at rank " + RANK, "scale": False}
        headers[key + "reads"] = {"title": label + " reads", "description": "Reads assigned to " + label.lower() + ". " + unit,
                                  "format": "{:,.0f}", "min": 0, "scale": "Greys", "hidden": True}
        headers[key + "pct_screened"] = {"title": label + ", % screened", "description": "Reads of " + label.lower() + " in percent of the reads screened",
                                         "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Blues"}
        headers[key + "pct_library"] = {"title": label + ", % library", "description": "% screened x screened pool / library reads",
                                        "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Reds"}

    screening = {
        "id": "kraken_screening",
        "section_name": "Kraken screening, share of the library",
        "description": description,
        "plot_type": "table",
        "pconfig": {"id": "kraken_screening_table", "title": "Kraken screening, share of the library",
                    "col1_header": "Sample"},
        "headers": headers,
        "data": table,
    }
    general = {
        "id": "kraken_library",
        "section_name": "Kraken, share of the library",
        "plot_type": "generalstats",
        "pconfig": [
            {"top_taxon_pct_library": {
                "title": "Top " + word + ", % library" + (" (after BBSplit)" if after_bbsplit else ""),
                "description": ("Top screened " + word + " of the contaminant screen in percent of the library: % of "
                                "the screened reads x screened pool / library reads (see the Kraken screening table)"
                                + ("; the library is STAR's input, counted after BBSplit" if after_bbsplit else "")),
                "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Reds"}},
            {"top_taxon_name": {
                "title": "Top " + word,
                "description": "Name of the top screened " + word + " (Bracken's estimate where Bracken ran, else Kraken2)",
                "scale": False}},
        ],
        "data": library,
    }
    for name, content in ((PREFIX + "_screening_mqc.json", screening), (PREFIX + "_library_mqc.json", general)):
        Path(name).write_text(json.dumps(content, indent=2, ensure_ascii=True, allow_nan=False) + NL, encoding="ascii")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(QUOTE + PROCESS_NAME + QUOTE + ":" + NL)
        handle.write("    python: " + platform.python_version() + NL)

    sys.stdout.write("KRAKEN_SCREEN_TABLE: " + str(len(table)) + " samples screened (" + KRAKEN_INPUT + ")" + NL)


if __name__ == "__main__":
    main()
