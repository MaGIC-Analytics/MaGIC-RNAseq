#!/usr/bin/env python3
# MAGIC_BBSPLIT_TABLE_TEMPLATE
#
# BBSPLIT_TABLE: what BBSplit kept for the primary genome and assigned to each other genome, for
# all samples in one task (PLAN.md 14.17 items 1 and 2). Inputs per sample (file names in the
# `samples` list, staged under stats/ and logs/): BBSplit's refstats file (<id>.stats.txt) and its
# log (<id>.log, BBSplit's standard error).
#
# Unit: read pairs for paired-end data, reads for single-end data, the unit of STAR's counts.
# BBSplit counts reads with both mates (a pair adds 2), so its counts are halved for paired-end
# samples; an odd count there is an input error.
#
#   reads_in      reads given to BBSplit: "Reads Used" of the log (the fastp output)
#   reads_kept    reads written to the primary genome's output, which is what STAR receives:
#                 the refstats unambiguousReads + ambiguousReads of "primary". With ambiguous2=all
#                 a read that maps to several genomes is written to each of them, and BBSplit's
#                 assignedReads counts it for one genome only, so assignedReads is not used here.
#   pct_kept      reads_kept / reads_in x 100
#   reads_ambiguous    kept reads that BBSplit also wrote to at least one other genome: the
#                      refstats ambiguousReads of "primary" (counted once per read for a genome)
#   reads_other_only   reads written only to other genomes (removed): the sum of assignedReads over
#                      all genomes minus reads_kept. BBSplit adds every read it assigns to the
#                      assignedReads of exactly one genome (the first of its genome set), so the
#                      sum is the number of distinct assigned reads, for any number of genomes
#   reads_unassigned   reads that mapped to no genome and were dropped: reads_in minus that sum
#   pct_unassigned     reads_unassigned / reads_in x 100
#   Identity, exact:   reads_in = reads_kept + reads_other_only + reads_unassigned
#   genome<i>_name, genome<i>_reads, genome<i>_pct   (i = 1..n, one per other genome)
#                 reads written to that genome's output (unambiguousReads + ambiguousReads; an
#                 ambiguous read is also counted in reads_kept when it maps to the primary genome
#                 too, so the shares can add up to more than 100) and their share of reads_in
#
# The genomes are those of the index, in the order BBSplit names its outputs (out_<name>= in the
# log), followed by any other name of a refstats file; refstats leaves out genomes without reads,
# which then count 0. A sample whose refstats file has no header is an input error.
#
# Outputs, both MultiQC custom content: <prefix>_kept_mqc.json (the table, its own section,
# which SUMMARY_JSON reads) and <prefix>_general_mqc.json (General Statistics: % kept,
# reads kept, and the reads assigned to each other genome). Python standard library only.
#
# Nextflow renders this file as a Groovy template: the only interpolated values are in the block
# below, hex-encoded. Elsewhere the code uses no dollar sign and no backslash.

import json
import platform
import re
import sys
from pathlib import Path

PREFIX = bytes.fromhex("${prefix.toString().bytes.encodeHex()}").decode("utf-8")
SAMPLES = json.loads(bytes.fromhex("${groovy.json.JsonOutput.toJson(samples).bytes.encodeHex()}").decode("utf-8"))
PROCESS_NAME = bytes.fromhex("${task.process.toString().bytes.encodeHex()}").decode("utf-8")

TAB = chr(9)
NL = chr(10)
QUOTE = chr(34)
PRIMARY = "primary"
HEADER = ["#name", "%unambiguousReads", "unambiguousMB", "%ambiguousReads", "ambiguousMB",
          "unambiguousReads", "ambiguousReads", "assignedReads", "assignedBases"]
READS_USED_RE = re.compile("^Reads Used:[ ]*" + chr(9) + "?[ ]*([0-9]+)")
OUT_RE = re.compile("[ ,[]out_([A-Za-z0-9_.-]+)=")


def fail(message):
    sys.stderr.write("BBSPLIT_TABLE input error: " + message + NL)
    sys.exit(1)


def staged(folder, name):
    if not name:
        fail("a sample has no " + folder + " file name")
    path = Path(folder) / name
    if not path.is_file():
        fail(folder + "/" + name + " was not staged")
    return path


def read_stats(path):
    """{genome: (unambiguousReads, ambiguousReads, assignedReads)} of a BBSplit refstats file."""
    lines = path.read_text(encoding="utf-8", errors="replace").split(NL)
    if not lines or lines[0].rstrip(chr(13)).split(TAB) != HEADER:
        fail(path.name + " is not a BBSplit refstats file (header line differs)")
    written = {}
    for number, line in enumerate(lines[1:], start=2):
        line = line.rstrip(chr(13))
        if not line:
            continue
        fields = line.split(TAB)
        if len(fields) != len(HEADER):
            fail(path.name + " line " + str(number) + " does not have " + str(len(HEADER)) + " columns")
        try:
            counts = (int(fields[5]), int(fields[6]), int(fields[7]))
        except ValueError:
            fail(path.name + " line " + str(number) + ": the read counts are not integers")
        if min(counts) < 0:
            fail(path.name + " line " + str(number) + ": negative read count")
        if fields[0] in written:
            fail(path.name + " line " + str(number) + ": genome " + fields[0] + " appears twice")
        written[fields[0]] = counts
    return written


def read_log(path):
    """(reads used or None, [genome names in output order]) from BBSplit's log."""
    reads_used = None
    names = []
    for line in path.read_text(encoding="utf-8", errors="replace").split(NL):
        match = READS_USED_RE.match(line.strip())
        if match and reads_used is None:
            reads_used = int(match.group(1))
        if "Executing align2.BBMap [" in line and not names:
            for name in OUT_RE.findall(line):
                if name not in names:
                    names.append(name)
    return reads_used, names


def per_unit(count, divisor, where):
    if count is None:
        return None
    if count % divisor:
        fail(where + ": " + str(count) + " reads cannot be paired-end mates (odd count)")
    return count // divisor


def pct(part, whole):
    return round(100.0 * part / whole, 4)


def main():
    parsed = []
    genomes = []
    for sample in sorted(SAMPLES, key=lambda s: s["id"]):
        written = read_stats(staged("stats", sample.get("stats")))
        reads_used, log_names = read_log(staged("logs", sample.get("log")))
        for name in log_names + list(written):
            if name != PRIMARY and name not in genomes:
                genomes.append(name)
        parsed.append((sample, written, reads_used))

    table = {}
    general = {}
    for sample, written, reads_used in parsed:
        sid = sample["id"]
        divisor = 1 if sample.get("single_end") else 2
        where = sid
        reads_in = per_unit(reads_used, divisor, where + " (Reads Used)")
        primary = written.get(PRIMARY, (0, 0, 0))
        kept = per_unit(primary[0] + primary[1], divisor, where + " (primary)")
        ambiguous = per_unit(primary[1], divisor, where + " (primary, ambiguous)")
        assigned = per_unit(sum(c[2] for c in written.values()), divisor, where + " (assigned)")
        if assigned < kept:
            fail(where + ": refstats assigns fewer reads in total than it writes to the primary genome")
        other_only = assigned - kept
        unassigned = None
        if reads_in is not None:
            if reads_in < assigned:
                fail(where + ": the log's Reads Used is below the reads assigned in refstats")
            unassigned = reads_in - assigned
        row = {}
        if reads_in is not None:
            row["bbsplit_reads_in"] = reads_in
        row["bbsplit_reads_kept"] = kept
        if reads_in:
            row["bbsplit_pct_kept"] = pct(kept, reads_in)
        row["bbsplit_reads_ambiguous"] = ambiguous
        row["bbsplit_reads_other_only"] = other_only
        if unassigned is not None:
            row["bbsplit_reads_unassigned"] = unassigned
        if reads_in:
            row["bbsplit_pct_unassigned"] = pct(unassigned, reads_in)
        row["bbsplit_unit"] = "reads" if divisor == 1 else "pairs"
        gs = {"bbsplit_reads_kept": kept}
        if reads_in:
            gs["bbsplit_pct_kept"] = row["bbsplit_pct_kept"]
        for i, name in enumerate(genomes, start=1):
            key = "genome" + str(i) + "_"
            counts = written.get(name, (0, 0, 0))
            reads = per_unit(counts[0] + counts[1], divisor, where + " (" + name + ")")
            row[key + "name"] = name
            row[key + "reads"] = reads
            gs["bbsplit_" + key + "reads"] = reads
            if reads_in:
                row[key + "pct"] = pct(reads, reads_in)
        table[sid] = row
        general[sid] = gs

    unit = "Read pairs for paired-end data, reads for single-end data (the unit of STAR's counts; BBSplit itself counts both mates)."
    description = ("What BBSplit kept for the primary genome and assigned to each other genome of --bbsplit_fasta_list. "
                   "Reads kept are the reads written to the primary genome's output, ambiguous reads included "
                   "(a read that maps to several genomes is written to each of them): they are what STAR "
                   "receives, so every figure from STAR onward is counted after BBSplit. Reads given to "
                   "BBSplit are the reads fastp kept. Every read given to BBSplit is counted once in exactly one of "
                   "reads kept, reads to other genomes only and reads unassigned (reads into BBSplit = kept + other "
                   "genomes only + unassigned); the ambiguous reads are part of the reads kept. " + unit)
    headers = {
        "bbsplit_reads_in": {"title": "Reads into BBSplit", "description": "Reads given to BBSplit (the fastp output). " + unit,
                             "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "bbsplit_reads_kept": {"title": "Reads kept", "description": ("Reads BBSplit kept for the primary genome, ambiguous reads "
                                                                      "included: what STAR receives. " + unit),
                               "format": "{:,.0f}", "min": 0, "scale": "Greens"},
        "bbsplit_pct_kept": {"title": "% Kept", "description": "Reads kept in percent of the reads given to BBSplit",
                             "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "RdYlGn"},
        "bbsplit_reads_ambiguous": {"title": "Ambiguous (kept)",
                                    "description": ("Reads kept that BBSplit also wrote to another genome (they map equally well to "
                                                    "both); part of the reads kept and of that genome's assigned reads. " + unit),
                                    "format": "{:,.0f}", "min": 0, "scale": "Purples"},
        "bbsplit_reads_other_only": {"title": "Other genomes only",
                                     "description": ("Reads BBSplit wrote only to other genomes: removed, not aligned. " + unit),
                                     "format": "{:,.0f}", "min": 0, "scale": "Oranges"},
        "bbsplit_reads_unassigned": {"title": "Unassigned",
                                     "description": ("Reads that mapped to none of the genomes: dropped by BBSplit, neither aligned "
                                                     "nor screened with --kraken_input unmapped. " + unit),
                                     "format": "{:,.0f}", "min": 0, "scale": "Greys"},
        "bbsplit_pct_unassigned": {"title": "% Unassigned", "description": "Unassigned reads in percent of the reads given to BBSplit",
                                   "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Greys"},
        "bbsplit_unit": {"title": "Unit", "description": "Unit of the counts of the row: pairs (paired-end) or reads (single-end)",
                         "scale": False},
    }
    pconfig = [
        {"bbsplit_pct_kept": {"title": "% Kept by BBSplit",
                              "description": ("Reads BBSplit kept for the primary genome in percent of the reads given to "
                                              "BBSplit; every figure from STAR onward is counted on the reads kept"),
                              "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "RdYlGn"}},
        {"bbsplit_reads_kept": {"title": "Reads kept by BBSplit",
                                "description": ("Reads BBSplit kept for the primary genome, ambiguous reads included: what "
                                                "STAR receives. " + unit),
                                "shared_key": "read_count", "min": 0, "scale": "Greens", "placement": 999.1}},
    ]
    for i, name in enumerate(genomes, start=1):
        key = "genome" + str(i) + "_"
        headers[key + "name"] = {"title": "Genome " + str(i), "description": "Short name of the other genome " + str(i),
                                 "scale": False, "hidden": True}
        headers[key + "reads"] = {"title": "Assigned to " + name,
                                  "description": ("Reads BBSplit assigned to " + name + ", ambiguous reads included (they also count "
                                                  "for every other genome they map to). " + unit),
                                  "format": "{:,.0f}", "min": 0, "scale": "Oranges"}
        headers[key + "pct"] = {"title": "% Assigned to " + name,
                                "description": "Reads assigned to " + name + " in percent of the reads given to BBSplit",
                                "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "Oranges"}
        pconfig.append({"bbsplit_" + key + "reads": {
            "title": "Assigned to " + name,
            "description": ("Reads BBSplit assigned to " + name + ", ambiguous reads included (they are also kept for the "
                            "primary genome when they map to it). " + unit),
            "shared_key": "read_count", "min": 0, "scale": "Oranges", "placement": round(999.2 + i / 1000.0, 3)}})

    section = {
        "id": "bbsplit_kept",
        "section_name": "BBSplit, reads kept",
        "description": description,
        "plot_type": "table",
        "pconfig": {"id": "bbsplit_kept_table", "title": "BBSplit, reads kept", "col1_header": "Sample"},
        "headers": headers,
        "data": table,
    }
    stats = {
        "id": "bbsplit_general",
        "section_name": "BBSplit, reads kept (General Statistics)",
        "plot_type": "generalstats",
        "pconfig": pconfig,
        "data": general,
    }
    for name, content in ((PREFIX + "_kept_mqc.json", section), (PREFIX + "_general_mqc.json", stats)):
        Path(name).write_text(json.dumps(content, indent=2, ensure_ascii=True, allow_nan=False) + NL, encoding="ascii")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(QUOTE + PROCESS_NAME + QUOTE + ":" + NL)
        handle.write("    python: " + platform.python_version() + NL)

    sys.stdout.write("BBSPLIT_TABLE: " + str(len(table)) + " samples, " + str(len(genomes)) + " other genomes" + NL)


if __name__ == "__main__":
    main()
