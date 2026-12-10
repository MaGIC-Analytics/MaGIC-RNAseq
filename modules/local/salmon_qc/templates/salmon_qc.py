#!/usr/bin/env python3
# MAGIC_SALMON_QC_TEMPLATE
#
# SALMON_QC: per-sample figures for MultiQC's General Statistics, from the Salmon quantification
# directories of all samples (staged as salmon/<sample>/) and the GTF, in one task:
#
#   rrna_pct     % rRNA     NumReads of the transcripts of genes of type rRNA or rRNA_pseudogene,
#                           in percent of the NumReads of all transcripts of the sample
#   mt_rrna_pct  % Mt rRNA  the same for genes of type Mt_rRNA
#   insert_size  Insert size  Salmon's mean fragment length (aux_info/meta_info.json
#                           frag_length_mean), only when Salmon estimated it from the alignments
#                           (frag_length_source "alignments", i.e. paired-end reads)
#
# The gene type is the GTF attribute gene_type (GENCODE) or gene_biotype (Ensembl). The GTF is
# read line by line (plain or gzip); only a transcript-to-category map is kept in memory.
# Annotation problems never fail the task: with no gene-type attribute in the GTF, or no
# transcript of quant.sf found in the GTF (exact IDs, then IDs without a trailing .<digits> on both
# sides), the two rRNA columns are left out, one warning naming the cause goes to stderr, and the
# task exits 0. Output: a MultiQC custom-content file (plot_type generalstats) and versions.yml.
# Python standard library only.
#
# Nextflow renders this file as a Groovy template: the only interpolated values are in the block
# below, hex-encoded. Elsewhere the code uses no dollar sign and no backslash.

import gzip
import json
import math
import platform
import sys
from pathlib import Path

PREFIX = bytes.fromhex("${prefix.toString().bytes.encodeHex()}").decode("utf-8")
GTF = bytes.fromhex("${gtf.toString().bytes.encodeHex()}").decode("utf-8")
PROCESS_NAME = bytes.fromhex("${task.process.toString().bytes.encodeHex()}").decode("utf-8")

TAB = chr(9)
NL = chr(10)
QUOTE = chr(34)

NUCLEAR_TYPES = {"rRNA", "rRNA_pseudogene"}
MITO_TYPES = {"Mt_rRNA"}
# Category codes in the transcript map: n nuclear rRNA, m mitochondrial rRNA, o any other type,
# None no gene type on the transcript's lines
NUCLEAR, MITO, OTHER = "n", "m", "o"


def warn(code, message):
    sys.stderr.write("SALMON_QC WARNING: " + code + " - " + message + NL)


def open_text(path):
    with open(path, "rb") as handle:
        magic = handle.read(2)
    if magic == bytes([0x1F, 0x8B]):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def attribute(attrs, key):
    """Value of a GTF attribute (key "value";) or None. The key must start the attribute."""
    needle = key + " " + QUOTE
    start = 0
    while True:
        pos = attrs.find(needle, start)
        if pos < 0:
            return None
        if pos == 0 or attrs[pos - 1] in (" ", ";", TAB):
            begin = pos + len(needle)
            end = attrs.find(QUOTE, begin)
            return attrs[begin:end] if end >= 0 else None
        start = pos + 1


def category(gene_type):
    if gene_type is None:
        return None
    if gene_type in NUCLEAR_TYPES:
        return NUCLEAR
    if gene_type in MITO_TYPES:
        return MITO
    return OTHER


def read_gtf(path):
    """Map transcript_id -> category, streaming; and whether any line carried a gene type."""
    types = {}
    any_type = False
    with open_text(path) as handle:
        for line in handle:
            if not line or line[0] == "#":
                continue
            fields = line.rstrip(NL).split(TAB, 8)
            if len(fields) < 9:
                continue
            attrs = fields[8]
            transcript = attribute(attrs, "transcript_id")
            if not transcript:
                continue
            if types.get(transcript, None) is not None:
                continue
            gene_type = attribute(attrs, "gene_type")
            if gene_type is None:
                gene_type = attribute(attrs, "gene_biotype")
            if gene_type is not None:
                any_type = True
            types[transcript] = category(gene_type)
    return types, any_type


def strip_version(name):
    head, dot, tail = name.rpartition(".")
    if dot and head and tail.isdigit():
        return head
    return name


def read_quant(path):
    """[(transcript name, NumReads)] of a quant.sf file."""
    rows = []
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip(NL).split(TAB)
        if "Name" not in header or "NumReads" not in header:
            return rows
        name_col = header.index("Name")
        reads_col = header.index("NumReads")
        for line in handle:
            fields = line.rstrip(NL).split(TAB)
            if len(fields) <= max(name_col, reads_col):
                continue
            try:
                reads = float(fields[reads_col])
            except ValueError:
                continue
            if math.isfinite(reads):
                rows.append((fields[name_col], reads))
    return rows


def insert_size(sample_dir):
    path = sample_dir / "aux_info" / "meta_info.json"
    if not path.is_file():
        return None
    try:
        info = json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, UnicodeDecodeError):
        return None
    if not isinstance(info, dict) or info.get("frag_length_source") != "alignments":
        return None
    value = info.get("frag_length_mean")
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0:
        return None
    return round(float(value), 1)


def rrna_shares(samples, types):
    """{sample: (nuclear %, mitochondrial %)} and the number of matched transcripts, for one ID mode."""
    shares = {}
    matched = 0
    for sample, rows in samples.items():
        total = nuclear = mito = 0.0
        for name, reads in rows:
            total += reads
            cat = types.get(name, False)
            if cat is False:
                continue
            matched += 1
            if cat == NUCLEAR:
                nuclear += reads
            elif cat == MITO:
                mito += reads
        if total > 0:
            shares[sample] = (round(100.0 * nuclear / total, 4), round(100.0 * mito / total, 4))
    return shares, matched


def main():
    root = Path("salmon")
    sample_dirs = sorted(p for p in root.iterdir() if p.is_dir()) if root.is_dir() else []

    quants = {}
    for sample_dir in sample_dirs:
        quant = sample_dir / "quant.sf"
        if quant.is_file():
            quants[sample_dir.name] = read_quant(quant)

    shares = {}
    types, any_type = read_gtf(GTF)
    if not any_type:
        warn("no_gene_type", "the GTF has no gene_type or gene_biotype attribute; the % rRNA and % Mt rRNA columns are left out")
    else:
        shares, matched = rrna_shares(quants, types)
        if matched == 0:
            stripped = {}
            for transcript, cat in types.items():
                key = strip_version(transcript)
                if stripped.get(key, None) is None:
                    stripped[key] = cat
            stripped_quants = {s: [(strip_version(n), r) for n, r in rows] for s, rows in quants.items()}
            shares, matched = rrna_shares(stripped_quants, stripped)
        if matched == 0:
            shares = {}
            warn("no_transcript_match", "no transcript ID of quant.sf matches a transcript_id of the GTF (also without version suffixes); the % rRNA and % Mt rRNA columns are left out")
    del types

    inserts = {}
    for sample_dir in sample_dirs:
        value = insert_size(sample_dir)
        if value is not None:
            inserts[sample_dir.name] = value

    data = {}
    for sample in sorted(set(shares) | set(inserts)):
        row = {}
        if sample in shares:
            row["rrna_pct"] = shares[sample][0]
            row["mt_rrna_pct"] = shares[sample][1]
        if sample in inserts:
            row["insert_size"] = inserts[sample]
        data[sample] = row

    columns = []
    if shares:
        columns.append({"rrna_pct": {
            "title": "% rRNA",
            "description": ("Reads assigned by Salmon to transcripts of nuclear rRNA genes (GTF gene type rRNA or "
                            "rRNA_pseudogene), in percent of all assigned reads. Only reads that align to annotated "
                            "rRNA genes are counted: the human GENCODE annotation holds almost none of the 45S rDNA "
                            "copies, so a human library can show about 0 % however much rRNA it holds."),
            "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "OrRd"}})
        columns.append({"mt_rrna_pct": {
            "title": "% Mt rRNA",
            "description": ("Reads assigned by Salmon to transcripts of mitochondrial rRNA genes (GTF gene type "
                            "Mt_rRNA), in percent of all assigned reads. Only reads that align to annotated genes "
                            "are counted."),
            "suffix": "%", "min": 0, "max": 100, "format": "{:,.2f}", "scale": "OrRd"}})
    if inserts:
        columns.append({"insert_size": {
            "title": "Insert size",
            "description": ("Mean fragment length on the transcript, estimated by Salmon from the transcriptome "
                            "alignments of the read pairs (empty for single-end samples)."),
            "suffix": " bp", "min": 0, "format": "{:,.0f}", "scale": "Blues"}})

    content = {
        "id": "salmon_qc",
        "section_name": "Salmon QC",
        "plot_type": "generalstats",
        "pconfig": columns,
        "data": data,
    }
    Path(PREFIX + "_mqc.json").write_text(json.dumps(content, indent=2, ensure_ascii=True, allow_nan=False) + NL,
                                          encoding="ascii")

    with open("versions.yml", "w", encoding="utf-8") as handle:
        handle.write(QUOTE + PROCESS_NAME + QUOTE + ":" + NL)
        handle.write("    python: " + platform.python_version() + NL)

    sys.stdout.write("SALMON_QC: " + str(len(sample_dirs)) + " samples, rRNA columns "
                     + ("written" if shares else "left out") + ", insert size for " + str(len(inserts)) + NL)


if __name__ == "__main__":
    main()
