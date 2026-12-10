#!/usr/bin/env python3
"""Write the synthetic SALMON_QC test fixtures (see README.md). Standard library only, deterministic.

Usage: python make_fixtures.py
Deletes and rewrites synthetic/ below this script's directory.
"""

import json
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAB = "\t"


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def gtf_line(gene, transcript, gene_type_key, gene_type, feature="exon", start=1, end=100):
    attrs = 'gene_id "%s"; transcript_id "%s";' % (gene, transcript)
    if gene_type_key:
        attrs += ' %s "%s";' % (gene_type_key, gene_type)
    attrs += ' transcript_type "decoy_rRNA";'   # transcript_type must not be read as the gene type
    return TAB.join(["chr1", "synthetic", feature, str(start), str(end), ".", "+", ".", attrs])


def quant(rows):
    lines = ["Name\tLength\tEffectiveLength\tTPM\tNumReads"]
    for name, reads in rows:
        lines.append("%s\t1000\t800.000\t1.000000\t%.3f" % (name, reads))
    return "\n".join(lines) + "\n"


def meta_info(source, mean):
    return json.dumps({"salmon_version": "2.11.0", "frag_length_mean": mean, "frag_length_sd": 50.0,
                       "frag_length_source": source, "num_processed": 1000, "percent_mapped": 100.0}, indent=2) + "\n"


def main():
    root = HERE / "synthetic"
    shutil.rmtree(root, ignore_errors=True)

    # GENCODE-style annotation with versioned transcript IDs: two nuclear rRNA genes (one of them
    # rRNA_pseudogene), one Mt_rRNA gene, two protein-coding genes; a transcript with two exon
    # lines; a comment line; gene and transcript lines.
    genes = [
        ("ENSG01.1", "ENST01.1", "rRNA"),
        ("ENSG02.1", "ENST02.3", "rRNA_pseudogene"),
        ("ENSG03.1", "ENST03.1", "Mt_rRNA"),
        ("ENSG04.2", "ENST04.2", "protein_coding"),
        ("ENSG05.1", "ENST05.1", "protein_coding"),
    ]
    lines = ["##description: synthetic GENCODE-style annotation for the SALMON_QC tests"]
    for gene, transcript, gtype in genes:
        lines.append(TAB.join(["chr1", "synthetic", "gene", "1", "200", ".", "+", ".",
                               'gene_id "%s"; gene_type "%s";' % (gene, gtype)]))
        lines.append(gtf_line(gene, transcript, "gene_type", gtype, feature="transcript", end=200))
        lines.append(gtf_line(gene, transcript, "gene_type", gtype, start=1, end=100))
        lines.append(gtf_line(gene, transcript, "gene_type", gtype, start=101, end=200))
    write(root / "gencode.gtf", "\n".join(lines) + "\n")

    # Ensembl-style: gene_biotype, transcript IDs without versions
    lines = []
    for gene, transcript, gtype in genes:
        lines.append(gtf_line(gene.split(".")[0], transcript.split(".")[0], "gene_biotype", gtype))
    write(root / "ensembl.gtf", "\n".join(lines) + "\n")

    # No gene-type attribute at all
    lines = [gtf_line(g, t, None, None) for g, t, _ in genes]
    write(root / "no_gene_type.gtf", "\n".join(lines) + "\n")

    # Gene types present, but transcript IDs that match nothing in quant.sf
    lines = [gtf_line("OTHER%d" % i, "OTHERT%d.1" % i, "gene_type", gtype) for i, (_, _, gtype) in enumerate(genes)]
    write(root / "other_ids.gtf", "\n".join(lines) + "\n")

    # Two samples with versioned names (as Salmon writes them from a GENCODE transcriptome):
    #   PRJ042_R01 paired-end: 1000 reads, nuclear 30 + 20 = 50 (5 %), Mt 100 (10 %), insert 180.46
    #   PRJ042_R02 single-end: 400 reads, nuclear 0 + 1 = 1 (0.25 %), Mt 0, prior fragment length
    write(root / "salmon" / "PRJ042_R01" / "quant.sf",
          quant([("ENST01.1", 30.0), ("ENST02.3", 20.0), ("ENST03.1", 100.0), ("ENST04.2", 600.0), ("ENST05.1", 250.0)]))
    write(root / "salmon" / "PRJ042_R01" / "aux_info" / "meta_info.json", meta_info("alignments", 180.4567))
    write(root / "salmon" / "PRJ042_R02" / "quant.sf",
          quant([("ENST01.1", 0.0), ("ENST02.3", 1.0), ("ENST03.1", 0.0), ("ENST04.2", 300.0), ("ENST05.1", 99.0)]))
    write(root / "salmon" / "PRJ042_R02" / "aux_info" / "meta_info.json", meta_info("prior", 250.0))


if __name__ == "__main__":
    main()
