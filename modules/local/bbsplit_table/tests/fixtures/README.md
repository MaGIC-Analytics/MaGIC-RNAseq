# BBSPLIT_TABLE module test fixtures

Public data only, opaque sample IDs: BBSplit 40.06 (`community.wave.seqera.io/library/bbmap_pigz:44cdaf601123e54a`,
the image of nf-core's `bbmap/bbsplit`) on the yeast reads of nf-core/test-datasets, with the
pipeline's arguments (`build=1 ambiguous2=all maxindel=150000 ow=f`). Each sample has its
refstats file (`<id>.stats.txt`) and its log (`<id>.log`, BBSplit's standard error).

| Path | Content |
|---|---|
| `se/PRJ001_S03.*` | single-end, index of `magic-testdata/rnaseq/pipeline/bbsplit_fasta_list.txt` (primary yeast chrI, `sarscov2`, `human`): 48,911 reads in, 47,633 written to the primary output (= STAR's input), no read for the other genomes (absent from refstats) |
| `se/PRJ001_FDROP.*` | single-end, same index: the 200 sarscov2 reads of the pipeline's filtering-drop test, all assigned to `sarscov2`, none kept |
| `pe/PRJ042_S01.*` | paired-end, same index: 95,922 reads (47,961 pairs) in, 95,526 reads (47,763 pairs) kept |
| `pe/PRJ042_AMB.*` | paired-end, an index of the yeast genome as primary and `copy`, bases 60,001 to 120,000 of chrI, so reads from that region map to both genomes: refstats `primary` 78,772 unambiguous + 16,758 ambiguous reads, `copy` 0 + 16,758; the primary output holds 47,765 pairs, the `copy` output 8,379 pairs (`assignedReads` of `primary`, 78,772, would miss the ambiguous reads that STAR receives) |

Derivation (task 12d): `se/` and `pe/PRJ042_S01.*` are copied from the BBSplit tasks of the
pipeline tests `bamqc_multiqc.nf.test` (filtering-drop test) and
`subworkflows/local/fastq_preprocess/tests/main.nf.test` (B8). `pe/PRJ042_AMB.*`:

```bash
# yeast.fa: the test genome (conf/test.config, params.fasta); yeastcopy.fa: '>copy' and bases
# 60,001..120,000 of it; R1/R2: the fastp output of PRJ042_S01 in the B8 test
bbsplit.sh -Xmx4g ref_primary=yeast.fa ref_copy=yeastcopy.fa path=idx build=1 threads=4
bbsplit.sh -Xmx4g path=idx threads=4 in=PRJ042_S01_R1.fastp.fastq.gz in2=PRJ042_S01_R2.fastp.fastq.gz \
    basename=PRJ042_AMB_%_#.fastq.gz refstats=PRJ042_AMB.stats.txt build=1 ambiguous2=all maxindel=150000 ow=f 2> PRJ042_AMB.log
```

`pe/PRJ042_AM2.*` and `se/PRJ001_AM2.*` (task 12d, part 3): the same reads (paired-end: the
fastp output of PRJ042_S01; single-end: the fastp output of PRJ001_S03 in `bamqc_multiqc.nf.test`)
against an index with two other genomes that overlap the primary genome and each other: `copy`
(bases 60,001 to 120,000) and `copy2` (bases 90,001 to 150,000, a `>copy2` record):

```bash
bbsplit.sh -Xmx4g ref_primary=yeast.fa ref_copy=yeastcopy.fa ref_copy2=copy2.fa path=idx3 build=1 threads=4
bbsplit.sh -Xmx4g path=idx3 threads=4 in=<R1> in2=<R2> basename=PE3_%_#.fastq.gz refstats=PE3.stats.txt \
    build=1 ambiguous2=all maxindel=150000 ow=f 2> PE3.log    # single-end: in=<reads>, basename=SE3_%.fastq.gz
```

Counted from the read names of the output FASTQ files (read 1 for paired-end): paired-end
47,961 pairs in, 47,764 in the primary output (15,672 of them also in `copy` or `copy2`), 2 only
in `copy` / `copy2`, 195 in no output; single-end 48,911 in, 47,639 primary (17,548 also
elsewhere), 2 only elsewhere, 1,270 in no output. The refstats `ambiguousReads` of `copy` and
`copy2` (16,758 and 16,108 reads, paired-end) overlap, because reads from bases 90,001 to
120,000 map to all three genomes.

The record counts of the output FASTQ files were counted with `zcat | wc -l`, the read sets with
Python's `gzip` module.
