# Genes-of-interest test fixtures

`genes_of_interest.txt` is the file form of `--genes_of_interest` (one gene per line), used by
`tests/dropped_sample.nf.test` (test T11):

- `YAL038W` and `YAL005C` are `gene_id` values of the test GTF
  `magic-testdata/rnaseq/pipeline/reference/genes.chrI.gtf.gz` (yeast chromosome I, the
  upstream `reference/genes.gtf.gz` of nf-core/test-datasets at commit
  `626c8fab639062eade4b10747e919341cbf9b41a`). Both are protein-coding genes with reads in the
  test samples, so they appear in `primary/salmon.merged.gene_counts.tsv`.
- `NOT_A_GENE` matches no gene ID or name, so `DE_PLOTS` records it as `not_found`
  (manifest warning `requested_genes_not_found:1`).

The comma-list form of the same three values is used by the end-to-end test in
`tests/default.nf.test`.
