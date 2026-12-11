# Task 12d test fixtures

`yeast_copy.fa.gz` is a second BBSplit genome for `tests/bbsplit.nf.test` (test T16): a FASTA
record `>copy` holding bases 60,001 to 120,000 of the test genome (yeast chromosome I,
`reference/genome.fasta` of nf-core/test-datasets at commit
`626c8fab639062eade4b10747e919341cbf9b41a`, `params.fasta` of `conf/test.config`), on one line.
Because the same bases are also in the primary genome, the test reads from that region map
equally well to both genomes: BBSplit counts them as ambiguous and, with the pipeline's
`ambiguous2=all`, writes them to both outputs. The test checks that the reads kept for the
primary genome, ambiguous ones included, are exactly STAR's input.

Derivation (Python standard library, then `gzip -n` so that the archive holds no name or time):

```python
seq = ''.join(line.strip() for line in open('genome.fasta') if not line.startswith('>'))
open('yeast_copy.fa', 'w').write('>copy\n' + seq[60000:120000] + '\n')
```
