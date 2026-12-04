# TreeMix test fixtures

Small static inputs for the `treemix` module in `nf-core/modules`. The starting tree is stored in `data/generic/newick/treemix_starting.nwk`.

| File                                                     | Purpose                                                                                                                                                                                                         |
| -------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `test.treemix.gz`                                        | Gzip-compressed allele-count input: 2,000 SNP rows and five population labels (`PopA` to `PopE`). Each row contains one pair of non-negative allele counts per population, totalling 20 alleles per population. |
| [`treemix_starting.nwk`](../newick/treemix_starting.nwk) | A Newick starting tree using the same five population labels, for testing the optional `-tf` argument.                                                                                                          |
| `second.treemix.gz`                                      | An identical copy of `test.treemix.gz` with a distinct filename, for the test that rejects multiple input files.                                                                                                |
