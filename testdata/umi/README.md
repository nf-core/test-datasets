# UMI test data

Paired-end test reads with UMIs for nf-core/methylseq `--with_umi`, used by `tests/umi.nf.test`. They have known PCR duplicates, so the tests can check that duplicates are marked.

The other test reads on this branch don't work for this. `SRR389222` is 36 bp, 28 bp once an 8 bp UMI is taken out, which is too short for bwa-meth and bwa-mem3 to align. The E. coli reads don't match `reference/genome.fa`.

## Files

| Path                                           | Contents                                                                               | Reference                     |
| ---------------------------------------------- | -------------------------------------------------------------------------------------- | ----------------------------- |
| `testdata/umi/bisulfite_umi_R1.fastq.gz`       | 2,650 simulated directional bisulfite read pairs, 100 bp, inline 8 bp UMI on each read | `reference/genome.fa`         |
| `testdata/umi/bisulfite_umi_R2.fastq.gz`       | Read 2 of the above                                                                    | `reference/genome.fa`         |
| `testdata/umi/bisulfite_umi_names_R1.fastq.gz` | The same read pairs, 92 bp, with the UMIs in the read names instead                    | `reference/genome.fa`         |
| `testdata/umi/bisulfite_umi_names_R2.fastq.gz` | Read 2 of the above                                                                    | `reference/genome.fa`         |
| `testdata/umi/taps_umi_R1.fastq.gz`            | 5,200 TAPS read pairs from `testdata/taps`, 44 to 88 bp, inline 8 bp UMI on each read  | `reference/genome_taps.fa.gz` |
| `testdata/umi/taps_umi_R2.fastq.gz`            | Read 2 of the above                                                                    | `reference/genome_taps.fa.gz` |
| `testdata/umi/make_umi_test_data.py`           | The script that made them                                                              |                               |

Inline UMIs are the first 8 bases of each read: read structure `8M+T 8M+T`. In the `_names` files the UMIs are the last colon-separated field of the read name, as `UMI1+UMI2`, as BCL Convert writes them (e.g. `@UMISIM:1:UMIBS01:1:1101:1000:1000:TGGAGAAG+TTGTAATT`).

## How they were made

```
python3 testdata/umi/make_umi_test_data.py \
  --genome reference/genome.fa \
  --taps-r1 testdata/taps/taps_mm10_chr19_R1.fastq.gz \
  --taps-r2 testdata/taps/taps_mm10_chr19_R2.fastq.gz \
  --outdir testdata/umi
```

The script uses the Python standard library only. With the same inputs and the default seed (671) it writes byte-identical files.

- **Bisulfite reads:** 2,000 fragments drawn at random from `reference/genome.fa` (lambda), 112 to 400 bp long, half from each strand. They are bisulfite-converted as a directional library: every C outside a CpG reads as T, and 75% of CpG Cs are methylated. Each read has 92 genomic bases.
- **TAPS reads:** 4,000 read pairs drawn at random from `testdata/taps/taps_mm10_chr19_R{1,2}.fastq.gz`, unchanged (36 to 80 bp).
- **UMIs:** each of these source pairs gets a random 8 bp UMI on each read.
- **PCR copies:** 500 (bisulfite) and 1,000 (TAPS) copies of randomly chosen source pairs, with the same sequence and UMIs. In a quarter of the copied families, one copy has one UMI base changed, as a sequencing error would. No family has more than one such copy, so all its members are within one mismatch of each other.
- **Twins:** 150 (bisulfite) and 200 (TAPS) more copies of source pairs with new UMIs, at least 4 mismatches from the source. They are separate molecules that share a position, so they must not be marked.
- All read pairs are shuffled and renamed `UMISIM:1:<flowcell>:1:<tile>:<x>:<y>`.

`--truth <file>` also writes the role of each read pair (source, copy, copy with a UMI error, twin) and its family.

## Expected results

UMI-aware duplicate marking (fgumi dedup, or `deduplicate_bismark --barcode --umi_mismatches 1`) should flag every PCR copy and no twin. With exact UMI matching (plain `--barcode`), the 112 copies with a UMI error in the bisulfite set are kept, so it removes 388:

| Read set        | Read pairs | PCR copies (expected duplicates) | Twins |
| --------------- | ---------- | -------------------------------- | ----- |
| `bisulfite_umi` | 2,650      | 500                              | 150   |
| `taps_umi`      | 5,200      | 1,000                            | 200   |

Checked with nf-core/methylseq `--with_umi` (`tests/umi.nf.test`): every bisulfite pair aligns (bwa-mem3, bwa-meth and Bismark, all unique), 99.8% of the TAPS reads align (bwa-mem and bwa-mem3), and each route flags exactly the PCR copies above.
