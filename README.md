# ![nfcore/test-datasets](docs/images/test-datasets_logo.png)
Test data to be used for automated testing with the nf-core pipelines

> ⚠️ **Do not merge your test data to `master`! Each pipeline has a dedicated branch (and a special one for modules)**

## Introduction

nf-core is a collection of high quality Nextflow pipelines. This repository contains various files for CI and unit testing of nf-core pipelines and infrastructure.

The principle for nf-core test data is as small as possible, as large as necessary. Please see the [guidelines](https://nf-co.re/docs/contributing/test_data_guidelines) for more detailed information. Always ask for guidance on the [nf-core slack](https://nf-co.re/join) before adding new test data.

## Documentation

nf-core/test-datasets comes with documentation in the `docs/` directory:

01. [Add a new  test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/ADD_NEW_DATA.md)
02. [Use an existing test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/USE_EXISTING_DATA.md)

## Downloading test data

Due the large number of large files in this repository for each pipeline, we highly recommend cloning only the branches you would use.

```bash
git clone <url> --single-branch --branch <pipeline/modules/branch_name>
```

To subsequently clone other branches[^1]

```bash
git remote set-branches --add origin [remote-branch]
git fetch
```

## Support

For further information or help, don't hesitate to get in touch on our [Slack organisation](https://nf-co.re/join/slack) (a tool for instant messaging).

## Datasets for nf-core/metatdenovo

### MetaEuk eukaryotic ORF-calling test data (RPL28 locus)

Created to support development of MetaEuk-based eukaryotic ORF calling ([issue #459](https://github.com/nf-core/metatdenovo/issues/459)), same-contig locus-level consolidation ([issue #463](https://github.com/nf-core/metatdenovo/issues/463)), and cross-contig protein-cluster-level consolidation ([issue #460](https://github.com/nf-core/metatdenovo/issues/460)).
The pipeline's existing test data has no eukaryotic genomic (intron-containing) content, so it can't exercise splice-aware gene calling or cross-caller/cross-contig consolidation.

Source: the *Saccharomyces cerevisiae* S288C RPL28 locus (60S ribosomal protein uL15), which has a single, well-annotated intron.
Downloaded from NCBI:

* Genomic region `NC_001139.9:310767-312127` (chromosome VII, includes the 511 bp intron plus flanking sequence)
* Spliced mRNA `NM_001180968.1` (exact CDS, no UTR)
* Protein `NP_011412.1` (149 aa)

Three read sets were simulated from these references with `wgsim -e 0.005 -r 0.0 -R 0.0` (sequencing error only, no true mutations/indels), 200 read pairs each:

* `rpl28_genomic` -- reads from the genomic (intron-containing) sequence.
* `rpl28_mrna` -- reads from the original spliced mRNA.
* `rpl28_mrna_recoded` -- reads from a synonymously recoded version of the same CDS (every codon substituted for its maximally-divergent synonymous alternative via a full genetic-code lookup table), 38.9% nucleotide-divergent from the original mRNA but translating to an identical 149 aa protein.

Assembly behaviour (MEGAHIT, `community.wave.seqera.io/library/megahit_pigz:87a590163e594224`), verified empirically before committing this data:

* `rpl28_genomic` + `rpl28_mrna` co-assemble into a single 1348 bp contig.
  MEGAHIT's graph merges the intron-skipping and intron-containing paths, since they share enough sequence identity/coverage support.
  This is the intended same-contig, splice-aware ORF-calling case for #459/#463: one contig, two valid gene models (spliced vs. unspliced) that a splice-aware caller like MetaEuk must resolve as one locus.
* `rpl28_genomic` + `rpl28_mrna_recoded` assemble into two separate contigs (1335 bp genomic, 449 bp recoded).
  The nucleotide divergence is large enough that MEGAHIT does not merge them.
* All three read sets combined assemble into exactly two contigs (1348 bp merged genomic+original-mRNA, 449 bp recoded-only).
  This is the intended cross-contig, protein-level consolidation case for #460: two contigs, two ORF calls, but one shared protein once translated.

`rpl28_reference_db.faa` (copy of `NP_011412.1`) is included as a minimal homology-search reference database for MetaEuk.

```
test_data/metaeuk/rpl28_genomic_R1.fastq.gz
test_data/metaeuk/rpl28_genomic_R2.fastq.gz
test_data/metaeuk/rpl28_mrna_R1.fastq.gz
test_data/metaeuk/rpl28_mrna_R2.fastq.gz
test_data/metaeuk/rpl28_mrna_recoded_R1.fastq.gz
test_data/metaeuk/rpl28_mrna_recoded_R2.fastq.gz
test_data/metaeuk/rpl28_reference_db.faa
```

### Single-row `diamond_dbs.csv` variant for CI-lightweight multi-caller testing

Added to support [issue #462](https://github.com/nf-core/metatdenovo/issues/462) (running multiple `--orf_caller` values in one execution).
The pipeline's `tests/megahit_prokka_transdecoder.nf.test` needs `--diamond_dbs` on to catch a real class of bug (a Nextflow `.join()` silently dropping duplicate left-side keys when multiple ORF callers share the same diamond db name) -- but that test already combines two ORF callers' own containers, and adding the full two-row `samplesheet/diamond_dbs.csv` (pulling both the `ncbi-refseq-test` and `gtdb-r220-test` databases/containers) pushed the combination over the CI runner's disk budget.

`diamond_dbs_single.csv` is the same `ncbi-refseq-test` row already used in `diamond_dbs.csv` (chosen over `gtdb-r220-test` since it also exercises the `parse_with_taxdump` code path), just as the only row -- still enough to reproduce the duplicate-key bug (two callers sharing one db name), at roughly half the diamond-side CI cost. No new database files -- points at the same `.dmnd`/`.dmp` files `diamond_dbs.csv` already references.

```
samplesheet/diamond_dbs_single.csv
```

### KofamScan subworkflow test proteins

Added for the KofamScan subworkflow test in nf-core/metatdenovo ([PR #589](https://github.com/nf-core/metatdenovo/pull/589)), which runs KofamScan on batches of proteins.
The pipeline test's proteins come from a MEGAHIT assembly, which differs slightly between runs, so they cannot back a test that asserts exact annotations.

`proteins.faa.gz` holds 42 Prodigal proteins from nf-core/metatdenovo's `-profile test_kofamscan` (megahit + prodigal), headers unchanged, 11076 residues in all.
They were picked by their hits against the tiny KOfam database in `test_data/kofamscan/`:

* 20 proteins with a hit above the KO's threshold, one per KO.
* 5 proteins with only hits below threshold.
* 2 proteins with hits to two KOs each (`k141_479_4`, `k141_1034_23`).
* 15 proteins with no hit.

Run directly with `exec_annotation --format detail-tsv` (kofamscan 1.3.0, `quay.io/biocontainers/kofamscan:1.3.0--hdfd78af_2`) against that database, they give 29 hit rows, 21 of them above threshold.

### Diamond taxonomy subworkflow test proteins

Added for the Diamond taxonomy subworkflow test in nf-core/metatdenovo, which runs Diamond on batches of proteins.

`test_data/diamond_taxonomy/proteins.faa.gz` holds 54 proteins, 10870 residues in all:

* the 27 reference sequences of `gtdb-r220-test.dmnd` and the 22 of `ncbi-refseq-test.dmnd`, dumped with `diamond getseq` (diamond 2.2.1);
* the first 5 proteins of `test_data/kofamscan/proteins.faa.gz`, which hit neither database.

The reference sequences keep their database names, `<db>_<taxid>_<n>`, so the taxid each should get in its own database is part of its name.

```
test_data/diamond_taxonomy/proteins.faa.gz
```

### eggNOG subworkflow test database

Added for the eggNOG subworkflow test in nf-core/metatdenovo ([issue #576](https://github.com/nf-core/metatdenovo/issues/576)), which runs eggNOG-mapper on batches of proteins.
The full eggNOG database is over 10 GB compressed.

The files have the names and compression of the official downloads, so the test passes them as `--eggnog_db_url`, `--eggnog_dmnd_url` and `--eggnog_taxa_url`:

* `eggnog.db.gz`: `data/delete_me/eggnogmapper/eggnog.db` from the `modules` branch, gzipped.
  It holds two proteins.
* `eggnog_proteins.dmnd.gz`: the 12 proteins of `data/genomics/sarscov2/genome/proteome.fasta` from the `modules` branch, formatted with `diamond makedb` (diamond 2.0.15, in `quay.io/biocontainers/eggnog-mapper:2.1.13--pyhdfd78af_2`) and gzipped.
* `eggnog.taxa.tar.gz`: placeholders for `eggnog.taxa.db` and `eggnog.taxa.db.traverse.pkl`, without any taxa.

Only `ENSSASP00005000002.1` is in both `eggnog.db` and the DIAMOND database, so only proteins similar to it get an annotation ("threonine synthase").
The annotation itself has no biological meaning.

```
test_data/eggnog/eggnog.db.gz
test_data/eggnog/eggnog_proteins.dmnd.gz
test_data/eggnog/eggnog.taxa.tar.gz
```


[^1]: From [stackoverflow](https://stackoverflow.com/a/60846265/11502856)

### User-supplied ORF test data

Added for the pipeline tests of `--user_orfs` and `--user_orfs_gff`/`--user_orfs_faa` in nf-core/metatdenovo ([issue #662](https://github.com/nf-core/metatdenovo/issues/662)).
The tests run with `--user_assembly`, so the ORFs must refer to the contigs of that assembly.

`test_data/user_orfs/contigs.fa.gz` holds 24 contigs (422327 bp in all) of the MEGAHIT assembly of the `-profile test` reads (`samplesheet/samplesheet.csv`), headers unchanged (`k141_<n> flag=<f> multi=<m> len=<l>`).
They are the 8 contigs with the most featureCounts reads from each of the three samples (SAMPLE1_PE, SAMPLE2_PE and SAMPLE3_PE_1), counted on the Prodigal ORFs of the whole assembly.
Every sample therefore has reads on these contigs.

The two ORF sets are gff and protein fasta pairs, gzipped:

* `prodigal_single.gff.gz` and `prodigal_single.faa.gz` hold the 381 ORFs of Prodigal 2.6.3 run on those contigs with `-p single`, so they differ from the `-p meta` calls the pipeline makes on the same contigs.
  The gff `ID=` is `prodigal_single_<contig>_<n>` and the fasta headers carry the same ID and nothing else.
  The prefix keeps the IDs from clashing with the ORF IDs of the pipeline's own Prodigal run.
* `subset.gff.gz` and `subset.faa.gz` hold the 130 ORFs of `prodigal_single` on the first 8 contigs (sorted by name), with `ID=subset_<contig>_<n>`.
  They overlap `prodigal_single` exactly, so most loci on those contigs have three calls when the pipeline also runs Prodigal.

`samplesheet/user_orfs.csv` is the `--user_orfs` sheet for both sets.

```
samplesheet/user_orfs.csv
test_data/user_orfs/contigs.fa.gz
test_data/user_orfs/prodigal_single.faa.gz
test_data/user_orfs/prodigal_single.gff.gz
test_data/user_orfs/subset.faa.gz
test_data/user_orfs/subset.gff.gz
```
