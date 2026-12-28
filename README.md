# ![nfcore/test-datasets](docs/images/test-datasets_logo.png)
Test data to be used for automated testing with the nf-core pipelines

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

## Test data for nf-core/proteinfamilies

This branch contains test data for the [nf-core/proteinfamilies](https://github.com/nf-core/proteinfamilies) pipeline, in the test_data folder.

* **mgnifams_input_small.faa**: An amino acid fasta file of metagenomics derived sequences called from the MGnify analysis pipelines. The file contains 50K sequences, a size that allows the pipeline to execute both fast and also create enough clusters/families to sufficiently test all modules of the proteinfamilies pipeline. Called by samplesheets samplesheet.csv, samplesheet_multi_sample_with_gz.csv and samplesheets/v3/samplesheet_update.csv (`create_only`). It is used in the default, minimal and multi-sample/compressed test configurations.
* **mgnifams_input_small_copy.faa.gz**: A compressed copy of mgnifams_input_small.faa. Called by samplesheet samplesheet_multi_sample_with_gz to simultaneously test for the functionality of both multi-sample and compressed fasta inputs, and by samplesheets/v3/samplesheet_update.csv (`update_hmm_seed_gz`).
* **mgnifams_extra.faa**: An amino acid fasta file of another 50K sequences. Called by samplesheets samplesheet_update.csv and samplesheet_full.csv to test the functionality of the update families mechanism. Sequences that match existing families are processed along those families, which are then updated. Non-hit sequences will go through the basic family generation workflow.
* **existing_hmms.tar.gz**: A compressed archive containing 5 HMM files (.hmm.gz) of previously generated families (from mgnifams_input_small.faa). Called by samplesheets samplesheet_update.csv and samplesheet_full.csv to test the functionality of the update families mechanism.
* **existing_msas.tar.gz**: A compressed archive containing 5 MSA files (.aln) of previously generated families (from mgnifams_input_small.faa). Called by samplesheets samplesheet_update.csv and samplesheet_full.csv to test the functionality of the update families mechanism. The files in the archive are the same in number as those in the HMM archive, and their base file names are matching.
* **mgnifams_extra.faa.gz**: A compressed copy of mgnifams_extra.faa. Used by the update families module and subworkflow tests of the pipeline to test compressed fasta input.

### v3 test data (pipeline v3.0.0 onwards)

Pipeline v3.0.0 changed the samplesheet columns to `id,fasta,existing_hmms,existing_seed_msas,existing_full_msas`. The new samplesheets live in `samplesheets/v3/`; the top-level `samplesheets/` and the archives above are kept unchanged for earlier pipeline releases.

* **samplesheets/v3/samplesheet.csv**, **samplesheet_multi_sample_with_gz.csv**, **samplesheet_full.csv**: Same inputs as their v2 counterparts, with the v3 columns. The `mgnifams_update` sample of samplesheet_full.csv uses the v3 archives below.
* **samplesheets/v3/samplesheet_update.csv**: One sample per update input combination: `update_hmm_only` (HMMs only), `update_hmm_seed_gz` (HMMs + seed MSAs, compressed fasta) and `update_hmm_seed_full` (HMMs + seed MSAs + full MSAs), plus `create_only` (fasta only), so that update and create-only samples run together. `update_hmm_seed_gz` uses mgnifams_input_small_copy.faa.gz, whose sequences differ from the mgnifams_extra.faa of the other update samples, so the update outputs differ per sample.
* **v3/existing_hmms.tar.gz**: A compressed archive containing 5 HMM files (.hmm.gz). `existing_fam_1` to `existing_fam_4` come from a pipeline v2.6.0 test_full run and all get hits in mgnifams_extra.faa. `existing_fam_zero_hits` is built from 5 sequences of the Pfam PF00087 (snake three-finger toxin) seed and gets no hits in mgnifams_extra.faa, to test the handling of existing families without hits.
* **v3/existing_seed_msas.tar.gz**: A compressed archive containing the 5 seed MSA files (.aln) the HMMs above were built from.
* **v3/existing_full_msas.tar.gz**: A compressed archive containing the 5 full MSA files (.aln) of the same families.

The three v3 archives contain the same families, and their base file names match each other and the `NAME` field of each HMM.

### v3.1 test data (pipeline v3.1.0 onwards)

In the files above, a sequence that is a slice of a protein is named `<protein>_<start>_<end>`, which the pipeline reads as a whole protein. `samplesheets/v3.1/` and `test_data/v3.1/` hold the same data with these names as `<protein>/<start>-<end>`; sequences, record order and base file names are unchanged. A second range is folded into the first (`4529851305_271_377/1-104` is now `4529851305/271-374`). The older files stay as they are, for earlier pipeline releases and the nf-core/modules tests.

* **samplesheets/v3.1/**: The same samples as in `samplesheets/v3/`, with the renamed files.
* **test_data/v3.1/**: Renamed copies of the files that hold sequence names, under the same relative paths. Files without sequence names (HMMs, `similarities.csv`, `redundant_fam_ids.txt`) have no copy here: use the existing ones, e.g. `v3/existing_hmms.tar.gz`.
* **v3.1/existing_full_msas.tar.gz**: Here the full MSA of `existing_fam_zero_hits` is a Stockholm file (`.sto`) with the first 48 columns of the v3 alignment. An update also searches the members of the given full MSAs; these fragments cover too little of the family's HMM to be recruited, so the family passes through the update with a Stockholm full MSA.
* **samplesheets/v3.1/samplesheet_full_merge.csv**: The two samples of `samplesheets/v3.1/samplesheet_full.csv` plus `curated_merge`, whose families get merged with the default merging parameters.
* **v3.1/curated_families.faa**: An amino acid fasta file of 1,122 sequences: members of six curated families, some of which split into similar clusters that the pipeline merges again, and 500 Swiss-Prot proteins as background. One of the merges needs a `family_similarity_min_model_coverage` of about 0.8 and is lost at 0.9. The sequences are unchanged; the names are written with letters, digits, `_`, `.`, `-` and, for a region of a protein, `/<start>-<end>`.

  | Source | Sequences | Families | Licence |
  |---|---|---|---|
  | [PANTHER](https://pantherdb.org) 20.0 | 490 | PTHR10300, PTHR13932, PTHR30371, PTHR43876 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) ([terms](https://pantherdb.org/tou.jsp)) |
  | [Pfam](https://www.ebi.ac.uk/interpro/entry/pfam/) 37.2 seed alignments, gaps removed | 132 | PF02936, PF06226 | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) |
  | [UniProtKB/Swiss-Prot](https://www.uniprot.org), downloaded in December 2026 | 500 | none | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

  UniProt asks to reproduce its statement with each copy: "We have chosen to apply the Creative Commons Attribution 4.0 International (CC BY 4.0) License (https://creativecommons.org/licenses/by/4.0/) to all copyrightable parts of our databases."

## Support

For further information or help, don't hesitate to get in touch on our [Slack organisation](https://nf-co.re/join/slack) (a tool for instant messaging).

[^1]: From [stackoverflow](https://stackoverflow.com/a/60846265/11502856)
