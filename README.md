# ![nfcore/test-datasets](docs/images/test-datasets_logo.png)

Test data to be used for automated testing with the nf-core pipelines

> ⚠️ **Do not merge your test data to `master`! Each pipeline has a dedicated branch (and a special one for modules)**

## Introduction

This branch contains test data for the [nf-core/genephylo](https://github.com/nf-core/genephylo) pipeline.

## Documentation

nf-core/test-datasets comes with documentation in the `docs/` directory:

1.  [Add a new test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/ADD_NEW_DATA.md)
2.  [Use an existing test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/USE_EXISTING_DATA.md)

## Downloading test data

Due the large number of large files in this repository for each pipeline, we highly recommend cloning only the branch you would use.

```bash
git clone https://github.com/nf-core/test-datasets.git --single-branch --branch genephylo
```

To subsequently clone other branches[^1]

```bash
git remote set-branches --add origin [remote-branch]
git fetch
```

## Content of this repository

`testdata/blastdb/mammals_db.fasta`: 67 full-length mRNAs (5'UTR + CDS + 3'UTR, 1.6 to 2.7 kb) from 15 mammal species, used to build a small nucleotide BLAST database. Seven of them are alternative transcripts (isoforms) of TSTG1 and TSTG2 (see [Isoforms](#isoforms)).

`testdata/blastdb/mammals_taxid_map.txt`: two-column, space-separated mapping `accession.version taxid` for every sequence in `mammals_db.fasta`, for use with `makeblastdb -taxid_map`.

`testdata/blastdb/mammals_taxid_names.tsv`: two-column, tab-separated mapping `taxid scientific name` for the 15 taxids of `mammals_taxid_map.txt`, for use with `--blastdb_taxnames`. It lets the pipeline name species without downloading NCBI's BLAST `taxdb`. The names are the NCBI Taxonomy scientific names, retrieved with E-utilities (`esummary.fcgi?db=taxonomy`) on 2026-12-18. Two are subspecies, as in the species tree codes: `Gorilla gorilla gorilla` (9595, `GORGOG`) and `Canis lupus familiaris` (9615, `CANLUF`).

`testdata/blastquery/TSTG1_nt.fasta`, `testdata/blastquery/TSTG2_nt.fasta`: CDS (nucleotide) of human TSTG1 and TSTG2 respectively. Queries for `blastn`.

`testdata/blastquery/TSTG1_aa.fasta`, `testdata/blastquery/TSTG2_aa.fasta`: translated CDS (protein) of human TSTG1 and TSTG2 respectively. Queries for `tblastn`.

`testdata/speciestree/mammals_sptree.nwk`: rooted species tree (Newick, topology only, no branch lengths) of the 15 species in `mammals_db.fasta`, with full species names as leaves (spaces replaced by underscores, e.g. `Homo_sapiens`). For reconciliation with `treerecs`.

`testdata/speciestree/mammals_sptree_codes.nwk`: same tree with species codes as leaves (first 3 letters of genus + first 3 letters of species, e.g. `HOMSAP`; for three-part names, 3 + 2 + 1 letters, e.g. `CANLUF` for _Canis lupus familiaris_).

### Species

| Species               | NCBI taxid | Sequences |
| --------------------- | ---------- | --------- |
| Homo sapiens          | 9606       | 8         |
| Pan troglodytes       | 9598       | 5         |
| Gorilla gorilla       | 9595       | 4         |
| Macaca mulatta        | 9544       | 4         |
| Callithrix jacchus    | 9483       | 3         |
| Mus musculus          | 10090      | 5         |
| Rattus norvegicus     | 10116      | 3         |
| Oryctolagus cuniculus | 9986       | 4         |
| Bos taurus            | 9913       | 6         |
| Ovis aries            | 9940       | 3         |
| Sus scrofa            | 9823       | 4         |
| Equus caballus        | 9796       | 5         |
| Canis lupus           | 9615       | 6         |
| Felis catus           | 9685       | 3         |
| Loxodonta africana    | 9785       | 4         |

### Genes

| Gene  | Description                              | Species |
| ----- | ---------------------------------------- | ------- |
| TSTG1 | test gene family member 1                | 15      |
| TSTG2 | test gene family member 2 (paralog)      | 13      |
| TSTG3 | test gene family member 3 (distant)      | 12      |
| TSTD1 | test decoy gene 1 (unrelated to TSTG1-3) | 10      |
| TSTD2 | test decoy gene 2 (unrelated to TSTG1-3) | 10      |

### Isoforms

To test isoform selection (IsoSel), seven alternative transcripts were derived from existing TSTG1 and TSTG2 records and appended to the end of `mammals_db.fasta`. The original records are unchanged. Following RefSeq, their headers carry `transcript variant N` (`NM_`) or `transcript variant XN` (`XM_`), e.g.:

```text
>NM_001337537.1 Homo sapiens test gene family member 1 (TSTG1), transcript variant 2, mRNA
```

| Accession      | Gene  | Species         | Derived from   | Change                                                                   | ORF (aa)  |
| -------------- | ----- | --------------- | -------------- | ------------------------------------------------------------------------ | --------- |
| NM_001337537.1 | TSTG1 | Homo sapiens    | NM_001337536.2 | in-frame exon skip (135 nt removed mid-CDS)                              | 451 → 406 |
| NM_001337538.1 | TSTG1 | Homo sapiens    | NM_001337536.2 | alternative last exon (CDS cut at 70%, 60 nt novel coding + stop)        | 451 → 336 |
| NM_001365210.1 | TSTG1 | Bos taurus      | NM_001365209.2 | alternative 5'UTR only (first 40 nt replaced by 75 nt, no ATG): same CDS | 421 → 421 |
| XM_062051671.1 | TSTG1 | Canis lupus     | XM_062051669.2 | in-frame exon skip (99 nt)                                               | 433 → 400 |
| NM_001365736.1 | TSTG2 | Homo sapiens    | NM_001365735.1 | in-frame exon skip (120 nt)                                              | 419 → 379 |
| XM_063851640.1 | TSTG2 | Pan troglodytes | XM_063851639.1 | alternative last exon (CDS cut at 75%, 45 nt novel coding + stop)        | 419 → 330 |
| XM_056207824.1 | TSTG2 | Equus caballus  | XM_056207823.1 | in-frame exon skip (126 nt)                                              | 419 → 377 |

Positions are taken on the longest ORF and cut on codon boundaries; novel sequence is random (seeded) and contains no stop codon (coding) or ATG (5'UTR). After isoform selection, one sequence per species and gene is expected to remain, and it should be the original (longest, best-aligning) record. For Bos taurus TSTG1, both transcripts share the same CDS, so either may be kept.

## Test dataset origin

The sequences are **simulated** and are not real biological sequences.

Accessions follow RefSeq style (`NM_` for human, mouse, rat and cow; `XM_` "PREDICTED" records for the other species) but are made up and may collide with real RefSeq records. FASTA headers follow the RefSeq format, e.g.:

```text
>XM_062602053.1 PREDICTED: Callithrix jacchus test gene family member 3 (TSTG3), mRNA
```

### Expected results

Verified with BLAST+ 2.12, using human TSTG1 or TSTG2 as query and `-task blastn`:

- `-perc_identity 80`: hits TSTG1 and TSTG2 in 13 species, no TSTG3 (paralog hits at 86 to 89% identity). All seven isoforms are hit (TSTG1: 19 sequences in 15 species; TSTG2: 16 sequences in 13 species, checked with BLAST+ 2.16).
- `-perc_identity 70`: additionally hits TSTG3 in 12 species (hits at 73.5 to 76% identity).
- The decoys (TSTD1, TSTD2) never hit.

## Support

For further information or help, don't hesitate to get in touch on our [Slack organisation](https://nf-co.re/join/slack) (a tool for instant messaging).

[^1]: From [stackoverflow](https://stackoverflow.com/a/60846265/11502856)
