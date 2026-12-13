# ![nfcore/test-datasets](docs/images/test-datasets_logo.png)

Test data to be used for automated testing with the nf-core pipelines

> ⚠️ **Do not merge your test data to `master`! Each pipeline has a dedicated branch (and a special one for modules)**

## Introduction

nf-core is a collection of high quality Nextflow pipelines. This repository contains various files for CI and unit testing of nf-core pipelines and infrastructure.

The principle for nf-core test data is as small as possible, as large as necessary. Please see the [guidelines](https://nf-co.re/docs/contributing/test_data_guidelines) for more detailed information. Always ask for guidance on the [nf-core slack](https://nf-co.re/join) before adding new test data.

## Documentation

nf-core/test-datasets comes with documentation in the `docs/` directory:

1.  [Add a new test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/ADD_NEW_DATA.md)
2.  [Use an existing test dataset](https://github.com/nf-core/test-datasets/blob/master/docs/USE_EXISTING_DATA.md)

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

## Datasets for nf-core/sativa

### raxtax prefilter module test fixtures

Small synthetic fixtures for the `RAXTAX`/`RAXTAXFILTER` local module tests (the raxtax-based prefilter added ahead of the pipeline's EPA-ng placement stage).

`raxtax_test.fasta`: a self-classification dataset for `RAXTAX`'s own test. Five short (80 bp) random DNA sequences forming two genuinely-consistent clusters (`SeqA1`/`SeqA2` labeled cluster A, `SeqB1`/`SeqB2` labeled cluster B) plus `SeqMisl`, whose sequence content is close to cluster A (5 mutations from `SeqA1`) but is deliberately labeled with cluster B's taxonomy. Mutation distances were chosen so `SeqA1`'s nearest neighbour stays `SeqA2` (not `SeqMisl`), keeping the genuine cluster A members correctly self-consistent. Verified against the real `raxtax` binary (with `--skip-exact-matches`, as the pipeline runs it) to confirm the expected classification: `SeqMisl` calls back to cluster A at confidence 1.0, everything else confidently confirms its own declared cluster.

`raxtaxfilter_test.tax`, `raxtaxfilter_test.out`, `raxtaxfilter_test.fasta`: a hand-authored fixture for `RAXTAXFILTER`'s own test (`raxtaxfilter_test.out` is a synthetic `raxtax.out`-format file, not produced by the real binary). Covers a correctly-classified sequence (`SeqOK`), a sequence needing best-hit selection among multiple candidate lines where the winning hit agrees at genus but disagrees at species (`SeqSpeciesMismatch`), and a sequence disagreeing at every rank (`SeqSevereMismatch`). Used to test both the best-hit-selection logic and the single-check-point (not cumulative) semantics of `--filter-rank`: at `--filter-rank 1` (species) `SeqSpeciesMismatch` is flagged, at `--filter-rank 2` (genus) it isn't, while `SeqSevereMismatch` is flagged at both.

### GTDB archaeal 16S dataset

121 real 16S rRNA gene sequences extracted from [GTDB release 220](https://data.gtdb.ecogenomic.org/releases/release220/220.0/genomic_files_all/ssu_all_r220.fna.gz) (`ssu_all_r220.fna.gz`, filtered to `d__Archaea`), covering 10 named species hand-picked to form a nested taxonomic relationship ladder:

- `Haloferax volcanii` / `Haloferax prahovense` -- a genus pair
- `Halorubrum distributum` -- same family (Haloferacaceae) as the pair, different genus
- `Haloarcula pellucida` -- same order (Halobacteriales), different family
- `Halorutilus salinus` -- same class (Halobacteria), different order
- `Methanosarcina barkeri` -- same phylum (Halobacteriota), different class
- `Saccharolobus islandicus` / `Saccharolobus solfataricus` -- a second genus pair, different phylum entirely (Thermoproteota)
- `Methanocaldococcus jannaschii` -- different phylum (Methanobacteriota_A); the first archaeal genome ever sequenced
- `Pyrococcus furiosus` -- different phylum (Methanobacteriota_B)

GTDB's own taxonomy was kept as-is, including several genuine `raxtax` self-classification disagreements found while building the set (e.g. all 3 `Pyrococcus furiosus` sequences classify as `Methanocaldococcus jannaschii` at full confidence, despite being full-length, non-truncated sequences) -- left in undoctored as honest hard cases rather than resolved one way or the other, since the panel is small enough that this may just reflect a small comparison pool. On top of the real data, one deliberate swapped-label pair was added as a guaranteed positive control: `DupHaloA` (real `H. volcanii` content, tagged with `S. islandicus`'s lineage) and `DupSulfoA` (the reverse), maximally divergent so the mismatch is unambiguous.

Provided in three forms:

- `gtdb_archaea_16s_unaligned.fasta` + `gtdb_archaea_16s.tax`: today's two-file pipeline input (unaligned FASTA + tab-separated taxonomy; needs aligning before use).
- `gtdb_archaea_16s_aligned.fasta`: the same 121 sequences aligned with MAFFT (`mafft --thread 4`), 2541 columns.
- `gtdb_archaea_16s_combined_unaligned.fasta` / `gtdb_archaea_16s_combined_aligned.fasta`: the same sequences/alignment in GTDB's own single-file convention (`>id taxonomy` header, no separate taxonomy file) -- built ahead of planned pipeline support for that as an alternative to the two-file input.

Sequence IDs are kept as GTDB's native `ACCESSION~CONTIG` form. Used by the `test_gtdb` Nextflow profile (`conf/test_gtdb.config` in the pipeline repo) and its pipeline-level nf-tests, which exercise the raxtax prefilter on real, full-length sequence data rather than the small structural fixtures used elsewhere.

### Barrnap archaeal rRNA HMM database

`barrnap_arc.hmm`: [Barrnap](https://github.com/tseemann/barrnap)'s bundled archaeal rRNA HMM database, extracted unmodified from `/usr/local/lib/barrnap/db/arc.hmm` inside the `quay.io/biocontainers/barrnap:0.9--hdfd78af_4` container (`docker cp`, no rebuild). A multi-profile HMMER3 file containing four separately-named profiles (`16S_rRNA` [Rfam RF01959], `23S_rRNA`, `5S_rRNA` [Rfam RF00001], `5_8S_rRNA` [Rfam RF00002]).

Used as the default `--hmm` value (with `--hmm_name 16S_rRNA`) for the pipeline's unaligned-input support: unaligned sequences are aligned via `hmmalign` against a single profile fetched from this database with `hmmfetch`, before continuing through the rest of the pipeline as a normal alignment. Paired with the `gtdb_archaea_16s_unaligned.fasta` fixture above (same sequences as the pre-aligned GTDB dataset, letting the two be cross-checked against each other) in the `test_gtdb_unaligned` profile.

### CHECKALIGNED module test fixture

`checkaligned_test_unaligned.fasta`: three short synthetic sequences of different lengths (16/10/20 bp), used by `CHECKALIGNED`'s own test to confirm it correctly classifies non-uniform-length FASTA as unaligned (paired with the already-uniform-length `sativa_loo_test.fasta` fixture above for the aligned case).

### Gap filter module test fixtures

`gapfilter_test.fasta` + `gapfilter_test.tax`: four short synthetic sequences for `GAPFILTER`'s own test -- `SeqGood1` (fully populated, non-gap proportion 1.0), `SeqGood2` (non-gap proportion exactly 0.8), `SeqBad1` (0.3) and `SeqBad2` (0.0, all gaps). Covers both the pipeline's default `--min_nongap` threshold (0.3) and a stricter one (0.8), including the exactly-at-threshold boundary case (`>=`, not `>`).

### Embedded-taxonomy module test fixtures

`resolvetaxonomy_test_embedded.fasta`: two short synthetic sequences (`SeqA`, `SeqB`) with taxonomy embedded directly in their FASTA header, GTDB-style (`>id taxonomy;string`), for `RESOLVETAXONOMY`'s own test of deriving a taxonomy file from `--sequences` headers when no separate `--taxonomy` file is given.

`resolvetaxonomy_test.tax`: a separate taxonomy file for the same two sequence names, but with deliberately _different_ (and clearly distinguishable -- `Archaea` rather than `Bacteria`) lineages than what's embedded in `resolvetaxonomy_test_embedded.fasta`'s headers. Used to test that an explicitly provided `--taxonomy` file always wins over embedded header text, with a warning rather than silently using the wrong source.

### Taxonomy backbone fixtures

Fixtures for the taxonomy backbone check, which compares the lineages of the input taxonomy with the Catalogue of Life (COL).
The COL data are a subset of lines of the COL monthly release of 2026-12-04: Bánki O, Roskov Y, et al. (2026). Catalogue of Life (COL26 Base). Catalogue of Life, Amsterdam, Netherlands. ISSN 2405-8858. [doi:10.48580/dgzzv](https://doi.org/10.48580/dgzzv). Licence CC BY 4.0; modified: a subset of lines.

- `col_mini_txtree.zip`: that release's TextTree cut down to the lines of the names the tests use and their ancestors, with its `metadata.yaml` (277 lines, 183 names at the ranks of the name table, in Bacillati (Bacteria), Animalia, Plantae, Fungi, Chromista and Protozoa). It holds, among others, the homonyms _Leichhardtia_ (an Apocynaceae genus, a snail, and synonyms of _Callitris_ and _Dendrophyllanthus_), _Morus_ (the mulberry and the gannet), _Pteridium_ (the bracken and a red alga) and _Phaseolus_ (the bean, a bivalve and a fossil alga); synonyms such as _Marsdenia australis_, _Anagallis arvensis_ and _Gentiana epichysantha_; the misapplied name _Ophryotrocha scutella_ auct.; and names written with a hybrid sign, a Unicode hyphen or Cyrillic letters. `dataset-317052.txtree` is a copy of nf-core/taxmarker's `tests/bin/taxonomybackbone/col_mini.txtree`. Used by `TAXONOMYBACKBONE_BUILD`'s test and the `test_taxonomy_backbone` profile.
- `col_mini.names.tsv`: the name table `TAXONOMYBACKBONE_BUILD` makes of that archive. Used by `TAXONOMYBACKBONE_CHECK`'s tests.
- `taxonomybackbone_test.tax`: the sequences of `sativa_test.phy` filed under UNITE-style plant lineages, among them _Leichhardtia_ under Pinales/Cupressaceae and _Swartzia_ under Dicranales/Ditrichaceae, which COL gives as Apocynaceae and Fabaceae genera.
- `taxonomybackbone_cases.tax`: one lineage per kind of name the check meets, for `TAXONOMYBACKBONE_CHECK`'s test: a species spelled with another Latin ending, a near spelling, another name of the same stem (_Cercospora caricis_, not _caricae_), placeholders, a named hybrid, a synonym that merges two species of the input, a synonym renamed with its genus (_Marsdenia australis_), an order COL places elsewhere (_Polygala_ under Polygalales, with _Abarema_ giving the input's own Fabales), a kingdom the sources disagree on and a misapplied name.
- `taxonomybackbone_cache/`: the name table (gzipped) and info file built from `col_mini_txtree.zip`, named as the `col` release of nf-core/taxmarker's `conf/taxonomy_backbones.config` (`col_2026-12-04`), so that the `test_taxonomy_backbone_cached` profile finds them and checks that a cached release is reused without a download. Rebuild it whenever `col_mini_txtree.zip` changes.
- `gtdb_archaea_16s.tax` is also used by `TAXONOMYBACKBONE_CHECK`'s test: GTDB lineages are skipped as prokaryotes.

To rebuild them from nf-core/taxmarker's `tests/bin/taxonomybackbone/`, with the pipeline's `bin/` on the `PATH` (the dates make the zip identical; `touch` takes local time):

```bash
cp col_mini.txtree dataset-317052.txtree
touch -t 202612040000 dataset-317052.txtree metadata.yaml
zip -X col_mini_txtree.zip dataset-317052.txtree metadata.yaml
taxonomybackbonebuild.py col_mini_txtree.zip names.tsv.gz info.tsv
gzip -dc names.tsv.gz > col_mini.names.tsv
gzip -dc names.tsv.gz | gzip -n -9 > taxonomybackbone_cache/col_2026-12-04.names.tsv.gz
cp info.tsv taxonomybackbone_cache/col_2026-12-04.info.tsv
```

## Support

For further information or help, don't hesitate to get in touch on our [Slack organisation](https://nf-co.re/join/slack) (a tool for instant messaging).

[^1]: From [stackoverflow](https://stackoverflow.com/a/60846265/11502856)
