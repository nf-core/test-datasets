# scdownstream test data

| Files | Contents | Generation |
| --- | --- | --- |
| `pbmc/` | Count matrices, PCA, neighbours, and Leiden labels | [Counts](generation/source.py), [analysis](generation/analysis.py) |
| `samplesheet.csv`, `samplesheet_single.csv`, `samplesheets/*.csv` | Samplesheets and analysis plans | |
| `extension_base/` | Atlas and matching scVI and Symphony models | [Reference recipe](generation/reference.py) |
| `extension_base_gene_presence/` | Atlas with per-sample gene presence and matching models | Copy the atlas and models from the scdownstream `tests/default.nf.test` run. Remove `uns/gene_presence_complete` from `merged.h5ad` with h5py. |
| `anndata-variations/*.h5ad` | AnnData variants, the Scanpy `.raw` pair, and the dense LIANA input | [AnnData variants](generation/structural.py), [Scanpy pair](generate_de_raw_fixtures.py), [LIANA input](generate_liana_dense_fixture.py) |
| `intermediates/fragments/merged_outer.h5ad` | AnnData base for fragment attachment | [Analysis recipe](generation/analysis.py) |
| `intermediates/fragments/**/*.parquet`, `intermediates/doublet_detection/edge_cases/*.parquet` | AnnData fragment tables and edge-case doublet calls and scores | [Parquet generator](generate_parquet_fixtures.py) |
| `intermediates/merge_embeddings/*.h5ad` | AnnData inputs for embedding merges | [Embedding generator](intermediates/merge_embeddings/generate.py) |
| `misc/filtered_feature_bc_matrix.h5` | 10x HDF5 count matrix | [Source recipe](generation/source.py) |
| `singleR/` | HPCA and Monaco Immune references | [SingleR recipe](generation/singler.py) |
| `volcanoplot/*.parquet` | Synthetic differential-expression tables | [Table generator](volcanoplot/make_fixtures.py) |

The count inputs come from [PRJNA1100403](https://www.ebi.ac.uk/ena/browser/view/PRJNA1100403).
Synthetic fixtures and generation scripts use the [MIT licence](LICENSE).
The LIANA consensus resource uses the BSD 3-Clause licence.
