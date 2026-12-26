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

## gwasgeneassociationtesting test data

Test data for the `test` profile of
[nf-core/gwasgeneassociationtesting](https://github.com/nf-core/gwasgeneassociationtesting).

100 protein-coding autosomal genes were sampled at random from GENCODE v19. Every
input was then restricted to what those genes need: gene annotation, GWAS summary statistics, and reference
panel to the genes ±10 kb, plus a few eQTL, Hi-C and co-expression (TOM) links per gene.

All coordinates are GRCh37/hg19. The GTEx v8 eQTL variant ids are hg38; the lookup table
subset translates them to hg19.

### Files

| File | Content |
| --- | --- |
| `gene_list/genes100.txt` | The 100 sampled genes (Ensembl ids without version), for the samplesheet column `score_genes`. |
| `gene_annotation/gencode.v19.annotation_subset.gtf` | GENCODE v19 gene / transcript / exon lines of the 100 sampled genes and their TOM partner genes (251 genes). |
| `gwas/afib_genes100.tbl` | AFib GWAS summary statistics: header + the 101,546 rows inside the 100 genes ±10 kb and at the kept eQTL / Hi-C SNPs. |
| `reference_panel/EUR_subset.bed`, `.bim`, `.fam` | 1000 Genomes phase 3 EUR PLINK panel, restricted to the 72,805 SNPs of the GWAS subset; all 503 samples. SNP ids are `CHR:POS:A1:A2` with the alleles sorted. |
| `eqtl/Heart_Atrial_Appendage.v8.signif_variant_gene_pairs_subset.txt.gz` | GTEx v8 Heart Atrial Appendage significant eQTL pairs (853 total): up to 5 per sampled / partner gene , most significant first, keeping only variants that lift to hg19 and are in the GWAS with the same alleles. |
| `eqtl/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table_subset.txt.gz` | GTEx v8 variant lookup table (hg38 → hg19) rows of those 853 variants. |
| `hic/heart_HiC_subset.bedpe` | Heart promoter-capture Hi-C promoter–other pairs (intra-chromosomal, see Sources): up to 3 per sampled gene with one anchor on its promoter (300 contacts, all 100 genes). |
| `expression/GTEx_v8_Heart_Atrial_Appendage_Expression_subset.txt` | GTEx v8 Heart Atrial Appendage TPM matrix (gene symbols × 429 samples) of 503 genes: the sampled genes in the co-expression network, their 3 most correlated partner genes each and 300 random background genes. Already restricted to the 20 % most variable genes. |



### How it was made

With `scripts/make_test_data.py` (Python ≥ 3.9; pandas and numpy for the TOM step, through
`scripts/build_tissue_expression.py`), from the full files listed under Sources (the Hi-C
input `heart_HiC.bedpe` first made with `scripts/prepare_heart_pcHiC_bedpe.sh`):

```bash
scripts/make_test_data.py --input-dir <folder of the full inputs> --n-genes 100 --seed 42
# defaults: --gene-window 10000 --eqtl-per-gene 5 --hic-per-gene 3 --hic-snps-per-anchor 10
#           --tom-partners 3 --tom-background 300 --tom-variance-quantile 0.8
```

What is kept per sampled gene:

- **Positional:** all GWAS / panel SNPs within ±10 kb of the gene.
- **eQTL:** the 5 most significant eQTLs (`pval_nominal`) whose variant lifts to hg19 and is in
  the GWAS with the same alleles.
- **Hi-C:** the 3 contacts with the highest `score` (column 7; column 4 of the GEO
  `.po.all.txt` files, copied unchanged) with one anchor on a promoter of the gene (2 kb
  upstream of a TSS), and 10 evenly spaced GWAS SNPs in each far anchor.
- **TOM:** the 3 genes with the highest |Pearson r| in the tissue network (top 20 % most
  variable genes) that have eQTLs and a GENCODE v19 symbol. Their eQTLs are kept like those of
  the sampled genes.

### Sources

| Data | Original file | Source | Reference |
| --- | --- | --- | --- |
| AFib GWAS | `nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl.gz`  | [Willer lab, University of Michigan](https://csg.sph.umich.edu/willer/public/afib2018/nielsen-thorolfsdottir-willer-NG2018-AFib-gwas-summary-statistics.tbl.gz) | Nielsen JB, Thorolfsdottir RB, et al. Biobank-driven genomic discovery yields new insight into atrial fibrillation biology. *Nat Genet* 50, 1234–1239 (2018). doi:10.1038/s41588-018-0171-3 |
| Reference panel | 1000 Genomes phase 3 GRCh37, EUR super-population, PLINK; built with [gnext_reference_data](https://github.com/DyHealthNet/gnext_reference_data).| [Zenodo](https://doi.org/10.5281/zenodo.17940903) | 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature* 526, 68–74 (2015). doi:10.1038/nature15393 |
| Gene annotation | `gencode.v19.annotation.gtf` | [GENCODE](https://www.gencodegenes.org/human/release_19.html) | Harrow J, et al. GENCODE: the reference human genome annotation for The ENCODE Project. *Genome Res* 22, 1760–1774 (2012). doi:10.1101/gr.135350.111 |
| eQTL, lookup table, expression | `Heart_Atrial_Appendage.v8.signif_variant_gene_pairs.txt.gz`, `GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table.txt.gz`, `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz`, `GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt` | [GTEx Portal](https://gtexportal.org/home/downloads/adult-gtex) | GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318–1330 (2020). doi:10.1126/science.aaz1776 |
| Hi-C | `GSE86189_RA.po.all.txt.bz2`, `GSE86189_LV.po.all.txt.bz2`, `GSE86189_RV.po.all.txt.bz2` (promoter–other interactions of right atrium, left ventricle, right ventricle) converted to `heart_HiC.bedpe` by `scripts/prepare_heart_pcHiC_bedpe.sh` (as in [doi:10.1371/journal.pcbi.1009908](https://doi.org/10.1371/journal.pcbi.1009908)).| [GEO GSE86189](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE86189) | Jung I, et al. A compendium of promoter-centered long-range chromatin interactions in the human genome. *Nat Genet* 51, 1442–1449 (2019). doi:10.1038/s41588-019-0494-8 |

## Support

For further information or help, don't hesitate to get in touch on our [Slack organisation](https://nf-co.re/join/slack) (a tool for instant messaging).

[^1]: From [stackoverflow](https://stackoverflow.com/a/60846265/11502856)
