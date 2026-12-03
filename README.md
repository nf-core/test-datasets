# ![nfcore/test-datasets](docs/images/test-datasets_logo.png)

Test data to be used for automated testing with the nf-core pipelines

## Test data for Demultiplex

Data also used by modules lives on the
[`modules` branch](https://github.com/nf-core/test-datasets/tree/modules/data/genomics/homo_sapiens),
and the samplesheets on this branch point there when possible.

### Illumina Runfolders

#### MiSeq

This folder contains data from a MiSeq run. The data has been trimmed to only
keep the first tile in each cycle. To demultiplex this data, you will need to
use `--tiles s_1_1101` with `bcl2fasq` or `--first-tile-only true` with
`bclconvert`.

#### NovaSeq 6000

This folder contains data from a NovaSeq 6000 run. The data has been trimmed to
only keep the first tile in each cycle. To demultiplex this data, you will need
to use `--tiles s_1_2101` with `bcl2fasq` or `--first-tile-only true` with
`bclconvert`.
