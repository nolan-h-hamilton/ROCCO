# [CoCUT&Tag](https://doi.org/10.64898/2026.04.27.721191) · BMMC · `hg38`

## Overview
This file provides a template for ROCCO peak calling in single-cell epigenomic assays (scATAC-seq, scCUT&Tag, etc.)

We use a dataset presented in [*CoCUT&Tag maps linked chromatin states at single-molecule, single-cell resolution*](https://doi.org/10.64898/2026.04.27.721191). This study profiled bone marrow mononuclear cells (BMMCs) from four human donors to measure H3K27me3, H3K4me1, H3K4me2, or H3K4me3.

We will focus our analysis on two opposing marks:

* H3K27me3 is a broad, repressive mark commonly associated with facultative heterochromatin states, in which DNA is compacted and made less accessible for TF binding, effectively silencing gene expression.

* H3K4me3 is a narrow promoter-associated mark linked to transcription initiation

## Donors, marks, and cell types

### Download

The following script will download and extract the necessary files and metadata for both makrs in 4 replicates.

Note this download script requires  [`bgzip`](https://github.com/samtools/htslib) and [`tabix`](https://github.com/samtools/htslib) installed and available in `PATH`. Both
are part of the [HTSlib](https://github.com/samtools/htslib) suite and can be
built from source or installed with popular library and package managers
like [`bioconda`](https://anaconda.org/channels/main/packages/htslib/overview).

```bash
cd examples
beds=data/Janssens_Lab_Data/BMMC_Beds

# this is about 12 Gb 
curl -fL 'https://zenodo.org/records/18683901/files/data.tar.gz?download=1' |
  tar -xzf - "$beds" data/sample_sheet_PR{001798,001799,001855,001856}.tsv

for mark in H3K27me3 H3K4me3; do
  awk -F '\t' -v mark="$mark" '$7 == mark && $14 == "CoCnT" {print $1}' data/sample_sheet_PR*.tsv |
    while read -r sample; do
      bgzip -dc "$beds"/PR*/BED/"$sample.bed.gz"
    done |
    awk -F '\t' -v mark="$mark" '
      NR == FNR {
        if ($4 == mark && ($5 == "PrePro_B" || $5 == "Plasma"))
          out[$1] = $2 ".bed"
        next
      }
      $4 in out { print > out[$4] }
    ' bmmc_cells.tsv -

  for bed in "${mark}"_Lot*.bed; do
    sort -k1,1 -k2,2n -k3,3n "$bed" | bgzip -c > "$bed.gz"
    tabix -p bed "$bed.gz"
    rm "$bed"
  done
done
BASH
```

In the above, if `curl` is not available, try `wget`.

### Sequencing Inputs

* **Single-cell formats and controls:**
  * [fragment files (`.tsv.gz`)](https://www.10xgenomics.com/support/software/cell-ranger-atac/latest/analysis/outputs/fragments-file)
    * These have tab-delimited format `chrom`, `start`, `end`, `barcode`, optional read support 5th column.
  * BAM files (barcodes in `scParams.barcodeTag`, default `CB`)
  * binned `.h5ad` matrices (`matrixRows`: `cells` or `pseudobulks`). Note that this limits preprocessing options compared to fragment or BAM files.
* **Cell metadata (`scParams.cellMetadata`):** TSV/CSV or `.h5ad` `obs` table with columns for barcodes, cell types/groups:
  * `barcodeColumn` (default: first column or `obs` index) identifies cells; `groupColumn` labels cell types or groups.
  * `sampleColumn` (optional) matches `metadataSample`, `samples[].name`, or the filename stem when donors or marks share one file.
* **Fits (`scParams.fits`):**
  * List `{name, selectGroups}` entries to fit separate, pooled, or chosen subsets from `groupColumn`.
  * Set `auto` for one fit per group

### Metadata

In these four rows from `bmmc_cells.tsv`, `sampleID` separates barcodes shared across marks; ROCCO ignores extra columns (`donor_lot`, `mark`):

| `barcode` | `sampleID` | `donor_lot` | `mark` | `cell_type` |
|:---|:---|:---|:---|:---|
| `AAATACAG_AGGTTGCC_E08-4` | `H3K27me3_Lot2501403007` | `Lot2501403007` | H3K27me3 | `PrePro_B` |
| `AAATACAG_AGGTTGCC_E08-4` | `H3K4me3_Lot2501403007` | `Lot2501403007` | H3K4me3 | `PrePro_B` |
| `AAACGGTC_AACATGAT_G01-4` | `H3K27me3_Lot2505407006` | `Lot2505407006` | H3K27me3 | `Plasma` |
| `AAACGGTC_AACATGAT_G01-4` | `H3K4me3_Lot2505407006` | `Lot2505407006` | H3K4me3 | `Plasma` |

## ROCCO Configuration

### [`bmmc_H3K27me3.yaml`](examples/bmmc_H3K27me3.yaml)

Note, `cell_type` in `bmmc_cells.tsv` corresponds to the `groupColumn`

```yaml
experimentName: bmmc_H3K27me3

genomeParams:
  name: hg38

inputParams:
  files: ["H3K27me3_Lot*.bed.gz"]

scParams:
  cellMetadata:
    path: bmmc_cells.tsv
    barcodeColumn: barcode
    sampleColumn: sampleID
    groupColumn: cell_type
  fits:
    - {name: PrePro_B, selectGroups: [PrePro_B]}
    - {name: Plasma, selectGroups: [Plasma]}
```

### [`bmmc_H3K4me3.yaml`](examples/bmmc_H3K4me3.yaml)

```yaml
experimentName: bmmc_H3K4me3

genomeParams:
  name: hg38

inputParams:
  files: ["H3K4me3_Lot*.bed.gz"]

scParams:
  cellMetadata:
    path: bmmc_cells.tsv
    barcodeColumn: barcode
    sampleColumn: sampleID
    groupColumn: cell_type
  fits:
    - {name: PrePro_B, selectGroups: [PrePro_B]}
    - {name: Plasma, selectGroups: [Plasma]}
```

### Run ROCCO

ROCCO can now be run on the specified configurations each mark and cell type:

```bash
rocco --config bmmc_H3K27me3.yaml
```

```bash
rocco --config bmmc_H3K4me3.yaml
```

both produce narrowPeak and gappedPeak output files (see [ROCCO outputs](README.md#outputs)).

```plain
bmmc_H3K27me3_PrePro_B.narrowPeak
bmmc_H3K27me3_PrePro_B.gappedPeak

bmmc_H3K27me3_Plasma.narrowPeak
bmmc_H3K27me3_Plasma.gappedPeak


bmmc_H3K4me3_PrePro_B.narrowPeak
bmmc_H3K4me3_PrePro_B.gappedPeak

bmmc_H3K4me3_Plasma.narrowPeak
bmmc_H3K4me3_Plasma.gappedPeak
```

### Interpreting Results

### Summary