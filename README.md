# ROCCO: [R]obust [O]pen [C]hromatin Detection via [C]onvex [O]ptimization

[![Tests](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml/badge.svg)](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml)
![PyPI - Version](https://img.shields.io/pypi/v/rocco?logo=Python&logoColor=%23FFFFFF&color=%233776AB&link=https%3A%2F%2Fpypi.org%2Fproject%2Frocco%2F)

## What

ROCCO is an algorithm for detecting consensus peaks across multisample high-throughput sequencing datasets where signal enrichment recurs across replicates or cell groups.

### Input/Output

* **Inputs** (powered by [`ccounts`](https://pypi.org/project/ccounts/)):
  * Bulk or barcoded `BAM` alignments
  * Coordinate-sorted, tabix-indexed `FRAGMENTS` tables (`.tsv.gz` / `.bed.gz`)
  * Binned single-cell or pseudobulk `H5AD` count matrices
  * Pre-scored `BEDGRAPH` continuous signal tracks
* **Outputs**:
  * Consensus BED3 intervals (`outputParams.outputFile`)
  * Optional `narrowPeak`, `gappedPeak`, and peak raw count matrix sidecars (`peakParams.peakMode: narrow | broad | both`) with empirical-null $p$-values and Benjamini–Hochberg $q$-values for count inputs (`BAM`, `FRAGMENTS`, `H5AD`)

## How

ROCCO formulates consensus peak calling as a penalized chain optimization problem over genomic bins:

* Empirical-Bayes moderated weighted least squares scores combine replicate signal magnitude and consistency
* Assembly blacklists (defaulting to `ccounts.assemblyBlacklistRanges` when available) mask artifactual loci from scoring, DP selection, and empirical-null sampling
* Feature length scale and dependence span are estimated via `ccounts` (`peakParams.lengthScaleOptions`), or overridden directly with `peakParams.lengthScaleBP`
* Scale-adaptive Dawid–Skene two-class Binomial replicate-agreement budgets (requiring at least 3 replicates) calibrate per-chromosome selection penalties without storing normalized replicate matrices across chromosomes
* Spatial fragmentation is penalized via total variation ($\gamma \sum_i |x_{i+1} - x_i|$) and solved exactly by dynamic programming

## CLI Usage

ROCCO uses a YAML configuration file with optional repeatable `--set KEY=VALUE` overrides:

```shell
rocco --config run.yaml
rocco --config run.yaml --set countingParams.intervalSizeBP=50
rocco --config run.yaml --set 'genomeParams.chromosomes=[chr21, chr22]' --set peakParams.peakMode=both
```

Run `rocco --help` for the CLI reference (`--config`, `--set`, `--verbose`, `--version`).

## YAML Configuration Examples

### Bulk BAM (`RPGC` normalization, default assembly blacklist, narrow + broad sidecars)

```yaml
experimentName: atacDemo

genomeParams:
  name: hg38
  chromosomes: [chr6, chr7, chr11, chr16, chr17, chr18, chr21, chr22]
  excludeChroms: []
  excludeForNorm: [chrX, chrY, chrM]
  useBlacklist: true

inputParams:
  bamFiles:
    - sample1.bam
    - sample2.bam
    - sample3.bam

countingParams:
  intervalSizeBP: 100
  normMethod: RPGC
  countMode: conservedFractionalOverlap
  bamInputMode: auto
  flagExclude: 3844
  minMappingQuality: 20
  threads: auto

peakParams:
  peakMode: both
  ecdfSamples: 2000

outputParams:
  outputFile: rocco_peaks.bed
```

### Single-Cell `FRAGMENTS` or `H5AD`

```yaml
experimentName: scAtacGroup

genomeParams:
  name: hg38
  chromosomes: [chr21, chr22]

inputParams:
  samples:
    - name: donor1
      path: donor1.fragments.tsv.gz
      selectGroups: [T_cell]
    - name: donor2
      path: donor2.fragments.tsv.gz
      selectGroups: [T_cell]
    - name: donor3
      path: donor3.fragments.tsv.gz
      selectGroups: [T_cell]

countingParams:
  intervalSizeBP: 100
  normMethod: RPGC
  fragmentsUseReadSupport: false
  cellMetadata:
    path: cell_metadata.tsv
    barcodeColumn: barcode
    sampleColumn: sample
    groupColumn: cell_type

peakParams:
  peakMode: narrow

outputParams:
  outputFile: tcell_peaks.bed
```

For `H5AD` inputs, `normMethod` defaults to `CPM` (use `CPM` or `RPKM`; `RPGC` is restricted to `BAM`/`FRAGMENTS`):

```yaml
experimentName: h5adPseudobulk

genomeParams:
  name: hg38
  chromosomes: [chr21, chr22]

inputParams:
  samples:
    - name: rep1
      path: rep1.h5ad
      matrixRows: cells
      selectGroups: [B_cell]
    - name: rep2
      path: rep2.h5ad
      matrixRows: cells
      selectGroups: [B_cell]
    - name: rep3
      path: rep3.h5ad
      matrixRows: cells
      selectGroups: [B_cell]

countingParams:
  intervalSizeBP: 100
  normMethod: CPM
  cellMetadata:
    groupColumn: cell_type

peakParams:
  peakMode: narrow

outputParams:
  outputFile: bcell_peaks.bed
```

### Pre-Scored `BEDGRAPH`

```yaml
experimentName: bedgraphDirect

genomeParams:
  name: hg38
  chromosomes: [chr21, chr22]

inputParams:
  files:
    - track1.bedgraph
    - track2.bedgraph
    - track3.bedgraph

countingParams:
  intervalSizeBP: 100
  normMethod: NONE

peakParams:
  peakMode: null

outputParams:
  outputFile: direct_peaks.bed
```

Built-in chromosome sizes from `ccounts` cover 15 assemblies (`ce10`, `ce11`, `danRer11`, `dm3`, `dm6`, `hg19`, `hg38`, `hs1`, `mm10`, `mm39`, `rn6`, `rn7`, `rn8`, `sacCer2`, `sacCer3`), with built-in blacklists for 10 assemblies (`ce10`, `ce11`, `dm3`, `dm6`, `hg19`, `hg38`, `hs1`, `mm10`, `mm39`, `sacCer3`). For custom genomes, provide `genomeParams.chromSizesFile` and optionally `genomeParams.blacklistFile` and `genomeParams.effectiveGenomeSizeBP`.

## Paper/Citation

If using ROCCO in your research, please cite the [original paper](https://doi.org/10.1093/bioinformatics/btad725) in *Bioinformatics* (DOI: `btad725`):

```plaintext
Nolan H Hamilton, Terrence S Furey, ROCCO: a robust method for detection of open chromatin via convex optimization,
Bioinformatics, Volume 39, Issue 12, December 2023
```

## Installation

### PyPI (`pip`)

```shell
python -m pip install rocco --upgrade
```

### Build from Source

```shell
git clone https://github.com/nolan-h-hamilton/ROCCO.git
cd ROCCO
python -m pip install -e .
```
