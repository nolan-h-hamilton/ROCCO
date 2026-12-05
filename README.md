# ROCCO: [R]obust [O]pen [C]hromatin Detection via [C]onvex [O]ptimization

[![Tests](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml/badge.svg)](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml)
![PyPI - Version](https://img.shields.io/pypi/v/rocco?logo=Python&logoColor=%23FFFFFF&color=%233776AB&link=https%3A%2F%2Fpypi.org%2Fproject%2Frocco%2F)

## What

ROCCO is an efficient algorithm for detection of 'consensus peaks' in replicated epigenomic sequencing datasets with multiple samples..

### Input/Output

* *Input*: Samples' `.bam` alignments (`-i`) and a reference genome assembly (`-g`) for chromosome sizes
* *Output*: BED file of consensus peak regions (Default format is BED3: `chrom,start,end`). narrowPeak and gappedPeak outputs are supported for BAM inputs. Use `--peak_mode both`.

## How

ROCCO models consensus peak calling as a constrained optimization problem: over genomic bins $i = 1, 2, \ldots, n$, select the most-enriched regions as peaks while **(i) penalizing total variation** and **(ii) controlling total genomic coverage** to avoid
spurious calls.

## Basic Usage

Run `rocco --help` for the complete command-line reference.

ROCCO is configured via a YAML file (`--config`) and accepts at least three replicates/samples in BAM (`.bam`), fragment (`.fragments.tsv.gz`, `.bed.gz`), pre-scored bedGraph (`.bedgraph`, `.bdg`, `.bg`, optionally `.gz`/`.bgz`), or `.h5ad` format (auto-detected from file extensions).

```shell
rocco --config run.yaml
```

A minimal `run.yaml`:

```yaml
genomeParams:
  name: hg19, hg38, mm10, ... see assembly resources below
inputParams:
  files:
    - <SAMPLE_1>
    - <SAMPLE_2>
    - <SAMPLE_3>
outputParams:
  outputFile: <OUTPUT.bed>
```

Built-in genome assemblies `hg38`, `hg19`, `hs1`, `mm10`, `mm39`, `dm6`, `dm3`, `ce10`, `ce11`, `sacCer2`, `sacCer3`, `rn6`, `rn7`, `rn8`, and `danRer11` can be used with `genomeParams.name` to supply chromosome sizes (canonical chromosomes only), effective genome size, and default blacklists where available.

If using ROCCO with another assembly, just provide the chromosome sizes file and effective genome size explicitly under `genomeParams`:

* `chromSizesFile`: chromosome names and sizes.
* `effectiveGenomeSizeBP`: [effective genome size](https://deeptools.readthedocs.io/en/latest/content/feature/effectiveGenomeSize.html), used for RPGC normalization (optional; derived from `chromSizesFile` if omitted).

For example:

```yaml
genomeParams:
  chromSizesFile: assemblyName.chrom.sizes
  effectiveGenomeSizeBP: <BASES>
inputParams:
  files:
    - sample1.bam
    - sample2.bam
    - sample3.bam
outputParams:
  outputFile: consensus_peaks.bed
```

When troubleshooting or tuning, consider processing a subset of
the genome for faster evaluation using `--set` overrides (or `genomeParams.chromosomes` in YAML):

```shell
rocco --config run.yaml \
  --set 'genomeParams.chromosomes=[chr11, chr20, chr21, chr22]'
```

### Example

Call consensus peaks from three BAM files and generate both narrowPeak and gappedPeak outputs:

```yaml
genomeParams:
  name: hg38
inputParams:
  files:
    - sample1.bam
    - sample2.bam
    - sample3.bam
peakParams:
  peakMode: both
outputParams:
  outputFile: consensus_peaks.bed
```

```shell
rocco --config run.yaml
```

## Paper/Citation

If using ROCCO in your research, please cite the [original paper](https://doi.org/10.1093/bioinformatics/btad725) in *Bioinformatics* (DOI: `btad725`)

   ```plaintext
    Nolan H Hamilton, Terrence S Furey, ROCCO: a robust method for detection of open chromatin via convex optimization,
    Bioinformatics, Volume 39, Issue 12, December 2023
   ```

## Installation

### PyPI (`pip`)

   ```shell
   python -m pip install rocco --upgrade
   ```

If lacking administrative control, you may need to append `--user` to the above.


### Build from Source

If preferred, ROCCO can easily be built from source:

* Clone or download this repository

  ```shell
  git clone https://github.com/nolan-h-hamilton/ROCCO.git
  cd ROCCO
  python setup.py sdist bdist_wheel
  python -m pip install -e .
  ```
