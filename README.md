# ROCCO: [R]obust [O]pen [C]hromatin Detection via [C]onvex [O]ptimization

[![Tests](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml/badge.svg)](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml)
![PyPI - Version](https://img.shields.io/pypi/v/rocco?logo=Python&logoColor=%23FFFFFF&color=%233776AB&link=https%3A%2F%2Fpypi.org%2Fproject%2Frocco%2F)

*ROCCO is an assay-flexible algorithm for detection of 'consensus peaks' in replicated, multi-sample epigenomic sequencing datasets*

**Contents**
- [ROCCO: \[R\]obust \[O\]pen \[C\]hromatin Detection via \[C\]onvex \[O\]ptimization](#rocco-robust-open-chromatin-detection-via-convex-optimization)
  - [Input/Output](#inputoutput)
  - [Running and configuring ROCCO](#running-and-configuring-rocco)
    - [Key parameters](#key-parameters)
  - [Paper/Citation](#papercitation)
  - [Installation](#installation)
    - [PyPI (`pip`)](#pypi-pip)
    - [Build from Source](#build-from-source)

* Many conventional peak callers only model data generated in a single experiment, ignoring replication and hierarchical structure

* The de facto standard for multi-sample studies is then to call peaks independently in each sample and reconcile the resulting intervals post hoc (e.g., via merging, union/intersection, or overlap voting)

But this *post hoc* collapsing / merging, can be problematic for downstream analyses:

  * weak-but-replicated peaks can be ignored
  * unreplicated, one-off peaks can be retained
  * peak boundaries can be blurred across samples

Likewise, without a model, users are forced into discretionary thresholding on the number of supporting samples, interval overlap, and merge distance.

ROCCO aims to side-step *post hoc* peak merging by (i) scalarizing enrichment vs. cross-sample dispersion and then (ii) selecting an optimal, model-implied set of peaks
that rewards cumulative enrichment and controls total genomic coverage + spatial fragmentation.

ROCCO peak outputs can be used for downstream analyses like motif discovery or differential analysis.

## Input/Output

* *Input*: [Sequence alignment files (BAM)](https://samtools.github.io/hts-specs/SAMv1.pdf), [single-cell fragments](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-output-atac-fragments), [AnnData H5AD](https://anndata.readthedocs.io/en/stable/fileformat-prose.html)
  * $m \geq 3$ replicates (plus optional 0, 1 broadcast, or $m$ matched controls)
  * Bulk and single-cell ChIP-seq, ATAC-seq, Cut&Run, Cut&Tag, etc. are accepted
* *Output*: 'consensus peaks': a genomic annotation of consensus-enriched loci ([BED](https://genome.ucsc.edu/FAQ/FAQformat.html#format1), [narrowPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format12), [gappedPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format14)) and a 4-axis `.sensitivity.tsv` summary

## Running and configuring ROCCO

ROCCO is configured via a YAML file (`--config`) and accepts at least three replicates/samples in BAM (`.bam`), fragment (`.fragments.tsv.gz`, `.bed.gz`), or `.h5ad` format (auto-detected from file extensions).

```shell
rocco --config run.yaml
```

A minimal example in a file named `run.yaml`:

```yaml
genomeParams:
  name: <hg19, hg38, mm10, ... see assembly resources below>
inputParams:
  files:
    - <REPL_1> # path to BAM file
    - <REPL_2> # path to BAM file
    - <REPL_3> # path to BAM file

```

For experiments with paired control data (for instance, ChIP-seq with input), use `bamFilesControl` or `role: control`:

```yaml
inputParams:
  bamFiles: [<TREAT_1>, <TREAT_2>, <TREAT_3>]
  bamFilesControl: [<CTRL_1>, <CTRL_2>, <CTRL_3>]
```

[`ccounts`](https://github.com/nolan-h-hamilton/ccounts)-packaged genome resources for `hg38`, `hg19`, `hs1`, `mm10`, `mm39`, `dm6`, `dm3`, `ce10`, `ce11`, `sacCer2`, `sacCer3`, `rn6`, `rn7`, `rn8`, and `danRer11` can be used with `genomeParams.name` to supply chromosome sizes (canonical chromosomes only), effective genome size, and default blacklists where available.

If using ROCCO with an assembly not listed above, please provide the chromosome sizes file and effective genome size explicitly under `genomeParams`:

* `chromSizesFile`: chromosome names and sizes.
* `effectiveGenomeSizeBP`: [effective genome size](https://deeptools.readthedocs.io/en/latest/content/feature/effectiveGenomeSize.html), used for RPGC normalization (optional; derived from `chromSizesFile` if omitted).

When troubleshooting or tuning, consider processing a subset of chromosomes for efficiency:

```yaml
genomeParams:
  chromosomes: [chr11, chr20, chr21, chr22]
```

### Key parameters

Many consequential parameters are data-derived in ROCCO, so tuning
burden should be modest for typical cases. But users can
choose to override these if needed for problem-specific tuning. Some
key parameters include:

* `peakParams.budget` (default: `null`, domain: `(0, 1]`): bounds the proportion of the genome which can be covered by peaks, i.e., smaller budgets make ROCCO more selective. When left unset, budgets are data-derived for each chromosome automatically. If set manually, per-chromosome budgets are rescaled proportionally so their mappable-weighted genome-wide mean matches `budget`.
* `peakParams.gamma` (default: `0.5`, domain: `[0, inf.)` or `'auto'`): controls peak resolution - smaller gammas yield finer peaks. Setting `gamma: auto` scales the transition penalty automatically by the empirical null SD of scores and bin size for consistency across assays and resolutions.
* `peakParams.scaleChromBudgets` (default: `1.0`, domain: `(0, inf.)`): scales the data-derived per-chromosome budgets up (`> 1.0`, less stringent) or down (`< 1.0`, more stringent).
* `peakParams.lengthScaleBP` (default: `null`, domain: positive integer in bp): overrides automatic feature length-scale estimation, controlling the local background window, smoothing, and correlation span for budget estimation and peak significance scoring.

`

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

* Clone this repo and `cd` into it

  ```shell
  git clone https://github.com/nolan-h-hamilton/ROCCO.git
  cd ROCCO
  ```

* Build/install with pip

  ```shell
  # python -m build # OPTIONAL, uncomment to build source 
  python -m pip install .
  ```
