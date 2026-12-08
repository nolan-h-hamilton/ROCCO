# ROCCO: [R]obust [O]pen [C]hromatin Detection via [C]onvex [O]ptimization

[![Tests](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml/badge.svg)](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml)
![PyPI - Version](https://img.shields.io/pypi/v/rocco?logo=Python&logoColor=%23FFFFFF&color=%233776AB&link=https%3A%2F%2Fpypi.org%2Fproject%2Frocco%2F)

*ROCCO is an assay-flexible algorithm for detection of 'consensus peaks' in replicated, multi-sample epigenomic sequencing datasets*

**Contents**
- [ROCCO: \[R\]obust \[O\]pen \[C\]hromatin Detection via \[C\]onvex \[O\]ptimization](#rocco-robust-open-chromatin-detection-via-convex-optimization)
  - [Input/Output](#inputoutput)
  - [Running and configuring ROCCO](#running-and-configuring-rocco)
    - [Key parameters](#key-parameters)
    - [Diagnostics](#diagnostics)
    - [Examples](#examples)
      - [Bulk ATAC-seq (`hg38`)](#bulk-atac-seq-hg38)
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

ROCCO aims to side-step *post hoc* peak merging and promote robust consensus peak calling by first quantifying enrichment signal and variance across replicates and then selecting an optimal set of peaks that balances enrichment, biological plausibility, and reproducibility.

ROCCO peak outputs can be used directly as robust genomic annotations or for downstream analyses like motif discovery and differential analysis.

---

## Input/Output

* *Input*: [Sequence alignment files (BAM)](https://samtools.github.io/hts-specs/SAMv1.pdf), [single-cell fragments](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-output-atac-fragments), [AnnData H5AD](https://anndata.readthedocs.io/en/stable/fileformat-prose.html)
  * $m \geq 3$ samples
  * Bulk and single-cell ChIP-seq, ATAC-seq, Cut&Run, Cut&Tag, etc. are accepted
* *Output*: 'consensus peaks': a genomic annotation of consensus-enriched loci ([BED](https://genome.ucsc.edu/FAQ/FAQformat.html#format1), [narrowPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format12), [gappedPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format14)) and a 4-axis `.sensitivity.tsv` summary

## Running and configuring ROCCO

ROCCO can be configured using a YAML file (`rocco --config`)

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

Then run ROCCO in the shell:

```shell
rocco --config run.yaml
```

For experiments with paired control data (for instance, ChIP-seq with input), use `bamFilesControl`:

```yaml
inputParams:
  bamFiles: [<TREAT_1>, <TREAT_2>, <TREAT_3>]
  bamFilesControl: [<CTRL_1>, <CTRL_2>, <CTRL_3>]
```

[`ccounts`](https://github.com/nolan-h-hamilton/ccounts)-packaged genome resources for `hg38`, `hg19`, `hs1`, `mm10`, `mm39`, `dm6`, `dm3`, `ce10`, `ce11`, `sacCer2`, `sacCer3`, `rn6`, `rn7`, `rn8`, and `danRer11` can be used with `genomeParams.name` to supply chromosome sizes (canonical chromosomes only), effective genome size, and default blacklists where available.

If using ROCCO with an assembly not listed above, please provide the chromosome sizes file and effective genome size explicitly under `genomeParams`:

* `chromSizesFile`: chromosome names and sizes.
* `effectiveGenomeSizeBP`: [effective genome size](https://deeptools.readthedocs.io/en/latest/content/feature/effectiveGenomeSize.html), used for RPGC normalization (optional; derived from `chromSizesFile` if omitted).

### Key parameters

Many consequential parameters are data-derived in ROCCO so that
tuning burden should be low in typical use cases. But users can
choose to override these if needed for problem-specific tuning. Some
key parameters include:

* `countingParams.intervalSizeBP` (default: `100`): size of counting bins in bp. Smaller
values typically increase peak resolution, and larger values can reduce noisy calls (FPR).

* `peakParams.budget` (default: `null`, domain: `(0, 1]`): bounds the proportion of the genome which can be covered by peaks, i.e., smaller budgets make ROCCO more selective. When left unset, budgets are data-derived for each chromosome automatically.

* `peakParams.budgetMode` (default: `'proportional'`, domain: `'proportional'` or `'flat'`): controls how a manual `peakParams.budget` is applied across chromosomes. `'proportional'` rescales data-derived per-chromosome budgets so their genome-wide mean matches `budget`. `'flat'` applies a single scalar `budget` uniformly to every chromosome (requires `peakParams.budget` to be set). Note that `flat` will raise if `peakParams.budget` is not set.

* `peakParams.scaleChromBudgets` (default: `1.0`, domain: `(0, inf.)`): scales the data-derived per-chromosome budgets up (`> 1.0`, less stringent) or down (`< 1.0`, more stringent)

* `peakParams.gamma` (default: `1.0`, domain: `[0, inf.)`): controls peak resolution on the 100 bp reference grid (scaled automatically as `gamma * 100 / intervalSizeBP` for the DP) - smaller gammas yield finer, more numerous peaks.

* `peakParams.lengthScaleBP` (default: `null`, domain: positive integer in bp): overrides automatic feature length-scale estimation, controlling the local background window, smoothing, and correlation span for budget estimation and peak significance scoring

Note, when troubleshooting or tuning, you can limit analysis to a few chromosomes for speed.

```yaml
genomeParams:
  chromosomes: [chr11, chr20, chr21, chr22]
```

### Diagnostics

See `<outputPrefix>.sensitivity.tsv` (written alongside the output BED by default; disable with `outputParams.writeSensitivity: false`) to check how results may depend on selected or estimated parameters. The quantity `jaccardVsDefault` measures similarity in peak calls to those obtained using the active parameters: large values indicate high similarity and stable performance across settings whereas small values indicate heightened sensitivity to parameter changes.

* `chrom`: `GENOME_WIDE` aggregate or chromosome name
* `budgetPct`, `pooledBudgetPct`: resolved active vs. pooled mappable coverage budget (%)
* `shBgToNull`: ratio of shared chromatin background SD to median replicate null SD
* `selectedPct`, `peakCount`, `medianWidthBP`: resulting mappable coverage (%), peak count, and median peak width (bp)
* `jaccardVsDefault`: bin-level Jaccard overlap of selected loci against the active run


### Examples

A few simple demonstrations are included below for quick reference.

#### Bulk ATAC-seq (`hg38`)

Download four LCL atac-seq BAM files directly from ENCODE:

```shell
for acc in ENCFF326QXM ENCFF447ZRG ENCFF462RHM ENCFF495DQP; do
  wget "https://www.encodeproject.org/files/${acc}/@@download/${acc}.bam"
done
```

Specify the input files in a YAML file named `demoAtac.yaml` in your working directory:

```yaml
genomeParams:
  name: hg38
inputParams:
  files:
    - ENCFF326QXM.bam
    - ENCFF447ZRG.bam
    - ENCFF462RHM.bam
    - ENCFF495DQP.bam
```

Run ROCCO

```shell
rocco --config demoAtac.yaml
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
