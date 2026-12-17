# ROCCO: [R]obust [O]pen [C]hromatin Detection via [C]onvex [O]ptimization

[![Tests](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml/badge.svg)](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml)
![PyPI - Version](https://img.shields.io/pypi/v/rocco?logo=Python&logoColor=%23FFFFFF&color=%233776AB&link=https%3A%2F%2Fpypi.org%2Fproject%2Frocco%2F)

**Contents**
- [ROCCO: \[R\]obust \[O\]pen \[C\]hromatin Detection via \[C\]onvex \[O\]ptimization](#rocco-robust-open-chromatin-detection-via-convex-optimization)
  - [Input/Output](#inputoutput)
  - [Running and configuring ROCCO](#running-and-configuring-rocco)
    - [Key parameters](#key-parameters)
    - [Diagnostics](#diagnostics)
    - [Examples](#examples)
      - [Bulk ATAC-seq (`hg38`)](#bulk-atac-seq-hg38)
      - [Single-cell epigenomic assays](#single-cell-epigenomic-assays)
  - [Paper/Citation](#papercitation)
  - [Installation](#installation)
    - [PyPI (`pip`)](#pypi-pip)
    - [Build from Source](#build-from-source)

*ROCCO is an assay-flexible algorithm for detection of 'consensus peaks' in replicated, multi-sample epigenomic sequencing datasets*

* Many conventional peak callers only model data generated in a single experiment, ignoring replication and hierarchical structure

* The de facto standard for multi-sample studies is then to call peaks independently in each sample and reconcile the resulting intervals post hoc (e.g., via merging, union/intersection, or overlap voting)

But this *post hoc* collapsing / merging, can be problematic for downstream analyses:

  * weak-but-replicated peaks can be ignored
  * unreplicated, one-off peaks can be retained
  * peak boundaries can be blurred across samples

Likewise, without a model, users are forced into discretionary thresholding on the number of supporting samples, interval overlap, and merge distance.

ROCCO aims to side-step *post hoc*  merging and address multi-sample consensus peak calling directly. ROCCO first quantifies enrichment and dispersion/spread across replicates.
Using these quantities to define scores/weights on each locus, ROCCO then selects an optimal set of peaks according to an objective that balances enrichment, biological plausibility, and reproducibility.

ROCCO peak outputs can be used directly as robust genomic annotations or for downstream analyses like motif discovery and differential analysis.

---

## Input/Output

* *Input*: [Sequence alignment files (BAM)](https://samtools.github.io/hts-specs/SAMv1.pdf), [single-cell fragments](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-output-atac-fragments), [AnnData H5AD](https://anndata.readthedocs.io/en/stable/fileformat-prose.html)
  * $`m \geq 3`$ samples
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

If using ROCCO with an assembly not listed above, please provide

* `chromSizesFile`: chromosome names and sizes, available from UCSC, e.g., for hg38: `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes`.
* (Optional) `effectiveGenomeSizeBP`: [effective genome size](https://deeptools.readthedocs.io/en/latest/content/feature/effectiveGenomeSize.html), used for RPGC normalization (optional; *derived from `chromSizesFile` if omitted*).

### Key parameters

*Many parameters are data-derived to minimize tuning burden*, but the following bullets list some key parameters and general guidance that may be helpful for certian use cases

* `countingParams.intervalSizeBP` (default: `100`): size of counting bins in bp. Smaller
values typically increase peak resolution, and larger values can reduce noisy calls (FPR).

* `peakParams.budget` (default: `null`, domain: `(0, 1]`): controls the proportion of the genome which can be covered by peaks, i.e., smaller budgets make ROCCO more selective. When left unset, budgets are data-derived for each chromosome automatically.

* `peakParams.scaleChromBudgets` (default: `1.0`, domain: `(0, inf.)`): scales the data-derived per-chromosome budgets up (`> 1.0`, less stringent) or down (`< 1.0`, more stringent)

* `peakParams.gamma` (default: `1.0`, domain: `[0, inf.)`): controls peak resolution - smaller gammas yield finer, more numerous peaks.

* `peakParams.lengthScaleBP` (default: `null`, domain: positive integer in bp): if set manually as a positive value, this overrides the data-derived genomic length-scale estimate from [`ccounts`](https://github.com/nolan-h-hamilton/ccounts). The length scale controls the width of local reference background window that is used for some scoring and nuisance factor estimation.
  * If flat, low-frequency mass is being declared peak/enriched $\rightarrow$ consider using a smaller value for `peakParams.lengthScaleBP`, e.g., `5000-10000` for chromatin accessibility, TF binding, narrow histone marks like H3K27ac and H3K4me3
  * If broad-but-enriched peak domains are being missed, consider using a larger value for `peakParams.lengthScaleBP`, e.g., `20000-50000` for broad histone marks like H3K36me3 and H3K27me3
For familiarity, the length-scale is similar to [`csaw` window size](https://bioconductor.org/books/release/csawBook/counting-reads-into-windows.html#sec:windowsize) or MACS' [local background windows (`--slocal`/`--llocal`)](https://macs3-project.github.io/MACS/docs/callpeak.html#options-controling-peak-calling-behaviors).

* `peakParams.scoreMode` (default: `'student'`, domain: `'student'`, `'wald'`, `'prob'`, `'composite'`): selects how each genomic interval's locus score is computed from the estimated local mean $`\hat{\mu}_i`$, standard error $`\mathrm{SE}_i`$, shared background variance $`\hat{\tau}_{\mathrm{bg}}^2`$, and effective degrees of freedom $`\nu_{\mathrm{eff},i}`$:

  * `'student'`: df-adjusted Wald statistic from $`\hat{\mu}_i`$, $`\mathrm{SE}_i`$, and $`\hat{\tau}_{\mathrm{bg}}^2`$, converted to an equivalent $`z`$-score (optional minimum effect via `peakParams.scoreMinEffect`, default `0`).
  * `'wald'`: unadjusted Wald $`z`$-statistic
  * `'prob'`: Student-$`t`$ probability in $`[0, 1]`$ that the local mean ($`\mu_i`$) exceeds `peakParams.scoreProbThreshold` (default threshold is `0.0`).
  * `'composite'`: combines estimated mean, uncertainty penalty, and local contrast with adjacent bins, weighted by `peakParams.scoreCompositeWeights` (default `[1.0, 1.0, 1.0]`).

Note, when troubleshooting or tuning, it may be useful to limit analysis to a subset of chromosomes for speed.

```yaml
genomeParams:
  chromosomes: [chr11, chr20, chr21, chr22]
```

### Diagnostics

See `<outputPrefix>.sensitivity.tsv` to check how results may depend on selected or estimated parameters. The quantity `jaccardVsDefault` measures similarity in peak calls to those obtained using the active parameters: large values indicate high similarity and stable performance across settings whereas small values indicate heightened sensitivity to parameter changes.

* `chrom`: `GENOME_WIDE` aggregate or chromosome name
* `budgetPct`, `pooledBudgetPct`: resolved active vs. pooled mappable coverage budget (%)
* `selectedPct`, `peakCount`, `medianWidthBP`: resulting mappable coverage (%), peak count, and median peak width (bp)
* `jaccardVsDefault`: bin-level Jaccard overlap of selected loci against the active run


### Examples

A few simple demonstrations are included below.

#### Bulk ATAC-seq (`hg38`)

Here, we run ROCCO using default parameters on LCL ATAC-seq samples from ENCODE.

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

#### Single-cell epigenomic assays

ROCCO can be applied to single-cell epigenomics
assays like scATAC-seq and scCUT&Tag. Some metadata
is required to specify cell types, barcodes, and
sample information for single-cell analyses.

See [singleCell.md](singleCell.md) for an example
using [CoCUT&Tag](https://doi.org/10.64898/2026.04.27.721191) in B cells with paired H3K27me3 (repressive) and H3K4me3 (active/TSS) marks.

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
