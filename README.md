# ROCCO: [R]obust [O]pen [C]hromatin Detection via [C]onvex [O]ptimization

[![Tests](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml/badge.svg)](https://github.com/nolan-h-hamilton/ROCCO/actions/workflows/tests.yml)
![PyPI - Version](https://img.shields.io/pypi/v/rocco?logo=Python&logoColor=%23FFFFFF&color=%233776AB&link=https%3A%2F%2Fpypi.org%2Fproject%2Frocco%2F)

*ROCCO is an assay-flexible algorithm for detection of 'consensus peaks' in replicated, multi-sample epigenomic sequencing datasets*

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
  * $m \geq 3$ replicates
  * Bulk and single-cell ChIP-seq, ATAC-seq, Cut&Run, Cut&Tag, etc. are accepted
* *Output*: 'consensus peaks': a genomic annotation of consensus-enriched loci ([BED](https://genome.ucsc.edu/FAQ/FAQformat.html#format1), [narrowPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format12), [gappedPeak](https://genome.ucsc.edu/FAQ/FAQformat.html#format14))

## Running and configuring ROCCO

ROCCO is configured via a YAML file (`--config`) and accepts at least three replicates/samples in BAM (`.bam`), fragment (`.fragments.tsv.gz`, `.bed.gz`), pre-scored bedGraph (`.bedgraph`, `.bdg`, `.bg`, optionally `.gz`/`.bgz`), or `.h5ad` format (auto-detected from file extensions).

```shell
rocco --config run.yaml
```

A minimal example in a file named `run.yaml`:

```yaml
genomeParams:
  name: <hg19, hg38, mm10, ... see assembly resources below>
inputParams:
  files:
    - <SAMPLE_1>
    - <SAMPLE_2>
    - <SAMPLE_3>

```

[`ccounts`](https://github.com/nolan-h-hamilton/ccounts)-packaged genome resources for `hg38`, `hg19`, `hs1`, `mm10`, `mm39`, `dm6`, `dm3`, `ce10`, `ce11`, `sacCer2`, `sacCer3`, `rn6`, `rn7`, `rn8`, and `danRer11` can be used with `genomeParams.name` to supply chromosome sizes (canonical chromosomes only), effective genome size, and default blacklists where available.

If using ROCCO with an assembly not listed above, please provide the chromosome sizes file and effective genome size explicitly under `genomeParams`:

* `chromSizesFile`: chromosome names and sizes.
* `effectiveGenomeSizeBP`: [effective genome size](https://deeptools.readthedocs.io/en/latest/content/feature/effectiveGenomeSize.html), used for RPGC normalization (optional; derived from `chromSizesFile` if omitted).

When troubleshooting or tuning, consider processing a subset of
the genome for faster evaluation using `--set` overrides (or `genomeParams.chromosomes` in YAML):

```shell
rocco --config run.yaml \
  --set 'genomeParams.chromosomes=[chr11, chr20, chr21, chr22]'
```

is equivalent to:

```yaml
genomeParams:
  chromosomes: [chr11, chr20, chr21, chr22]
```

Most consequential parameters are data-derived and plugged-in by default, but users can override them to tune performance. The soft/hard selection budget and gamma total-variation penalty control stringency and resolution of peaks:

```yaml
peakParams:
  # <Increase,decrease> scaleChromBudgets for <less, more>-stringent results
  # domain: [0,inf.)
  scaleChromBudgets: 1.0 # default - uses exact data-derived budget/penalties

  # <Increase,decrease> gamma for <lower, higher> peak resolution
  # domain: [0,inf.) or 'auto'
  gamma: 0.5 # default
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
