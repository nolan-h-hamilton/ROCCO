import importlib as _importlib

from ._version import __version__
from .config import (
    SingleCellConfig,
    SingleCellFitConfig,
    applyConfigOverrides,
    loadConfig,
    resolveConfig,
)
from .constants import (
    DEFAULT_EFFECTIVE_GENOME_SIZES,
    resolveBlacklistRanges,
    resolveEffectiveGenomeSizeBP,
    resolveGenomeSizes,
)
from .dp import (
    build_switch_costs,
    objective_value,
    resolveDpGamma,
    solve_chrom_exact,
    solve_penalized_chain,
)
from .given import (
    GivenTrackReader,
    estimateGivenBgSharedVar,
    estimateGivenTrackBudgets,
    scoreGivenLoci,
)
from .inference import (
    estimateDawidSkeneBudget,
    estimateGaussianEmpiricalNull,
    finalizeChromosomeBudgets,
    moderateChromosomeNullScales,
    score_loci_wls,
    summarizeChromosomeNullScale,
)
from .readtracks import (
    buildNormalization,
    buildSourceSpecs,
    estimateLengthScale,
    openCcountsReader,
    readChromosomeTrack,
)
from .scores import (
    raw_count_matrix,
    score_peaks,
    score_peaks_from_gls,
)

_ROCCO_EXPORTS = {
    "chrom_solution_to_bed",
    "combine_chrom_results",
    "cscores_quantiles",
    "main",
    "run_rocco",
}
_SUBMODULES = {
    "config",
    "constants",
    "dp",
    "given",
    "inference",
    "readtracks",
    "rocco",
    "scores",
    "singlecell",
}

__all__ = [
    "DEFAULT_EFFECTIVE_GENOME_SIZES",
    "GivenTrackReader",
    "SingleCellConfig",
    "SingleCellFitConfig",
    "__version__",
    "applyConfigOverrides",
    "buildNormalization",
    "buildSourceSpecs",
    "build_switch_costs",
    "chrom_solution_to_bed",
    "combine_chrom_results",
    "cscores_quantiles",
    "estimateDawidSkeneBudget",
    "estimateGaussianEmpiricalNull",
    "estimateGivenBgSharedVar",
    "estimateGivenTrackBudgets",
    "estimateLengthScale",
    "finalizeChromosomeBudgets",
    "loadConfig",
    "main",
    "moderateChromosomeNullScales",
    "objective_value",
    "openCcountsReader",
    "raw_count_matrix",
    "readChromosomeTrack",
    "resolveBlacklistRanges",
    "resolveConfig",
    "resolveDpGamma",
    "resolveEffectiveGenomeSizeBP",
    "resolveGenomeSizes",
    "run_rocco",
    "scoreGivenLoci",
    "score_loci_wls",
    "score_peaks",
    "score_peaks_from_gls",
    "solve_chrom_exact",
    "solve_penalized_chain",
    "summarizeChromosomeNullScale",
]


def __getattr__(name):
    if name in _ROCCO_EXPORTS:
        rocco_module = _importlib.import_module(".rocco", __name__)
        value = getattr(rocco_module, name)
        globals()[name] = value
        for module_name in _SUBMODULES:
            globals().pop(module_name, None)
        return value
    if name in _SUBMODULES:
        return _importlib.import_module(f".{name}", __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(__all__)


for _module_name in _SUBMODULES - {"rocco"}:
    globals().pop(_module_name, None)
del _module_name
