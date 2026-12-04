import importlib as _importlib

from ._version import __version__
from .config import (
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
    solve_chrom_exact,
    solve_penalized_chain,
)
from .inference import (
    candidate_mask_from_wls,
    estimateGaussianEmpiricalNull,
    estimateGaussianEmpiricalNullFdrThreshold,
    estimateStationaryBootstrapBudget,
    estimate_empirical_bayes_budgets,
    fit_beta_prior_mle,
    score_loci_wls,
)
from .readtracks import (
    buildNormalization,
    buildSourceSpecs,
    estimateLengthScale,
    estimateLengthScaleFromTracks,
    openCcountsReader,
    readChromosomeTrack,
)
from .scores import (
    EmpiricalNull,
    raw_count_matrix,
    score_peaks,
    score_peaks_from_tracks,
)

_ROCCO_EXPORTS = {
    "chrom_solution_to_bed",
    "combine_chrom_results",
    "cscores_quantiles",
    "main",
    "run_rocco",
    "score_central_tendency_chrom",
}
_SUBMODULES = {
    "config",
    "constants",
    "dp",
    "inference",
    "readtracks",
    "rocco",
    "scores",
}

__all__ = [
    "DEFAULT_EFFECTIVE_GENOME_SIZES",
    "EmpiricalNull",
    "__version__",
    "applyConfigOverrides",
    "buildNormalization",
    "buildSourceSpecs",
    "build_switch_costs",
    "candidate_mask_from_wls",
    "chrom_solution_to_bed",
    "combine_chrom_results",
    "cscores_quantiles",
    "estimateGaussianEmpiricalNull",
    "estimateGaussianEmpiricalNullFdrThreshold",
    "estimateLengthScale",
    "estimateLengthScaleFromTracks",
    "estimateStationaryBootstrapBudget",
    "estimate_empirical_bayes_budgets",
    "fit_beta_prior_mle",
    "loadConfig",
    "main",
    "objective_value",
    "openCcountsReader",
    "raw_count_matrix",
    "readChromosomeTrack",
    "resolveBlacklistRanges",
    "resolveConfig",
    "resolveEffectiveGenomeSizeBP",
    "resolveGenomeSizes",
    "run_rocco",
    "score_central_tendency_chrom",
    "score_loci_wls",
    "score_peaks",
    "score_peaks_from_tracks",
    "solve_chrom_exact",
    "solve_penalized_chain",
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
