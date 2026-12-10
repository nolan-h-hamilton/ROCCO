from __future__ import annotations

import logging
from typing import Dict, Optional, Tuple

import numpy as np

from ._checking import (
    check1dArray,
    checkFloat,
    checkInt,
    checkNativeExtension,
    checkSameLength,
    checkUnitInterval,
)
from .constants import _DEFAULT_GAMMA, _GAMMA_REFERENCE_BIN_BP

try:
    from . import _chain_dp
except ImportError:
    _chain_dp = None

logger = logging.getLogger(__name__)


def objective_value(
    solution: np.ndarray,
    scores: np.ndarray,
    switch_costs: np.ndarray | float,
) -> float:
    solution_ = check1dArray(solution, "solution", dtype=np.float64, allowEmpty=True)
    scores_ = check1dArray(scores, "scores", dtype=np.float64, allowEmpty=True)
    checkSameLength(solution_, scores_, "solution", "scores")
    if np.isscalar(switch_costs):
        switch_costs_ = np.full(
            max(solution_.shape[0] - 1, 0),
            checkFloat(switch_costs, "switch_costs"),
            dtype=np.float64,
        )
    else:
        switch_costs_ = check1dArray(
            switch_costs,
            "switch_costs",
            dtype=np.float64,
            allowEmpty=(solution_.shape[0] <= 1),
            expectedLen=max(solution_.shape[0] - 1, 0),
        )
    penalty = 0.0
    if solution_.shape[0] > 1:
        penalty = float(switch_costs_ @ np.abs(np.diff(solution_, 1)))
    return float(-(scores_ @ solution_) + penalty)


def resolveDpGamma(
    gamma: float,
    intervalBP: int,
) -> float:
    """Scale reference 100 bp transition penalty inversely with bin width."""
    gammaVal = checkFloat(gamma, "gamma", minVal=0.0)
    stepBP = checkInt(intervalBP, "intervalBP", minVal=1)
    dpGamma = float(gammaVal * (float(_GAMMA_REFERENCE_BIN_BP) / float(stepBP)))
    logger.debug(
        "Resolved DP gamma=%.4g from gamma=%.4g for %d bp bins (reference=%d bp)",
        dpGamma,
        gammaVal,
        stepBP,
        _GAMMA_REFERENCE_BIN_BP,
    )
    return dpGamma


def build_switch_costs(
    scores: np.ndarray,
    gamma: float = _DEFAULT_GAMMA,
) -> np.ndarray:
    scores_ = check1dArray(scores, "scores", dtype=np.float64, allowEmpty=True)
    gammaVal = checkFloat(gamma, "gamma")
    if scores_.shape[0] <= 1:
        return np.zeros(0, dtype=np.float64)
    return np.full(scores_.shape[0] - 1, gammaVal, dtype=np.float64)


def solve_penalized_chain(
    scores: np.ndarray,
    switch_costs: np.ndarray,
    selection_penalty: float,
) -> Tuple[np.ndarray, float, int]:
    r"""Solve the penalized binary chain problem for one chromosome.

    A solution to the following is used to select and merge
    loci into peaks:

    .. math::

       \max_{z \in \{0,1\}^n}
       \sum_{j=1}^n (s_j - \lambda) z_j
       \;-\;
       \sum_{j=1}^{n-1} c_j |z_{j+1} - z_j|,

    where :math:`s_j` are locus scores, :math:`c_j` are boundary penalties,
    and :math:`\lambda` is the direct penalty on selecting a locus.

    This problem (with a hard budget :math:`\sum_j z_j \le B`) was previously
    solved as an ILP with a convex relaxation :math:`\{0,1\}^n \mapsto [0,1]^n`
    and a heuristic rounding step to get the final binary solution. As a DP, we
    give up an *exact* budget and some flexibility to model richer constraints
    but obtain a deterministic, exact integral solution in linear time without an LP
    solver or rounding error. See related problems treated in  Johnson (2013, JCGS, doi:10.1080/10618600.2012.681238) and
    Madrid Padilla et al. (2017, JMLR 18). For the broader chain-DP context,
    see Forney (1973, Proc. IEEE, doi:10.1109/PROC.1973.9030).
    """
    chainDp = checkNativeExtension(_chain_dp, "rocco._chain_dp")
    scores_ = check1dArray(
        scores,
        "scores",
        dtype=np.float64,
        contiguous=True,
        allowEmpty=False,
        requireFinite=True,
    )
    switch_costs_ = check1dArray(
        switch_costs,
        "switch_costs",
        dtype=np.float64,
        contiguous=True,
        allowEmpty=(scores_.shape[0] <= 1),
        expectedLen=max(scores_.shape[0] - 1, 0),
        requireFinite=True,
    )
    penaltyVal = checkFloat(selection_penalty, "selection_penalty")
    solution, penalized_objective, selected_count = chainDp.solve_penalized_chain(
        scores_,
        switch_costs_,
        penaltyVal,
    )
    return (
        np.asarray(solution, dtype=np.uint8),
        float(penalized_objective),
        int(selected_count),
    )


def solve_chrom_exact(
    scores: np.ndarray,
    budget: Optional[float] = None,
    gamma: float = _DEFAULT_GAMMA,
    selection_penalty: Optional[float] = None,
    return_details: bool = False,
) -> Tuple[np.ndarray, float] | Tuple[np.ndarray, float, Dict[str, float]]:
    r"""Solve one chromosome with the exact penalized-chain dynamic program.

    If ``selection_penalty`` is not supplied and ``budget`` is supplied, use a
    quantile-derived soft penalty :math:`\lambda`.

    If ``selection_penalty`` is supplied, skip that calibration step and
    solve the penalized chain directly with the supplied value.
    """
    scores_ = check1dArray(
        scores,
        "scores",
        dtype=np.float64,
        contiguous=True,
        allowEmpty=True,
    )
    switch_costs = build_switch_costs(
        scores_,
        gamma=gamma,
    )
    budget_mode = "unpenalized"
    budget_ = None
    target_count = None
    if selection_penalty is None and budget is not None:
        if scores_.size == 0:
            raise ValueError("`budget` requires at least one score")
        budget_arr = np.asarray(budget, dtype=np.float64)
        if budget_arr.ndim != 0:
            raise ValueError("`budget` must be scalar")
        budget_ = checkUnitInterval(float(budget_arr), "budget", includeZero=True, includeOne=True)
        target_count = int(np.floor(len(scores_) * budget_))
        if budget_ >= 1.0:
            selection_penalty_ = 0.0
        else:
            penalty_quantile = float(np.clip(1.0 - budget_, 0.0, 1.0))
            selection_penalty_ = float(
                max(0.0, np.quantile(scores_, penalty_quantile))
            )
        budget_mode = "soft_selection_penalty"
    elif selection_penalty is None:
        selection_penalty_ = 0.0
    else:
        selection_penalty_ = checkFloat(selection_penalty, "selection_penalty")
        budget_mode = "manual_selection_penalty"

    if scores_.size == 0:
        empty_solution = np.zeros(0, dtype=np.uint8)
        if not return_details:
            return empty_solution, 0.0
        empty_details = {
            "penalized_objective": 0.0,
            "selected_count": 0,
            "selected_fraction": 0.0,
            "selection_penalty": float(selection_penalty_),
            "budget_mode": budget_mode,
        }
        return empty_solution, 0.0, empty_details

    solution, penalized_objective, selected_count = solve_penalized_chain(
        scores_,
        switch_costs,
        selection_penalty_,
    )

    objective = objective_value(solution, scores_, switch_costs)
    if not return_details:
        return solution.astype(np.uint8, copy=False), objective
    details = {
        "penalized_objective": float(penalized_objective),
        "selected_count": int(selected_count),
        "selected_fraction": float(selected_count / len(scores_)),
        "selection_penalty": float(selection_penalty_),
        "budget_mode": budget_mode,
    }
    if budget_ is not None:
        details["budget"] = float(budget_)
        details["budget_target_count"] = int(target_count)
    return (
        solution.astype(np.uint8, copy=False),
        objective,
        details,
    )
