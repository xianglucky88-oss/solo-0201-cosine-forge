"""Allocate whole grids to worst-error segments while preserving coverage on exhaustion."""

from dataclasses import dataclass
from math import isfinite

from .fit import segment
from .nodes import PrecisionLimit
from .observe import sample_points
from .piecewise import Piecewise
from .reuse import BudgetExhausted, Observations
from .split import halves


@dataclass(frozen=True)
class Fit:
    curve: Piecewise
    quality: tuple
    used: int
    status: str


def fit(function, domain, *, tolerance, degree=8, budget=501, max_segments=32):
    if (
        not isfinite(tolerance)
        or tolerance < 0
        or type(max_segments) is not int
        or max_segments < 1
    ):
        raise ValueError("invalid adaptive stopping bound")
    observed = Observations(function, budget)
    leaves = [segment(domain, degree, observed)]
    while True:
        i = max(range(len(leaves)), key=lambda k: leaves[k][1].error)
        if leaves[i][1].error <= tolerance:
            status = "probed"
            break
        if len(leaves) == max_segments:
            status = "segment_limit"
            break
        children = halves(leaves[i][0].domain)
        if children is None:
            status = "precision_limit"
            break
        try:
            # A split is committed only if both child grids fit and remain distinct.
            observed.require_capacity(
                x
                for child in children
                for grid in sample_points(child, degree)
                for x in grid
            )
            replacements = [segment(child, degree, observed) for child in children]
        except BudgetExhausted:
            status = "sample_limit"
            break
        except PrecisionLimit:
            status = "precision_limit"
            break
        leaves[i : i + 1] = replacements
    series, quality = zip(*leaves)
    return Fit(Piecewise(series), quality, observed.used, status)
