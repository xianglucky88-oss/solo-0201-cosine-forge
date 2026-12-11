"""Fit full coverage under one budget and return a conditional error bound."""

from dataclasses import dataclass
from fractions import Fraction

from . import exact_series
from .domain import Domain
from .piecewise import Piecewise
from .refinement import advance
from .regional_grid import acquire, grid
from .regions import nonnegative, ordered
from .reuse import Observations


@dataclass(frozen=True)
class Certificate:
    domain: Domain
    region: int
    lower: Fraction
    upper: Fraction
    samples: int
    status: str


@dataclass(frozen=True)
class Step:
    kind: str
    domain: Domain
    spent: int
    before_upper: Fraction
    after_upper: Fraction


@dataclass(frozen=True)
class BoundedFit:
    curve: Piecewise
    certificates: tuple[Certificate, ...]
    used: int
    status: str
    steps: tuple[Step, ...]

    def exact_value(self, x):
        return exact_series.value(self.curve.series_at(x), x)


def fit_bounded(regions, *, tolerance, degree=8, budget=501, max_segments=32):
    regions = ordered(regions)
    tolerance = nonnegative(tolerance, "tolerance")
    if type(max_segments) is not int or max_segments < len(regions):
        raise ValueError("segment limit must cover every source region")
    ledger = Observations(lambda key: regions[key[0]].sample(key[1]), budget)
    initial = tuple(grid(i, region.domain, degree) for i, region in enumerate(regions))
    cells = acquire(ledger, regions, initial)
    steps = []
    while True:
        remaining = sorted(
            (i for i, cell in enumerate(cells) if cell.envelope.upper > tolerance),
            key=lambda i: (-cells[i].envelope.upper, i),
        )
        stopped = {}
        for i in remaining:
            cell = cells[i]
            used = ledger.used
            can_split = len(cells) < max_segments
            action = advance(ledger, regions, cell, degree, tolerance, can_split)
            if action.replacements:
                after = max(new.envelope.upper for new in action.replacements)
                steps.append(Step(
                    action.kind, cell.series.domain, ledger.used - used,
                    cell.envelope.upper, after,
                ))
                cells[i:i + 1] = action.replacements
                break
            stopped[i] = action.kind
        else:
            break
    certificates = tuple(
        Certificate(
            cell.series.domain, cell.region, cell.envelope.lower, cell.envelope.upper,
            len(cell.envelope.readings), stopped.get(i, "bounded"),
        )
        for i, cell in enumerate(cells)
    )
    return BoundedFit(
        Piecewise(tuple(cell.series for cell in cells)), certificates, ledger.used,
        "limited" if stopped else "bounded", tuple(steps),
    )
