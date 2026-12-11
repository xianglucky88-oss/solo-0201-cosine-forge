"""Choose between tightening evidence and replacing a demonstrably poor segment."""

from dataclasses import dataclass
from fractions import Fraction
from math import nextafter

from .envelope import reading
from .regional_grid import Cell, acquire, grid
from .reuse import BudgetExhausted
from .split import halves


@dataclass(frozen=True)
class Action:
    kind: str
    replacements: tuple[Cell, ...] = ()


def _probe(ledger, regions, cell, tolerance):
    for gap in sorted(cell.envelope.gaps, key=lambda gap: (-gap.upper, gap.left)):
        if gap.upper <= tolerance:
            break
        point = float((Fraction(gap.left) + Fraction(gap.right)) / 2)
        if not gap.left < point < gap.right:
            point = nextafter(gap.left, gap.right)
        if gap.left < point < gap.right:
            (measured,) = ledger.request(((cell.region, point),))
            sample_error = regions[cell.region].sample_error
            observation = reading(cell.series, point, measured, sample_error)
            refined = Cell(cell.region, cell.series, cell.envelope.add(observation))
            return Action("probe", (refined,))
    return Action("precision_limit")


def _split(ledger, regions, cell, degree):
    try:
        children = halves(cell.series.domain)
        if children is None:
            return Action("precision_limit")
        grids = tuple(grid(cell.region, domain, degree) for domain in children)
    except ValueError:
        return Action("precision_limit")
    inherited = tuple(row.x for row in cell.envelope.readings)
    return Action("split", tuple(acquire(ledger, regions, grids, inherited)))


def advance(ledger, regions, cell, degree, tolerance, can_split):
    try:
        if cell.envelope.lower <= tolerance:
            return _probe(ledger, regions, cell, tolerance)
        if not can_split:
            return Action("segment_limit")
        return _split(ledger, regions, cell, degree)
    except BudgetExhausted:
        return Action("sample_limit")
