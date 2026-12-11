"""Price regional grids atomically and preserve points inherited across a split."""

from dataclasses import dataclass

from . import envelope
from .domain import Domain
from .observe import sample_points
from .series import Series
from .transform import coefficients


@dataclass(frozen=True)
class Grid:
    region: int
    domain: Domain
    fit: tuple
    keys: tuple


@dataclass(frozen=True)
class Cell:
    region: int
    series: Series
    envelope: envelope.Envelope


def grid(region, domain, degree):
    fit, check = sample_points(domain, degree)
    return Grid(region, domain, fit, tuple((region, x) for x in fit + check))


def acquire(ledger, regions, grids, inherited=()):
    keys = tuple(key for entry in grids for key in entry.keys)
    ledger.request(keys)
    cells = []
    for entry in grids:
        region = regions[entry.region]
        values = tuple(ledger.known[entry.region, x] for x in entry.fit)
        series = Series(entry.domain, coefficients(values))
        points = {x for _, x in entry.keys}
        points.update(x for x in inherited if entry.domain.lo <= x <= entry.domain.hi)
        observations = tuple((x, ledger.known[entry.region, x]) for x in sorted(points))
        cells.append(Cell(entry.region, series, envelope.build(series, region, observations)))
    return cells
