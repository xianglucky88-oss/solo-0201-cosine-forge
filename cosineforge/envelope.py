"""Bound residuals between observations with intersecting Lipschitz cones."""

from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction

from . import exact_series


@dataclass(frozen=True)
class Reading:
    x: float
    minimum: Fraction
    maximum: Fraction


@dataclass(frozen=True)
class Gap:
    left: float
    right: float
    upper: Fraction


def _gap(left, right, slope):
    span = slope * (Fraction(right.x) - Fraction(left.x))
    a, b = left.maximum, right.maximum
    return Gap(left.x, right.x, min(a + span, b + span, (a + b + span) / 2))


def reading(series, x, observed, sample_error):
    residual = abs(exact_series.value(series, x) - Fraction(observed))
    return Reading(x, max(Fraction(), residual - sample_error), residual + sample_error)


@dataclass(frozen=True)
class Envelope:
    slope: Fraction
    readings: tuple[Reading, ...]
    gaps: tuple[Gap, ...]

    @property
    def lower(self):
        return max(row.minimum for row in self.readings)

    @property
    def upper(self):
        return max(gap.upper for gap in self.gaps)

    def add(self, point):
        i = bisect_left(self.readings, point.x, key=lambda row: row.x)
        left, right = self.readings[i - 1], self.readings[i]
        if not left.x < point.x < right.x:
            raise ValueError("observation must be interior to a gap")
        gaps = (_gap(left, point, self.slope), _gap(point, right, self.slope))
        return Envelope(
            self.slope,
            self.readings[:i] + (point,) + self.readings[i:],
            self.gaps[:i - 1] + gaps + self.gaps[i:],
        )


def build(series, region, points):
    slope = region.lipschitz + exact_series.slope_bound(series)
    rows = tuple(reading(series, x, observed, region.sample_error) for x, observed in points)
    return Envelope(slope, rows, tuple(_gap(a, b, slope) for a, b in zip(rows, rows[1:])))
