"""Compare recurrence results and independent source samples over each segment."""

from .quality import assess
from .reference import value


def report(curve, oracle, points):
    points = tuple(points)
    if not points:
        raise ValueError("audit needs checks")
    quality = assess(curve, ((x, oracle(x)) for x in points))
    drift = max(abs(curve(x) - value(curve.series_at(x), x)) for x in points)
    return quality, drift
