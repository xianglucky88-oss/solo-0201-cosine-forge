"""Evaluate ordered external queries without changing result order."""


def query(curve, points):
    return tuple((curve.series_at(x).domain, curve(x)) for x in points)
