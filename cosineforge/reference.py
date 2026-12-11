"""Evaluate directly using trigonometric basis identities as an independent path."""

from math import acos, cos, fsum


def value(series, physical_x):
    if not series.domain.lo <= physical_x <= series.domain.hi:
        raise ValueError("point outside series domain")
    t = series.domain.coordinate(physical_x)
    angle = acos(min(1, max(-1, t)))
    return fsum(
        coefficient * cos(i * angle)
        for i, coefficient in enumerate(series.coefficients)
    )
