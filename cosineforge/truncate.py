"""Clip polynomial degree and attach a uniform discarded-term bound."""

from .series import Series
from .tails import l1


def drop(series, degree):
    if type(degree) is not int or degree < 0:
        raise ValueError("degree must be nonnegative")
    keep = min(degree + 1, len(series.coefficients))
    return Series(series.domain, series.coefficients[:keep]), l1(series, keep)
