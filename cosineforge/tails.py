"""Compute coefficient-tail magnitude for numerical inspection."""

from math import fsum


def l1(series, first):
    if not 0 <= first <= len(series.coefficients):
        raise ValueError("invalid tail start")
    return fsum(abs(value) for value in series.coefficients[first:])
