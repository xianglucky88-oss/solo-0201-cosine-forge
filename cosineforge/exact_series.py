"""Use exact arithmetic for the stored polynomial and its derivative bound."""

from fractions import Fraction

from .clenshaw import evaluate


def value(series, x):
    low, high = Fraction(series.domain.lo), Fraction(series.domain.hi)
    x = Fraction(x)
    if not low <= x <= high:
        raise ValueError("point outside series domain")
    coordinate = 2 * (x - low) / (high - low) - 1
    return evaluate(tuple(map(Fraction, series.coefficients)), coordinate)


def slope_bound(series):
    # |T'_k(t)| <= k² on [-1, 1], followed by the exact affine scale.
    width = Fraction(series.domain.hi) - Fraction(series.domain.lo)
    return 2 * sum(k * k * abs(Fraction(c)) for k, c in enumerate(series.coefficients)) / width
