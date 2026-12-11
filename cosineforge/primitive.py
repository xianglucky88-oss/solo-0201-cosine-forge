"""Integrate each Chebyshev basis term in coefficient space."""

from .series import Series


def primitive(series):
    a = series.coefficients
    b = [0.0] * (len(a) + 1)
    b[1] = a[0]
    if len(a) > 1:
        b[2] = a[1] / 4
    for i, value in enumerate(a[2:], 2):
        b[i + 1] += value / (2 * (i + 1))
        b[i - 1] -= value / (2 * (i - 1))
    return Series(series.domain, tuple(v * series.domain.half for v in b))
