"""Differentiate in normalized coordinates and apply the physical scale."""

from .series import Series


def derivative(series):
    a = series.coefficients
    n = len(a) - 1
    if n == 0:
        return Series(series.domain, (0.0,))
    b = [0.0] * (n + 2)
    for i in reversed(range(n)):
        b[i] = b[i + 2] + 2 * (i + 1) * a[i + 1]
    b[0] /= 2
    return Series(series.domain, tuple(v / series.domain.half for v in b[:n]))
