"""Convert Lobatto values into standard (unprimed) Chebyshev coefficients."""

from math import cos, fsum, pi


def coefficients(values):
    degree = len(values) - 1
    if degree < 1:
        raise ValueError("at least two samples required")
    result = []
    for k in range(degree + 1):
        terms = (
            (0.5 if j in (0, degree) else 1)
            * (value / degree)
            * cos(pi * k * j / degree)
            for j, value in enumerate(values)
        )
        result.append(fsum(terms) * (1 if k in (0, degree) else 2))
    return tuple(result)
