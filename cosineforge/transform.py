"""Convert Lobatto values into standard (unprimed) Chebyshev coefficients."""

from math import cos, fsum, pi


def coefficients(values):
    degree = len(values) - 1
    if degree < 1:
        raise ValueError("at least two samples required")
    # Normalize before the weighted sums and rescale once at the end. Dividing a
    # subnormal sample by ``degree`` first rounds every term to zero, silently
    # turning a readable weak response into the zero polynomial.
    scale = max(abs(float(value)) for value in values)
    if scale == 0.0:
        return (0.0,) * (degree + 1)
    normalized = [float(value) / scale for value in values]
    result = []
    for k in range(degree + 1):
        terms = (
            (0.5 if j in (0, degree) else 1)
            * (normalized[j] / degree)
            * cos(pi * k * j / degree)
            for j in range(degree + 1)
        )
        result.append(fsum(terms) * (1 if k in (0, degree) else 2))
    return tuple(value * scale for value in result)
