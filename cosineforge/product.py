"""Multiply two local series via Chebyshev product identities."""

from .series import Series


def multiply(left, right):
    if left.domain != right.domain:
        raise ValueError("coefficient product requires a shared basis")
    coefficients = [0.0] * (len(left.coefficients) + len(right.coefficients) - 1)
    for i, a in enumerate(left.coefficients):
        for j, b in enumerate(right.coefficients):
            half = a * b / 2
            coefficients[i + j] += half
            coefficients[abs(i - j)] += half
    return Series(left.domain, tuple(coefficients))
