"""Construct a separate half-offset validation grid."""

from math import cos, pi


def grid(count):
    if type(count) is not int or count < 1:
        raise ValueError("probe count must be positive")
    return tuple(cos(pi * (j + 0.5) / count) for j in range(count))
