"""Construct the endpoint-including interpolation grid."""

from math import cos, pi


def grid(degree):
    if type(degree) is not int or not 1 <= degree <= 256:
        raise ValueError("degree must be in 1..256")
    return tuple(cos(pi * j / degree) for j in range(degree + 1))
