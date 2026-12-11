"""Integrate over a composite window with compensated term summation."""

from math import fsum

from .clip import pieces
from .segment_integral import between


def area(curve, left, right):
    if right < left:
        return -area(curve, right, left)
    return fsum(between(series, a, b) for series, a, b in pieces(curve, left, right))
