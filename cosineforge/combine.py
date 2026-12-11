"""Multiply piecewise polynomials while honoring each operand's subdivision."""

from .boundaries import common
from .piecewise import Piecewise
from .product import multiply
from .remesh import rebase


def multiply_curves(left, right):
    return Piecewise(
        tuple(
            multiply(rebase(left.series_at(d.lo), d), rebase(right.series_at(d.lo), d))
            for d in common(left, right)
        )
    )
