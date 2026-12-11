"""Budgeted Chebyshev approximation and piecewise calculus."""

from .adaptive import Fit, fit
from .combine import multiply_curves
from .differentiate import derivative
from .domain import Domain
from .integrate import area
from .piecewise import Piecewise
from .series import Series

__all__ = [
    "Domain",
    "Series",
    "Piecewise",
    "Fit",
    "fit",
    "derivative",
    "area",
    "multiply_curves",
]
