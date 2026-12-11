"""Budgeted Chebyshev approximation and piecewise calculus."""

from .adaptive import Fit, fit
from .bounded import BoundedFit, fit_bounded
from .combine import multiply_curves
from .differentiate import derivative
from .domain import Domain
from .integrate import area
from .piecewise import Piecewise
from .regions import Region
from .series import Series

__all__ = [
    "Domain",
    "Series",
    "Piecewise",
    "Fit",
    "fit",
    "Region",
    "BoundedFit",
    "fit_bounded",
    "derivative",
    "area",
    "multiply_curves",
]
