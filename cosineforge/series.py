"""Validate finite coefficients and expose physical-coordinate evaluation."""

from dataclasses import dataclass
from math import isfinite

from .clenshaw import evaluate
from .domain import Domain


@dataclass(frozen=True)
class Series:
    domain: Domain
    coefficients: tuple

    def __post_init__(self):
        object.__setattr__(self, "coefficients", tuple(self.coefficients))
        if not self.coefficients or not all(isfinite(v) for v in self.coefficients):
            raise ValueError("series requires finite coefficients")

    def __call__(self, x):
        if not self.domain.lo <= x <= self.domain.hi:
            raise ValueError("point outside series domain")
        result = evaluate(self.coefficients, self.domain.coordinate(x))
        if not isfinite(result):
            raise OverflowError("series value is not representable")
        return result
