"""Validate finite coefficients and expose physical-coordinate evaluation."""

import math
from dataclasses import dataclass
from math import isfinite

from .clenshaw import evaluate
from .domain import Domain


@dataclass(frozen=True)
class Series:
    domain: Domain
    coefficients: tuple
    # The stored coefficients are ``true_coefficients / 2**scale_exp`` when
    # the unscaled product coefficients would leave the finite float range.
    # A power-of-two scale keeps every stored coefficient finite and correctly
    # rounded while the exact evaluation lane restores the full polynomial.
    scale_exp: int = 0

    def __post_init__(self):
        object.__setattr__(self, "coefficients", tuple(self.coefficients))
        if not self.coefficients or not all(isfinite(v) for v in self.coefficients):
            raise ValueError("series requires finite coefficients")
        if type(self.scale_exp) is not int:
            raise ValueError("scale_exp must be an integer exponent")

    def scaled_value(self, result):
        """Apply the segment's power-of-two scale to a basis evaluation."""
        if self.scale_exp == 0:
            return result
        return math.ldexp(result, self.scale_exp)

    def __call__(self, x):
        if not self.domain.lo <= x <= self.domain.hi:
            raise ValueError("point outside series domain")
        result = evaluate(self.coefficients, self.domain.coordinate(x))
        result = self.scaled_value(result)
        if not isfinite(result):
            raise OverflowError("series value is not representable")
        return result
