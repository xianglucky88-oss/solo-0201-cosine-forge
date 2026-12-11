"""Declare contiguous source regions with separate one-sided sampling contracts."""

from dataclasses import dataclass
from fractions import Fraction
from typing import Callable

from .domain import Domain


def nonnegative(value, name):
    try:
        exact = Fraction(value)
    except (ValueError, TypeError, OverflowError, ZeroDivisionError) as error:
        raise ValueError(f"{name} must be finite and nonnegative") from error
    if exact < 0:
        raise ValueError(f"{name} must be finite and nonnegative")
    return exact


@dataclass(frozen=True)
class Region:
    domain: Domain
    sample: Callable[[float], float]
    lipschitz: Fraction
    sample_error: Fraction = Fraction()

    def __post_init__(self):
        if not isinstance(self.domain, Domain) or not callable(self.sample):
            raise TypeError("each region needs a Domain and a callable source")
        object.__setattr__(self, "lipschitz", nonnegative(self.lipschitz, "Lipschitz bound"))
        object.__setattr__(self, "sample_error", nonnegative(self.sample_error, "sample error"))


def ordered(regions):
    regions = tuple(regions)
    if not regions or any(not isinstance(region, Region) for region in regions):
        raise ValueError("supply one or more source regions")
    if any(left.domain.hi != right.domain.lo for left, right in zip(regions, regions[1:])):
        raise ValueError("regions must be ordered and contiguous")
    return regions
