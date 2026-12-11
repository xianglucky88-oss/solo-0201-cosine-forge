"""Represent a finite interval with a representable affine scale."""

from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class Domain:
    lo: float
    hi: float

    def __post_init__(self):
        if not (
            isfinite(self.lo)
            and isfinite(self.hi)
            and self.lo < self.hi
            and isfinite(self.hi - self.lo)
            and (self.hi - self.lo) / 2 > 0
        ):
            raise ValueError("invalid approximation interval")

    @property
    def half(self):
        return (self.hi - self.lo) / 2

    def point(self, coordinate):
        if coordinate == -1:
            return self.lo
        if coordinate == 1:
            return self.hi
        return self.lo + self.half * (1 + coordinate)

    def coordinate(self, x):
        if x == self.hi:
            return 1.0
        return (x - self.lo) / self.half - 1
