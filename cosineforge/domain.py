"""Represent a finite interval with a representable affine scale.

The interval endpoints are the authoritative floating-point records.  The
normalized coordinate ``t`` maps ``lo -> -1`` and ``hi -> +1`` through the
affine map used by the Chebyshev basis.  The map is expressed through the
interval width rather than ``(hi-lo)/2`` so that intervals whose half width
rounds to zero at the subnormal floor (an overlap holding only the two
endpoint floats) still map their endpoints exactly and never divide by zero.
"""

from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True)
class Domain:
    lo: float
    hi: float

    def __post_init__(self):
        width = self.hi - self.lo
        if not (
            isfinite(self.lo)
            and isfinite(self.hi)
            and self.lo < self.hi
            and isfinite(width)
            and width > 0
        ):
            raise ValueError("invalid approximation interval")

    @property
    def width(self):
        """Exact-as-stored (correctly rounded) physical width."""
        return self.hi - self.lo

    @property
    def half(self):
        """Half width; may be ``0.0`` for widths below the subnormal half."""
        return (self.hi - self.lo) / 2

    def point(self, coordinate):
        if coordinate == -1:
            return self.lo
        if coordinate == 1:
            return self.hi
        # The half-width form stays well scaled for ordinary intervals.
        half = self.half
        if half > 0.0:
            return self.lo + half * (1 + coordinate)
        # Sub-ULP half width: every interior normalized node collapses onto
        # an endpoint at this precision; return the endpoint-side projection.
        return self.lo if coordinate < 0 else self.hi

    def coordinate(self, x):
        if x == self.lo:
            return -1.0
        if x == self.hi:
            return 1.0
        width = self.width
        # Ratio first so the intermediate stays in [0, 2] even when the
        # width is near the finite range of float.
        return (x - self.lo) / width * 2.0 - 1.0
