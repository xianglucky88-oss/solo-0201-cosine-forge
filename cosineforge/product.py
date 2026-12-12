"""Multiply two local series via Chebyshev product identities.

The Chebyshev identity ``T_i T_j = (T_{i+j} + T_{|i-j|}) / 2`` is
accumulated in exact rational arithmetic over the stored float coefficients.
This makes the result independent of operand order and iteration order, keeps
subnormal products that naive ``a*b/2`` rounding would erase, and yields
correctly rounded float coefficients.  If an exact coefficient lies outside
the finite float range the whole coefficient vector is stored under a common
power-of-two scale (``Series.scale_exp``) so the product entry still delivers
a complete segment; pointwise range reporting lives in the delivery layer.
"""

import math
from fractions import Fraction

from .series import Series

_MAX_FLOAT = Fraction(1.7976931348623157e308)
_MIN_NORMAL = Fraction(2) ** -1022
_MIN_SUBNORMAL = Fraction(2) ** -1074


def fraction_to_float(value):
    """Correctly rounded float for a Fraction, mapping overflow to +/-inf."""
    try:
        return float(value)
    except OverflowError:
        return -math.inf if value < 0 else math.inf


def choose_lane_exponent(values):
    """Choose the power-of-two lane exponent ``e`` for stored coefficients.

    The stored lane coefficients are ``c'_k = round(b_k / 2**e)`` and the
    owning :class:`~cosineforge.series.Series` carries ``scale_exp=e``, so
    evaluation restores ``b_k ~= c'_k * 2**e``.

    * ``e > 0`` downscales a vector whose largest coefficient would leave the
      finite float range (overflow lane);
    * ``e < 0`` upscales a vector whose tiniest nonzero coefficient would be
      rounded to zero or to a coarse subnormal.  The lane is lifted until the
      tiny end reaches the normal range, stopping earlier if the large end
      approaches overflow (the two ends then exceed float's dynamic range).
    """
    magnitudes = [abs(v) for v in values if v != 0]
    if not magnitudes:
        return 0
    largest = max(magnitudes)
    smallest = min(magnitudes)

    exponent = 0
    while largest / (Fraction(2) ** exponent) > _MAX_FLOAT:
        exponent += 1
        if exponent > 4096:  # pragma: no cover - defensive bound
            break
    if exponent > 0:
        return exponent

    # At exponent zero every coefficient already fits; only lift the lane when
    # the smallest exact coefficient is below the smallest subnormal spacing
    # (it would otherwise be erased or coarsely rounded).
    if smallest >= _MIN_SUBNORMAL:
        return 0

    while exponent > -4096:
        candidate = exponent - 1
        scaled = [m / (Fraction(2) ** candidate) for m in magnitudes]
        if any(value > _MAX_FLOAT for value in scaled):
            break
        exponent = candidate
        if min(scaled) >= _MIN_NORMAL:
            break
    return exponent


# Backwards-compatible name for the overflow-only choice.
def choose_scale_exponent(values):
    return max(0, choose_lane_exponent(values))


def round_coefficient(value, scale_exp=0):
    scaled = value if scale_exp == 0 else value / (Fraction(2) ** scale_exp)
    return fraction_to_float(scaled)


def multiply(left, right):
    if left.domain != right.domain:
        raise ValueError("coefficient product requires a shared basis")
    a = tuple(Fraction(c) for c in left.coefficients)
    b = tuple(Fraction(c) for c in right.coefficients)
    bins = [Fraction(0)] * (len(a) + len(b) - 1)
    # Exact accumulation of the two identity destinations per ordered pair.
    # Fraction addition is exact and order independent, so swapping the
    # operands (or iterating in another order) cannot change the coefficients.
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            half = ai * bj / 2
            bins[i + j] += half
            bins[abs(i - j)] += half
    lane_scale = choose_lane_exponent(bins)
    coefficients = tuple(round_coefficient(v, lane_scale) for v in bins)
    # Each operand may already live under a power-of-two coefficient lane;
    # the product's true scale is the sum of all lane exponents.
    return Series(
        left.domain,
        coefficients,
        scale_exp=left.scale_exp + right.scale_exp + lane_scale,
    )
