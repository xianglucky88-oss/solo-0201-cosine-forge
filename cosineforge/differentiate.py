"""Differentiate in normalized coordinates and apply the physical scale."""

import math

from .product import choose_lane_exponent, round_coefficient
from .series import Series


def derivative(series):
    a = series.coefficients
    n = len(a) - 1
    if n == 0:
        return Series(series.domain, (0.0,))
    b = [0.0] * (n + 2)
    for i in reversed(range(n)):
        b[i] = b[i + 2] + 2 * (i + 1) * a[i + 1]
    b[0] /= 2

    half = series.domain.half
    width = series.domain.width
    physical = []
    out_of_range = False
    for value in b[:n]:
        if series.scale_exp:
            value = math.ldexp(value, series.scale_exp)
        if half > 0.0:
            scaled = value / half
        else:
            # The half width rounds to zero only at the subnormal floor; use
            # the width form instead of raising ZeroDivisionError.
            scaled = value * (2.0 / width)
        physical.append(scaled)
        if not math.isfinite(scaled):
            out_of_range = True

    if not out_of_range:
        return Series(series.domain, tuple(physical))

    # The physical derivative coefficients leave the float range in the
    # direct lane (or the half width collapsed).  Rebuild them on the exact
    # rational lane and store under a power-of-two coefficient scale so the
    # returned series remains constructible and point evaluation stays
    # available; genuine pointwise overflow is still raised by Series.__call__
    # and classified by the delivery acceptance layer.
    from .exact_series import physical_derivative_coefficients

    exact = physical_derivative_coefficients(series)
    lane = choose_lane_exponent(exact)
    coefficients = tuple(round_coefficient(value, lane) for value in exact)
    return Series(series.domain, coefficients, scale_exp=lane)
