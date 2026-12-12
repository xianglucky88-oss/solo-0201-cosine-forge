"""Use exact arithmetic for the stored polynomial and its derivative bound.

The evaluation lane works directly from the stored float coefficients treated
as exact binary rationals (and from the exact binary endpoint records).  It is
the reference-grade path used by the self-contained product delivery: zero is
exact, subnormal rounding is correctly bounded, and results outside the float
range are reported by the caller instead of raising mid-evaluation.
"""

from fractions import Fraction

from .clenshaw import evaluate


def coordinate_fraction(domain, x):
    """Exact normalized coordinate of ``x`` in ``domain``."""
    low = Fraction(domain.lo)
    high = Fraction(domain.hi)
    point = Fraction(x)
    if not low <= point <= high:
        raise ValueError("point outside series domain")
    return 2 * (point - low) / (high - low) - 1


def _scale_fraction(series):
    return Fraction(2) ** series.scale_exp if series.scale_exp else Fraction(1)


def value(series, x):
    """Exact value of the polynomial represented by the stored series."""
    coordinate = coordinate_fraction(series.domain, x)
    result = evaluate(tuple(map(Fraction, series.coefficients)), coordinate)
    scale = _scale_fraction(series)
    return result * scale


def derivative_coefficients(series):
    """Exact Chebyshev coefficients of the normalized-coordinate derivative."""
    a = tuple(map(Fraction, series.coefficients))
    n = len(a) - 1
    if n == 0:
        return (Fraction(0),)
    b = [Fraction(0)] * (n + 2)
    for i in reversed(range(n)):
        b[i] = b[i + 2] + 2 * (i + 1) * a[i + 1]
    b[0] /= 2
    return tuple(b[:n])


def derivative_value(series, x):
    """Exact physical-coordinate derivative ``dP/dx`` at ``x``.

    The normalized derivative is multiplied by ``2 / (hi - lo)``, the affine
    physical scale, and by the series' coefficient-lane scale.
    """
    coordinate = coordinate_fraction(series.domain, x)
    normalized = evaluate(derivative_coefficients(series), coordinate)
    width = Fraction(series.domain.hi) - Fraction(series.domain.lo)
    physical = normalized * 2 / width
    return physical * _scale_fraction(series)


def physical_derivative_coefficients(series):
    """Exact Chebyshev coefficients of the physical derivative ``dP/dx``."""
    normalized = derivative_coefficients(series)
    width = Fraction(series.domain.hi) - Fraction(series.domain.lo)
    scale = _scale_fraction(series)
    return tuple(coefficient * 2 / width * scale for coefficient in normalized)


def slope_bound(series):
    # |T'_k(t)| <= k² on [-1, 1], followed by the exact affine scale.
    width = Fraction(series.domain.hi) - Fraction(series.domain.lo)
    return 2 * sum(k * k * abs(Fraction(c)) for k, c in enumerate(series.coefficients)) / width
