"""Apply a local antiderivative to a pair of physical coordinates."""

from fractions import Fraction


def _chebyshev(t, count):
    """Return ``T_0(t), ..., T_count(t)`` exactly via the three-term recurrence."""
    values = [Fraction(1), t]
    for _ in range(2, count + 1):
        values.append(2 * t * values[-1] - values[-2])
    return values


def between(series, left, right):
    if not (
        series.domain.lo <= left <= series.domain.hi
        and series.domain.lo <= right <= series.domain.hi
    ):
        raise ValueError("integration window outside series domain")
    if right < left:
        return -between(series, right, left)
    low = Fraction(series.domain.lo)
    high = Fraction(series.domain.hi)
    half = (high - low) / 2
    ta = (Fraction(left) - low) / half - 1
    tb = (Fraction(right) - low) / half - 1
    coefficients = series.coefficients
    degree = len(coefficients) - 1
    # Evaluate the local antiderivative at both endpoints in exact rational
    # arithmetic. Subtracting two nearly equal floating antiderivatives loses
    # every digit of a short window (an exact one-ulp window collapses to zero).
    at_a = _chebyshev(ta, degree + 1)
    at_b = _chebyshev(tb, degree + 1)
    total = Fraction(coefficients[0]) * (tb - ta)
    if degree >= 1:
        total += Fraction(coefficients[1]) * (tb * tb - ta * ta) / 2
    for k in range(2, degree + 1):
        # integral of T_k = (T_{k+1}/(k+1) - T_{k-1}/(k-1)) / 2
        upper = (at_b[k + 1] - at_a[k + 1]) / (k + 1)
        lower = (at_b[k - 1] - at_a[k - 1]) / (k - 1)
        total += Fraction(coefficients[k]) * (upper - lower) / 2
    return float(half * total)
