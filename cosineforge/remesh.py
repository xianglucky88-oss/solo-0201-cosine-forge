"""Express one polynomial on a subinterval in its local coordinate basis.

The remap is performed directly in coefficient space with exact rational
arithmetic: Chebyshev coefficients are expanded to monomial form, the affine
change of normalized coordinate is composed, and the result is inverted back
to Chebyshev coefficients.  Unlike Lobatto resampling this never collapses on
an overlap that only contains the two endpoint floats and it is insensitive to
the order in which equivalent partitions are submitted.
"""

from fractions import Fraction
from math import comb

from .product import choose_lane_exponent, round_coefficient
from .series import Series


def chebyshev_monomial_basis(degree):
    """Return ``mono[k][j]`` = coefficient of ``s**j`` in ``T_k(s)``."""
    mono = [[Fraction(1)]]
    if degree >= 1:
        mono.append([Fraction(0), Fraction(1)])
    for k in range(2, degree + 1):
        previous_two = mono[k - 2]
        previous_one = mono[k - 1]
        current = [Fraction(0)] * (k + 1)
        for j, coefficient in enumerate(previous_one):
            current[j + 1] += 2 * coefficient
        for j, coefficient in enumerate(previous_two):
            current[j] -= coefficient
        mono.append(current)
    return mono


def affine_remap_coefficients(coefficients, source_domain, target_domain):
    """Exact Chebyshev coefficients on ``target_domain`` of one polynomial.

    Given the stored coefficients ``c_i`` in the source normalized coordinate
    ``t0``, return Fractions ``d_k`` such that the same physical polynomial is
    ``sum_k d_k T_k(t)`` where ``t`` is the target normalized coordinate.
    """
    source_coefficients = tuple(Fraction(c) for c in coefficients)
    degree = len(source_coefficients) - 1
    mono = chebyshev_monomial_basis(degree)

    # Old-coordinate monomial expansion: P(t0) = sum_j m_j t0**j.
    monomial = [Fraction(0)] * (degree + 1)
    for i, coefficient in enumerate(source_coefficients):
        for j, basis_coefficient in enumerate(mono[i]):
            monomial[j] += coefficient * basis_coefficient

    # Exact affine map t0 = alpha * t + beta between the stored endpoint
    # records (Fraction(float) preserves the exact binary endpoints).
    source_low = Fraction(source_domain.lo)
    source_high = Fraction(source_domain.hi)
    target_low = Fraction(target_domain.lo)
    target_high = Fraction(target_domain.hi)
    source_width = source_high - source_low
    target_width = target_high - target_low
    alpha = target_width / source_width
    beta = (
        (target_low + target_high) - (source_low + source_high)
    ) / source_width

    # Compose with t0 = alpha*t + beta -> target-coordinate monomial form.
    composed = [Fraction(0)] * (degree + 1)
    for j, mj in enumerate(monomial):
        for k in range(j + 1):
            composed[k] += (
                mj
                * comb(j, k)
                * alpha ** k
                * beta ** (j - k)
            )

    # Invert the triangular Chebyshev/monomial change of basis.
    remapped = [Fraction(0)] * (degree + 1)
    for k in range(degree, -1, -1):
        residual = composed[k]
        for r in range(k + 1, degree + 1):
            residual -= remapped[r] * mono[r][k]
        remapped[k] = residual / mono[k][k]
    return tuple(remapped)


def rebase(series, domain):
    if not series.domain.lo <= domain.lo < domain.hi <= series.domain.hi:
        raise ValueError("new domain must be a subset of the source segment")
    if domain == series.domain:
        return Series(domain, series.coefficients, scale_exp=series.scale_exp)
    if len(series.coefficients) == 1:
        # A degree-zero series is a constant T0 and is basis independent.
        return Series(domain, series.coefficients, scale_exp=series.scale_exp)

    exact = affine_remap_coefficients(
        series.coefficients, series.domain, domain
    )
    extra_scale = choose_lane_exponent(exact)
    coefficients = tuple(
        round_coefficient(value, extra_scale) for value in exact
    )
    return Series(
        domain,
        coefficients,
        scale_exp=series.scale_exp + extra_scale,
    )
