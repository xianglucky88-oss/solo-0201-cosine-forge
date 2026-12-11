"""Fit and independently probe one segment using the caller's sample ledger."""

from .observe import collect
from .quality import assess
from .series import Series
from .transform import coefficients


def segment(domain, degree, observations):
    values, check = collect(domain, degree, observations)
    interpolant = Series(domain, coefficients(values))
    return interpolant, assess(interpolant, check)
