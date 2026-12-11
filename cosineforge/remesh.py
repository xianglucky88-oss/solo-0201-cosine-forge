"""Express one polynomial on a subinterval in its local coordinate basis."""

from . import lobatto, nodes
from .series import Series
from .transform import coefficients


def rebase(series, domain):
    if not series.domain.lo <= domain.lo < domain.hi <= series.domain.hi:
        raise ValueError("new domain must be a subset of the source segment")
    if domain == series.domain or len(series.coefficients) == 1:
        return Series(domain, series.coefficients)
    grid = nodes.position(domain, lobatto.grid(len(series.coefficients) - 1))
    return Series(domain, coefficients(tuple(series(x) for x in grid)))
