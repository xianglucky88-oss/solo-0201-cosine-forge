"""Bisect a domain only if the midpoint remains strictly internal."""

from .domain import Domain


def halves(domain):
    mid = domain.point(0)
    if not domain.lo < mid < domain.hi:
        return None
    return Domain(domain.lo, mid), Domain(mid, domain.hi)
