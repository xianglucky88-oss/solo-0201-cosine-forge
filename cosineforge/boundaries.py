"""Build the common subdivision over the overlap of two curves."""

from .domain import Domain


def common(left, right):
    lower, upper = (
        max(left.edges[0], right.edges[0]),
        min(left.edges[-1], right.edges[-1]),
    )
    if lower >= upper:
        raise ValueError("curves have no positive-length intersection")
    cuts = sorted(
        {lower, upper, *[x for x in (*left.edges, *right.edges) if lower < x < upper]}
    )
    return tuple(Domain(a, b) for a, b in zip(cuts, cuts[1:]))
