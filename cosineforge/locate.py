"""Locate a segment with a right-side rule at interior junctions."""

from bisect import bisect_right


def index(edges, x):
    if not edges[0] <= x <= edges[-1]:
        raise ValueError("point outside piecewise domain")
    return min(bisect_right(edges, x) - 1, len(edges) - 2)
