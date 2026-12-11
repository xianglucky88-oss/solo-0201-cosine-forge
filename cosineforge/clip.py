"""Enumerate the covered intersection of an integration window and each segment."""


def pieces(curve, left, right):
    if not curve.edges[0] <= left <= right <= curve.edges[-1]:
        raise ValueError("integration window outside curve")
    for segment in curve.segments:
        lower, upper = max(left, segment.domain.lo), min(right, segment.domain.hi)
        if lower < upper:
            yield segment, lower, upper
