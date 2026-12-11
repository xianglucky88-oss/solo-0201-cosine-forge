"""Enforce an ordered, gap-free partition."""


def validate(segments):
    if not segments or any(
        a.domain.hi != b.domain.lo for a, b in zip(segments, segments[1:])
    ):
        raise ValueError("piecewise curve requires an ordered contiguous cover")
