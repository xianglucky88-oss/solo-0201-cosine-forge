"""Apply a local antiderivative to a pair of physical coordinates."""

from .primitive import primitive


def between(series, left, right):
    cumulative = primitive(series)
    return cumulative(right) - cumulative(left)
