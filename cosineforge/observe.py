"""Collect separate interpolation and validation observations in one budget transaction."""

from . import lobatto, nodes, probes


def sample_points(domain, degree):
    points = nodes.position(domain, lobatto.grid(degree))
    check = nodes.position(domain, probes.grid(degree * 2 + 1))
    if set(points).intersection(check):
        # An odd probe grid includes the midpoint used by even-degree interpolation.
        shared = set(points).intersection(check)
        check = tuple(x for x in check if x not in shared)
    if not check:
        raise nodes.PrecisionLimit("no distinct validation points")
    return points, check


def collect(domain, degree, cache):
    points, check = sample_points(domain, degree)
    values = cache.request(points + check)
    return values[: len(points)], tuple(zip(check, values[len(points) :]))
