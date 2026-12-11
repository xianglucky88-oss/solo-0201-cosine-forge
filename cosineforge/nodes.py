"""Map a grid to physical coordinates and detect collapsed samples."""


class PrecisionLimit(ValueError):
    """The physical sample grid collapses at the working precision."""


def position(domain, grid):
    points = tuple(domain.point(t) for t in grid)
    if len(set(points)) != len(points):
        raise PrecisionLimit("sampling grid is indistinguishable at this precision")
    return points
