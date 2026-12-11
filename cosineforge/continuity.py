"""Read both values at every interior junction."""


def jumps(curve):
    return tuple(
        (x, left(x), right(x))
        for x, left, right in zip(curve.edges[1:-1], curve.segments, curve.segments[1:])
    )
