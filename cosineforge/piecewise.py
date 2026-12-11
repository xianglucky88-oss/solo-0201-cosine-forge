"""Bind segment data and the immutable lookup index."""

from dataclasses import dataclass, field

from .cover import validate
from .locate import index


@dataclass(frozen=True)
class Piecewise:
    segments: tuple
    edges: tuple = field(init=False)

    def __post_init__(self):
        segments = tuple(self.segments)
        validate(segments)
        object.__setattr__(self, "segments", segments)
        object.__setattr__(
            self,
            "edges",
            tuple(s.domain.lo for s in segments) + (segments[-1].domain.hi,),
        )

    def series_at(self, x):
        return self.segments[index(self.edges, x)]

    def __call__(self, x):
        return self.series_at(x)(x)
