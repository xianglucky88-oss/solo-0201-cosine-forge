"""Publish empirical maximum error and its physical coordinate."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Quality:
    error: float
    worst_x: float
    count: int


def assess(series, samples):
    observations = [(abs(series(x) - value), x) for x, value in samples]
    error, where = max(observations)
    return Quality(error, where, len(observations))
