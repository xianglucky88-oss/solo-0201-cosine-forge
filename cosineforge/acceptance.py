"""Acceptance entry for two published piecewise proxies.

This module is the acceptance vocabulary on top of the original product
entry :func:`cosineforge.combine.multiply_curves`.  It builds the same
self-contained :class:`cosineforge.delivery.Delivery` and evaluates the
product readings and physical-coordinate rates at the laboratory's recorded
designated points.

The receiver only needs the returned delivery (or its JSON payload): the
original proxies and any instrument are not referenced afterwards.
"""

from .delivery import (
    Channel,
    Delivery,
    DeliveryReport,
    PointAcceptance,
    acceptance_report,
    deliver,
)

__all__ = [
    "Delivery",
    "DeliveryReport",
    "PointAcceptance",
    "Channel",
    "deliver",
    "accept",
    "acceptance_report",
]


def accept(left, right, points):
    """Build the product delivery and return the report for ``points``."""
    return acceptance_report(left, right, points)
