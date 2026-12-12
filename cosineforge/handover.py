"""Handover vocabulary for the product-delivery workflow.

Thin alias module over :mod:`cosineforge.delivery` for callers that receive
two published piecewise proxies and hand the receiver a self-contained
queryable/differentiable product result.
"""

from .delivery import (
    Channel,
    Delivery,
    DeliveryReport,
    PointAcceptance,
    acceptance_report,
    deliver,
    handover,
)

deliver_product = deliver
hand_over = handover

__all__ = [
    "Delivery",
    "DeliveryReport",
    "PointAcceptance",
    "Channel",
    "deliver",
    "deliver_product",
    "handover",
    "hand_over",
    "acceptance_report",
]
