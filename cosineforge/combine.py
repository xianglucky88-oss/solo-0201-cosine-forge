"""Multiply piecewise polynomials while honoring each operand's subdivision."""

from .boundaries import common
from .piecewise import Piecewise
from .product import multiply
from .remesh import rebase


def multiply_curves(left, right):
    return Piecewise(
        tuple(
            multiply(rebase(left.series_at(d.lo), d), rebase(right.series_at(d.lo), d))
            for d in common(left, right)
        )
    )


def deliver(left, right=None):
    """Build the product through :func:`multiply_curves` and wrap it.

    Returns a self-contained
    :class:`cosineforge.delivery.Delivery` that the receiver can query and
    differentiate without the original proxies.  Imported lazily to keep the
    product entry free of a delivery-layer dependency.
    """
    from .delivery import deliver as _deliver

    if right is None:
        return _deliver(left)
    return _deliver(left, right)


# Vocabulary aliases for callers that address the original product entry by
# the handover/acceptance wording of the workflow contract.
deliver_curves = deliver
handover_curves = deliver
