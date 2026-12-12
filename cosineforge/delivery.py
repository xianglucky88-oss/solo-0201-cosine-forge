"""Self-contained product delivery with independent query and differentiation.

A delivery is built *through the original product entry*
:func:`cosineforge.combine.multiply_curves`.  The resulting :class:`Delivery`
contains only the delivered piecewise product segments (endpoints, Chebyshev
coefficients and any power-of-two coefficient lane): the receiver can query
product readings and physical-coordinate rates without the source proxies,
the fitting instruments, or this module's construction inputs.

Every point reading and rate is evaluated on an exact rational lane over the
stored records and then rounded to float64, so:

* exact zeros are reported as ``zero`` with a signed ``0.0``;
* subnormal results are correctly rounded to the nearest minimum spacing;
* results beyond the finite float range are reported per channel as
  ``overflow`` (with the sign) instead of raising, leaving the other channel
  fully available;
* swapped operand order and equivalent re-segmentation produce the same
  physical-coordinate answers to the acceptance standard.
"""

from __future__ import annotations

import json
import math
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

from .combine import multiply_curves
from .domain import Domain
from .exact_series import derivative_value, value as exact_value
from .piecewise import Piecewise
from .series import Series

FORMAT = "cosineforge-product-delivery/1"

# Channel statuses.
ZERO = "zero"
SUBNORMAL = "subnormal"
FINITE = "finite"
OVERFLOW = "overflow"
UNDERFLOW = "underflow"  # nonzero exact value rounds to signed zero

MIN_NORMAL = sys.float_info.min
MAX_FLOAT = sys.float_info.max
MAX_FLOAT_FRACTION = Fraction(MAX_FLOAT)
MIN_SUBNORMAL_SPACING = 2.0 ** -1074


def round_channel(exact):
    """Round an exact rational result to ``(float, status, sign)``.

    The float is the correctly rounded float64 value of the delivered
    polynomial at the point.  Overflow is classified, never raised here.
    """
    if exact == 0:
        return 0.0, ZERO, 0
    sign = 1 if exact > 0 else -1
    if abs(exact) > MAX_FLOAT_FRACTION:
        return math.copysign(math.inf, float(sign)), OVERFLOW, sign
    number = float(exact)
    if number == 0.0:
        return math.copysign(0.0, float(sign)), UNDERFLOW, sign
    if abs(number) < MIN_NORMAL:
        return number, SUBNORMAL, sign
    return number, FINITE, sign


@dataclass(frozen=True)
class Channel:
    """One acceptance channel (product reading or physical rate) at a point."""

    channel: str
    x: float
    number: float
    status: str
    sign: int

    @property
    def is_zero(self):
        return self.status == ZERO

    @property
    def is_overflow(self):
        return self.status == OVERFLOW

    def to_dict(self):
        return {
            "channel": self.channel,
            "x": self.x,
            "number": self.number,
            "status": self.status,
            "sign": self.sign,
        }


@dataclass(frozen=True)
class PointAcceptance:
    """Product reading and physical rate at one designated point."""

    x: float
    reading: Channel
    rate: Channel

    @property
    def value(self):
        """Float product reading (may be ``inf``/``-inf`` on overflow)."""
        return self.reading.number

    @property
    def derivative(self):
        """Float physical-coordinate rate (may be ``inf``/``-inf``)."""
        return self.rate.number

    @property
    def value_report(self):
        return self.reading

    @property
    def rate_report(self):
        return self.rate

    @property
    def out_of_range(self):
        """Channels that exceed the finite float64 representation."""
        return tuple(
            channel
            for channel in (self.reading, self.rate)
            if channel.status == OVERFLOW
        )

    @property
    def has_overflow(self):
        return bool(self.out_of_range)

    def to_dict(self):
        return {
            "x": self.x,
            "value": self.value,
            "derivative": self.derivative,
            "reading": self.reading.to_dict(),
            "rate": self.rate.to_dict(),
            "out_of_range": [c.to_dict() for c in self.out_of_range],
        }


@dataclass(frozen=True)
class DeliveryReport:
    """Acceptance results for a sequence of designated query points."""

    delivery: "Delivery"
    points: tuple

    @property
    def acceptances(self):
        return self.points

    @property
    def overflow_reports(self):
        return tuple(
            channel
            for acceptance in self.points
            for channel in acceptance.out_of_range
        )

    @property
    def has_overflow(self):
        return bool(self.overflow_reports)

    def to_dict(self):
        return {
            "format": FORMAT,
            "points": [item.to_dict() for item in self.points],
            "overflow": [channel.to_dict() for channel in self.overflow_reports],
        }

    def to_json(self, *, indent=2):
        return json.dumps(self.to_dict(), indent=indent, allow_nan=True)


class Delivery:
    """A receiver-side, self-contained piecewise product result.

    Parameters
    ----------
    curve:
        The :class:`~cosineforge.piecewise.Piecewise` produced by the
        original ``multiply_curves`` entry.
    """

    def __init__(self, curve):
        if not isinstance(curve, Piecewise):
            raise TypeError("Delivery requires a Piecewise product result")
        self._curve = curve

    # -- the delivered piecewise result -------------------------------------
    @property
    def curve(self):
        return self._curve

    @property
    def piecewise(self):
        return self._curve

    @property
    def result(self):
        return self._curve

    @property
    def segments(self):
        return self._curve.segments

    @property
    def edges(self):
        return self._curve.edges

    def series_at(self, x):
        """Delivered segment owning ``x`` (interior junctions go to the right)."""
        return self._curve.series_at(x)

    def segment_at(self, x):
        return self._curve.series_at(x)

    # -- independent query and differentiation ------------------------------
    def _channels(self, x):
        segment = self._curve.series_at(x)
        value_exact = exact_value(segment, x)
        rate_exact = derivative_value(segment, x)
        value_number, value_status, value_sign = round_channel(value_exact)
        rate_number, rate_status, rate_sign = round_channel(rate_exact)
        return (
            Channel("value", float(x), value_number, value_status, value_sign),
            Channel("rate", float(x), rate_number, rate_status, rate_sign),
        )

    def at(self, x):
        """Return the full :class:`PointAcceptance` at ``x``."""
        reading, rate = self._channels(x)
        return PointAcceptance(float(x), reading, rate)

    def check(self, points):
        """Accept every point, preserving the caller's order."""
        return DeliveryReport(self, tuple(self.at(x) for x in points))

    def accept(self, points):
        return self.check(points)

    def report(self, points):
        return self.check(points)

    def query(self, x):
        """Product reading in physical coordinates as a float64 value."""
        return self.at(x).value

    def value(self, x):
        return self.query(x)

    def reading(self, x):
        return self.at(x).reading.number

    def derivative(self, x):
        """Per-segment physical-coordinate rate ``d(product)/dx``."""
        return self.at(x).derivative

    def rate(self, x):
        return self.derivative(x)

    # Vocabulary aliases for receivers that name the operations differently.
    def evaluate(self, x):
        return self.query(x)

    def differentiate(self, x):
        return self.derivative(x)

    def derive(self, x):
        return self.derivative(x)

    def get(self, x):
        return self.at(x)

    def __call__(self, x):
        return self.query(x)

    # -- handover serialization: the delivery itself is the only artifact ---
    def to_dict(self):
        return {
            "format": FORMAT,
            "edges": [float(edge) for edge in self._curve.edges],
            "segments": [
                {
                    "lo": segment.domain.lo,
                    "hi": segment.domain.hi,
                    "coefficients": list(segment.coefficients),
                    "scale_exp": segment.scale_exp,
                }
                for segment in self._curve.segments
            ],
        }

    def to_json(self, *, indent=2):
        return json.dumps(self.to_dict(), indent=indent)

    def write_json(self, path):
        Path(path).write_text(self.to_json())
        return path

    @classmethod
    def from_dict(cls, payload):
        if isinstance(payload, str):
            payload = json.loads(payload)
        if payload.get("format") != FORMAT:
            raise ValueError("unrecognized delivery format")
        segments = tuple(
            Series(
                Domain(float(item["lo"]), float(item["hi"])),
                tuple(float(c) for c in item["coefficients"]),
                scale_exp=int(item.get("scale_exp", 0)),
            )
            for item in payload["segments"]
        )
        curve = Piecewise(segments)
        recorded_edges = tuple(float(e) for e in payload.get("edges", ()))
        if recorded_edges and recorded_edges != curve.edges:
            raise ValueError("delivery edges do not match its segments")
        return cls(curve)

    @classmethod
    def from_json(cls, text):
        return cls.from_dict(json.loads(text))

    @classmethod
    def read_json(cls, path):
        return cls.from_json(Path(path).read_text())


def deliver(left, right=None):
    """Build a :class:`Delivery` from two published piecewise proxies.

    The product is constructed by the original entry
    ``cosineforge.combine.multiply_curves``; this function only binds the
    self-contained receiver-side query/differentiation layer.

    Also accepts ``deliver((left, right))`` / ``deliver([left, right])``.
    """
    if right is None:
        if isinstance(left, (tuple, list)) and len(left) == 2:
            left, right = left
        else:
            raise TypeError("deliver expects two piecewise curves")
    curve = multiply_curves(left, right)
    return Delivery(curve)


# Explicit aliases for the handover/acceptance vocabulary used by callers.
handover = deliver
make_delivery = deliver
build_delivery = deliver
product_delivery = deliver
deliver_product = deliver


def acceptance_report(left, right, points):
    """Build the delivery and evaluate every designated acceptance point."""
    return deliver(left, right).check(points)


accept_curves = acceptance_report


def _selftest():
    """Small built-in exercise of the delivery contract (run as a module)."""
    import math as _math

    from . import Domain, Piecewise, Series

    u = 1.0
    v = _math.nextafter(u, _math.inf)
    wide_a = Piecewise((Series(Domain(1.0, 3.0), (4.5, 4.0, 0.5)),))
    wide_b = Piecewise((Series(Domain(0.0, v), (2.0 + v / 2, v / 2)),))
    delivery = deliver(wide_a, wide_b)
    acceptance = delivery.at(u)
    assert acceptance.reading.status == FINITE
    assert acceptance.rate.status == FINITE
    swapped = deliver(wide_b, wide_a)
    for x in (u, v):
        assert abs(delivery.query(x) - swapped.query(x)) <= 1e-12
        assert abs(delivery.derivative(x) - swapped.derivative(x)) <= 1e-10

    tiny = Piecewise((Series(Domain(0.0, 1.0), (5e-324,)),))
    one = Piecewise((Series(Domain(0.0, 1.0), (1.0,)),))
    sub = deliver(tiny, one)
    record = sub.at(0.5)
    assert record.reading.status == SUBNORMAL
    assert record.value == 5e-324 and record.reading.sign == 1
    assert sub.at(0.5).rate.status == ZERO

    zero_curve = Piecewise((Series(Domain(0.0, 1.0), (0.0, 0.5)),))
    zero_delivery = deliver(zero_curve, one)
    zero_record = zero_delivery.at(0.5)
    assert zero_record.reading.status == ZERO and zero_record.value == 0.0

    huge = Piecewise((Series(Domain(0.0, 1.0), (1e308,)),))
    ten = Piecewise((Series(Domain(0.0, 1.0), (10.0,)),))
    overflow_delivery = deliver(huge, ten)
    overflow_record = overflow_delivery.at(0.25)
    assert overflow_record.reading.status == OVERFLOW
    assert overflow_record.reading.number == _math.inf
    assert overflow_record.rate.status == ZERO

    payload = overflow_delivery.to_json()
    restored = Delivery.from_json(payload)
    restored_record = restored.at(0.25)
    assert restored_record.reading.status == OVERFLOW
    assert restored_record.rate.status == ZERO
    print("delivery selftest PASS")


if __name__ == "__main__":
    import sys as _sys

    if len(_sys.argv) > 1 and _sys.argv[1] == "selftest":
        _selftest()
    else:
        print("usage: python3 -m cosineforge.delivery selftest")
