"""Acceptance tests for the self-contained product delivery workflow.

The references are computed exactly with :class:`fractions.Fraction` from the
recorded endpoints and Chebyshev coefficients, matching the laboratory
records described in the workflow contract.  Run with::

    python3 -m unittest discover -s tests -v
"""

import math
import unittest
from fractions import Fraction

from cosineforge import Domain, Piecewise, Series, deliver, derivative, multiply_curves
from cosineforge.delivery import (
    FINITE,
    OVERFLOW,
    SUBNORMAL,
    ZERO,
    Delivery,
)
from cosineforge.exact_series import derivative_value, value as exact_value
from cosineforge.remesh import rebase

MIN_SUBNORMAL_SPACING = Fraction(2) ** -1074
MAX_FLOAT_FRACTION = Fraction(1.7976931348623157e308)
MIN_NORMAL = Fraction(2.2250738585072014e-308)


def reference(curve_a, curve_b, x):
    """Exact product and physical rate from the recorded source proxies."""
    sa = curve_a.series_at(x)
    sb = curve_b.series_at(x)
    va = exact_value(sa, Fraction(x))
    vb = exact_value(sb, Fraction(x))
    ra = derivative_value(sa, Fraction(x))
    rb = derivative_value(sb, Fraction(x))
    return va * vb, ra * vb + va * rb


def split_curve(curve, cuts):
    segments = []
    for lo, hi in zip(curve.edges, curve.edges[1:]):
        inside = [c for c in cuts if lo < c < hi]
        bounds = (lo, *inside, hi)
        for a, b in zip(bounds, bounds[1:]):
            segments.append(rebase(curve.series_at(a), Domain(a, b)))
    return Piecewise(tuple(segments))


class DeliveryContractTests(unittest.TestCase):
    def assertChannelStandard(self, acceptance, expected_value, expected_rate, x):
        rec = acceptance.at(x)
        if expected_value == 0:
            self.assertEqual(rec.reading.status, ZERO)
            self.assertEqual(rec.value, 0.0)
        elif abs(expected_value) > MAX_FLOAT_FRACTION:
            self.assertEqual(rec.reading.status, OVERFLOW)
            self.assertEqual(
                math.copysign(1.0, rec.value),
                1.0 if expected_value > 0 else -1.0,
            )
        elif abs(float(expected_value)) < float(MIN_NORMAL):
            self.assertEqual(rec.reading.status, SUBNORMAL)
            self.assertLessEqual(
                abs(Fraction(rec.value) - expected_value), MIN_SUBNORMAL_SPACING
            )
            self.assertEqual(
                math.copysign(1.0, rec.value),
                1.0 if expected_value > 0 else -1.0,
            )
        else:
            rel = abs(Fraction(rec.value) - expected_value) / abs(expected_value)
            self.assertLessEqual(rel, Fraction(1, 10**9), msg=(x, rec.value, expected_value))

        if expected_rate == 0:
            self.assertEqual(rec.rate.status, ZERO)
            self.assertEqual(rec.derivative, 0.0)
        elif abs(expected_rate) > MAX_FLOAT_FRACTION:
            self.assertEqual(rec.rate.status, OVERFLOW)
        else:
            rel = abs(Fraction(rec.derivative) - expected_rate) / abs(expected_rate)
            self.assertLessEqual(rel, Fraction(1, 10**9), msg=(x, rec.derivative, expected_rate))
        return rec

    def test_normal_overlap_order_and_equivalence(self):
        left = Piecewise((
            Series(Domain(-1.0, 0.0), (0.5, 0.5)),
            Series(Domain(0.0, 1.0), (2.5, -0.5)),
        ))
        right = Piecewise((Series(Domain(-0.5, 1.5), (1.75, 1.0, 0.5)),))
        points = (-0.49, -0.25, 0.0, 0.25, 0.75, 1.0)
        delivery = deliver(left, right)
        swapped = deliver(right, left)
        equivalent = deliver(split_curve(left, (-0.3, 0.4)), right)
        for x in points:
            ev, er = reference(left, right, x)
            self.assertChannelStandard(delivery, ev, er, x)
            self.assertChannelStandard(swapped, ev, er, x)
            self.assertChannelStandard(equivalent, ev, er, x)
            self.assertEqual(
                delivery.at(x).value, swapped.at(x).value,
                msg=f"order changed reading at {x}",
            )

    def test_one_ulp_overlap_degree_two_is_delivered(self):
        u = 1.0
        v = math.nextafter(u, math.inf)
        narrow_a = Piecewise((Series(Domain(1.0, 3.0), (4.5, 4.0, 0.5)),))
        narrow_b = Piecewise((Series(Domain(0.0, v), (2.0 + v / 2, v / 2)),))
        delivery = deliver(narrow_a, narrow_b)
        self.assertEqual(delivery.edges, (u, v))
        raw = multiply_curves(narrow_a, narrow_b)
        self.assertEqual(raw.edges, (u, v))
        for x in (u, v):
            ev, er = reference(narrow_a, narrow_b, x)
            self.assertChannelStandard(delivery, ev, er, x)
            self.assertChannelStandard(deliver(narrow_b, narrow_a), ev, er, x)

    def test_subnormal_product_is_preserved(self):
        tiny = Piecewise((Series(Domain(0.0, 1.0), (5e-324,)),))
        unit = Piecewise((Series(Domain(0.0, 1.0), (1.0,)),))
        rec = deliver(tiny, unit).at(0.5)
        self.assertEqual(rec.reading.status, SUBNORMAL)
        self.assertEqual(rec.value, 5e-324)
        self.assertEqual(rec.reading.sign, 1)
        self.assertEqual(rec.rate.status, ZERO)
        # The old naive product path used to erase this to exactly zero.
        self.assertEqual(multiply_curves(tiny, unit).segments[0].coefficients, (5e-324,))

    def test_true_zero_is_identifiable(self):
        root = Piecewise((Series(Domain(0.0, 1.0), (0.0, 0.5)),))
        unit = Piecewise((Series(Domain(0.0, 1.0), (1.0,)),))
        for x in (0.5,):
            rec = deliver(root, unit).at(x)
            self.assertEqual(rec.reading.status, ZERO)
            self.assertEqual(rec.value, 0.0)
            self.assertEqual(rec.rate.status, FINITE)

    def test_value_overflow_reported_with_rate_still_available(self):
        huge = Piecewise((Series(Domain(0.0, 1.0), (1e308,)),))
        ten = Piecewise((Series(Domain(0.0, 1.0), (10.0,)),))
        delivery = deliver(huge, ten)
        rec = delivery.at(0.25)
        self.assertEqual(rec.reading.status, OVERFLOW)
        self.assertTrue(math.isinf(rec.value))
        self.assertEqual(rec.reading.sign, 1)
        self.assertEqual(rec.rate.status, ZERO)
        self.assertEqual(rec.derivative, 0.0)
        # The serialized delivery alone still carries the answer.
        restored = Delivery.from_json(delivery.to_json())
        self.assertEqual(restored.at(0.25).reading.status, OVERFLOW)
        self.assertEqual(restored.at(0.25).derivative, 0.0)

    def test_rate_overflow_reported_while_value_finite(self):
        u = 1.0
        v = math.nextafter(u, math.inf)
        steep = Piecewise((
            Series(Domain(0.0, 1.0), (0.0, 0.0)),
            Series(Domain(1.0, v), (0.0, 1e300)),
        ))
        constant = Piecewise((Series(Domain(0.0, 2.0), (1.0,)),))
        for x, expected_value in ((u, -1e300), (v, 1e300)):
            rec = deliver(steep, constant).at(x)
            self.assertEqual(rec.rate.status, OVERFLOW)
            self.assertEqual(rec.reading.status, FINITE)
            self.assertEqual(rec.value, expected_value)

    def test_junction_ownership_is_right_side_and_order_invariant(self):
        seam_a = Piecewise((
            Series(Domain(0.0, 1.0), (1.0,)),
            Series(Domain(1.0, 2.0), (3.0,)),
        ))
        seam_b = Piecewise((Series(Domain(0.5, 1.5), (2.0,)),))
        self.assertEqual(deliver(seam_a, seam_b).at(1.0).value, 6.0)
        self.assertEqual(deliver(seam_b, seam_a).at(1.0).value, 6.0)
        self.assertEqual(deliver(seam_a, seam_b).at(0.999999999999).value, 2.0)
        self.assertEqual(deliver(seam_a, seam_b).at(1.000000000001).value, 6.0)

    def test_report_preserves_points_and_collects_overflows(self):
        huge = Piecewise((Series(Domain(0.0, 1.0), (1e308,)),))
        ten = Piecewise((Series(Domain(0.0, 1.0), (10.0,)),))
        report = deliver(huge, ten).check((0.0, 0.5, 1.0))
        self.assertEqual([p.x for p in report.points], [0.0, 0.5, 1.0])
        self.assertEqual(len(report.overflow_reports), 3)
        self.assertTrue(report.has_overflow)

    def test_floor_width_overlap_preserves_finite_physical_rate(self):
        # Overlap [0, 5e-324] holds exactly the two subnormal-floor endpoints;
        # the remapped slope lane is far below the subnormal floor and must be
        # carried by a negative power-of-two scale instead of collapsing to
        # a zero rate (the old entry raised on grid collapse / zeroed rates).
        wmin = 5e-324
        curve_a = Piecewise((Series(Domain(0.0, 1.0), (0.7, -0.3, 0.2)),))
        curve_b = Piecewise((Series(Domain(-0.7, wmin), (1.1, 0.4, -0.1, 0.05)),))
        delivery = deliver(curve_a, curve_b)
        self.assertEqual(delivery.edges, (0.0, wmin))
        for x in (0.0, wmin):
            ev, er = reference(curve_a, curve_b, x)
            rec = self.assertChannelStandard(delivery, ev, er, x)
            # The legacy derivative entry on the delivered segment agrees.
            raw_rate = derivative(delivery.series_at(x))(x)
            self.assertLessEqual(
                abs(Fraction(raw_rate) - er) / abs(er), Fraction(1, 10**9)
            )
        # The serialized-only receiver keeps the finite rate too.
        restored = Delivery.from_json(delivery.to_json())
        self.assertAlmostEqual(restored.derivative(0.0), delivery.derivative(0.0), places=15)


if __name__ == "__main__":
    unittest.main()
