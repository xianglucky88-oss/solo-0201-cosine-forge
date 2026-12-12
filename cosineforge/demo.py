"""Exercise smooth fitting, coverage and composite calculus through public results."""

import sys
from fractions import Fraction
from math import cos, isclose, sin

from .adaptive import fit
from .audit import report
from .batch import query
from .bounded import fit_bounded
from .combine import multiply_curves
from .delivery import deliver
from .continuity import jumps
from .differentiate import derivative
from .domain import Domain
from .exact_series import derivative_value as exact_rate
from .exact_series import value as exact_value
from .integrate import area
from .nodes import PrecisionLimit
from .observe import collect
from .piecewise import Piecewise
from .regions import Region
from .remesh import rebase
from .reuse import BudgetExhausted, Observations
from .series import Series
from .truncate import drop


def bounded_example(flow):
    if flow == "bounded_fit":
        region = Region(Domain(0, 1), lambda x: x * x, 2, Fraction(1, 2**52))
        limited = fit_bounded((region,), degree=1, tolerance="0.12", budget=5)
        assert limited.status == "limited" and limited.curve.edges == (0, 1)
        assert limited.certificates[0].status == "sample_limit"
        result = fit_bounded((region,), degree=1, tolerance="0.12", budget=64)
        assert result.status == "bounded" and result.used <= 64
        assert {step.kind for step in result.steps} == {"probe", "split"}
        for certificate, segment in zip(result.certificates, result.curve.segments):
            midpoint = (Fraction(segment.domain.lo) + Fraction(segment.domain.hi)) / 2
            assert abs(midpoint**2 - exact_value(segment, midpoint)) <= certificate.upper
            assert certificate.upper <= Fraction("0.12")
    else:
        calls = []

        def sample(value, x):
            calls.append((value, x))
            return value

        regions = (
            Region(Domain(-1, 0), lambda x: sample(1, x), 0),
            Region(Domain(0, 1), lambda x: sample(3, x), 0),
        )
        try:
            fit_bounded(regions, degree=1, tolerance=0, budget=9)
        except BudgetExhausted:
            assert calls == []
        else:
            raise AssertionError("initial grids exceeded the global budget")
        result = fit_bounded(regions, degree=1, tolerance=0, budget=10)
        assert result.status == "bounded" and result.curve.edges == (-1, 0, 1)
        assert (1, 0) in calls and (3, 0) in calls and len(calls) == result.used == 10
        assert result.exact_value(Fraction(-1, 10)) == 1 and result.exact_value(0) == 3
    print(f"{flow} PASS (source calls {result.used}; segments {len(result.certificates)})")


def product_delivery_example():
    """Accept two published piecewise proxies through the product entry."""
    import math
    import tempfile
    from fractions import Fraction
    from pathlib import Path

    from .delivery import (
        FINITE,
        OVERFLOW,
        SUBNORMAL,
        ZERO,
        Delivery,
    )

    def reference(curve_a, curve_b, x):
        sa, sb = curve_a.series_at(x), curve_b.series_at(x)
        va, vb = exact_value(sa, Fraction(x)), exact_value(sb, Fraction(x))
        ra, rb = exact_rate(sa, Fraction(x)), exact_rate(sb, Fraction(x))
        return va * vb, ra * vb + va * rb

    def assert_standard(record, expected_value, expected_rate, x):
        if expected_value == 0:
            assert record.reading.status == ZERO and record.value == 0.0
        elif abs(expected_value) > Fraction(1.7976931348623157e308):
            assert record.reading.status == OVERFLOW
            assert math.copysign(1, record.value) == (1 if expected_value > 0 else -1)
        elif abs(float(expected_value)) < sys.float_info.min:
            assert record.reading.status == SUBNORMAL
            assert abs(Fraction(record.value) - expected_value) <= Fraction(2) ** -1074
        else:
            assert abs(Fraction(record.value) - expected_value) / abs(expected_value) <= Fraction(1e-9)
        if expected_rate == 0:
            assert record.rate.status == ZERO and record.derivative == 0.0
        elif abs(expected_rate) > Fraction(1.7976931348623157e308):
            assert record.rate.status == OVERFLOW
        else:
            assert abs(Fraction(record.derivative) - expected_rate) / abs(expected_rate) <= Fraction(1e-9)

    # Ordinary multi-segment overlap with an interior breakpoint owned right.
    left = Piecewise((
        Series(Domain(-1.0, 0.0), (0.5, 0.5)),
        Series(Domain(0.0, 1.0), (2.5, -0.5)),
    ))
    right = Piecewise((Series(Domain(-0.5, 1.5), (1.75, 1.0, 0.5)),))
    points = (-0.25, 0.0, 0.4, 1.0)
    delivery = deliver(left, right)
    swapped = deliver(right, left)
    for x in points:
        ev, er = reference(left, right, x)
        assert_standard(delivery.at(x), ev, er, x)
        assert_standard(swapped.at(x), ev, er, x)

    # Equivalent re-segmentation (split the left curve at two new cuts).
    split_segments = []
    for lo, hi in zip(left.edges, left.edges[1:]):
        cuts = [c for c in (-0.3, 0.4) if lo < c < hi]
        bounds = (lo, *cuts, hi)
        for a, b in zip(bounds, bounds[1:]):
            split_segments.append(rebase(left.series_at(a), Domain(a, b)))
    equivalent = Piecewise(tuple(split_segments))
    equivalent_delivery = deliver(equivalent, right)
    for x in points:
        ev, er = reference(left, right, x)
        assert_standard(equivalent_delivery.at(x), ev, er, x)

    # A one-ULP overlap holding only its two endpoint floats must be delivered
    # even when the source segments have degree two (old grid collapse).
    u, v = 1.0, math.nextafter(1.0, math.inf)
    narrow_a = Piecewise((Series(Domain(1.0, 3.0), (4.5, 4.0, 0.5)),))
    narrow_b = Piecewise((Series(Domain(0.0, v), (2.0 + v / 2, v / 2)),))
    narrow_delivery = deliver(narrow_a, narrow_b)
    assert narrow_delivery.edges == (u, v)
    for x in (u, v):
        ev, er = reference(narrow_a, narrow_b, x)
        assert_standard(narrow_delivery.at(x), ev, er, x)
        assert_standard(deliver(narrow_b, narrow_a).at(x), ev, er, x)

    # A min-subnormal product must survive instead of reading zero.
    subnormal_a = Piecewise((Series(Domain(0.0, 1.0), (5e-324,)),))
    unit_b = Piecewise((Series(Domain(0.0, 1.0), (1.0,)),))
    sub_record = deliver(subnormal_a, unit_b).at(0.5)
    assert sub_record.reading.status == SUBNORMAL and sub_record.value == 5e-324
    assert sub_record.rate.status == ZERO

    # Exact root is an identifiable true zero with a zero rate lane.
    root_curve = Piecewise((Series(Domain(0.0, 1.0), (0.0, 0.5)),))
    root_record = deliver(root_curve, unit_b).at(0.5)
    assert root_record.reading.status == ZERO and root_record.value == 0.0

    # Overflow on one channel is reported separately; the other stays usable,
    # including after the receiver reloads the serialized delivery alone.
    huge = Piecewise((Series(Domain(0.0, 1.0), (1e308,)),))
    ten = Piecewise((Series(Domain(0.0, 1.0), (10.0,)),))
    overflow_delivery = deliver(huge, ten)
    overflow_record = overflow_delivery.at(0.25)
    assert overflow_record.reading.status == OVERFLOW and math.isinf(overflow_record.value)
    assert overflow_record.rate.status == ZERO and overflow_record.derivative == 0.0
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "product_delivery.json"
        overflow_delivery.write_json(path)
        reloaded = Delivery.read_json(path)
        assert reloaded.at(0.25).reading.status == OVERFLOW
        assert reloaded.at(0.25).derivative == 0.0
        assert reloaded.edges == overflow_delivery.edges

    # Rate overflow on the narrow segment while the reading stays finite.
    steep = Piecewise((
        Series(Domain(0.0, 1.0), (0.0, 0.0)),
        Series(Domain(1.0, v), (0.0, 1e300)),
    ))
    constant = Piecewise((Series(Domain(0.0, 2.0), (1.0,)),))
    steep_record = deliver(steep, constant).at(u)
    assert steep_record.rate.status == OVERFLOW and steep_record.reading.status == FINITE
    assert steep_record.value == -1e300

    report = delivery.check(points)
    assert len(report.points) == len(points) and not report.has_overflow
    print(f"product_delivery PASS (segments {len(delivery.segments)}; points {len(points) + 2})")


def run(flow):
    if flow in {"bounded_fit", "regional_seams"}:
        bounded_example(flow)
        return
    if flow in {"product_delivery", "delivery", "product_acceptance", "acceptance", "handover"}:
        product_delivery_example()
        return
    field = lambda x: cos(6 * x)
    result = fit(field, Domain(-1.0, 1.0), degree=8, tolerance=1e-7, budget=1500)
    curve = result.curve
    if flow == "fit":
        assert result.status == "probed" and abs(curve(0.18) - field(0.18)) < 1e-7
    elif flow == "adaptive":
        stopped = fit(field, Domain(-1.0, 1.0), tolerance=1e-14, budget=28)
        assert stopped.status == "sample_limit" and stopped.curve.edges == (-1.0, 1.0)
        assert stopped.used <= 28 and len(curve.segments) > 1
    elif flow == "evaluate":
        coords = (1, -1, 0, 0.125, 0)
        assert all(
            abs(v - field(x)) < 1e-7 for x, (_, v) in zip(coords, query(curve, coords))
        )
        assert all(abs(left - right) < 1e-10 for _, left, right in jumps(curve))
    elif flow == "calculus":
        assert isclose(area(curve, -0.8, 0.3), (sin(1.8) - sin(-4.8)) / 6, abs_tol=1e-7)
        assert abs(derivative(curve.series_at(0.18))(0.18) + 6 * sin(1.08)) < 1e-5
    elif flow == "algebra":
        other = fit(lambda x: x + 2, Domain(-0.7, 1.3), tolerance=1e-10).curve
        multiplied = multiply_curves(curve, other)
        assert abs(multiplied(0.17) - field(0.17) * 2.17) < 1e-7
        series = multiplied.series_at(0.17)
        smaller, bound = drop(series, 3)
        assert abs(series(0.17) - smaller(0.17)) <= bound + 1e-12
    elif flow == "audit":
        quality, drift = report(curve, field, (i / 80 for i in range(-80, 81)))
        assert quality.error < 1e-7 and drift < 1e-12
    elif flow == "sample_grid":
        observations = Observations(field, 28)
        collect(Domain(-1, 1), 8, observations)
        count = observations.used
        collect(Domain(-1, 1), 8, observations)
        assert count == observations.used == 25
        try:
            collect(Domain(5, 6), 8, observations)
        except BudgetExhausted:
            assert observations.used == count
        else:
            raise AssertionError("whole-grid budget overrun")
    elif flow == "precision":
        narrow = Domain(1.0, 1.0 + 2**-52)
        try:
            fit(field, narrow, tolerance=1e-6, degree=8)
        except PrecisionLimit:
            pass
        else:
            raise AssertionError("collapsed sample grid accepted")
        stopped = fit(field, Domain(-1, 1), tolerance=1e-14, budget=40)
        assert stopped.status == "sample_limit" and stopped.used == 25
    elif flow == "restrict":
        segment = Series(Domain(-2, 2), (1, 3, -2, 0.5))
        local = rebase(segment, Domain(-1, 0.5))
        for x in (-1, -0.5, 0, 0.5):
            assert isclose(local(x), segment(x), abs_tol=1e-12)
        try:
            rebase(segment, Domain(-1, 3))
        except ValueError:
            pass
        else:
            raise AssertionError("outside domain accepted")
    elif flow == "oriented_area":
        assert isclose(area(curve, -0.5, 0.8), -area(curve, 0.8, -0.5), abs_tol=1e-12)
        assert area(curve, 0.5, 0.5) == 0.0
        try:
            area(curve, -2, 0.5)
        except ValueError:
            pass
        else:
            raise AssertionError("integral extrapolated outside coverage")
    else:
        raise ValueError(flow)
    print(f"{flow} PASS (source calls {result.used}; segments {len(curve.segments)})")


if __name__ == "__main__":
    run(sys.argv[1])
