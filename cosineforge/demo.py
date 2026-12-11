"""Exercise smooth fitting, coverage and composite calculus through public results."""

import sys
from math import cos, isclose, sin

from .adaptive import fit
from .audit import report
from .batch import query
from .combine import multiply_curves
from .continuity import jumps
from .differentiate import derivative
from .domain import Domain
from .integrate import area
from .nodes import PrecisionLimit
from .observe import collect
from .remesh import rebase
from .reuse import BudgetExhausted, Observations
from .series import Series
from .truncate import drop


def run(flow):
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
