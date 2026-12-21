"""V5: every edge ends on its vertices, by the Judge's own tolerance
(oracle review H3).

OCCT's validity check (V1) compares an edge-to-vertex gap with the tolerance
*stored on the vertex*. Whoever writes the result file picks that number, so
a result can declare its way out of an open corner. V5 measures the gap and
compares it with ``seam_tol`` from tolerances.toml.
"""

import math

import pytest
from OCP.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone, BRepPrimAPI_MakeSphere

import judge.checks.analytic  # noqa: F401
import judge.checks.fillet  # noqa: F401
import judge.checks.validity  # noqa: F401
from fixtures import bad
from fixtures.builders import (
    BOX,
    box,
    box_edge_locator,
    box_with_hole,
    corner_locators,
    cylinder_on_plate,
    filleted_box,
    l_bracket,
    rotation,
    rounded_corner_box,
    transformed,
    turned_part,
    wedge_prism,
)
from fixtures.cases import context, fillet_case
from judge.cases import Case
from judge.checks.base import FAIL, PASS, run_check
from judge.checks.validity import vertex_gaps
from judge.oracles.analytic import straight_edge_volume
from occt_ref import occt_fillet

R = 4.0
L = BOX[0]

GOOD = {
    "box": box,
    "filleted_box": lambda: filleted_box(R),
    "filleted_box_rotated": lambda: transformed(filleted_box(R), rotation()),
    "filleted_box_as_nurbs": lambda: BRepBuilderAPI_NurbsConvert(filleted_box(R), True).Shape(),
    "cylinder_on_plate": cylinder_on_plate,
    "box_with_hole": box_with_hole,
    "rounded_corner_box": lambda: rounded_corner_box(R),
    "turned_part_both_fillets": lambda: turned_part(concave_r=2.0, convex_r=1.5),
    "wedge_60": lambda: wedge_prism(math.pi / 3, R),
    "l_bracket_concave": lambda: l_bracket(concave_r=2.0),
    "sphere_with_poles": lambda: BRepPrimAPI_MakeSphere(5.0).Shape(),
    "cone_with_apex": lambda: BRepPrimAPI_MakeCone(5.0, 0.0, 8.0).Shape(),
    "stock_occt_box_edge": lambda: occt_fillet(box(), R, [box_edge_locator()]),
    "stock_occt_box_corner": lambda: occt_fillet(box(), R, list(corner_locators())),
}


@pytest.mark.parametrize("name", GOOD)
def test_known_good_passes_v5(name):
    r = run_check("V5", context(GOOD[name]()))
    assert r.status == PASS, (r.message, r.measured)
    assert r.measured["max_gap"] < 1e-9  # exact shapes and stock OCCT on a box: far below the 1e-5 limit
    assert r.measured["edge_ends"] > 0


def test_degenerate_edges_are_measured_not_skipped():
    ctx = context(BRepPrimAPI_MakeSphere(5.0).Shape())
    gaps = vertex_gaps(ctx.result)
    assert sum(g["end"] == "degenerate" for g in gaps) == 2  # the two poles
    assert max(g["gap"] for g in gaps) < 1e-12


# ---- known-bad -------------------------------------------------------------------

ALL = ["V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "A1"]


def _box_edge_case():
    obj = fillet_case(R, [box_edge_locator()]).to_json()
    obj["expect"]["analytic"] = {"volume_removed": straight_edge_volume(R, math.pi / 2, L)}
    return Case.parse(obj)


def _statuses(shape):
    ctx = context(shape, case=_box_edge_case(), base_shape=box())
    return {c: run_check(c, ctx) for c in ALL}


def test_h3_gap_of_0_05_mm_hidden_by_a_declared_tolerance_fails_v5():
    # The review's case: a seam edge of the fillet stops 0.05 mm short of its
    # vertex, and the file declares vertex tolerance 0.1 mm. OCCT calls it valid.
    res = _statuses(bad.edge_short_of_vertex(filleted_box(R), gap=0.05, declared_tol=0.1, length=L))
    assert res["V1"].status == PASS  # which is the problem
    assert res["V5"].status == FAIL
    m = res["V5"].measured
    assert m["max_gap"] == pytest.approx(0.05, rel=1e-9)
    assert m["over_tol"] == 1 and m["worst"][0]["end"] == "end"
    assert m["declared_vertex_tolerance_max"] == pytest.approx(0.1)
    # Before V5 only A1 noticed, and A1 exists for a minority of cases.
    others = {c: r.status for c, r in res.items() if c not in ("V5", "A1")}
    assert others == {c: PASS for c in others}


@pytest.mark.parametrize(
    "gap, declared, expected",
    [
        (1e-3, 2e-3, FAIL),  # declared tolerance covers it: V1 passes, V5 must not
        (1e-3, 1e-7, FAIL),  # honest tolerance: V1 fails too
        (2e-5, 1.0, FAIL),  # just over seam_tol
        (5e-6, 1.0, PASS),  # just under: the verdict depends on the gap alone...
        (5e-6, 1e-7, PASS),  # ...whatever the file declares
    ],
)
def test_v5_depends_on_the_gap_not_on_declared_tolerances(gap, declared, expected):
    s = bad.edge_short_of_vertex(filleted_box(R), gap=gap, declared_tol=declared, length=L)
    r = run_check("V5", context(s))
    assert r.status == expected, r.measured
    assert r.measured["max_gap"] == pytest.approx(gap, rel=1e-6)


def test_vertex_moved_under_cover_of_its_tolerance_fails_v5():
    s = bad.moved_vertex(filleted_box(R), dx=1e-3, declared_tol=1e-2)
    ctx = context(s)
    assert run_check("V1", ctx).status == PASS
    r = run_check("V5", ctx)
    assert r.status == FAIL
    assert r.measured["over_tol"] == 3  # the three edge ends at that vertex
    assert all(g["gap"] == pytest.approx(1e-3) for g in r.measured["worst"])


def test_moved_pole_of_a_degenerate_edge_fails_v5():
    # The first vertex of a sphere is a pole: only a degenerate edge ends there.
    s = bad.moved_vertex(BRepPrimAPI_MakeSphere(5.0).Shape(), dx=1e-3, declared_tol=1e-2)
    r = run_check("V5", context(s))
    assert r.status == FAIL
    assert {g["end"] for g in r.measured["worst"]} >= {"degenerate"}
