"""V1-V4: each with known-good fixtures that pass and known-bad that fail."""

import pytest
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.TopoDS import TopoDS

from fixtures import bad
from fixtures.builders import box, box_edge_locator, box_with_hole, cylinder_on_plate, filleted_box, rotation, transformed
from fixtures.cases import context, single_edge_case
from judge.brep import BrepModel
from judge.cases import EdgeLocator, locate_edge
from judge.checks.base import ERROR, FAIL, PASS, run_check
import judge.checks.validity  # noqa: F401  (registers V1-V4)

GOOD = {
    "box": box,
    "filleted_box": lambda: filleted_box(4.0),
    "filleted_box_rotated": lambda: transformed(filleted_box(4.0), rotation()),
    "cylinder_on_plate": cylinder_on_plate,
}


@pytest.mark.parametrize("cid", ["V1", "V2", "V3", "V4"])
@pytest.mark.parametrize("name", GOOD)
def test_known_good_passes(cid, name):
    r = run_check(cid, context(GOOD[name]()))
    assert r.status == PASS, (r.message, r.measured)


BAD = [
    ("V1", "moved_vertex", lambda: bad.moved_vertex(filleted_box(4.0)), {}),
    ("V2", "open_box", bad.open_box, {}),
    ("V2", "misoriented_box", bad.misoriented_box, {}),
    ("V3", "box_with_hole", box_with_hole, {}),
    ("V4", "two_boxes", bad.two_boxes, {}),
    ("V4", "inside_out", bad.inside_out_box, {}),
]


@pytest.mark.parametrize("cid,name,build,expect", BAD, ids=[f"{c}-{n}" for c, n, _, _ in BAD])
def test_known_bad_fails(cid, name, build, expect):
    r = run_check(cid, context(build(), case=single_edge_case(**expect)))
    assert r.status == FAIL, (r.message, r.measured)


def test_moved_vertex_fails_only_v1():
    ctx = context(bad.moved_vertex(filleted_box(4.0)))
    assert [run_check(c, ctx).status for c in ("V1", "V2", "V3", "V4")] == [FAIL, PASS, PASS, PASS]


def test_v2_counts():
    r = run_check("V2", context(bad.open_box()))
    assert r.measured["free_edges"] == 4
    r = run_check("V2", context(bad.misoriented_box()))
    assert r.measured["misoriented_edges"] == 4


def test_v3_uses_case_genus_when_given():
    assert run_check("V3", context(box_with_hole(), case=single_edge_case(genus=1))).status == PASS
    assert run_check("V3", context(box(), case=single_edge_case(genus=1))).status == FAIL
    assert run_check("V3", context(box_with_hole(), base_shape=box_with_hole())).status == PASS


def test_v4_accepts_declared_solid_count():
    assert run_check("V4", context(bad.two_boxes(), case=single_edge_case(solids=2))).status == PASS


def test_crash_is_error_not_pass():
    ctx = context(box())
    ctx.result = None
    assert run_check("V2", ctx).status == ERROR


def test_stock_occt_single_edge_fillet_is_valid():
    """Not a fixture of the check: if this ever fails it's a finding about
    stock OCCT (record it in the Failure Atlas), not a reason to loosen V1-V4."""
    b = box()
    mb = BrepModel(b)
    e = locate_edge(mb, EdgeLocator.parse(box_edge_locator(), "loc"), 1e-4)
    mk = BRepFilletAPI_MakeFillet(b)
    mk.Add(4.0, TopoDS.Edge(mb.edges[e.edge_index].shape))
    mk.Build()
    ctx = context(mk.Shape())
    assert [run_check(c, ctx).status for c in ("V1", "V2", "V3", "V4")] == [PASS] * 4
