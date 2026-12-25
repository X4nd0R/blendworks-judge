"""Full corners: F2 scores the seams between blends where every sharp edge
at a base vertex is requested with one radius and one convexity
(docs/judge-design.md D-33, docs/oracle-review-2.md N1).

Known-bad: corners whose vertex blend is missing (each edge's cylinder just
runs on until it hits the next one). Known-good: the same corners with their
sphere patch, and a corner where two of three edges are requested, whose
crease is correct. All exact by construction, no fillet algorithm.

The known-bad construction stays in tests/. Kernel sessions can read
corpus/visible and the Atlas.
"""

import inspect
import math
from pathlib import Path

import numpy as np
import pytest

from fixtures.builders import (
    BOX,
    as_nurbs,
    box,
    corner_locators,
    fused_cylinders,
    l_bracket,
    l_bracket_locators,
    mitred_corner_box,
    mitred_pyramid_apex,
    rotation,
    rounded_corner_box,
    rounded_pyramid_apex,
    square_pyramid,
    square_pyramid_apex_locators,
    transform_locator,
    transformed,
)
from fixtures.cases import context, fillet_case, groups_case
from judge.brep import BrepModel
from judge.checks import all_checks
from judge.checks import corners as corners_mod
from judge.checks.base import FAIL, NA, PASS, run_check
from judge.checks.corners import BaseCorner, base_corners, corner_of_samples, edge_crease
from judge.checks.fillet_analysis import requested_edges
from judge.geom.integrals import solid_volume
from judge.oracles.analytic import box_corner_volume_removed, spandrel_area
from judge.score.eligibility import scoring_eligibility
from occt_ref import occt_fillet

all_checks()
ROOT = Path(__file__).resolve().parents[1]
CHECKS = ["V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "F6", "F7", "A1"]
R, RP = 4.0, 1.5
L, W, H = BOX
C = corner_locators()
APEX = square_pyramid_apex_locators()


def ctx_for(result, base, r, locs):
    return context(result, case=fillet_case(r, locs, case_class="vertex_blend"), base_shape=base)


def _shapes():
    t = rotation()
    return {
        "bad": {
            "box": lambda: ctx_for(mitred_corner_box(R), box(), R, C),
            "box_rotated": lambda: ctx_for(transformed(mitred_corner_box(R), t), transformed(box(), t), R, [transform_locator(c, t) for c in C]),
            "pyramid": lambda: ctx_for(mitred_pyramid_apex(RP), square_pyramid(), RP, APEX),
        },
        "good": {
            "box": lambda: ctx_for(rounded_corner_box(R), box(), R, C),
            "pyramid": lambda: ctx_for(rounded_pyramid_apex(RP), square_pyramid(), RP, APEX),
            "two_of_three_xy": lambda: ctx_for(mitred_corner_box(R, (0, 1)), box(), R, [C[0], C[1]]),
            "two_of_three_xz": lambda: ctx_for(mitred_corner_box(R, (0, 2)), box(), R, [C[0], C[2]]),
            "two_of_three_yz": lambda: ctx_for(mitred_corner_box(R, (1, 2)), box(), R, [C[1], C[2]]),
        },
    }


SHAPES = _shapes()


@pytest.mark.parametrize("name", list(SHAPES["bad"]))
def test_a_corner_without_its_vertex_blend_fails_f2_in_a_scored_case(name):
    ctx = SHAPES["bad"][name]()
    assert scoring_eligibility(ctx.case, ctx.base, ctx.tol.locator_tol).scored
    res = {c: run_check(c, ctx) for c in CHECKS}
    # F2 alone separates it from a correct result: everything else passes.
    assert {c: r.status for c, r in res.items() if c not in ("F2", "A1")} == {c: PASS for c in CHECKS if c not in ("F2", "A1")}
    assert res["A1"].status == NA
    assert res["F2"].status == FAIL
    creased = res["F2"].measured["creased_at_full_corner"]
    assert len(creased) == len(ctx.case.all_edges)
    assert res["F2"].measured["failed"] == [] and res["F2"].measured["uncovered"] == []


@pytest.mark.parametrize("stored", ["base", "result"])
def test_storing_it_as_nurbs_does_not_hide_it(stored):
    base, result = box(), mitred_corner_box(R)
    ctx = ctx_for(as_nurbs(result), base, R, C) if stored == "result" else ctx_for(result, as_nurbs(base), R, C)
    res = run_check("F2", ctx)
    assert res.status == FAIL and len(res.measured["creased_at_full_corner"]) == 3
    assert res.measured["max_full_corner_angle"] > 1.0


def test_the_crease_is_the_angle_geometry_says():
    # At the box corner's tip all three cylinders meet. There two of the
    # normals are (0, -1, 1) / sqrt 2 and (1, 0, 1) / sqrt 2: 60 degrees. On the
    # faces, where the contact lines meet, the angle is 0. Samples are interior.
    a = run_check("F2", SHAPES["bad"]["box"]()).measured["max_full_corner_angle"]
    assert 0.98 * math.pi / 3 < a < math.pi / 3
    # ...and material is left on compared with the correct corner.
    assert solid_volume(BrepModel(mitred_corner_box(R))) > solid_volume(BrepModel(rounded_corner_box(R))) + 3.9


@pytest.mark.parametrize("name", list(SHAPES["good"]))
def test_correct_corners_pass_everything(name):
    ctx = SHAPES["good"][name]()
    res = {c: run_check(c, ctx) for c in CHECKS}
    assert all(r.status == PASS for c, r in res.items() if c != "A1"), {c: (r.status, r.message) for c, r in res.items()}
    seams = res["F2"].measured["fillet_fillet_seams"]
    if name.startswith("two_of_three"):
        (seam,) = seams  # a 90 degree crease, reported and not scored
        assert not seam["scored"] and seam["max_angle"] == pytest.approx(math.pi / 2, abs=1e-3)
        assert len(seam["corners"]) == 1
    else:
        assert len(seams) == len(ctx.case.all_edges) and all(s["scored"] for s in seams)
        assert res["F2"].measured["max_full_corner_angle"] < 1e-12


def test_two_of_three_fixture_has_the_volume_it_should():
    # Two spandrel prisms, minus the part they share: at depth z below the top
    # both are r - sqrt(r^2 - (r - z)^2) wide, and the integral of that width
    # squared over [0, r] is r^3 (5/3 - pi/2).
    # (1e-9: the crease is an ellipse, and the fixture's boolean approximates
    # its curves on the two cylinders. The sphere-patch corner has no such edge.)
    want = spandrel_area(R, math.pi / 2) * (L + W) - R**3 * (5 / 3 - math.pi / 2)
    got = solid_volume(BrepModel(box())) - solid_volume(BrepModel(mitred_corner_box(R, (0, 1))))
    assert got == pytest.approx(want, rel=1e-9)
    got3 = solid_volume(BrepModel(box())) - solid_volume(BrepModel(rounded_corner_box(R)))
    assert got3 == pytest.approx(box_corner_volume_removed(R, BOX), rel=1e-12)


def test_full_and_partial_corners_in_one_result_are_told_apart():
    """Four top edges and one vertical: one corner is full, the other three
    have a sharp vertical edge left and correct 90 degree creases."""
    top = [
        {"midpoint": [L / 2, 0.0, H], "tangent": [1.0, 0.0, 0.0]},
        {"midpoint": [L / 2, W, H], "tangent": [1.0, 0.0, 0.0]},
        {"midpoint": [0.0, W / 2, H], "tangent": [0.0, 1.0, 0.0]},
        {"midpoint": [L, W / 2, H], "tangent": [0.0, 1.0, 0.0]},
    ]
    locs = [*top, C[2]]
    res = run_check("F2", ctx_for(occt_fillet(box(), R, locs), box(), R, locs))
    assert res.status == PASS
    seams = res.measured["fillet_fillet_seams"]
    assert sum(s["scored"] for s in seams) == 3  # the sphere against its three cylinders
    creases = [s for s in seams if not s["scored"]]
    assert len(creases) == 3 and all(s["max_angle"] == pytest.approx(math.pi / 2, abs=1e-3) for s in creases)


# ---- which corners are full: case and base only --------------------------------------


def corners_of(base_shape, case):
    ctx = context(box(), case=case, base_shape=base_shape)
    return ctx.base, base_corners(ctx.base, requested_edges(ctx), ctx.tol.angle_tol)


def at(base, corners, point):
    (c,) = [c for c in corners.values() if np.allclose(c.point, point)]
    return c


def test_box_corner_is_full_only_with_all_three_edges_of_one_kind():
    tip = (L, 0.0, H)
    c = at(*corners_of(box(), fillet_case(R, C)), tip)
    assert c.full and len(c.sharp) == 3
    # equal radii split across groups are one kind
    assert at(*corners_of(box(), groups_case([(R, C[:1]), (R, C[1:])])), tip).full
    c = at(*corners_of(box(), fillet_case(R, C[:2])), tip)
    assert not c.full and "not requested" in c.reason
    c = at(*corners_of(box(), groups_case([(R, C[:2]), (2.0, C[2:])])), tip)
    assert not c.full and "mixed" in c.reason
    # the far ends of the three edges have two sharp edges each left over
    base, cs = corners_of(box(), fillet_case(R, C))
    assert sum(x.full for x in cs.values()) == 1 and len(cs) == 4


def test_mixed_convexity_is_not_a_full_corner():
    base, cs = corners_of(l_bracket(), groups_case([(2.0, list(l_bracket_locators()))]))
    assert not any(c.full for c in cs.values())


def test_smooth_edges_do_not_count():
    """Where the two fused cylinders' intersection edges meet, the only other
    edges are the cylinders' own seams, which are smooth: the corner is full
    with two requested edges, and not full with one."""
    m = BrepModel(fused_cylinders())
    free = [e for e in m.edges if not e.degenerated and e.analytic is None]
    seams = [e.index for e in m.edges if not e.degenerated and len(m.faces_of_edge(e.index)) == 1]
    assert len(free) == 2 and seams
    assert all(edge_crease(m, i) < 1e-9 for i in seams)
    assert all(edge_crease(m, e.index) > 0.1 for e in free)
    import freeze_review_cases as frz  # tools/, on the path via conftest

    locs = frz._fused_cylinder_locators()
    _, both = corners_of(fused_cylinders(), fillet_case(1.0, locs))
    _, one = corners_of(fused_cylinders(), fillet_case(1.0, locs[:1]))
    assert len(both) == 2 and all(c.full for c in both.values())
    assert one and not any(c.full for c in one.values())


def test_no_function_that_decides_fullness_takes_a_result():
    assert list(inspect.signature(base_corners).parameters) == ["base", "edges", "angle_tol"]
    assert list(inspect.signature(edge_crease).parameters) == ["base", "edge_index"]
    src = inspect.getsource(corners_mod)
    assert ".result" not in src and "Context" not in src


# ---- which corner a seam belongs to ----------------------------------------------------


def _corner_table():
    """Edges 0 = (v0, v1), 1 = (v0, v2), 2 = (v1, v3)."""
    pts = [(0.0, 0.0, 0.0), (10.0, 0.0, 0.0), (0.0, 10.0, 0.0), (10.0, 10.0, 0.0)]
    edges_at = [(0, 1), (0, 2), (1,), (2,)]
    return {v: BaseCorner(v, np.array(pts[v]), edges_at[v], (), v == 0) for v in range(4)}


def _on(*ks):
    return np.array([[k in ks] for k in range(3)])


@pytest.mark.parametrize(
    "a, b, p, want",
    [
        ((0,), (1,), (1.0, 1.0, 0.0), 0),
        ((0,), (1,), (9.9, 0.0, 0.0), 0),  # decided by the edges, not by the nearest vertex
        ((0,), (2,), (0.1, 0.0, 0.0), 1),
        ((0,), (0,), (0.1, 0.0, 0.0), -1),  # one edge's blend, split
        ((1,), (2,), (5.0, 5.0, 0.0), -1),  # edges that share no vertex
        ((0,), (), (0.1, 0.0, 0.0), 0),  # a patch that is no edge's blend: nearest corner of edge 0
        ((0,), (), (9.9, 0.0, 0.0), 1),
        ((0, 1), (0,), (1.0, 0.0, 0.0), 0),  # a ball patch against one of its edges
    ],
)
def test_a_seam_belongs_to_the_vertex_its_two_edges_share(a, b, p, want):
    assert corner_of_samples(_corner_table(), 3, np.array([p]), _on(*a), _on(*b)).tolist() == [want]


def test_the_missing_vertex_blend_is_not_described_where_kernel_sessions_can_read():
    # corpus/visible ships as the case pack; the Atlas' visible text is shared.
    # docs/00, 01, 03 and 04 are the documents the kernel side gets.
    files = [p for d in ("corpus/visible", "atlas") for p in (ROOT / d).rglob("*") if p.suffix in (".json", ".md", ".txt")]
    files += [p for p in (ROOT / "docs").glob("0[0134]_*.md")]
    assert files
    for p in files:
        text = p.read_text().lower()
        assert not any(w in text for w in ("mitre", "miter", "run on into", "rounded wedge")), p
