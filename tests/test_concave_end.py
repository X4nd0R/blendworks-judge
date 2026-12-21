"""Concave fillets that end on a face (oracle review H2).

A concave fillet adds material. Where it runs out through a face, that face
correctly grows by the fillet's cross-section, so the "kept faces stay
inside their base face" half of F5 has to allow exactly that region and
nothing more. Known-good shapes here are exact by construction (a tangent
arc in an extruded profile); no fillet algorithm is involved.
"""

import math

import numpy as np
import pytest

import judge.checks.analytic  # noqa: F401
import judge.checks.fillet  # noqa: F401
import judge.checks.validity  # noqa: F401
from fixtures.builders import LBRACKET, cut_by_plane, l_bracket, l_bracket_locators
from fixtures.cases import context, fillet_case
from judge.cases import Case
from judge.checks.base import FAIL, PASS, run_check
from judge.checks.blend_math import ball_centre_near, in_blend_gap
from judge.checks.fillet_analysis import classify
from judge.oracles.analytic import straight_edge_volume
from occt_ref import occt_fillet

R = 2.0
T, LEN = LBRACKET["T"], LBRACKET["L"]
INNER = l_bracket_locators()[0]
ALL = ["V1", "V2", "V3", "V4", "F1", "F2", "F3", "F4", "F5", "A1"]
F = ["F1", "F2", "F3", "F4", "F5"]


def _case(r=R, loc=INNER, volume=None):
    obj = fillet_case(r, [loc]).to_json()
    if volume is not None:
        obj["expect"]["analytic"] = {"volume_removed": volume}
    return Case.parse(obj)


def _run(result, ids=F, base=None, case=None):
    ctx = context(result, case=case or _case(), base_shape=base if base is not None else l_bracket())
    return {c: run_check(c, ctx) for c in ids}


# ---- known-good ----------------------------------------------------------------


def test_exact_concave_fillet_ending_on_both_end_faces_passes_everything():
    # The fillet fills the corner: volume_removed is minus the spandrel prism.
    case = _case(volume=-straight_edge_volume(R, math.pi / 2, LEN))
    res = _run(l_bracket(concave_r=R), ids=ALL, case=case)
    assert {c: r.status for c, r in res.items()} == {c: PASS for c in ALL}
    m = res["F5"].measured
    assert m["kept_faces_outside_base"] == []
    assert m["kept_points_in_concave_fillet_material"] > 0  # the end caps did grow


def test_exact_concave_fillet_ending_on_an_oblique_face_passes():
    # Same bracket with one end sawn off at an angle: the fillet's end is not
    # a normal section of the edge, and the edge is shorter than the bar.
    point, normal = (LEN - 6.0, 0.0, 0.0), (1.0, 0.35, 0.5)
    base, good = cut_by_plane(l_bracket(), point, normal), cut_by_plane(l_bracket(concave_r=R), point, normal)
    x_end = point[0] - (normal[1] * T + normal[2] * T) / normal[0]
    case = _case(loc={"midpoint": [x_end / 2, T, T], "tangent": [1.0, 0.0, 0.0]})
    res = _run(good, ids=["V1", "V2", "V3", "V4", *F], base=base, case=case)
    assert all(r.status == PASS for r in res.values()), {c: r.status for c, r in res.items()}
    assert res["F5"].measured["kept_points_in_concave_fillet_material"] > 0


def test_stock_occt_concave_fillet_ending_on_a_face_passes():
    res = _run(occt_fillet(l_bracket(), R, [INNER]))
    assert [res[c].status for c in F] == [PASS] * 5


# ---- known-bad: the allowance is the ideal spandrel, nothing wider ---------------


@pytest.mark.parametrize(
    "make",
    [lambda: l_bracket(concave_r=3.0), lambda: l_bracket(chamfer=R)],
    ids=["radius_3_where_2_was_asked", "chamfer_between_the_contact_lines"],
)
def test_too_much_added_material_still_fails_f5(make):
    res = _run(make())
    assert res["F5"].status == FAIL
    bad = res["F5"].measured["kept_faces_outside_base"]
    assert len(bad) == 2  # both end caps
    assert all(b["max_distance"] > 0.1 for b in bad)
    assert res["F1"].status == FAIL


def test_material_added_at_a_convex_edge_gets_no_allowance():
    # Ask for the *convex* end-face edge and hand back the concave fillet:
    # the end caps grow near a requested edge, but not one that adds material.
    convex = l_bracket_locators()[1]
    res = _run(l_bracket(concave_r=R), case=_case(loc=convex))
    assert res["F5"].status == FAIL
    assert res["F5"].measured["kept_points_in_concave_fillet_material"] == 0


# ---- the region itself -----------------------------------------------------------


def _inner_edge():
    ctx = context(l_bracket(concave_r=R), case=_case(), base_shape=l_bracket())
    e = classify(ctx).edges[0]
    return e, ctx.base.faces[e.supports[0]], ctx.base.faces[e.supports[1]]


def test_ball_centre_curve_of_two_planes_is_found_exactly():
    e, f1, f2 = _inner_edge()
    assert e.convexity == -1
    Q = np.array([[3.0, T + 0.3, T + 0.2], [17.0, T + 5.0, T - 4.0], [-2.0, 0.0, 30.0]])
    c, n1, n2, ok = ball_centre_near(f1, f2, -1, R, Q)
    assert ok.all()
    assert np.allclose(c, np.column_stack([Q[:, 0], [T + R] * 3, [T + R] * 3]), atol=1e-12)
    assert abs(np.einsum("ij,ij->i", n1, n2)).max() < 1e-12


def test_blend_gap_membership():
    e, f1, f2 = _inner_edge()
    k = R * (1 - math.sqrt(0.5))  # distance from the corner to the arc, per axis
    Q = np.array(
        [
            [5.0, T + 0.3, T + 0.3],  # between the corner and the arc
            [5.0, T + 0.01, T + 1.5],  # hugging one support, still outside the ball
            [5.0, T + k - 1e-3, T + k - 1e-3],  # just short of the arc
            [5.0, T + k + 1e-3, T + k + 1e-3],  # just past the arc: inside the ball
            [5.0, T + 1.5, T + 1.5],  # well inside the ball
            [5.0, T - 0.1, T + 0.1],  # inside the solid
            [5.0, T + 0.01, T + 2.5],  # along a support, past the contact line
        ]
    )
    got = in_blend_gap(f1, f2, -1, R, Q, tol=1e-5)
    assert got.tolist() == [True, True, True, False, False, False, False]
