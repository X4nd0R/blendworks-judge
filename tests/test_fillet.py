"""F1-F5: known-good fixtures pass, known-bad fixtures fail.

Known-good results are built by construction (exact tangent arcs, or a
Minkowski-style union for the corner), never by OCCT's fillet. Stock OCCT
fillets are run separately as "should pass, else it's a finding".

Each bad fixture is aimed at one check; where possible we also assert the
*other* F-checks pass, which shows the checks measure different things.
"""

import math

import numpy as np
import pytest

import judge.checks.fillet  # noqa: F401  (registers F1-F5)
from fixtures.bad import dropped_pcurve_surface, is_cylindrical, slid_face_surface
from fixtures.builders import (
    BOX,
    PARALLEL_MIXED,
    parallel_mixed_box,
    parallel_mixed_locators,
    arc_radius_box,
    box,
    box_edge_locator,
    corner_locators,
    filleted_box,
    rotation,
    rounded_corner_box,
    tilted_arc_box,
    wedge_prism,
    transform_locator,
    transformed,
    turned_locator,
    turned_part,
)
from fixtures.cases import context, fillet_case, groups_case
from judge.brep import BrepModel, MalformedShapeError
from judge.checks.base import ERROR, FAIL, NA, PASS, run_check
from judge.checks.fillet_analysis import classify
from judge.score.eligibility import DIAGNOSTIC, SCORED, scoring_eligibility
from occt_ref import occt_fillet, occt_fillet_groups

F = ["F1", "F2", "F3", "F4", "F5"]
R = 4.0
L, W, H = BOX
FRONT_TOP = box_edge_locator()
BACK_TOP = {"midpoint": [L / 2, W, H], "tangent": [1.0, 0.0, 0.0]}


def run(result, r=R, locs=(FRONT_TOP,), base=None, **kw):
    ctx = context(result, case=fillet_case(r, locs, **kw), base_shape=base if base is not None else box())
    return {c: run_check(c, ctx) for c in F}


def statuses(res):
    return [res[c].status for c in F]


# ---- known-good --------------------------------------------------------------


def _good():
    t = rotation()
    return {
        "box_edge": dict(result=filleted_box(R)),
        "box_edge_rotated": dict(
            result=transformed(filleted_box(R), t), base=transformed(box(), t), locs=(transform_locator(FRONT_TOP, t),)
        ),
        "concave_circle": dict(result=turned_part(concave_r=2.0), r=2.0, base=turned_part(), locs=(turned_locator("junction"),)),
        "convex_circle": dict(result=turned_part(convex_r=1.5), r=1.5, base=turned_part(), locs=(turned_locator("top"),)),
        "corner_3_edges": dict(result=rounded_corner_box(R), locs=corner_locators(), case_class="vertex_blend"),
        "wedge_60": dict(result=wedge_prism(math.pi / 3, R), base=wedge_prism(math.pi / 3)),
        "wedge_120": dict(result=wedge_prism(2 * math.pi / 3, R), base=wedge_prism(2 * math.pi / 3)),
    }


GOOD = _good()


@pytest.mark.parametrize("name", list(GOOD))
def test_known_good_passes_all_f_checks(name):
    res = run(**GOOD[name])
    assert statuses(res) == [PASS] * 5, {c: (r.status, r.message) for c, r in res.items()}
    # Constructed geometry is exact: residuals are at rounding level, far
    # below the tolerances.
    assert res["F1"].measured["max_residual"] < 1e-12
    assert res["F2"].measured["max_angle"] < 1e-12
    assert res["F3"].measured["max_gap"] < 1e-12


def test_analysis_reads_convexity_and_wedge_from_the_base():
    ctx = context(filleted_box(R), case=fillet_case(R, (FRONT_TOP,)))
    (e,) = classify(ctx).edges
    assert e.convexity == 1 and np.allclose(e.alphas, math.pi / 2)
    assert e.contact_distance == pytest.approx(R)
    assert np.allclose(e.gaps, R * (math.sqrt(2) - 1))
    ctx = context(turned_part(concave_r=2.0), case=fillet_case(2.0, (turned_locator("junction"),)), base_shape=turned_part())
    (e,) = classify(ctx).edges
    assert e.convexity == -1 and np.allclose(e.alphas, math.pi / 2)
    ctx = context(wedge_prism(math.pi / 3, R), case=fillet_case(R, (FRONT_TOP,)), base_shape=wedge_prism(math.pi / 3))
    (e,) = classify(ctx).edges
    assert e.convexity == 1 and np.allclose(e.alphas, math.pi / 3)
    assert e.contact_distance == pytest.approx(R / math.tan(math.pi / 6))


# ---- stock OCCT: should pass, else it's a finding (atlas/) ---------------------


OCCT_CASES = {
    "box_edge": dict(base=box(), r=R, locs=(FRONT_TOP,)),
    "concave_circle": dict(base=turned_part(), r=2.0, locs=(turned_locator("junction"),)),
    "convex_circle": dict(base=turned_part(), r=1.5, locs=(turned_locator("top"),)),
    "corner_3_edges": dict(base=box(), r=R, locs=corner_locators(), case_class="vertex_blend"),
    "two_edges_mitre": dict(base=box(), r=R, locs=corner_locators()[:2], case_class="vertex_blend"),
    "wedge_60": dict(base=wedge_prism(math.pi / 3), r=R, locs=(FRONT_TOP,)),
    "wedge_120": dict(base=wedge_prism(2 * math.pi / 3), r=R, locs=(FRONT_TOP,)),
}


@pytest.mark.parametrize("name", list(OCCT_CASES))
def test_stock_occt_fillet_passes(name):
    kw = OCCT_CASES[name]
    res = run(occt_fillet(kw["base"], kw["r"], kw["locs"]), **kw)
    assert statuses(res) == [PASS] * 5, {c: (r.status, r.message) for c, r in res.items()}


# ---- F1 ------------------------------------------------------------------------


def test_f1_wrong_radius_fails_only_f1():
    res = run(arc_radius_box(1.001 * R))
    assert statuses(res) == [FAIL, PASS, PASS, PASS, PASS]
    # worst residual sits at the arc ends; interior samples get within ~2%
    assert res["F1"].measured["max_residual"] == pytest.approx(0.001 * R, rel=0.03)


@pytest.mark.parametrize("dr, expected", [(2e-5, FAIL), (5e-6, PASS)])
def test_f1_resolves_radius_errors_at_radius_tol(dr, expected):
    """An arc of radius R + dr checked against R has residual dr * (1 - n_z),
    worst (= dr) at the end on the front face, so F1 flips near radius_tol."""
    res = run(arc_radius_box(R + dr))
    assert res["F1"].status == expected
    assert res["F1"].measured["max_residual"] == pytest.approx(dr, rel=0.03)


def test_f1_wrong_edge_filleted():
    res = run(filleted_box(R), locs=(BACK_TOP,))
    assert res["F1"].status == FAIL
    assert res["F1"].measured["failed"][0]["reason"] == "new face near no requested edge"
    assert res["F1"].measured["edges_without_verified_face"] == [0]
    assert res["F4"].status == FAIL and res["F5"].status == FAIL


# ---- F2 ------------------------------------------------------------------------


def test_f2_non_tangent_arc_fails():
    res = run(tilted_arc_box(R, 0.3))
    assert res["F2"].status == FAIL
    assert res["F2"].measured["max_angle"] == pytest.approx(0.3, rel=1e-9)
    assert res["F1"].status == FAIL  # wrong arc, so the ball test fails too


@pytest.mark.parametrize("theta, expected", [(2e-4, FAIL), (5e-5, PASS)])
def test_f2_resolves_kinks_at_angle_tol(theta, expected):
    res = run(tilted_arc_box(R, theta))
    assert res["F2"].status == expected
    assert res["F2"].measured["max_angle"] == pytest.approx(theta, rel=1e-6)


def test_f2_chamfer_fails():
    res = run(filleted_box(R, corner=[("line", (R, H), (0.0, H - R))]))
    assert res["F1"].status == FAIL and res["F2"].status == FAIL
    assert res["F2"].measured["max_angle"] == pytest.approx(math.pi / 4)


def test_f2_ignores_fillet_end_caps_and_reports_fillet_fillet_seams():
    """A two-edge corner without the third edge: the two fillets meet in a
    mitre at 90 degrees. That's correct geometry: the third edge is still
    sharp, so the corner isn't full and the seam is reported, not scored
    (D-33); fillet-to-end-cap seams aren't contacts."""
    res = run(occt_fillet(box(), R, corner_locators()[:2]), locs=corner_locators()[:2], case_class="vertex_blend")
    assert res["F2"].status == PASS
    ff = res["F2"].measured["fillet_fillet_seams"]
    assert ff and max(s["max_angle"] for s in ff) == pytest.approx(math.pi / 2, abs=1e-3)


# ---- F3 ------------------------------------------------------------------------


def test_f3_slid_surface_fails_only_f3():
    """Same point set, shifted boundary: F1/F2/F5 can't see it, F3 does."""
    res = run(slid_face_surface(filleted_box(R), is_cylindrical, (1e-3, 0, 0)))
    assert statuses(res) == [PASS, PASS, FAIL, PASS, PASS]
    assert res["F3"].measured["max_gap"] == pytest.approx(1e-3, rel=1e-6)


@pytest.mark.parametrize("d, expected", [(2e-5, FAIL), (5e-6, PASS)])
def test_f3_resolves_gaps_at_seam_tol(d, expected):
    res = run(slid_face_surface(filleted_box(R), is_cylindrical, (d, 0, 0)))
    assert res["F3"].status == expected
    assert res["F3"].measured["max_gap"] == pytest.approx(d, rel=1e-6)


def test_missing_pcurve_is_an_error_not_a_crash():
    with pytest.raises(MalformedShapeError):
        BrepModel(dropped_pcurve_surface(filleted_box(R), is_cylindrical))


# ---- F4 ------------------------------------------------------------------------


def test_f4_unfilleted_result_fails():
    res = run(box())
    assert res["F4"].status == FAIL
    (hit,) = res["F4"].measured["locator_still_resolves"]
    assert hit["edge"] == 0 and len(hit["result_edges"]) == 1
    assert res["F4"].measured["too_close"][0]["min_distance"] == 0.0
    assert res["F1"].status == FAIL  # no fillet face covers the edge


def test_f4_token_fillet_fails():
    """A 1e-3 fillet where 4 was asked: the edge is technically rounded but
    effectively still sharp."""
    res = run(filleted_box(1e-3))
    assert res["F4"].status == FAIL
    assert res["F4"].measured["locator_still_resolves"] == []  # the locator alone would miss it
    assert res["F4"].measured["too_close"][0]["min_ratio_to_gap"] < 1e-3


# ---- F5 ------------------------------------------------------------------------


def test_f5_moved_far_face_fails_only_f5():
    res = run(filleted_box(R, z0=1e-4))
    assert statuses(res) == [PASS, PASS, PASS, PASS, FAIL]
    assert res["F5"].measured["far_base_max_distance"] == pytest.approx(1e-4, rel=1e-6)
    assert res["F5"].measured["kept_faces_max_distance"] == pytest.approx(1e-4, rel=1e-6)


@pytest.mark.parametrize("dz, expected", [(2e-5, FAIL), (5e-6, PASS)])
def test_f5_resolves_moves_at_meta_tol(dz, expected):
    assert run(filleted_box(R, z0=dz))["F5"].status == expected


# ---- applicability -------------------------------------------------------------


def test_f_checks_are_na_for_infeasible_cases():
    res = run(box(), outcome="infeasible")
    assert statuses(res) == [NA] * 5


CASE_DEPENDENT = ["F1", "F2", "F4", "F5"]  # F3 only looks at the result


def test_same_edge_in_two_radius_groups_is_an_error():
    """D-05: ops are radius groups of one fillet, so naming an edge twice is
    contradictory."""
    res = run(filleted_box(R), n_ops=2)
    assert [res[c].status for c in CASE_DEPENDENT] == [ERROR] * 4
    assert "same edge" in res["F1"].message
    assert res["F3"].status == PASS


# ---- radius groups (D-05) -------------------------------------------------------


def run_groups(result, groups, base=None):
    ctx = context(result, case=groups_case(groups), base_shape=base if base is not None else box())
    return {c: run_check(c, ctx) for c in F}


def test_equal_radius_split_across_groups_is_the_same_fillet():
    locs = corner_locators()
    res = run_groups(rounded_corner_box(R), [(R, locs[:2]), (R, locs[2:])])
    assert statuses(res) == [PASS] * 5, {c: (r.status, r.message) for c, r in res.items()}


@pytest.mark.parametrize("radii", [(4.0, 3.0, 2.0), (4.0, 4.0, 2.0)])
def test_stock_occt_mixed_radius_corner(radii):
    """The corner patch where edges of different radii meet isn't a
    constant-radius blend of any of them, so F1 fails it: the checks have no
    leniency (review H1). Whether that counts is eligibility's call, made
    from the case and the base: these cases are diagnostic (D-18).
    Everything else about the stock result should pass, else a finding."""
    locs = corner_locators()
    groups = {}
    for r, l in zip(radii, locs):
        groups.setdefault(r, []).append(l)
    groups = list(groups.items())
    res = run_groups(occt_fillet_groups(box(), groups), groups)
    assert statuses(res) == [FAIL, PASS, PASS, PASS, PASS], {c: (r.status, r.message) for c, r in res.items()}
    (patch,) = res["F1"].measured["failed"]
    assert patch["near_mixed_kinds"]
    assert res["F1"].measured["edges_without_verified_face"] == []
    assert scoring_eligibility(groups_case(groups), BrepModel(box()), 1e-4).status == DIAGNOSTIC


def test_wrong_radius_in_one_group_fails_f1():
    """The result rounds all three edges at 4; the case asked for 3 on the
    vertical edge. Its face fails, and the vertical edge has no verified
    face."""
    locs = corner_locators()
    res = run_groups(rounded_corner_box(R), [(R, locs[:2]), (3.0, locs[2:])])
    assert res["F1"].status == FAIL
    assert res["F1"].measured["failed"]
    assert res["F1"].measured["edges_without_verified_face"] == [2]


# ---- review H1: no leniency inside the check ------------------------------------

PM_GROUPS = [(PARALLEL_MIXED["r_top"], parallel_mixed_locators()[:1]), (PARALLEL_MIXED["r_bottom"], parallel_mixed_locators()[1:])]
PM_BASE = dict(base=box(PARALLEL_MIXED["L"], PARALLEL_MIXED["W"], PARALLEL_MIXED["H"]))


def test_parallel_mixed_radii_exact_result_passes_and_is_scored():
    """Two parallel edges of different radii that share no vertex: nothing
    about a correct result needs leniency, so the case counts."""
    res = run_groups(parallel_mixed_box(), PM_GROUPS, **PM_BASE)
    assert statuses(res) == [PASS] * 5, {c: (r.status, r.message) for c, r in res.items()}
    assert scoring_eligibility(groups_case(PM_GROUPS), BrepModel(PM_BASE["base"]), 1e-4).status == SCORED


def test_h1_parabolic_blend_in_a_scored_mixed_radius_case_fails_f1():
    """Known-bad (review H1). 39 of the top edge's 40 mm carry a parabola
    instead of the arc, 0.18 mm off. The last millimetre is exact, so every
    edge has a verified face; the parabola is tangent, so F2 is happy; F4
    and F5 have nothing to say about a new face. Only the rolling-ball test
    sees it, and it must not be excused because the junk faces also sit near
    an edge of another radius."""
    res = run_groups(parallel_mixed_box(junk_until=39.0), PM_GROUPS, **PM_BASE)
    assert res["F1"].status == FAIL
    m = res["F1"].measured
    assert len(m["failed"]) == 2 and all(f["near_mixed_kinds"] for f in m["failed"])
    assert m["edges_without_verified_face"] == []  # coverage alone would have passed it
    assert m["max_residual"] > 0.1
    assert [res[c].status for c in ("F2", "F3", "F4", "F5")] == [PASS] * 4  # nothing else catches it
    assert "unverified_mixed" not in m


def test_f_checks_error_when_locator_does_not_resolve_on_base():
    res = run(filleted_box(R), locs=({"midpoint": [L / 2, 1.0, H], "tangent": [1.0, 0.0, 0.0]},))
    assert [res[c].status for c in CASE_DEPENDENT] == [ERROR] * 4
    assert "LocatorError" in res["F1"].message
