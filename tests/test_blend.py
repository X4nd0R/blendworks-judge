"""F6: constant-radius tangent blend (oracle review H4, docs/judge-design.md D-32).

Definition under test: the blend is made of circular cross-sections of
radius r, each tangent to both support faces. Two section families satisfy
it: sections normal to the base edge, and the rolling ball (sections normal
to the ball-centre curve). F6 accepts either, but each blend face must fit
one family throughout. They coincide when the angle between the supports is
constant along the edge.

The fixture that separates them is ``twisted_wedge``: its angle varies along
a straight edge and its blend is written down exactly from the edge-normal
definition (no fillet algorithm). F6 must pass it; F1, the rolling-ball
test, must not.
"""

import math

import numpy as np
import pytest

import judge.checks.fillet  # noqa: F401
import judge.checks.validity  # noqa: F401
from fixtures.builders import (
    BOX,
    PARALLEL_MIXED,
    TWISTED,
    arc_radius_box,
    box,
    box_edge_locator,
    corner_locators,
    filleted_box,
    l_bracket,
    l_bracket_locators,
    parallel_mixed_box,
    parallel_mixed_locators,
    rotation,
    rounded_corner_box,
    sliced_cylinder,
    sliced_cylinder_locator,
    tilted_arc_box,
    transform_locator,
    transformed,
    turned_locator,
    turned_part,
    twisted_wedge,
    twisted_wedge_locator,
    wedge_prism,
)
from fixtures.cases import context, fillet_case, groups_case
from judge.checks.base import FAIL, NA, PASS, run_check
from judge.checks.blend_math import ball_centre_near, edge_stations, section_circle
from judge.checks.fillet import EDGE_NORMAL, ROLLING_BALL, blend_face_fit
from judge.checks.fillet_analysis import classify
from occt_ref import occt_fillet

R = 4.0
L, W, H = BOX
FRONT_TOP = box_edge_locator()
RT = 2.0  # twisted wedge radius


def ctx_for(result, r=R, locs=(FRONT_TOP,), base=None, case=None, **kw):
    return context(result, case=case or fillet_case(r, locs, **kw), base_shape=base if base is not None else box())


def f6(result, **kw):
    return run_check("F6", ctx_for(result, **kw))


def twisted_ctx(result):
    return ctx_for(result, r=RT, locs=(twisted_wedge_locator(),), base=twisted_wedge())


# ---- known-good -------------------------------------------------------------------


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
        "concave_ending_on_faces": dict(result=l_bracket(concave_r=2.0), r=2.0, base=l_bracket(), locs=(l_bracket_locators()[0],)),
        "twisted_wedge": dict(result=twisted_wedge(RT), r=RT, base=twisted_wedge(), locs=(twisted_wedge_locator(),)),
    }


GOOD = _good()


@pytest.mark.parametrize("name", list(GOOD))
def test_known_good_passes_f6(name):
    res = f6(**GOOD[name])
    assert res.status == PASS, (res.message, res.measured)
    # Exact geometry: orders of magnitude below radius_tol (1e-5) and angle_tol (1e-4).
    assert res.measured["max_radius_residual"] < 1e-9
    assert res.measured["max_normal_angle"] < 1e-9
    assert res.measured["edges_without_verified_face"] == []


def test_twisted_wedge_is_the_edge_normal_blend_and_not_a_ball_envelope():
    ctx = twisted_ctx(twisted_wedge(RT))
    res = {c: run_check(c, ctx) for c in ["V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "F6"]}
    assert {c: r.status for c, r in res.items() if c != "F1"} == {c: PASS for c in res if c != "F1"}
    # Tangent to both supports to rounding: it is a genuine tangent blend.
    assert res["F2"].measured["max_angle"] < 1e-12
    (face,) = res["F6"].measured["new_faces"]
    assert face["family"] == "edge_normal_section" and face["fit_edge_normal_section"] == face["samples"]
    assert face["fit_rolling_ball"] < 0.01 * face["samples"]  # the ball fits a stray sample or two
    # The rolling-ball test rejects it by three orders of magnitude over tolerance.
    assert res["F1"].status == FAIL
    assert res["F1"].measured["max_residual"] > 1e-2


def test_ball_trapped_in_a_corner_passes_by_the_rolling_ball_family():
    ctx = ctx_for(rounded_corner_box(R), locs=corner_locators(), case_class="vertex_blend")
    res = run_check("F6", ctx)
    assert res.status == PASS
    sphere = [f for f in res.measured["new_faces"] if ctx.result.faces[f["face"]].surface.kind == "sphere"]
    assert len(sphere) == 1 and sphere[0]["fit_rolling_ball"] == sphere[0]["samples"]
    # No single edge's normal section explains a sphere patch: without the
    # rolling-ball family this correct corner would fail.
    e = classify(ctx).edges
    from judge.checks.fillet import _section_residuals

    _, P, N = ctx.result.faces[sphere[0]["face"]].sample(n_min=400)
    for k in range(3):
        pos, _, _ = _section_residuals(ctx.base, e[k], P, N)
        assert np.median(pos) > 1e-2


def test_parallel_mixed_radii_exact_result_passes_f6():
    case = groups_case([(PARALLEL_MIXED["r_top"], [parallel_mixed_locators()[0]]), (PARALLEL_MIXED["r_bottom"], [parallel_mixed_locators()[1]])])
    base = box(PARALLEL_MIXED["L"], PARALLEL_MIXED["W"], PARALLEL_MIXED["H"])
    assert f6(parallel_mixed_box(), base=base, case=case).status == PASS


# ---- known-bad --------------------------------------------------------------------


def _bad():
    pm_case = groups_case([(PARALLEL_MIXED["r_top"], [parallel_mixed_locators()[0]]), (PARALLEL_MIXED["r_bottom"], [parallel_mixed_locators()[1]])])
    pm_base = box(PARALLEL_MIXED["L"], PARALLEL_MIXED["W"], PARALLEL_MIXED["H"])
    return {
        "radius_off_by_0.1_percent": dict(result=arc_radius_box(1.001 * R)),
        "radius_half": dict(result=arc_radius_box(0.5 * R)),
        "arc_not_tangent": dict(result=tilted_arc_box(R, 0.01)),
        "sharp_edge_left": dict(result=box()),
        "chamfer": dict(result=l_bracket(chamfer=2.0), r=2.0, base=l_bracket(), locs=(l_bracket_locators()[0],)),
        "parabola_h1": dict(result=parallel_mixed_box(junk_until=PARALLEL_MIXED["L"] - 1.0), base=pm_base, case=pm_case),
        "twisted_wedge_radius_off_by_0.1_percent": dict(
            result=twisted_wedge(1.001 * RT), r=RT, base=twisted_wedge(), locs=(twisted_wedge_locator(),)
        ),
        "twisted_wedge_radius_half": dict(result=twisted_wedge(0.5 * RT), r=RT, base=twisted_wedge(), locs=(twisted_wedge_locator(),)),
    }


BAD = _bad()


@pytest.mark.parametrize("name", list(BAD))
def test_known_bad_fails_f6(name):
    res = f6(**BAD[name])
    assert res.status == FAIL, res.measured


def test_wrong_radius_residual_is_a_distance_in_mm():
    # An arc of radius r' tangent to both faces of a 90 degree edge: its
    # points are up to (r' - r)(sqrt 2 - 1) from the circle of radius r.
    res = f6(arc_radius_box(1.001 * R))
    (face,) = res.measured["failed"]
    assert face["section_max_radius_residual"] == pytest.approx(0.001 * R * (math.sqrt(2) - 1), rel=0.02)
    assert face["fit_neither"] > 0.9 * face["samples"]


@pytest.mark.parametrize("rel_dr, expected", [(2e-6, PASS), (2e-5, FAIL)])
def test_f6_resolves_radius_errors_at_radius_tol(rel_dr, expected):
    # 4 mm * 2e-6 * 0.41 = 3e-6 mm (under 1e-5); 4 mm * 2e-5 * 0.41 = 3e-5 (over).
    assert f6(arc_radius_box(R * (1 + rel_dr))).status == expected


def test_f6_measures_the_surface_and_leaves_the_seams_to_f2():
    # An arc tangent to the top but meeting the front face at 1e-3 rad is a
    # circle of radius r / cos(1e-3): 2e-6 mm from the ideal surface, well
    # inside radius_tol. What is wrong with it is the kink at the seam, and
    # that is F2's to catch (angle_tol = 1e-4), not F6's.
    ctx = ctx_for(tilted_arc_box(R, 1e-3))
    r6, r2 = run_check("F6", ctx), run_check("F2", ctx)
    assert r6.status == PASS and r6.measured["max_radius_residual"] < 5e-6
    assert r2.status == FAIL and r2.measured["max_angle"] == pytest.approx(1e-3, rel=1e-6)
    # Tilt it by 0.01 rad and the surface itself is 2e-4 mm off: F6 fails too.
    assert f6(tilted_arc_box(R, 0.01)).status == FAIL


def test_f6_is_na_for_infeasible_cases():
    assert f6(box(), outcome="infeasible").status == NA


def test_f1_pass_implies_f6_pass_on_every_known_good_of_f1():
    # F6's acceptance set contains F1's: a face that passes F1's test throughout is a rolling-ball face.
    for name, kw in GOOD.items():
        ctx = ctx_for(**kw)
        if run_check("F1", ctx).status == PASS:
            assert run_check("F6", ctx).status == PASS, name


# ---- one family per face ------------------------------------------------------------


def _twisted_samples():
    """On the twisted wedge base: samples of the exact edge-normal blend
    (from the fixture's face) and samples of the true rolling-ball envelope
    (ball centres on the centre curve, points on the arc between the two
    contacts, normal radial). The two surfaces are different there."""
    ctx = twisted_ctx(twisted_wedge(RT))
    an = classify(ctx)
    (e,) = an.edges
    f1, f2 = ctx.base.faces[e.supports[0]], ctx.base.faces[e.supports[1]]
    _, Ps, Ns = ctx.result.faces[an.new_faces[0].face].sample(n_min=600)
    xs = np.linspace(3.0, TWISTED["L"] - 3.0, 40)
    c, n1, n2, ok = ball_centre_near(f1, f2, e.convexity, RT, np.column_stack([xs, 0 * xs, 0 * xs]))
    assert ok.all()
    Pb, Nb = [], []
    for t in np.linspace(0.1, 0.9, 9):
        u = (1 - t) * n1 + t * n2
        u /= np.linalg.norm(u, axis=1)[:, None]
        Pb.append(c + e.convexity * RT * u)
        Nb.append(u)
    return ctx, an.edges, (Ps, Ns), (np.concatenate(Pb), np.concatenate(Nb))


def test_each_blend_face_must_fit_one_family_throughout():
    ctx, edges, (Ps, Ns), (Pb, Nb) = _twisted_samples()
    tol = ctx.tol
    fit = lambda P, N: blend_face_fit(ctx.base, edges, [0], P, N, tol.radius_tol, tol.angle_tol)  # noqa: E731
    # Each surface alone is a blend of its own family...
    sec, ball = fit(Ps, Ns), fit(Pb, Nb)
    assert sec["family"] == EDGE_NORMAL and sec["fit_edge_normal_section"] == sec["samples"]
    assert ball["family"] == ROLLING_BALL and ball["ball_max_residual"] < 1e-8
    # ...and each fails the other family's test nearly everywhere, so the pair is a real mix.
    assert sec["fit_rolling_ball"] < 0.01 * sec["samples"]
    # A face made of both, every sample correct for *some* family, is not one blend.
    mixed = fit(np.concatenate([Ps, Pb]), np.concatenate([Ns, Nb]))
    assert mixed["family"] is None and mixed["mixed"] is True
    assert mixed["fit_neither"] == 0
    assert mixed["fit_rolling_ball"] >= len(Pb) and mixed["fit_edge_normal_section"] >= len(Ps)
    assert mixed["fit_edge_normal_section"] < mixed["samples"] and mixed["fit_rolling_ball"] < mixed["samples"]


def test_envelope_samples_do_not_fit_the_edge_normal_sections():
    # The other half of "the pair is a real mix": on this base the true ball
    # envelope is not an edge-normal blend, by about 1e-2 mm.
    from judge.checks.fillet import _section_residuals

    ctx, edges, _, (Pb, Nb) = _twisted_samples()
    pos, _, ok = _section_residuals(ctx.base, edges[0], Pb, Nb)
    assert ok.all() and np.median(pos) > 1e-4 and pos.max() > 1e-3
    assert np.mean(pos <= ctx.tol.radius_tol) < 0.05


def test_f6_reports_the_family_of_every_face_and_faces_may_differ_in_family():
    res = f6(**GOOD["twisted_wedge"])
    assert [f["family"] for f in res.measured["new_faces"]] == [EDGE_NORMAL]
    res = f6(**GOOD["corner_3_edges"])
    assert [f["family"] for f in res.measured["new_faces"]] == [ROLLING_BALL] * 4
    assert all(f["fit_edge_normal_section"] is None for f in res.measured["new_faces"])  # not measured, not zero
    bad = f6(arc_radius_box(1.001 * R))
    assert bad.measured["failed"][0]["family"] is None and bad.measured["failed"][0]["mixed"] is False


# ---- what stock OCCT does (recorded, never tuned to) -------------------------------


def test_stock_occt_on_a_varying_angle_edge_is_edge_normal_not_rolling_ball():
    # Orders of magnitude only: this records which family stock OCCT builds,
    # without pinning pass/fail at today's tolerances.
    base, loc = sliced_cylinder(), sliced_cylinder_locator()
    ctx = ctx_for(occt_fillet(base, 2.0, [loc]), r=2.0, locs=(loc,), base=base)
    f1, f6_ = run_check("F1", ctx), run_check("F6", ctx)
    assert f1.status == FAIL and f1.measured["max_residual"] > 1e-3
    (face,) = [f for f in f6_.measured["new_faces"]]
    assert face["fit_rolling_ball"] < 0.05 * face["samples"]
    assert face["section_max_radius_residual"] < 1e-4 and face["section_max_normal_angle"] < 1e-4
    assert face["fit_neither"] < 0.05 * face["samples"]  # it is the edge-normal family, to OCCT's accuracy


# ---- the section solver ------------------------------------------------------------


def _edge(ctx):
    (e,) = classify(ctx).edges
    return e, ctx.base.faces[e.supports[0]], ctx.base.faces[e.supports[1]], ctx.base.edges[e.base_edge]


def test_edge_on_the_natural_boundary_of_a_patch_can_be_analysed():
    # The twisted face's patch ends exactly at the sharp edge. Stepping off
    # the edge away from the face leaves the surface; that must read as
    # "outside", or the analysis can't tell convex from concave.
    e, f1, f2, _ = _edge(twisted_ctx(twisted_wedge(RT)))
    assert e.convexity == 1
    assert {f1.surface.kind == "plane", f2.surface.kind == "plane"} == {True, False}
    h0, h1 = TWISTED["h0"], TWISTED["h1"]
    assert 2 * math.atan(h0) < e.alpha_min < e.alpha_max < 2 * math.atan(h1)


def test_section_circle_matches_the_closed_form_on_the_twisted_wedge():
    e, f1, f2, _ = _edge(twisted_ctx(twisted_wedge(RT)))
    xs = np.linspace(0.5, TWISTED["L"] - 0.5, 30)
    E = np.column_stack([xs, 0 * xs, 0 * xs])
    T = np.tile([1.0, 0.0, 0.0], (len(xs), 1))
    C, x1, x2, m1, m2, ok = section_circle(f1, f2, e.convexity, RT, E, T)
    assert ok.all()
    h = TWISTED["h0"] + (TWISTED["h1"] - TWISTED["h0"]) * xs / TWISTED["L"]
    assert np.abs(C - np.column_stack([xs, RT / h, RT + 0 * xs])).max() < 1e-9  # centre (r / h, r)
    # Both tangency points are in the section plane and r from the centre.
    for x in (x1, x2):
        assert np.abs(x[:, 0] - xs).max() < 1e-9
        assert np.abs(np.linalg.norm(x - C, axis=1) - RT).max() < 1e-9
    # And the rolling ball's centre curve is somewhere else: the two definitions differ here.
    c, _, _, okb = ball_centre_near(f1, f2, e.convexity, RT, E)
    assert okb.all() and np.linalg.norm(c - C, axis=1).min() > 1e-3


def test_section_circle_on_plane_and_cylinder():
    # Turned part, concave junction of the plate's top and the boss: in every
    # meridian plane the section centre is r out from the boss and r above the plate.
    ctx = ctx_for(turned_part(concave_r=2.0), r=2.0, locs=(turned_locator("junction"),), base=turned_part())
    e, f1, f2, be = _edge(ctx)
    assert e.convexity == -1
    phi = np.linspace(0.1, 6.0, 12)
    P = np.column_stack([20 * np.cos(phi), 20 * np.sin(phi), 0 * phi + 3.0])
    E, T, ok = edge_stations(be, f1, f2, P)
    assert ok.all()
    C, *_, conv = section_circle(f1, f2, -1, 2.0, E, T)
    assert conv.all()
    rho = np.hypot(C[:, 0], C[:, 1])
    assert np.ptp(rho) < 1e-12 and np.ptp(C[:, 2]) < 1e-12
    assert np.allclose(np.arctan2(C[:, 1], C[:, 0]) % (2 * np.pi), phi)
    assert np.allclose(np.linalg.norm(E - C, axis=1), 2.0 * math.sqrt(2))  # centre is r*sqrt(2) from the edge


def test_stations_are_square_to_the_edge_whatever_curve_it_is():
    ctx = ctx_for(filleted_box(R))
    _, f1, f2, be = _edge(ctx)
    P = np.array([[-5.0, 1.0, H - 1.0], [L + 5.0, 2.0, H - 2.0], [L / 2, 1.0, H]])
    E, T, ok = edge_stations(be, f1, f2, P)
    assert ok.all() and np.allclose(E[:, 0], P[:, 0]) and np.allclose(np.abs(T[:, 0]), 1.0)
    # The twisted wedge's sharp edge is stored as a Bezier curve after sewing
    # only if the sewing kept that copy; either way interior points have stations.
    _, f1, f2, be = _edge(twisted_ctx(twisted_wedge(RT)))
    E, T, ok = edge_stations(be, f1, f2, np.array([[10.0, 1.0, 1.0]]))
    assert ok.all() and np.allclose(E, [[10.0, 0.0, 0.0]], atol=1e-9)
    base, loc = sliced_cylinder(), sliced_cylinder_locator()
    ctx = ctx_for(base, r=2.0, locs=(loc,), base=base)
    _, f1, f2, be = _edge(ctx)
    assert be.analytic is None  # an ellipse: no closed form here, handled by the general path
    E, T, ok = edge_stations(be, f1, f2, np.array(loc["midpoint"])[None] + 0.3 * np.cross(loc["tangent"], [0.0, 0.0, 1.0]))
    assert ok.all() and np.allclose(E, [loc["midpoint"]], atol=1e-9)
