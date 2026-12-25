"""F7: no creases inside a blend face (docs/judge-design.md D-36)."""

import inspect
import math
from functools import cache
from pathlib import Path

import numpy as np
import pytest
from OCP.BRep import BRep_Tool
from OCP.Geom import Geom_BezierCurve, Geom_BSplineSurface, Geom_SurfaceOfLinearExtrusion
from OCP.collections import Array1_gp_Pnt
from OCP.gp import gp_Dir, gp_Pnt, gp_Vec
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder

from fixtures.builders import as_nurbs, as_open_nurbs, filleted_box, corner_locators, rounded_corner_box, turned_locator, turned_part, twisted_wedge, twisted_wedge_locator
from fixtures.cases import context, fillet_case
from fixtures.one_face import (
    bent_top_band_face,
    bent_top_base,
    bent_top_locators,
    mitred_corner_one_face,
    rounded_corner_one_face,
)
from judge.brep import BrepModel
from judge.checks import SPEC_IDS, all_checks
from judge.checks.base import run_check
from judge.checks.blend_math import blend_turning_rate
from judge.checks.creases import closing_seams, face_creases, turning_limit
from judge.checks.fillet import _samples_in_every_piece, blend_face_fit
from judge.checks.fillet_analysis import classify, requested_edges
from judge.geom.bspline import BSplineSurface
from judge.score.roles import SCORED_CHECKS
from judge.tolerances import load_tolerances

all_checks()
TOL = load_tolerances()
ROOT = Path(__file__).resolve().parents[1]
R = 4.0


def corner(shape, r=R):
    return context(shape, case=fillet_case(r, corner_locators(), case_class="vertex_blend"))


@cache
def hidden_creases(band):
    return corner(mitred_corner_one_face(R, band))


@cache
def one_face_corner():
    return corner(rounded_corner_one_face(R))


def turned(shape, r, which="junction", **base):
    return context(shape, case=fillet_case(r, [turned_locator(which)]), base_shape=turned_part(**base))


def f7(ctx):
    res = run_check("F7", ctx)
    assert res.status in ("pass", "fail"), res
    return res


def test_f7_is_scored():
    assert "F7" in SPEC_IDS and "F7" in SCORED_CHECKS


# ---- reading the surface ---------------------------------------------------------


def _bspline_of(face):
    s = BRep_Tool.Surface_s(face.shape)
    return s if isinstance(s, Geom_BSplineSurface) else None


@pytest.mark.parametrize("model", [lambda: BrepModel(as_nurbs(BRepPrimAPI_MakeCylinder(3.0, 7.0).Shape())), lambda: BrepModel(rounded_corner_one_face(R)), lambda: BrepModel(mitred_corner_one_face(R, 0.1))])
def test_own_bspline_evaluation_agrees_with_occts(model):
    # OCCT is the second opinion here, not the judge: LocalD1 takes the piece.
    checked = 0
    for f in model().faces:
        s = _bspline_of(f)
        if s is None:
            continue
        for i in range(s.FirstUKnotIndex(), s.LastUKnotIndex()):
            for j in range(s.FirstVKnotIndex(), s.LastVKnotIndex()):
                (u0, u1), (v0, v1) = ((k(n), k(n + 1)) for k, n in ((s.UKnot, i), (s.VKnot, j)))
                for u, su in ((u0, 1), (0.3 * u0 + 0.7 * u1, 1), (u1, -1)):
                    for v, sv in ((v0, 1), (0.6 * v0 + 0.4 * v1, 1), (v1, -1)):
                        p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
                        s.LocalD1(u, v, i, i + 1, j, j + 1, p, du, dv)
                        got = f.pieces.eval([u], [v], [su], [sv])
                        for g, w in zip(got, (p, du, dv)):
                            w = np.array([w.X(), w.Y(), w.Z()])
                            assert np.abs(g[0] - w).max() <= 1e-11 * (1 + np.abs(w).max())
                            checked += 1
    assert checked > 50


def test_one_sided_derivatives_differ_across_a_crease_and_only_there():
    # z = |v - 1|, degree 1.
    xyz = [[(u, v, abs(v - 1.0)) for v in (0, 1, 2)] for u in (0, 1)]
    s = BSplineSurface(1, 1, [0, 0, 1, 1], [0, 0, 1, 2, 2], np.array(xyz, float), np.ones((2, 3)))
    (left,), (right,) = (s.eval(np.array([0.5]), np.array([1.0]), np.array([1.0]), np.array([d]))[2] for d in (-1.0, 1.0))
    assert np.allclose(left, (0, 1, -1)) and np.allclose(right, (0, 1, 1))


# ---- the limit -------------------------------------------------------------------


def test_the_limit_sees_the_case_and_the_base_and_nothing_else():
    assert list(inspect.signature(blend_turning_rate).parameters) == ["edge", "f1", "f2", "s", "r", "P", "family"]
    assert list(inspect.signature(turning_limit).parameters) == ["base", "edges", "near", "P", "dist_tol"]


@pytest.mark.parametrize("family", ["ball", "section"])
@pytest.mark.parametrize("boss,r", [(5.0, 2.0), (0.25, 2.0), (5.0, 0.5)])
def test_the_limit_on_a_torus_is_its_larger_principal_curvature(boss, r, family):
    ctx = turned(turned_part(R=boss), r, R=boss) if boss == 5.0 else context(
        turned_part(R=boss), case=fillet_case(r, [{"midpoint": [boss, 0, 4], "tangent": [0, 1, 0]}]), base_shape=turned_part(R=boss)
    )
    (e,) = requested_edges(ctx)
    f1, f2 = (ctx.base.faces[i] for i in e.supports)
    phi = np.linspace(0.05, math.pi / 2 - 0.05, 9)  # from the boss down to the plate
    rho = boss + r - r * np.cos(phi)
    P = np.column_stack([rho, 0 * phi, 4.0 + r - r * np.sin(phi)])
    rate, off = blend_turning_rate(ctx.base.edges[e.base_edge], f1, f2, e.convexity, r, P, family)
    assert off.max() < 1e-9
    assert rate == pytest.approx(np.maximum(1 / r, np.cos(phi) / rho), rel=1e-5)


# ---- known good -------------------------------------------------------------------


def with_extra_knots(shape):
    """Knots added to every B-spline face, up to C0-as-stored. The geometry
    doesn't change by a hair."""
    n = 0
    for f in BrepModel(shape).faces:
        s = _bspline_of(f)
        if s is None:
            continue
        for insert, knots, deg in ((s.InsertUKnot, s.Bounds()[:2], s.UDegree()), (s.InsertVKnot, s.Bounds()[2:], s.VDegree())):
            for x, m in ((0.21, 1), (0.5, deg), (0.5001, deg), (0.83, max(1, deg - 1))):
                insert(knots[0] + x * (knots[1] - knots[0]), m, 1e-12)
                n += 1
    assert n
    return shape


GOOD = {
    "box": lambda: context(filleted_box(R)),
    "box corner, B-splines": lambda: corner(as_nurbs(rounded_corner_box(R))),
    "box corner in one face": one_face_corner,
    "extra knots": lambda: context(with_extra_knots(as_nurbs(filleted_box(R)))),
    "convex rim, nearly a sphere": lambda: turned(turned_part(convex_r=4.9), 4.9, "rim"),
}


GOOD_SLOW = {
    "free-form support": lambda: context(twisted_wedge(0.5), case=fillet_case(0.5, [twisted_wedge_locator()]), base_shape=twisted_wedge()),
    "extra knots, closed": lambda: turned(with_extra_knots(as_open_nurbs(turned_part(2.0))), 2.0),
    "closed, periodic": lambda: turned(as_nurbs(turned_part(2.0)), 2.0),
    "convex rim, nearly a sphere, B-splines": lambda: turned(as_nurbs(turned_part(convex_r=4.9)), 4.9, "rim"),
    "free-form support, r = 2": lambda: context(twisted_wedge(2.0), case=fillet_case(2.0, [twisted_wedge_locator()]), base_shape=twisted_wedge()),
}


@pytest.mark.parametrize("make", [*GOOD.values(), *(pytest.param(f, marks=pytest.mark.corpus) for f in GOOD_SLOW.values())], ids=[*GOOD, *GOOD_SLOW])
def test_a_correct_blend_passes(make):
    res = f7(make())
    assert res.status == "pass", res.measured["failed"]


def test_a_correct_blend_round_a_thin_boss_may_turn_faster_than_the_ball():
    # A concave edge far tighter than the ball. Boss of radius 0.25, blend of radius 2: near the boss the blend bends
    # with the boss, eight times as fast as 1/r.
    case = fillet_case(2.0, [{"midpoint": [0.25, 0, 4], "tangent": [0, 1, 0]}])
    ctx = context(turned_part(concave_r=2.0, R=0.25), case=case, base_shape=turned_part(R=0.25))
    res = f7(ctx)
    assert res.status == "pass"
    assert res.measured["faces"][0]["largest_limit"] == pytest.approx(4.0, rel=0.01)
    # Not by luck: against 1/r alone the same face fails by a mile.
    an = classify(ctx)
    (fc,) = an.new_faces
    far = face_creases(ctx.result.faces[fc.face], ctx.base, an.edges, fc.near_edges, -1.0, TOL.angle_tol)
    assert far["largest_limit"] == 0.5 and far["max_excess"] > 1.0


def test_the_one_face_corner_passes_every_other_scored_check_but_f2():
    # F2 gives up on it (error): the patch has a side collapsed to a point,
    # review 1's M3. Not F7's doing, and never a pass by mistake.
    ctx = one_face_corner()
    got = {i: run_check(i, ctx).status for i in ("V1", "V2", "V3", "V4", "V5", "F3", "F4", "F5", "F6", "F7")}
    assert set(got.values()) == {"pass"}, got
    assert run_check("F2", ctx).status == "error"


# ---- known bad --------------------------------------------------------------------


@pytest.mark.parametrize("band", [0.0, 1e-3, *(pytest.param(w, marks=pytest.mark.corpus) for w in (1e-12, 1e-6, 0.1, 1.5, 5.0))])
def test_every_crease_of_a_corner_hidden_inside_faces_fails(band):
    res = f7(hidden_creases(band))
    assert res.status == "fail" and len(res.measured["failed"]) == 3
    if band < 0.01:
        # Between the two cylinders' normals. At the tip cos = 1/2.
        assert 1.0 < res.measured["max_excess"] <= math.pi / 3 + 1e-9


def test_nothing_else_sees_the_sharp_ones():
    # Why F7 exists. If this ever fails, another check has learned to.
    ctx = hidden_creases(0.0)
    got = {i: run_check(i, ctx).status for i in ("V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "F6")}
    assert set(got.values()) == {"pass"}, got


def test_one_crease_in_one_face_fails_without_f2():
    # The face alone, no solid and so no F2: F7 reads the surface itself.
    ctx, f, edges = _bent(0.5, 0.0)
    assert face_creases(f, ctx.base, edges, [0, 1, 2], 2e-3, TOL.angle_tol)["max_excess"] == pytest.approx(0.5, rel=0.01)


def test_a_crease_where_a_face_closes_on_itself_fails():
    # A drop-shaped tube: one face, closed, smooth except at its closure.
    poles = Array1_gp_Pnt(1, 4)
    for i, p in enumerate(((0, 0), (6, 6), (-6, 6), (0, 0))):
        poles.SetValue(i + 1, gp_Pnt(*map(float, p), 0.0))
    srf = Geom_SurfaceOfLinearExtrusion(Geom_BezierCurve(poles), gp_Dir(0, 0, 1))
    m = BrepModel(BRepBuilderAPI_MakeFace(srf, 0.0, 1.0, 0.0, 5.0, 1e-7).Face())
    assert closing_seams(m.faces[0], m) == pytest.approx(math.pi / 2, abs=1e-9)
    # The good ones: test_closed_surfaces.py runs F7 on exact closed blends.


# ---- how wide a band is caught, and by what -----------------------------------------


def _bent(beta, band, r=2.0):
    base = bent_top_base(beta)
    ctx = context(base, case=fillet_case(r, bent_top_locators(beta)), base_shape=base)
    return ctx, BrepModel(bent_top_band_face(r, beta, band)).faces[0], requested_edges(ctx)


def _caught(beta, band):
    ctx, f, edges = _bent(beta, band)
    near = [0, 1, 2]
    by_f7 = face_creases(f, ctx.base, edges, near, 2e-3, TOL.angle_tol)["max_excess"] > TOL.angle_tol
    fits = lambda P, N: blend_face_fit(ctx.base, edges, near, P, N, TOL.radius_tol, TOL.angle_tol)["family"]  # noqa: E731
    _, P, N = f.sample(n_min=2000)
    return by_f7, fits(*_samples_in_every_piece(f)) is None, fits(P, N) is None


@pytest.mark.parametrize(
    "beta,band,want",
    # (F7, F6, F6 on its uniform grid alone). F7 lets go at band = r * beta.
    [
        (math.pi / 2, 0.0, (True, False, False)),
        (math.pi / 2, 1e-9, (True, True, False)),
        (math.pi / 2, 3.0, (True, True, True)),
        (0.02, 1e-9, (True, False, False)),
        (0.02, 0.03, (True, True, False)),
        (0.02, 0.05, (False, True, False)),  # caught by nothing before F6 looked into every piece
        (0.02, 0.5, (False, True, False)),
        (0.02, 1.0, (False, True, True)),
    ],
)
def test_what_f7_lets_go_f6_catches(beta, band, want):
    assert _caught(beta, band) == want


def test_the_gap_that_is_left_is_within_f6s_own_tolerance():
    # A corner so flat that a band as wide as r * beta stays within
    # radius_tol of both blends: beta < sqrt(8 * radius_tol / r), 6 mrad here.
    # Nothing fails it. It's 1e-5 mm away from a correct blend.
    assert _caught(3e-3, 0.01) == (False, False, False)


# ---- keeping the recipes in -----------------------------------------------------------


def test_the_recipes_stay_where_kernel_sessions_cannot_read():
    # Same files as in test_full_corners.py: the visible pack, the Atlas and
    # the documents the kernel side gets.
    files = [p for d in ("corpus/visible", "atlas") for p in (ROOT / d).rglob("*") if p.suffix in (".json", ".md", ".txt")]
    files += list((ROOT / "docs").glob("0[0134]_*.md"))
    assert files
    words = ("mitre", "miter", "crease", "one face", "one_face", "stitched", "bent_top", "knot line", "narrow band", "parabola", "used up", "used-up", "use up")
    for p in files:
        text = p.read_text().lower()
        assert not [w for w in words if w in text], p
