"""A blend may run past the end of its edge, and the verdict must not depend
on how the base is stored (docs/judge-design.md D-34, docs/oracle-review-2.md
N3).

Each geometry comes twice: as built (lines, circles, planes, cylinders) and
with every curve and surface of the base stored as a B-spline.
"""

import math
from functools import lru_cache

import numpy as np
import pytest

from fixtures.builders import (
    BOX,
    TURNED,
    as_nurbs,
    box,
    box_edge_locator,
    oblique_end_turned_arc,
    oblique_end_turned_locator,
    oblique_end_turned_part,
    oblique_end_wedge,
    oblique_end_wedge_locator,
)
from fixtures.cases import context, fillet_case
from judge.brep import BrepModel
from judge.checks import all_checks
from judge.checks.base import FAIL, PASS, run_check
from judge.checks.blend_math import edge_stations
from judge.checks.fillet import EDGE_NORMAL, ROLLING_BALL, blend_face_fit
from judge.checks.fillet_analysis import classify

all_checks()
R = 2.0
STORED = {"as_built": lambda s: s, "nurbs": as_nurbs}
WEDGE, TURN = oblique_end_wedge(), oblique_end_turned_part()
BASES = {("wedge", k): f(WEDGE) for k, f in STORED.items()} | {("turned", k): f(TURN) for k, f in STORED.items()}


@lru_cache(maxsize=None)
def ctx_for(shape, stored, r_actual=R):
    if shape == "wedge":
        result, loc = oblique_end_wedge(r_actual), oblique_end_wedge_locator()
    else:
        result, loc = oblique_end_turned_part(concave_r=r_actual), oblique_end_turned_locator()
    return context(result, case=fillet_case(R, [loc]), base_shape=BASES[shape, stored])


def the_edge(ctx):
    (e,) = classify(ctx).edges
    return ctx.base.edges[e.base_edge], [ctx.base.faces[i] for i in e.supports]


# ---- known-good, both ways ----------------------------------------------------------


@pytest.mark.parametrize("stored", list(STORED))
@pytest.mark.parametrize("shape", ["wedge", "turned"])
def test_correct_blend_past_the_end_passes_f6_however_the_base_is_stored(shape, stored):
    ctx = ctx_for(shape, stored)
    edge, _ = the_edge(ctx)
    assert (edge.analytic is None) == (stored == "nurbs")
    res = run_check("F6", ctx)
    assert res.status == PASS, res.message
    (face,) = res.measured["new_faces"]
    if shape == "wedge":
        assert face["family"] == EDGE_NORMAL and face["no_section"] == 0
        assert face["section_max_radius_residual"] < 1e-9 and face["section_max_normal_angle"] < 1e-9
    else:
        assert face["family"] == ROLLING_BALL and face["ball_max_residual"] < 1e-9


@pytest.mark.corpus
@pytest.mark.parametrize("stored", list(STORED))
@pytest.mark.parametrize("shape", ["wedge", "turned"])
def test_and_every_other_check_agrees(shape, stored):
    ctx = ctx_for(shape, stored)
    ids = ["V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "F6"]
    want = {c: PASS for c in ids}
    if shape == "wedge":
        want["F1"] = FAIL  # an edge-normal blend isn't a ball envelope (D-32)
    assert {c: run_check(c, ctx).status for c in ids} == want


def _samples(ctx):
    an = classify(ctx)
    (fc,) = an.new_faces
    _, P, N = ctx.result.faces[fc.face].sample(n_min=500)
    return an, P, N


def test_the_wedge_fixture_really_goes_past_the_end():
    ctx = ctx_for("wedge", "as_built")
    an, P, _ = _samples(ctx)
    edge, _ = the_edge(ctx)
    assert edge.points([edge.t0, edge.t1])[:, 0].max() == pytest.approx(22.0, abs=1e-9)
    assert (P[:, 0] > 22.0).sum() >= 5
    tip = max(ctx.result.edges[i].polyline[:, 0].max() for i in ctx.result.faces[an.new_faces[0].face].edge_ids)
    assert 0.5 < tip - 22.0 < 0.7


# ---- known-bad, both ways -----------------------------------------------------------


@pytest.mark.parametrize("stored", list(STORED))
def test_wrong_radius_past_the_end_still_fails(stored):
    assert run_check("F6", ctx_for("wedge", stored, r_actual=1.001 * R)).status == FAIL


@pytest.mark.parametrize("stored", list(STORED))
@pytest.mark.parametrize("off, fits", [(1e-6, True), (1e-4, False)])
def test_samples_past_the_end_are_judged_like_any_other(stored, off, fits):
    """Correct up to the edge's end and ``off`` mm off the surface beyond it."""
    ctx = ctx_for("wedge", stored)
    an, P, N = _samples(ctx)
    past = P[:, 0] > 22.0
    keep = past | (np.arange(len(P)) % 10 == 0)
    P, N, past = P[keep], N[keep], past[keep]
    P = P + off * past[:, None] * N
    fit = blend_face_fit(ctx.base, an.edges, [0], P, N, ctx.tol.radius_tol, ctx.tol.angle_tol)
    assert (fit["family"] == EDGE_NORMAL) == fits
    assert fit["samples"] - fit["fit_edge_normal_section"] == (0 if fits else past.sum())


# ---- where the edge goes on: its supports' intersection --------------------------------


@pytest.mark.parametrize("stored", list(STORED))
def test_an_arc_goes_on_as_its_circle(stored):
    edge, supports = the_edge(ctx_for("turned", stored))
    a, b = oblique_end_turned_arc()
    phi = np.array([a - 1.0, a - 0.3, a - 1e-3, a + 0.2, (a + b) / 2, b - 0.1, b + 1e-3, b + 0.4, b + 1.0])
    around = lambda rho, z: np.column_stack([rho * np.cos(phi), rho * np.sin(phi), 0 * phi + z])  # noqa: E731
    E, T, ok = edge_stations(edge, *supports, around(6.3, 4.7))
    assert ok.all()
    assert np.abs(E - around(TURNED["R"], TURNED["tp"])).max() < 1e-9
    want = np.column_stack([-np.sin(phi), np.cos(phi), 0 * phi])
    assert np.allclose(np.abs((T * want).sum(1)), 1.0, atol=1e-12)


@pytest.mark.parametrize("stored", list(STORED))
def test_a_straight_edge_goes_on_as_its_line(stored):
    L, _, H = BOX
    ctx = context(box(), case=fillet_case(4.0, [box_edge_locator()]), base_shape=STORED[stored](box()))
    edge, supports = the_edge(ctx)
    P = np.array([[-5.0, 1.0, H - 1.0], [L + 5.0, 2.0, H - 2.0], [L / 2, 1.0, H]])
    E, T, ok = edge_stations(edge, *supports, P)
    assert ok.all() and np.allclose(E, [[x, 0.0, H] for x in P[:, 0]], atol=1e-12)
    assert np.allclose(np.abs(T[:, 0]), 1.0, atol=1e-14)


def test_supports_continue_past_their_window_like_the_analytic_surface():
    """Every face of the sliced turned part, analytic against B-spline: the
    same signed distances for points beyond the stored patch."""
    from judge.checks.blend_math import signed_distance_and_normal

    plain, nurbs = BrepModel(TURN), BrepModel(BASES["turned", "nurbs"])
    seen = 0
    for f, g in zip(plain.faces, nurbs.faces):
        u0, u1, v0, v1 = f.uv_bounds
        if f.surface.kind == "cylinder" and u1 - u0 > 1.9 * math.pi:
            continue
        s = np.array([-0.15, -0.05, 0.5, 1.05, 1.15])
        U, V = (a.ravel() for a in np.meshgrid(u0 + s * (u1 - u0), v0 + s * (v1 - v0)))
        Q, n, _ = f.outward(U, V)
        for h in (-0.4, 0.0, 0.7):
            sd, m, _ = signed_distance_and_normal(g, Q + h * n)
            assert np.abs(sd - h).max() < 1e-9 and np.abs(m - n).max() < 1e-9, (f.index, f.surface.kind, h)
            seen += 1
    assert seen >= 12


def test_inside_the_window_nothing_changes():
    m = BrepModel(BASES["turned", "nurbs"])
    for f in m.faces:
        _, P, N = f.sample(n_min=100)
        a, b = f.surface.project(P + 0.2 * N), f.surface.project_extended(P + 0.2 * N)
        for x, y in zip(a, b):
            assert np.array_equal(x, y)
