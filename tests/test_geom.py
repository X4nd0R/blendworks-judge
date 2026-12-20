"""Our numpy surface math vs OCCT evaluation, projections vs brute force,
trimmed distances vs closed-form box distances."""

import numpy as np
import pytest
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

from fixtures.builders import box, filleted_box, rotation, transformed
from judge.brep import BrepModel
from judge.geom.distance import distance_to_face, distance_to_model

RNG = np.random.default_rng(20261220)


def mirror():
    t = gp_Trsf()
    t.SetMirror(gp_Ax2(gp_Pnt(1, 2, 3), gp_Dir(0.3, 1, 0.2)))
    return t


SHAPES = {
    "sphere": lambda: BRepPrimAPI_MakeSphere(5).Shape(),
    "torus": lambda: BRepPrimAPI_MakeTorus(10, 3).Shape(),
    "cone": lambda: BRepPrimAPI_MakeCone(5, 2, 7).Shape(),
    "cylinder": lambda: BRepPrimAPI_MakeCylinder(4, 9).Shape(),
    "filleted_box": lambda: filleted_box(4.0),
}
FRAMES = {"identity": None, "rotated": rotation(), "mirrored": mirror()}


@pytest.mark.parametrize("frame", FRAMES)
@pytest.mark.parametrize("name", SHAPES)
def test_eval_matches_occt_and_projection_is_closest(name, frame):
    sh = SHAPES[name]()
    if FRAMES[frame] is not None:
        sh = transformed(sh, FRAMES[frame])
    m = BrepModel(sh)
    p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    for f in m.faces:
        ad = BRepAdaptor_Surface(TopoDS.Face(f.shape))
        uv, Ppts, N = f.sample(300)
        assert len(Ppts) >= 300
        Pn, Su, Sv = f.surface.eval(uv[:, 0], uv[:, 1])
        for i in range(0, len(uv), 17):
            ad.D1(uv[i, 0], uv[i, 1], p, du, dv)
            assert np.allclose(Pn[i], [p.X(), p.Y(), p.Z()], atol=1e-12)
            assert np.allclose(Su[i], [du.X(), du.Y(), du.Z()], atol=1e-12)
            assert np.allclose(Sv[i], [dv.X(), dv.Y(), dv.Z()], atol=1e-12)
        # Outward normals point out of the solid: a small step along them
        # leaves the bounding box of... (checked via volume sign in V4); here
        # we check projection: offset points project back onto the samples.
        off = RNG.uniform(-0.4, 0.4, size=len(Ppts))
        Q = Ppts + off[:, None] * N
        u, v, foot, d = f.surface.project(Q)
        assert np.allclose(d, np.abs(off), atol=1e-11)
        assert np.allclose(foot, Ppts, atol=1e-9)
        # trimmed distance of on-face points is ~0
        assert np.max(distance_to_face(Ppts, f, m.edges)) < 1e-11


def test_projection_beats_brute_force_on_random_points():
    m = BrepModel(transformed(BRepPrimAPI_MakeTorus(10, 3).Shape(), rotation()))
    f = m.faces[0]
    U, V = np.meshgrid(np.linspace(0, 2 * np.pi, 400), np.linspace(0, 2 * np.pi, 400))
    S = f.surface.point(U.ravel(), V.ravel())
    Q = RNG.uniform(-15, 15, size=(200, 3))
    _, _, _, d = f.surface.project(Q)
    brute = np.array([np.min(np.linalg.norm(S - q, axis=1)) for q in Q])
    assert np.all(d <= brute + 1e-12)
    assert np.all(brute - d < 0.1)  # brute is a coarse upper bound


def _box_boundary_distance(Q, lo, hi):
    out = np.maximum(np.maximum(lo - Q, Q - hi), 0)
    d_out = np.linalg.norm(out, axis=1)
    d_in = np.min(np.minimum(Q - lo, hi - Q), axis=1)
    inside = np.all((Q > lo) & (Q < hi), axis=1)
    return np.where(inside, d_in, d_out)


def test_distance_to_model_matches_closed_form_box():
    lo, hi = np.zeros(3), np.array([40.0, 30.0, 20.0])
    m = BrepModel(box())
    Q = RNG.uniform(-10, 50, size=(3000, 3))
    d = distance_to_model(Q, m)
    assert np.max(np.abs(d - _box_boundary_distance(Q, lo, hi))) < 1e-10


def test_distance_to_model_on_rotated_box():
    tr = rotation()
    m = BrepModel(transformed(box(), tr))
    Q = RNG.uniform(-10, 50, size=(1000, 3))
    # rotate Q with the same transform; distances are invariant
    Qr = np.array([[p.X(), p.Y(), p.Z()] for p in (gp_Pnt(*q).Transformed(tr) for q in Q)])
    d = distance_to_model(Qr, m)
    assert np.max(np.abs(d - _box_boundary_distance(Q, np.zeros(3), np.array([40.0, 30.0, 20.0])))) < 1e-9


def test_filleted_box_distance_is_exact_near_the_arc():
    r, H = 4.0, 20.0
    m = BrepModel(filleted_box(r))
    # Points along the arc's bisector, inside and outside the round.
    c = np.array([20.0, r, H - r])
    bis = np.array([0.0, -1.0, 1.0]) / np.sqrt(2)
    s = np.linspace(-2.0, 3.0, 41)
    Q = c + (r + s)[:, None] * bis
    d = distance_to_model(Q, m)
    assert np.max(np.abs(d - np.abs(s))) < 1e-10


# ---- fast paths must agree with OCCT and with brute force -----------------


@pytest.mark.parametrize("mirror", [False, True])
def test_analytic_curve_fast_paths_match_occt(mirror):
    """Line/circle edges and pcurves are evaluated in numpy from their
    parameters; compare against the OCCT adaptors on a part full of
    circles, rotated and optionally mirrored."""
    from OCP.gp import gp_Ax2 as Ax2
    from fixtures.builders import turned_part

    t = rotation()
    if mirror:
        m = gp_Trsf()
        m.SetMirror(Ax2(gp_Pnt(1, 2, 3), gp_Dir(0.3, -1, 0.2)))
        t = m.Multiplied(t)
    model = BrepModel(transformed(turned_part(concave_r=2.0, convex_r=1.0), t))
    n_fast = 0
    for e in model.edges:
        if e.degenerated or e._analytic is None:
            continue
        n_fast += 1
        ts = np.linspace(e.t0, e.t1, 17)
        fast = e.eval_d2(ts)
        spec, e._analytic = e._analytic, None
        slow = e.eval_d2(ts)
        e._analytic = spec
        for a, b in zip(fast, slow):
            assert np.abs(a - b).max() < 1e-12
    for f in model.faces:
        for bc in f.boundary:
            if bc._analytic is None:
                continue
            n_fast += 1
            ts = np.linspace(bc.t0, bc.t1, 17)
            fast = bc.eval_uv(ts)
            spec, bc._analytic = bc._analytic, None
            slow = bc.eval_uv(ts)
            bc._analytic = spec
            for a, b in zip(fast, slow):
                assert np.abs(a - b).max() < 1e-12
    assert n_fast > 20


def test_pruned_polygon_routines_match_brute_force():
    from judge.geom.polygon import point_polyline_distance, points_in_segments_evenodd

    rng = np.random.default_rng(7)
    t = np.linspace(0, 2 * np.pi, 3001)
    loop = np.column_stack([np.cos(t) + 0.3 * np.cos(5 * t), np.sin(t)])
    sq = np.array([[-2, -2], [2, -2], [2, 2], [-2, 2], [-2, -2]], float)
    a = np.vstack([loop[:-1], sq[:-1]])
    b = np.vstack([loop[1:], sq[1:]])
    pts = np.vstack([rng.uniform(-2.5, 2.5, (4000, 2)), loop[::7] + 1e-12, [[0.0, 2.0], [0.0, -2.0]]])
    # brute force crossing number
    py, px = pts[:, 1:2], pts[:, :1]
    straddle = (a[:, 1] > py) != (b[:, 1] > py)
    with np.errstate(divide="ignore", invalid="ignore"):
        xint = a[:, 0] + (py - a[:, 1]) * (b[:, 0] - a[:, 0]) / (b[:, 1] - a[:, 1])
    brute = ((straddle & (px < xint)).sum(1) % 2) == 1
    assert np.array_equal(points_in_segments_evenodd(pts, a, b), brute)

    curve = np.column_stack([np.cos(t) * (1 + 0.2 * np.sin(7 * t)), np.sin(t), 0.3 * np.sin(3 * t)])
    Q = np.vstack([rng.uniform(-2, 2, (1500, 3)), curve[::11] + rng.normal(0, 1e-3, (len(curve[::11]), 3))])
    A, AB = curve[:-1], curve[1:] - curve[:-1]
    w = np.clip(((Q[:, None] - A[None]) * AB[None]).sum(-1) / (AB * AB).sum(1)[None], 0, 1)
    dd = np.linalg.norm(Q[:, None] - (A[None] + w[..., None] * AB[None]), axis=-1)
    d, _ = point_polyline_distance(Q, curve, t)
    assert np.array_equal(d, dd.min(1))
