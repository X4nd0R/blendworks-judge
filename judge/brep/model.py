"""Read a TopoDS_Shape into plain-Python views the checks can use.

What comes out of OCCT here: topology (faces, edges, vertices, shells,
solids, edge uses with orientation), surface/curve *parameters* of analytic
types, and point/derivative evaluation of curves and pcurves. Nothing here
judges anything.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import cached_property
from pathlib import Path

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
from OCP.BRepTools import BRepTools
from OCP.GeomAbs import (
    GeomAbs_Circle,
    GeomAbs_Cone,
    GeomAbs_Cylinder,
    GeomAbs_Line,
    GeomAbs_Plane,
    GeomAbs_Sphere,
    GeomAbs_Torus,
)
from OCP.TopAbs import (
    TopAbs_EDGE,
    TopAbs_FACE,
    TopAbs_FORWARD,
    TopAbs_REVERSED,
    TopAbs_SHELL,
    TopAbs_SOLID,
    TopAbs_VERTEX,
    TopAbs_WIRE,
)
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Shape
from OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as _IndexedMap
from OCP.gp import gp_Pnt, gp_Pnt2d, gp_Vec, gp_Vec2d

from judge.brep.io import read_brep
from judge.brep.pieces import pieces_of
from judge.geom.polygon import points_in_segments_evenodd
from judge.geom.surfaces import (
    ConeSurf,
    CylinderSurf,
    Frame,
    PlaneSurf,
    SampledSurf,
    SphereSurf,
    Surface,
    TorusSurf,
    unit_normals,
)

# Target 3D chord sagitta for trimming polygons, mm. Two orders of magnitude
# below the tightest spec tolerance (1e-5), so polygonisation can't move a
# point across a face boundary by a measurable amount.
UV_POLY_TOL = 1e-7
EDGE_POLY_TOL = 1e-6


class MalformedShapeError(ValueError):
    """The shape lacks geometry a valid B-rep must carry (a 3D curve, a
    surface, a pcurve). Raised before OCCT would dereference a null handle
    and take the whole process down."""


def _xyz(p) -> np.ndarray:
    return np.array([p.X(), p.Y(), p.Z()], dtype=float)


def _frame(ax3) -> Frame:
    return Frame(
        loc=_xyz(ax3.Location()),
        X=_xyz(ax3.XDirection()),
        Y=_xyz(ax3.YDirection()),
        Z=_xyz(ax3.Direction()),
    )


def _shape_map(shape: TopoDS_Shape, kind) -> _IndexedMap:
    m = _IndexedMap()
    TopExp.MapShapes_s(shape, kind, m)
    return m


def _iter(shape, kind):
    exp = TopExp_Explorer(shape, kind)
    while exp.More():
        yield exp.Current()
        exp.Next()


def surface_of(adaptor: BRepAdaptor_Surface, uv_bounds) -> Surface:
    t = adaptor.GetType()
    if t == GeomAbs_Plane:
        return PlaneSurf(_frame(adaptor.Plane().Position()))
    if t == GeomAbs_Cylinder:
        c = adaptor.Cylinder()
        return CylinderSurf(_frame(c.Position()), c.Radius())
    if t == GeomAbs_Cone:
        c = adaptor.Cone()
        return ConeSurf(_frame(c.Position()), c.RefRadius(), c.SemiAngle())
    if t == GeomAbs_Sphere:
        s = adaptor.Sphere()
        return SphereSurf(_frame(s.Position()), s.Radius())
    if t == GeomAbs_Torus:
        s = adaptor.Torus()
        return TorusSurf(_frame(s.Position()), s.MajorRadius(), s.MinorRadius())

    p, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()

    def eval_fn(u, v):
        out = []  # one flat list: three array rows per point cost more than OCCT does
        for a, b in zip(u.tolist(), v.tolist()):
            adaptor.D1(a, b, p, du, dv)
            out += (p.X(), p.Y(), p.Z(), du.X(), du.Y(), du.Z(), dv.X(), dv.Y(), dv.Z())
        X = np.array(out, dtype=float).reshape(-1, 3, 3)
        return X[:, 0], X[:, 1], X[:, 2]

    u0, u1, v0, v1 = uv_bounds
    du_, dv_ = 0.05 * (u1 - u0), 0.05 * (v1 - v0)
    lo_u, hi_u = adaptor.FirstUParameter(), adaptor.LastUParameter()
    lo_v, hi_v = adaptor.FirstVParameter(), adaptor.LastVParameter()
    return SampledSurf(
        eval_fn=eval_fn,
        u_range=(max(lo_u, u0 - du_), min(hi_u, u1 + du_)),
        v_range=(max(lo_v, v0 - dv_), min(hi_v, v1 + dv_)),
        u_period=adaptor.UPeriod() if adaptor.IsUPeriodic() else None,
        v_period=adaptor.VPeriod() if adaptor.IsVPeriodic() else None,
        kind=f"sampled:{int(t)}",
    )


def _eval_analytic(spec, t):
    """Lines and circles evaluated in numpy from parameters OCCT reports.
    Same parametrisation as OCCT's (line: P0 + t D; circle: angle), checked
    against the adaptors in tests/test_geom.py."""
    t = t[:, None]
    if spec[0] == "line":
        _, P0, D = spec
        return P0 + t * D, np.repeat(D[None], len(t), 0), np.zeros((len(t), len(D)))
    _, C, X, Y, R = spec
    c, s = np.cos(t), np.sin(t)
    return C + R * (c * X + s * Y), R * (-s * X + c * Y), -R * (c * X + s * Y)


def _analytic_3d(ad: BRepAdaptor_Curve):
    k = ad.GetType()
    if k == GeomAbs_Line:
        ln = ad.Line()
        return ("line", _xyz(ln.Location()), _xyz(ln.Direction()))
    if k == GeomAbs_Circle:
        c = ad.Circle()
        ax = c.Position()
        return ("circle", _xyz(ax.Location()), _xyz(ax.XDirection()), _xyz(ax.YDirection()), c.Radius())
    return None


def _analytic_2d(c2d: BRepAdaptor_Curve2d):
    k = c2d.GetType()
    if k == GeomAbs_Line:
        ln = c2d.Line()
        p, d = ln.Location(), ln.Direction()
        return ("line", np.array([p.X(), p.Y()]), np.array([d.X(), d.Y()]))
    if k == GeomAbs_Circle:
        c = c2d.Circle()
        ax = c.Position()
        p, x, y = ax.Location(), ax.XDirection(), ax.YDirection()
        return ("circle", np.array([p.X(), p.Y()]), np.array([x.X(), x.Y()]), np.array([y.X(), y.Y()]), c.Radius())
    return None


@dataclass
class EdgeView:
    index: int
    shape: TopoDS_Shape
    degenerated: bool
    t0: float = 0.0
    t1: float = 0.0
    v_first: int = -1
    v_last: int = -1
    v_start: int = -1  # vertex stored at parameter t0 (orientation-independent), -1 if none
    v_end: int = -1  # vertex stored at parameter t1
    polyline: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))
    params: np.ndarray = field(default_factory=lambda: np.zeros(0))
    _adaptor: BRepAdaptor_Curve | None = None
    _analytic: tuple | None = None  # ("line", P0, D) | ("circle", C, X, Y, R)

    @property
    def closed(self) -> bool:
        return self.v_first == self.v_last

    @property
    def analytic(self) -> tuple | None:
        """("line", P0, D) or ("circle", C, X, Y, R) when the edge's curve is
        one, else None. The formula holds outside [t0, t1] too."""
        return self._analytic

    def eval_d2(self, t):
        """Points, first and second derivatives at parameters t (n,)."""
        t = np.atleast_1d(np.asarray(t, dtype=float))
        if self._analytic is not None:
            return _eval_analytic(self._analytic, t)
        P, D1, D2 = np.empty((len(t), 3)), np.empty((len(t), 3)), np.empty((len(t), 3))
        if self._adaptor is None:
            raise ValueError("degenerated edge has no 3D curve")
        p, d1, d2 = gp_Pnt(), gp_Vec(), gp_Vec()
        for i, ti in enumerate(t):
            self._adaptor.D2(float(ti), p, d1, d2)
            P[i], D1[i], D2[i] = _xyz(p), _xyz(d1), _xyz(d2)
        return P, D1, D2

    def points(self, t):
        return self.eval_d2(t)[0]


@dataclass
class BoundaryCurve:
    """One edge's pcurve on one (FORWARD-oriented) face."""

    edge_index: int
    reversed: bool  # edge is REVERSED in the forward face
    t0: float
    t1: float
    _c2d: BRepAdaptor_Curve2d
    _analytic: tuple | None = None

    def eval_uv(self, t):
        """UV points and dUV/dt at parameters t."""
        t = np.atleast_1d(np.asarray(t, dtype=float))
        if self._analytic is not None:
            P, D1, _ = _eval_analytic(self._analytic, t)
            return P, D1
        uv, duv = np.empty((len(t), 2)), np.empty((len(t), 2))
        p, d = gp_Pnt2d(), gp_Vec2d()
        for i, ti in enumerate(t):
            self._c2d.D1(float(ti), p, d)
            uv[i] = (p.X(), p.Y())
            duv[i] = (d.X(), d.Y())
        return uv, duv

    @property
    def is_line(self) -> bool:
        return self._c2d.GetType() == GeomAbs_Line


@dataclass
class FaceView:
    index: int
    shape: TopoDS_Shape  # orientation as it sits in the model
    reversed: bool
    surface: Surface
    uv_bounds: tuple[float, float, float, float]
    boundary: list[BoundaryCurve]
    seg_a: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    seg_b: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))

    @cached_property
    def pieces(self):
        """The surface's own structure (judge/brep/pieces.py)."""
        return pieces_of(self)

    @property
    def sign(self) -> float:
        return -1.0 if self.reversed else 1.0

    @property
    def edge_ids(self) -> set[int]:
        return {b.edge_index for b in self.boundary}

    def wrap_uv(self, u, v):
        """Bring projected (u, v) into this face's parameter window on
        periodic surfaces, so they can be tested against the pcurves."""
        u = np.asarray(u, dtype=float).copy()
        v = np.asarray(v, dtype=float).copy()
        u0, _, v0, _ = self.uv_bounds
        eps = 1e-9
        if self.surface.u_period:
            P = self.surface.u_period
            u = (u0 - eps) + np.mod(u - (u0 - eps), P)
        if self.surface.v_period:
            P = self.surface.v_period
            v = (v0 - eps) + np.mod(v - (v0 - eps), P)
        return u, v

    def contains_uv(self, uv) -> np.ndarray:
        return points_in_segments_evenodd(uv, self.seg_a, self.seg_b)

    def outward(self, u, v):
        """Points and outward unit normals (w.r.t. the solid) at (u, v)."""
        P, Su, Sv = self.surface.eval(u, v)
        n, mag = unit_normals(Su, Sv)
        return P, self.sign * n, mag

    def sample(self, n_min: int = 400, max_grid: int = 400):
        """Points strictly inside the trimmed face on a UV grid (cell centres).

        Grows the grid until at least ``n_min`` points land inside. Returns
        uv (n,2), P (n,3), outward normals (n,3).
        """
        u0, u1, v0, v1 = self.uv_bounds
        g = max(8, int(np.ceil(np.sqrt(n_min))))
        while True:
            us = u0 + (np.arange(g) + 0.5) * (u1 - u0) / g
            vs = v0 + (np.arange(g) + 0.5) * (v1 - v0) / g
            U, V = np.meshgrid(us, vs, indexing="ij")
            uv = np.column_stack([U.ravel(), V.ravel()])
            keep = self.contains_uv(uv)
            if keep.sum() >= n_min or g >= max_grid:
                break
            g = min(max_grid, int(g * 1.6) + 1)
        uv = uv[keep]
        P, N, mag = self.outward(uv[:, 0], uv[:, 1])
        good = mag > 1e-12
        return uv[good], P[good], N[good]


def _adaptive_params(t0, t1, value_fn, dev_fn, n0=33, max_pts=40000):
    """Refine a parameter list until every chord's deviation is small."""
    ts = list(np.linspace(t0, t1, n0))
    for _ in range(20):
        new = []
        refined = False
        vals = value_fn(np.array(ts))
        mids = 0.5 * (np.array(ts[:-1]) + np.array(ts[1:]))
        mvals = value_fn(mids)
        devs = dev_fn(0.5 * (vals[:-1] + vals[1:]), mvals, mids)
        for i in range(len(ts) - 1):
            new.append(ts[i])
            if devs[i] > 0:
                new.append(mids[i])
                refined = True
        new.append(ts[-1])
        ts = new
        if not refined or len(ts) > max_pts:
            break
    return np.array(ts)


def _pcurve_polyline(bc: BoundaryCurve, surface: Surface) -> np.ndarray:
    if bc.is_line:
        return bc.eval_uv([bc.t0, bc.t1])[0]

    def value_fn(t):
        return bc.eval_uv(t)[0]

    def dev_fn(chord_mid, true_mid, _t):
        _, Su, Sv = surface.eval(true_mid[:, 0], true_mid[:, 1])
        d = chord_mid - true_mid
        dev3 = np.linalg.norm(Su * d[:, :1] + Sv * d[:, 1:], axis=1)
        return np.where(dev3 > UV_POLY_TOL, dev3, 0.0)

    ts = _adaptive_params(bc.t0, bc.t1, value_fn, dev_fn)
    return bc.eval_uv(ts)[0]


# Pcurve endpoints that should coincide (consecutive edges of a wire, or the
# two ends of a closed circle) often differ by ~1e-15 in UV. A crossing-number
# ray passing through such a gap misses a crossing, so endpoints closer than
# this are snapped together. Real gaps (F3 territory) are many orders larger.
UV_SNAP = 1e-6


def _snap_endpoints(polys: list[np.ndarray]) -> list[np.ndarray]:
    polys = [p.copy() for p in polys]
    ends = [(i, 0) for i in range(len(polys))] + [(i, -1) for i in range(len(polys))]
    pts = np.array([polys[i][j] for i, j in ends]).reshape(-1, 2)
    if len(pts) == 0:
        return polys
    group = -np.ones(len(pts), dtype=int)
    for a in range(len(pts)):
        if group[a] >= 0:
            continue
        near = np.linalg.norm(pts - pts[a], axis=1) <= UV_SNAP
        group[near & (group < 0)] = a
    for g in np.unique(group):
        members = np.where(group == g)[0]
        mean = pts[members].mean(axis=0)
        for k in members:
            i, j = ends[k]
            polys[i][j] = mean
    return polys


def _edge_polyline(ev: EdgeView):
    if ev._adaptor.GetType() == GeomAbs_Line:
        ts = np.array([ev.t0, ev.t1])
    else:

        def value_fn(t):
            return ev.points(t)

        def dev_fn(chord_mid, true_mid, _t):
            dev = np.linalg.norm(chord_mid - true_mid, axis=1)
            return np.where(dev > EDGE_POLY_TOL, dev, 0.0)

        ts = _adaptive_params(ev.t0, ev.t1, value_fn, dev_fn, n0=17, max_pts=8000)
    return ev.points(ts), ts


class BrepModel:
    """Indexed, read-only view of a shape. Indices are 0-based."""

    def __init__(self, shape: TopoDS_Shape):
        if shape is None or shape.IsNull():
            raise ValueError("null shape")
        self.shape = shape
        self._fmap = _shape_map(shape, TopAbs_FACE)
        self._emap = _shape_map(shape, TopAbs_EDGE)
        self._vmap = _shape_map(shape, TopAbs_VERTEX)

        self.vertices = np.array(
            [_xyz(BRep_Tool.Pnt_s(TopoDS.Vertex(self._vmap.FindKey(i)))) for i in range(1, self._vmap.Extent() + 1)]
        ).reshape(-1, 3)
        # Tolerances the file *declares* for its vertices. Written by whoever
        # produced the shape: report them, never judge by them.
        self.vertex_declared_tol = np.array(
            [BRep_Tool.Tolerance_s(TopoDS.Vertex(self._vmap.FindKey(i))) for i in range(1, self._vmap.Extent() + 1)]
        )

        self.edges: list[EdgeView] = []
        for i in range(1, self._emap.Extent() + 1):
            e = TopoDS.Edge(self._emap.FindKey(i))
            deg = bool(BRep_Tool.Degenerated_s(e))
            v1 = TopExp.FirstVertex_s(e, True)
            v2 = TopExp.LastVertex_s(e, True)
            # Without the edge's orientation: the vertices at t0 and t1 of
            # the 3D curve, whichever way the edge is used.
            vs = TopExp.FirstVertex_s(e, False)
            ve = TopExp.LastVertex_s(e, False)
            ev = EdgeView(
                index=i - 1,
                shape=e,
                degenerated=deg,
                v_first=self._vmap.FindIndex(v1) - 1 if not v1.IsNull() else -1,
                v_last=self._vmap.FindIndex(v2) - 1 if not v2.IsNull() else -1,
                v_start=self._vmap.FindIndex(vs) - 1 if not vs.IsNull() else -1,
                v_end=self._vmap.FindIndex(ve) - 1 if not ve.IsNull() else -1,
            )
            if not deg:
                if BRep_Tool.Curve_s(e, 0.0, 0.0) is None:
                    raise MalformedShapeError(f"edge {i - 1} has no 3D curve")
                ad = BRepAdaptor_Curve(e)
                ev._adaptor = ad
                ev._analytic = _analytic_3d(ad)
                ev.t0, ev.t1 = ad.FirstParameter(), ad.LastParameter()
                ev.polyline, ev.params = _edge_polyline(ev)
            self.edges.append(ev)

        # Faces as they sit in the model (orientation composed from solid/shell).
        oriented: dict[int, TopoDS_Shape] = {}
        for f in _iter(shape, TopAbs_FACE):
            idx = self._fmap.FindIndex(f)
            oriented.setdefault(idx, f)

        self.faces: list[FaceView] = []
        for i in range(1, self._fmap.Extent() + 1):
            f = TopoDS.Face(oriented.get(i, self._fmap.FindKey(i)))
            fwd = TopoDS.Face(f.Oriented(TopAbs_FORWARD))
            if BRep_Tool.Surface_s(fwd) is None:
                raise MalformedShapeError(f"face {i - 1} has no surface")
            uvb = BRepTools.UVBounds_s(fwd)
            surf = surface_of(BRepAdaptor_Surface(fwd), uvb)
            boundary = []
            for e in _iter(fwd, TopAbs_EDGE):
                e = TopoDS.Edge(e)
                if BRep_Tool.CurveOnSurface_s(e, fwd, 0.0, 0.0) is None:
                    raise MalformedShapeError(f"edge {self._emap.FindIndex(e) - 1} has no pcurve on face {i - 1}")
                c2d = BRepAdaptor_Curve2d(e, fwd)
                boundary.append(
                    BoundaryCurve(
                        edge_index=self._emap.FindIndex(e) - 1,
                        reversed=e.Orientation() == TopAbs_REVERSED,
                        t0=c2d.FirstParameter(),
                        t1=c2d.LastParameter(),
                        _c2d=c2d,
                        _analytic=_analytic_2d(c2d),
                    )
                )
            fv = FaceView(
                index=i - 1,
                shape=f,
                reversed=f.Orientation() == TopAbs_REVERSED,
                surface=surf,
                uv_bounds=tuple(uvb),
                boundary=boundary,
            )
            polys = _snap_endpoints([_pcurve_polyline(bc, surf) for bc in boundary])
            if polys:
                fv.seg_a = np.concatenate([p[:-1] for p in polys])
                fv.seg_b = np.concatenate([p[1:] for p in polys])
            self.faces.append(fv)

    # ---- topology -------------------------------------------------------

    def face_index(self, f) -> int:
        return self._fmap.FindIndex(f) - 1

    def edge_index(self, e) -> int:
        return self._emap.FindIndex(e) - 1

    @cached_property
    def edge_uses(self) -> dict[int, list[tuple[int, str]]]:
        """edge index -> [(face index, 'F' | 'R'), ...] over every face use,
        with orientations as they sit in the model. A seam edge shows up
        twice for the same face."""
        uses: dict[int, list[tuple[int, str]]] = {e.index: [] for e in self.edges}
        for fv in self.faces:
            for e in _iter(fv.shape, TopAbs_EDGE):
                o = e.Orientation()
                tag = "F" if o == TopAbs_FORWARD else "R" if o == TopAbs_REVERSED else "?"
                uses[self.edge_index(e)].append((fv.index, tag))
        return uses

    @cached_property
    def solids(self) -> list[TopoDS_Shape]:
        return list(_iter(self.shape, TopAbs_SOLID))

    @cached_property
    def shells(self) -> list[dict]:
        """Per shell: face, edge, vertex index sets and the number of wires."""
        out = []
        for sh in _iter(self.shape, TopAbs_SHELL):
            fmap = _shape_map(sh, TopAbs_FACE)
            emap = _shape_map(sh, TopAbs_EDGE)
            vmap = _shape_map(sh, TopAbs_VERTEX)
            faces = {self.face_index(fmap.FindKey(i)) for i in range(1, fmap.Extent() + 1)}
            edges = {self.edge_index(emap.FindKey(i)) for i in range(1, emap.Extent() + 1)}
            verts = {self._vmap.FindIndex(vmap.FindKey(i)) - 1 for i in range(1, vmap.Extent() + 1)}
            loops = sum(1 for f in faces for _ in _iter(self.faces[f].shape, TopAbs_WIRE))
            out.append({"faces": faces, "edges": edges, "vertices": verts, "loops": loops})
        return out

    def faces_of_edge(self, edge_index: int) -> list[int]:
        return sorted({f for f, _ in self.edge_uses[edge_index]})


def load_model(path: str | Path) -> BrepModel:
    return BrepModel(read_brep(path))
