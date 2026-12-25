"""Corners whose blends are stitched into single faces (docs/judge-design.md
D-36).

Everything is written down from formulas and assembled by hand: no fillet
algorithm, no boolean, no sewing. Every patch is an exact rational B-spline.

The creased ones are KNOWN BAD on purpose. They live in the Judge's own tests
only: never copy a construction, or a description of one, into
corpus/visible, the Atlas, or anything else a kernel session can read
(``test_the_recipes_stay_where_kernel_sessions_cannot_read``).

Set-up. The box corner (L, 0, H) has outward face normals ``N[0]`` (top),
``N[1]`` (front), ``N[2]`` (right). ``c`` is the centre of the ball that
touches all three. The blend of the edge between faces i and j is a cylinder
along the third normal, ending on the far face opposite to it.
"""

from __future__ import annotations

import math

import numpy as np
from OCP.BRep import BRep_Builder
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
from OCP.BRepLib import BRepLib
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.collections import Array1_double, Array1_gp_Pnt, Array1_int, Array2_double, Array2_gp_Pnt
from OCP.Geom import Geom_BSplineCurve, Geom_BSplineSurface, Geom_Plane
from OCP.Geom2d import Geom2d_Line
from OCP.gp import gp_Dir, gp_Dir2d, gp_Pln, gp_Pnt, gp_Pnt2d, gp_Vec
from OCP.ShapeFix import ShapeFix_Shell
from OCP.TopAbs import TopAbs_REVERSED
from OCP.TopoDS import TopoDS, TopoDS_Edge, TopoDS_Face, TopoDS_Shell, TopoDS_Solid, TopoDS_Vertex, TopoDS_Wire

from fixtures.builders import BOX

TOL = 1e-7
N = np.array([[0.0, 0.0, 1.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]])


def _pnt(p):
    return gp_Pnt(*(float(x) for x in p))


def bspline_surface(poles, weights, knots_u, mults_u, knots_v, mults_v, deg_u, deg_v):
    poles, weights = np.asarray(poles, float), np.asarray(weights, float)
    nu, nv = weights.shape
    P, W = Array2_gp_Pnt(1, nu, 1, nv), Array2_double(1, nu, 1, nv)
    for i in range(nu):
        for j in range(nv):
            P.SetValue(i + 1, j + 1, _pnt(poles[i, j]))
            W.SetValue(i + 1, j + 1, float(weights[i, j]))

    def arr(kind, xs):
        a = kind(1, len(xs))
        for i, x in enumerate(xs):
            a.SetValue(i + 1, x)
        return a

    ku, kv = (arr(Array1_double, [float(k) for k in ks]) for ks in (knots_u, knots_v))
    mu, mv = (arr(Array1_int, [int(m) for m in ms]) for ms in (mults_u, mults_v))
    return Geom_BSplineSurface(P, W, ku, kv, mu, mv, deg_u, deg_v, False, False)


def _line_curve(poles, length):
    knots, mults = Array1_double(1, 2), Array1_int(1, 2)
    for i, k in enumerate((0.0, float(length))):
        knots.SetValue(i + 1, k)
        mults.SetValue(i + 1, 2)
    return Geom_BSplineCurve(poles, knots, mults, 1)


class Assembly:
    """A solid put together by hand: named vertices, edges with their exact
    3D curve, faces that list their edges in order round the boundary."""

    def __init__(self):
        self.b = BRep_Builder()
        self.v, self.e, self.range, self.faces = {}, {}, {}, []

    def vertex(self, name, p):
        self.v[name] = TopoDS_Vertex()
        self.b.MakeVertex(self.v[name], _pnt(p), TOL)

    def _finish(self, name, e, a, b, t0, t1):
        self.b.Add(e, self.v[a])
        self.b.Add(e, TopoDS.Vertex(self.v[b].Oriented(TopAbs_REVERSED)))
        self.b.Range(e, t0, t1)
        self.e[name], self.range[name] = e, (t0, t1)

    def edge(self, name, a, b, curve, t0=0.0, t1=1.0):
        e = TopoDS_Edge()
        self.b.MakeEdge(e, curve, TOL)
        self._finish(name, e, a, b, float(t0), float(t1))

    def segment(self, name, a, b, pa, pb, length=1.0):
        """Straight, with parameter 0 to ``length``."""
        poles = Array1_gp_Pnt(1, 2)
        poles.SetValue(1, _pnt(pa))
        poles.SetValue(2, _pnt(pb))
        self.edge(name, a, b, _line_curve(poles, length), 0.0, length)

    def pole(self, name, a, t0, t1):
        """An edge collapsed to a point."""
        e = TopoDS_Edge()
        self.b.MakeEdge(e)
        self.b.Degenerated(e, True)
        self._finish(name, e, a, a, float(t0), float(t1))

    def _wire(self, uses):
        w = TopoDS_Wire()
        self.b.MakeWire(w)
        for name, fwd in uses:
            self.b.Add(w, self.e[name] if fwd else TopoDS.Edge(self.e[name].Oriented(TopAbs_REVERSED)))
        w.Closed(True)
        return w

    def patch(self, surface, uses):
        """``uses``: [(edge, forward, uv at the edge's start, uv at its end)].
        Pcurves are straight and run at the 3D curve's speed."""
        f = TopoDS_Face()
        self.b.MakeFace(f, surface, TOL)
        for name, _, a, b in uses:
            t0, t1 = self.range[name]
            d = np.subtract(b, a)
            assert abs(np.linalg.norm(d) - (t1 - t0)) < 1e-12, name
            d = d / np.linalg.norm(d)
            o = np.asarray(a, float) - t0 * d
            self.b.UpdateEdge(self.e[name], Geom2d_Line(gp_Pnt2d(*o), gp_Dir2d(*d)), f, TOL)
            self.b.Range(self.e[name], f, t0, t1)
        self.b.Add(f, self._wire([(n, fwd) for n, fwd, _, _ in uses]))
        self.faces.append(f)

    def plane(self, point, normal, uses):
        pl = gp_Pln(_pnt(point), gp_Dir(*(float(x) for x in normal)))
        self.faces.append(BRepBuilderAPI_MakeFace(pl, self._wire(uses), True).Face())

    def solid(self):
        sh = TopoDS_Shell()
        self.b.MakeShell(sh)
        for f in self.faces:
            self.b.Add(sh, f)
        fix = ShapeFix_Shell(sh)
        fix.FixFaceOrientation(sh, True, False)
        s = TopoDS_Solid()
        self.b.MakeSolid(s)
        self.b.Add(s, fix.Shell())
        BRepLib.OrientClosedSolid_s(s)
        return s


# ---- the box corner -------------------------------------------------------------


def _corner(r, dims=BOX):
    """(ball centre, depth of the far face opposite to face i)."""
    L, W, H = dims
    return np.array([L - r, r, H - r]), (H, W, L)


def _arc(half_angle):
    """A circular arc from angle 0 to 2 * half_angle as a rational quadratic:
    its poles' (cos, sin) parts, and the weights."""
    a = half_angle
    return np.array([[1.0, 0.0], [1.0, math.tan(a)], [math.cos(2 * a), math.sin(2 * a)]]), np.array([1.0, math.cos(a), 1.0])


def _homogeneous(P, w):
    return np.column_stack([np.asarray(P) * np.asarray(w)[:, None], w])


def _elevate(H):
    """Bezier control points of one degree more."""
    n = len(H)
    k = np.arange(n + 1)[:, None] / n
    return k * np.vstack([H[:1], H]) + (1 - k) * np.vstack([H, H[-1:]])


def _surface_from_rows(rows, knots_v, mults_v, deg_v):
    """``rows``: homogeneous Bezier control points in u, one array per pole
    in v."""
    H = np.stack(rows, axis=1)  # (nu, nv, 4)
    n = H.shape[0]
    return bspline_surface(H[..., :3] / H[..., 3:], H[..., 3], (0.0, 1.0), (n, n), knots_v, mults_v, n - 1, deg_v)


# Length of the quadratic Bezier across a square corner, for legs of length 1.
_BAND = 1.0 + math.asinh(1.0) / math.sqrt(2.0)


def _crease_patch(r, s, i, j, band, dims):
    """The blends of the edges (s, i) and (s, j) from face s down to their
    common ruling direction at 45 degrees, in one patch: u is the angle from
    face s, v runs along the first blend, over the crease and out along the
    second.

    ``band`` = 0: a crease along v = 1. Else the corner of that path is
    rounded by a parabola whose length is ``band`` on face s and shrinks
    linearly to nothing at the tip, where three creases meet. v is in mm
    along the path, so the band is as narrow in v as it is in space."""
    c, D = _corner(r, dims)
    cs, w = _arc(math.pi / 8)
    ring = lambda *ns: c + r * (np.outer(cs[:, 0], N[s]) + np.outer(cs[:, 1], sum(N[n] for n in ns)))  # noqa: E731
    far_a = _homogeneous(ring(i) - (D[j] - r) * N[j], w)
    far_b = _homogeneous(ring(j) - (D[i] - r) * N[i], w)
    crease = _homogeneous(ring(i, j), w)
    la, lb = D[j] - r, D[i] - r
    if not band:
        return _surface_from_rows([far_a, crease, far_b], (0.0, la, la + lb), (2, 1, 2), 1)
    leg = band / _BAND
    # w(u) (1 - u) as a cubic: how far the band reaches along the blends.
    shrink = np.array([w[0], 2 * w[1] / 3, w[2] / 3, 0.0])
    far_a, far_b, crease = (_elevate(h) for h in (far_a, far_b, crease))
    shift = lambda n: crease - leg * np.column_stack([np.outer(shrink, N[n]), np.zeros(4)])  # noqa: E731
    a, b = shift(j), shift(i)
    return _surface_from_rows([far_a, (far_a + a) / 2, a, crease, b, (b + far_b) / 2, far_b], (0.0, la, la + band, la + band + lb), (3, 2, 2, 3), 2)


def mitred_corner_one_face(r, band=0.0, dims=BOX):
    """KNOWN BAD. ``builders.mitred_corner_box`` (three edge blends run on
    into each other, no vertex blend) with **no crease on any edge**.

    Each cylinder is split along its middle ruling, where it's smooth, and
    the two halves on either side of a crease are one face. So there are
    three blend faces, each with a crease inside, and every edge of the
    solid is tangent. ``band`` > 0 smooths every crease over a band of that
    width (its width on the box face; it narrows to nothing at the tip)."""
    c, D = _corner(r, dims)
    A = Assembly()
    depth = lambda a: c + r * N.sum(0) - np.asarray(a, float) @ N  # noqa: E731  point at depths a below the three faces
    q = r * (1 - math.sqrt(0.5))
    A.vertex("tip", depth((q, q, q)))
    others = {0: (1, 2), 1: (0, 2), 2: (0, 1)}

    def at(**k):
        a = [0.0, 0.0, 0.0]
        for key, val in k.items():
            a[int(key[1])] = val
        return a

    for l in range(3):  # the blend along N[l], between faces i and j
        i, j = others[l]
        A.vertex(f"mid{l}", depth(at(**{f"d{l}": D[l], f"d{i}": q, f"d{j}": q})))
        A.segment(f"ruling{l}", f"mid{l}", "tip", depth(at(**{f"d{l}": D[l], f"d{i}": q, f"d{j}": q})), depth((q, q, q)), D[l] - r)
        A.vertex(f"P{i}{l}", depth(at(**{f"d{l}": D[l], f"d{j}": r})))
        A.vertex(f"P{j}{l}", depth(at(**{f"d{l}": D[l], f"d{i}": r})))
        A.vertex(f"V{l}", depth(at(**{f"d{i}": D[i], f"d{j}": D[j]})))
    A.vertex("W", depth(D))
    for s in range(3):
        i, j = others[s]
        srf = _crease_patch(r, s, i, j, band, dims)
        la, lb = D[j] - r, D[i] - r
        top = la + band + lb
        A.edge(f"contact{s}", f"P{s}{j}", f"P{s}{i}", srf.UIso(0.0), 0.0, top)
        A.edge(f"arc{s}{j}", f"P{s}{j}", f"mid{j}", srf.VIso(0.0))
        A.edge(f"arc{s}{i}", f"P{s}{i}", f"mid{i}", srf.VIso(top))
        uses = [
            (f"arc{s}{j}", True, (0, 0), (1, 0)),
            (f"ruling{j}", True, (1, 0), (1, la)),
            (f"ruling{i}", False, (1, top), (1, la + band)),
            (f"arc{s}{i}", False, (0, top), (1, top)),
            (f"contact{s}", False, (0, 0), (0, top)),
        ]
        if band:
            A.pole(f"pole{s}", "tip", la, la + band)
            uses.insert(2, (f"pole{s}", True, (1, la), (1, la + band)))
        A.patch(srf, uses)
    _flat_faces(A, r, dims, lambda l, i, j: [(f"arc{i}{l}", True), (f"arc{j}{l}", False)], lambda s: [(f"contact{s}", True)])
    return A.solid()


def _flat_faces(A, r, dims, arcs, contact):
    """The six planes of the box: three supports, each bounded by
    ``contact(s)``, three far faces, each with ``arcs(l, i, j)`` running from
    face i to face j."""
    from OCP.BRep import BRep_Tool

    c, D = _corner(r, dims)
    others = {0: (1, 2), 1: (0, 2), 2: (0, 1)}
    at = lambda v: BRep_Tool.Pnt_s(A.v[v])  # noqa: E731
    xyz = lambda v: np.array([at(v).X(), at(v).Y(), at(v).Z()])  # noqa: E731
    for l in range(3):
        for s in others[l]:
            A.segment(f"side{s}{l}", f"P{s}{l}", f"V{s}", xyz(f"P{s}{l}"), xyz(f"V{s}"))  # on face s and the far face l
        A.segment(f"back{l}", f"V{l}", "W", xyz(f"V{l}"), xyz("W"))
    for s in range(3):
        i, j = others[s]
        A.plane(c + r * N[s], N[s], [*contact(s), (f"side{s}{i}", True), (f"side{s}{j}", False)])
    for l in range(3):
        i, j = others[l]
        A.plane(c + (r - D[l]) * N[l], -N[l], [*arcs(l, i, j), (f"side{j}{l}", True), (f"back{j}", True), (f"back{i}", False), (f"side{i}{l}", False)])


def rounded_corner_one_face(r, dims=BOX):
    """KNOWN GOOD. The exact corner (three cylinders and a sphere octant)
    with two of the cylinders and the octant stitched into one patch, tangent
    across both joins but only C0 as stored. The third cylinder is a face of
    its own."""
    c, D = _corner(r, dims)
    cs, w = _arc(math.pi / 4)
    # u: angle from N[0] to the horizontal. v: along the blend of (0, 1) from
    # the far face, round N[0] through 90 degrees, out along the blend of (0, 2).
    ring = lambda n: c + r * (np.outer(cs[:, 0], N[0]) + np.outer(cs[:, 1], n))  # noqa: E731
    far_a, a = _homogeneous(ring(N[1]) - (D[2] - r) * N[2], w), _homogeneous(ring(N[1]), w)
    far_b, b = _homogeneous(ring(N[2]) - (D[1] - r) * N[1], w), _homogeneous(ring(N[2]), w)
    mid = _homogeneous(ring(N[1] + N[2]), w) * math.cos(math.pi / 4)
    srf = _surface_from_rows([far_a, (far_a + a) / 2, a, mid, b, (b + far_b) / 2, far_b], (0.0, 1.0, 2.0, 3.0), (3, 2, 2, 3), 2)
    A = Assembly()
    P = {
        "top": c + r * N[0], "Q1": c + r * N[1], "Q2": c + r * N[2],
        "P02": c + r * N[0] - (D[2] - r) * N[2], "P12": c + r * N[1] - (D[2] - r) * N[2],
        "P01": c + r * N[0] - (D[1] - r) * N[1], "P21": c + r * N[2] - (D[1] - r) * N[1],
        "P10": c + r * N[1] - (D[0] - r) * N[0], "P20": c + r * N[2] - (D[0] - r) * N[0],
    }
    corner = c + r * N.sum(0)
    P |= {f"V{l}": corner - sum(D[k] * N[k] for k in range(3) if k != l) for l in range(3)}
    P["W"] = corner - sum(D[k] * N[k] for k in range(3))
    for k, p in P.items():
        A.vertex(k, p)
    A.edge("arc2", "P02", "P12", srf.VIso(0.0))
    A.edge("arc1", "P01", "P21", srf.VIso(3.0))
    A.segment("c02", "P02", "top", P["P02"], P["top"])
    A.segment("c01", "top", "P01", P["top"], P["P01"])
    A.segment("c12", "P12", "Q1", P["P12"], P["Q1"])
    A.segment("c21", "Q2", "P21", P["Q2"], P["P21"])
    A.edge("equator", "Q1", "Q2", srf.UIso(1.0), 1.0, 2.0)
    A.pole("pole", "top", 1.0, 2.0)
    A.patch(
        srf,
        [
            ("arc2", True, (0, 0), (1, 0)),
            ("c12", True, (1, 0), (1, 1)),
            ("equator", True, (1, 1), (1, 2)),
            ("c21", True, (1, 2), (1, 3)),
            ("arc1", False, (0, 3), (1, 3)),
            ("c01", False, (0, 2), (0, 3)),
            ("pole", False, (0, 1), (0, 2)),
            ("c02", False, (0, 0), (0, 1)),
        ],
    )
    # The third blend, hanging from the equator, as a patch of the same kind.
    down = lambda p: p - (D[0] - r) * N[0]  # noqa: E731
    ring3 = np.array([c + r * N[1], c + r * (N[1] + N[2]), c + r * N[2]])
    wr = np.array([1.0, math.cos(math.pi / 4), 1.0])
    third = _surface_from_rows([_homogeneous(down(ring3), wr), _homogeneous(ring3, wr)], (0.0, 1.0), (2, 2), 1)
    A.segment("c10", "Q1", "P10", P["Q1"], P["P10"])
    A.segment("c20", "Q2", "P20", P["Q2"], P["P20"])
    A.edge("arc0", "P10", "P20", third.VIso(0.0))
    A.patch(
        third,
        [
            ("equator", False, (0, 1), (1, 1)),
            ("c10", True, (0, 1), (0, 0)),
            ("arc0", True, (0, 0), (1, 0)),
            ("c20", False, (1, 1), (1, 0)),
        ],
    )
    contact = {0: [("c02", True), ("c01", True)], 1: [("c12", True), ("c10", True)], 2: [("c21", False), ("c20", True)]}
    _flat_faces(A, r, dims, lambda l, i, j: [(f"arc{l}", True)], lambda s: contact[s])
    return A.solid()


# ---- one crease of constant width ---------------------------------------------------


def bent_top_base(beta, dims=(30.0, 20.0, 20.0)):
    """A prism whose two front faces meet in a vertical edge, turning by
    ``beta`` there. That edge is x = y = 0 and the top is z = H."""
    L, W, H = dims
    d1, d2 = _bent_directions(beta)
    m = np.array([0.0, 1.0, 0.0])
    p = [-L * d1, np.zeros(3), L * d2, L * d2 + W * m, -L * d1 + W * m]
    poly = BRepBuilderAPI_MakePolygon()
    for q in p:
        poly.Add(_pnt(q))
    poly.Close()
    return BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(poly.Wire(), True).Face(), gp_Vec(0, 0, H)).Shape()


def _bent_directions(beta):
    """Unit vectors along the two front edges, in the order of increasing x."""
    h = beta / 2
    return np.array([math.cos(h), -math.sin(h), 0.0]), np.array([math.cos(h), math.sin(h), 0.0])


def bent_top_locators(beta, dims=(30.0, 20.0, 20.0)):
    L, _, H = dims
    up = np.array([0.0, 0.0, H])
    d1, d2 = _bent_directions(beta)
    out = [{"midpoint": list(up + s * L / 2 * d), "tangent": list(d)} for s, d in ((-1, d1), (1, d2))]
    return out + [{"midpoint": [0.0, 0.0, H / 2], "tangent": [0.0, 0.0, 1.0]}]


def bent_top_band_face(r, beta, band=0.0, dims=(30.0, 20.0, 20.0), reach=(10.0, 13.7)):
    """KNOWN BAD, a single face and not a solid: the blends of the two front
    top edges of ``bent_top_base``, run on into each other, with the crease
    between them smoothed by a parabola of the same length ``band`` all the
    way from the top (where the crease angle is 0) to the front (``beta``).
    """
    _, _, H = dims
    d1, d2 = _bent_directions(beta)
    up = np.array([0.0, 0.0, 1.0])
    cs, w = _arc(math.pi / 4)
    n1, n2 = np.cross(d1, up), np.cross(d2, up)  # outward normals of the front faces
    # The section of the first blend, slid along it onto the plane x = 0.
    sec = r * (np.outer(cs[:, 0], up) + np.outer(cs[:, 1], n1)) - r * (up + n1) + H * up
    crease = sec - np.outer(sec[:, 0] / d1[0], d1)
    leg = band / _parabola_length(beta)
    ra, rb = reach  # unequal, so that no uniform grid has a point in the band by luck
    far_a, far_b = crease - ra * d1, crease + rb * d2
    rows = [_homogeneous(x, w) for x in (far_a, crease, far_b)]
    if not band:
        srf = _surface_from_rows(rows, (0.0, ra, ra + rb), (2, 1, 2), 1)
        top = ra + rb
    else:
        a, b = _homogeneous(crease - leg * d1, w), _homogeneous(crease + leg * d2, w)
        la, top = ra - leg, ra + rb - 2 * leg + band
        srf = _surface_from_rows([rows[0], (rows[0] + a) / 2, a, rows[1], b, (b + rows[2]) / 2, rows[2]], (0.0, la, la + band, top), (3, 2, 2, 3), 2)
    return BRepBuilderAPI_MakeFace(srf, 0.0, 1.0, 0.0, top, 1e-7).Face()


def _parabola_length(beta):
    """Length of the quadratic Bezier rounding a turn of ``beta``, for legs
    of length 1."""
    x, wx = np.polynomial.legendre.leggauss(40)
    t = (x + 1) / 2
    d1, d2 = _bent_directions(beta)
    v = 2 * ((1 - t)[:, None] * d1 + t[:, None] * d2)
    return float((wx / 2 * np.linalg.norm(v, axis=1)).sum())
