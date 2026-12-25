"""Fixture shapes for the Judge's own tests.

Known-good fillet results here are built *by construction* (a 2D profile
with an exact tangent arc, extruded), not by OCCT's fillet algorithm, so a
check that passes them isn't passing OCCT's opinion of itself. OCCT is used
only as a modelling tool for primitives, prisms and booleans, whose results
are exact analytic surfaces we can reason about.
"""

from __future__ import annotations

import math

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Transform,
)
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism
from OCP.GC import GC_MakeArcOfCircle, GC_MakeArcOfEllipse, GC_MakeSegment
from OCP.gp import gp_Ax1, gp_Ax2, gp_Ax3, gp_Dir, gp_Elips, gp_Pnt, gp_Trsf, gp_Vec

BOX = (40.0, 30.0, 20.0)  # L (x), W (y), H (z)


def P(y, z, x=0.0):
    return gp_Pnt(x, y, z)


def box(L=BOX[0], W=BOX[1], H=BOX[2]):
    return BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), L, W, H).Shape()


def _edge(seg):
    kind = seg[0]
    if kind == "line":
        _, a, b = seg
        return BRepBuilderAPI_MakeEdge(GC_MakeSegment(P(*a), P(*b)).Value()).Edge()
    if kind == "arc":
        _, a, m, b = seg
        return BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(P(*a), P(*m), P(*b)).Value()).Edge()
    raise ValueError(kind)


def profile_prism(segments, L=BOX[0]):
    """Extrude a closed (y, z) profile at x=0 along +x by L."""
    wire = BRepBuilderAPI_MakeWire()
    for s in segments:
        wire.Add(_edge(s))
    face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(L, 0, 0)).Shape()


def box_edge_locator(L=BOX[0], H=BOX[2]):
    """The front-top edge y=0, z=H, running along x."""
    return {"midpoint": [L / 2, 0.0, H], "tangent": [1.0, 0.0, 0.0]}


def filleted_box(r, L=BOX[0], W=BOX[1], H=BOX[2], corner=None, z0=0.0):
    """Box [0,L]x[0,W]x[z0,H] with the front-top edge (y=0, z=H) rounded.

    ``corner`` replaces the exact quarter arc with arbitrary segments from
    (r, H) on the top face to (0, H - r) on the front face, to build
    known-bad variants.
    """
    if corner is None:
        c = (r, H - r)
        m = (c[0] - r / math.sqrt(2), c[1] + r / math.sqrt(2))
        corner = [("arc", (r, H), m, (0.0, H - r))]
    segs = [
        ("line", (0.0, z0), (W, z0)),
        ("line", (W, z0), (W, H)),
        ("line", (W, H), corner[0][1]),
        *corner,
        ("line", corner[-1][-1], (0.0, z0)),
    ]
    return profile_prism(segs, L)


def cylinder_on_plate(R=5.0, h=8.0, plate=(40.0, 30.0, 4.0)):
    """A plate with a cylinder standing on it; the junction is a closed
    circular edge (concave)."""
    pl = box(*plate)
    cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(plate[0] / 2, plate[1] / 2, plate[2]), gp_Dir(0, 0, 1)), R, h).Shape()
    return BRepAlgoAPI_Fuse(pl, cyl).Shape()


def box_with_hole(R=4.0, L=BOX[0], W=BOX[1], H=BOX[2]):
    """Box with a vertical through-hole: genus 1."""
    cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(L / 2, W / 2, -1), gp_Dir(0, 0, 1)), R, H + 2).Shape()
    return BRepAlgoAPI_Cut(box(L, W, H), cyl).Shape()


def ellipse_arc_prism(a=10.0, b=4.0, L=12.0):
    """A prism whose profile has a quarter-ellipse side: its edges along the
    ellipse are parametrised by angle, not arc length."""
    el = gp_Elips(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0), gp_Dir(0, 1, 0)), a, b)
    arc = GC_MakeArcOfEllipse(el, 0.0, math.pi / 2, True).Value()
    w = BRepBuilderAPI_MakeWire()
    w.Add(BRepBuilderAPI_MakeEdge(arc).Edge())
    w.Add(_edge(("line", (0.0, b), (0.0, 0.0))))
    w.Add(_edge(("line", (0.0, 0.0), (a, 0.0))))
    face = BRepBuilderAPI_MakeFace(w.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(L, 0, 0)).Shape()


def rotation(axis=(1.0, 2.0, 0.5), angle=0.7321, origin=(3.0, -2.0, 5.0)):
    t = gp_Trsf()
    t.SetRotation(gp_Ax1(gp_Pnt(*origin), gp_Dir(*axis)), angle)
    return t


def transformed(shape, trsf):
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


# ---- turned parts: closed circular edges, torus fillets --------------------

TURNED = dict(Rp=15.0, tp=4.0, R=5.0, h=12.0)  # plate radius/thickness, boss radius/top


def revolved_profile(points_or_segs):
    """Revolve a closed (rho, z) profile in the xz-plane a full turn about z."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol

    wire = BRepBuilderAPI_MakeWire()
    for seg in points_or_segs:
        if seg[0] == "line":
            _, a, b = seg
            e = GC_MakeSegment(gp_Pnt(a[0], 0, a[1]), gp_Pnt(b[0], 0, b[1])).Value()
        else:
            _, a, m, b = seg
            e = GC_MakeArcOfCircle(gp_Pnt(a[0], 0, a[1]), gp_Pnt(m[0], 0, m[1]), gp_Pnt(b[0], 0, b[1])).Value()
        wire.Add(BRepBuilderAPI_MakeEdge(e).Edge())
    face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
    return BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2 * math.pi).Shape()


def turned_part(concave_r=None, convex_r=None, Rp=TURNED["Rp"], tp=TURNED["tp"], R=TURNED["R"], h=TURNED["h"]):
    """A round plate with a round boss on it, made by revolution.

    ``concave_r`` rounds the boss-to-plate junction (a concave closed edge,
    the fillet adds material); ``convex_r`` rounds the boss's top rim. Both
    fillets are exact tangent arcs, so their faces are exact tori.
    """
    s = math.sqrt(0.5)
    segs = [("line", (0.0, 0.0), (Rp, 0.0)), ("line", (Rp, 0.0), (Rp, tp))]
    if concave_r:
        r = concave_r
        c = (R + r, tp + r)
        segs += [("line", (Rp, tp), (R + r, tp)), ("arc", (R + r, tp), (c[0] - r * s, c[1] - r * s), (R, tp + r))]
        cur = (R, tp + r)
    else:
        segs += [("line", (Rp, tp), (R, tp))]
        cur = (R, tp)
    if convex_r:
        r = convex_r
        c = (R - r, h - r)
        segs += [("line", cur, (R, h - r)), ("arc", (R, h - r), (c[0] + r * s, c[1] + r * s), (R - r, h))]
        cur = (R - r, h)
    else:
        segs += [("line", cur, (R, h))]
        cur = (R, h)
    segs += [("line", cur, (0.0, h)), ("line", (0.0, h), (0.0, 0.0))]
    return revolved_profile(segs)


def turned_locator(which):
    """Locators for the turned part's two circular edges."""
    if which == "junction":
        return {"midpoint": [TURNED["R"], 0.0, TURNED["tp"]], "tangent": [0.0, 1.0, 0.0]}
    return {"midpoint": [TURNED["R"], 0.0, TURNED["h"]], "tangent": [0.0, 1.0, 0.0]}


def transform_locator(loc, trsf):
    p = gp_Pnt(*loc["midpoint"]).Transformed(trsf)
    d = gp_Dir(*loc["tangent"]).Transformed(trsf)
    return {"midpoint": [p.X(), p.Y(), p.Z()], "tangent": [d.X(), d.Y(), d.Z()]}


def rounded_corner_box(r, L=BOX[0], W=BOX[1], H=BOX[2]):
    """Box with the three edges at the (L, 0, H) corner rounded to radius r
    and a spherical corner patch, by construction: the inset solid
    S' = {x <= L-r, y >= r, z <= H-r} grown by a ball of radius r (three
    slabs, three edge cylinders and the corner ball: exactly the points
    within r of S'), cut back to the box. Every surface is exact."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere

    cx, cy, cz = L - r, r, H - r  # corner ball centre
    e = 1.0  # overshoot so nothing ends flush with a box face
    parts = [
        BRepPrimAPI_MakeBox(gp_Pnt(-e, cy, -e), gp_Pnt(L + e, W + e, cz)).Shape(),  # S' grown in +x
        BRepPrimAPI_MakeBox(gp_Pnt(-e, -e, -e), gp_Pnt(cx, W + e, cz)).Shape(),  # grown in -y
        BRepPrimAPI_MakeBox(gp_Pnt(-e, cy, -e), gp_Pnt(cx, W + e, H + e)).Shape(),  # grown in +z
        BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(-e, cy, cz), gp_Dir(1, 0, 0)), r, cx + e).Shape(),  # along x (top-front)
        BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(cx, cy, cz), gp_Dir(0, 1, 0)), r, W + e - cy).Shape(),  # along y (top-right)
        BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(cx, cy, -e), gp_Dir(0, 0, 1)), r, cz + e).Shape(),  # along z (front-right)
        BRepPrimAPI_MakeSphere(gp_Pnt(cx, cy, cz), r).Shape(),
    ]
    tool = parts[0]
    for p in parts[1:]:
        tool = BRepAlgoAPI_Fuse(tool, p).Shape()
    return BRepAlgoAPI_Common(box(L, W, H), tool).Shape()


def corner_locators(L=BOX[0], W=BOX[1], H=BOX[2]):
    """The three edges meeting at (L, 0, H)."""
    return [
        {"midpoint": [L / 2, 0.0, H], "tangent": [1.0, 0.0, 0.0]},
        {"midpoint": [L, W / 2, H], "tangent": [0.0, 1.0, 0.0]},
        {"midpoint": [L, 0.0, H / 2], "tangent": [0.0, 0.0, 1.0]},
    ]


def tilted_arc_box(r, theta, L=BOX[0], W=BOX[1], H=BOX[2]):
    """Front-top edge rounded by an arc tangent to the top face but meeting
    the front face at angle ``theta`` (circle of radius r / cos(theta)
    centred straight below the top contact point)."""
    rho = r / math.cos(theta)
    c = (r, H - rho)
    a_mid = (math.pi / 2 + math.pi - theta) / 2
    mid = (c[0] + rho * math.cos(a_mid), c[1] + rho * math.sin(a_mid))
    end = (0.0, H - rho + rho * math.sin(theta))
    return filleted_box(r, L, W, H, corner=[("arc", (r, H), mid, end)])


def arc_radius_box(r_actual, L=BOX[0], W=BOX[1], H=BOX[2]):
    """Exact tangent quarter arc of radius ``r_actual`` (for cases asking
    for a different radius)."""
    R = r_actual
    c = (R, H - R)
    m = (c[0] - R / math.sqrt(2), c[1] + R / math.sqrt(2))
    return filleted_box(R, L, W, H, corner=[("arc", (R, H), m, (0.0, H - R))])


def wedge_prism(alpha, r=None, L=BOX[0], W=BOX[1], H=BOX[2]):
    """Prism whose front-top edge (along x through (0, H) in (y, z)) has
    interior angle ``alpha`` between the top face and a sloped front face.
    With ``r`` the edge is rounded by the exact tangent arc."""
    fy, fz = math.cos(alpha), -math.sin(alpha)  # down the front face from the edge
    yb = H * math.cos(alpha) / math.sin(alpha)
    if r is None:
        corner = [("line", (W, H), (0.0, H)), ("line", (0.0, H), (yb, 0.0))]
    else:
        d = r / math.tan(alpha / 2)
        b = (1 + fy, fz)
        nb = math.hypot(*b)
        b = (b[0] / nb, b[1] / nb)
        c = (b[0] * r / math.sin(alpha / 2), H + b[1] * r / math.sin(alpha / 2))
        mid = (c[0] - r * b[0], c[1] - r * b[1])
        p_front = (d * fy, H + d * fz)
        corner = [("line", (W, H), (d, H)), ("arc", (d, H), mid, p_front), ("line", p_front, (yb, 0.0))]
    segs = [("line", (yb, 0.0), (W, 0.0)), ("line", (W, 0.0), (W, H)), *corner]
    return profile_prism(segs, L)


# ---- review fixtures (docs/oracle-review.md) --------------------------------


def _profile_edge(seg, x):
    """Like ``_edge`` but at a given x, and with a quadratic Bezier segment
    ("bezier", a, control, b) for deliberately non-circular blends."""
    kind = seg[0]
    if kind == "line":
        _, a, b = seg
        return BRepBuilderAPI_MakeEdge(GC_MakeSegment(P(*a, x), P(*b, x)).Value()).Edge()
    if kind == "arc":
        _, a, m, b = seg
        return BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(P(*a, x), P(*m, x), P(*b, x)).Value()).Edge()
    if kind == "bezier":
        from OCP.collections import Array1_gp_Pnt
        from OCP.Geom import Geom_BezierCurve

        _, a, c, b = seg
        poles = Array1_gp_Pnt(1, 3)
        for i, q in enumerate((a, c, b)):
            poles.SetValue(i + 1, P(*q, x))
        return BRepBuilderAPI_MakeEdge(Geom_BezierCurve(poles)).Edge()
    raise ValueError(kind)


def profile_prism_between(segments, x0, x1):
    """Extrude a closed (y, z) profile from x0 to x1."""
    wire = BRepBuilderAPI_MakeWire()
    for s in segments:
        wire.Add(_profile_edge(s, x0))
    face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(x1 - x0, 0, 0)).Shape()


PARALLEL_MIXED = dict(L=40.0, W=30.0, H=5.0, r_top=2.9, r_bottom=2.0)


def parallel_mixed_locators(L=PARALLEL_MIXED["L"], H=PARALLEL_MIXED["H"]):
    """Front-top and front-bottom edges of the thin box: parallel, no shared
    vertex."""
    return (
        {"midpoint": [L / 2, 0.0, H], "tangent": [1.0, 0.0, 0.0]},
        {"midpoint": [L / 2, 0.0, 0.0], "tangent": [1.0, 0.0, 0.0]},
    )


def parallel_mixed_box(junk_until=None, L=PARALLEL_MIXED["L"], W=PARALLEL_MIXED["W"], H=PARALLEL_MIXED["H"],
                       r_top=PARALLEL_MIXED["r_top"], r_bottom=PARALLEL_MIXED["r_bottom"]):
    """Thin box with the front-top edge rounded at ``r_top`` and the
    front-bottom edge at ``r_bottom``, both by exact tangent arcs.

    With ``junk_until = x`` the top edge keeps its exact arc only for
    x in [junk_until, L]. On [0, junk_until] it gets a parabola through the
    same two contact lines, tangent to both faces there (a quadratic Bezier
    with its middle pole on the sharp edge): smooth, plausible, and not a
    constant-radius blend. Review finding H1.
    """
    s = math.sqrt(0.5)

    def profile(top):
        cb = (r_bottom, r_bottom)
        ct = (r_top, H - r_top)
        if top == "arc":
            blend = ("arc", (r_top, H), (ct[0] - r_top * s, ct[1] + r_top * s), (0.0, H - r_top))
        else:
            blend = ("bezier", (r_top, H), (0.0, H), (0.0, H - r_top))
        return [
            ("line", (r_bottom, 0.0), (W, 0.0)),
            ("line", (W, 0.0), (W, H)),
            ("line", (W, H), (r_top, H)),
            blend,
            ("line", (0.0, H - r_top), (0.0, r_bottom)),
            ("arc", (0.0, r_bottom), (cb[0] - r_bottom * s, cb[1] - r_bottom * s), (r_bottom, 0.0)),
        ]

    if junk_until is None:
        return profile_prism_between(profile("arc"), 0.0, L)
    return BRepAlgoAPI_Fuse(
        profile_prism_between(profile("bezier"), 0.0, junk_until), profile_prism_between(profile("arc"), junk_until, L)
    ).Shape()


LBRACKET = dict(T=8.0, W=30.0, H=20.0, L=40.0)  # leg thickness, leg lengths (y, z), extrusion length (x)


def l_bracket(concave_r=None, T=LBRACKET["T"], W=LBRACKET["W"], H=LBRACKET["H"], L=LBRACKET["L"], chamfer=None):
    """An L-shaped bar extruded along x. Its inner edge (y = z = T) is
    concave and ends on the two end faces. With ``concave_r`` that edge is
    rounded by the exact tangent arc (centre (T + r, T + r)): the fillet adds
    material and runs out through both end faces. With ``chamfer`` = d the
    edge is instead filled by the flat (T + d, T)-(T, T + d): wrong on
    purpose."""
    s = math.sqrt(0.5)
    segs = [("line", (0.0, 0.0), (W, 0.0)), ("line", (W, 0.0), (W, T))]
    if concave_r:
        r = concave_r
        c = (T + r, T + r)
        segs += [("line", (W, T), (T + r, T)), ("arc", (T + r, T), (c[0] - r * s, c[1] - r * s), (T, T + r)), ("line", (T, T + r), (T, H))]
    elif chamfer:
        segs += [("line", (W, T), (T + chamfer, T)), ("line", (T + chamfer, T), (T, T + chamfer)), ("line", (T, T + chamfer), (T, H))]
    else:
        segs += [("line", (W, T), (T, T)), ("line", (T, T), (T, H))]
    segs += [("line", (T, H), (0.0, H)), ("line", (0.0, H), (0.0, 0.0))]
    return profile_prism(segs, L)


def cut_by_plane(shape, point, normal, size=1000.0):
    """``shape`` minus the half-space on the ``normal`` side of the plane
    through ``point`` (a plain boolean with a big box, no filleting)."""
    big = BRepPrimAPI_MakeBox(gp_Pnt(-size, -size, 0.0), gp_Pnt(size, size, 2 * size)).Shape()
    n = gp_Dir(*normal)
    t = gp_Trsf()
    t.SetTransformation(gp_Ax3(gp_Pnt(*point), n), gp_Ax3())
    return BRepAlgoAPI_Cut(shape, transformed(big, t)).Shape()


def l_bracket_locators(T=LBRACKET["T"], W=LBRACKET["W"], L=LBRACKET["L"]):
    """(the concave inner edge, the convex edge on the x = L end face that
    meets it at the vertex (L, T, T))."""
    return (
        {"midpoint": [L / 2, T, T], "tangent": [1.0, 0.0, 0.0]},
        {"midpoint": [L, (T + W) / 2, T], "tangent": [0.0, 1.0, 0.0]},
    )


# ---- twisted wedge: the wedge angle varies along a straight edge ------------------

TWISTED = dict(L=30.0, W=12.0, D=12.0, h0=0.6, h1=1.5)


def _bezier_rows(rows, L, degree=5):
    """Bezier poles and weights over x in [0, L] for curves given in
    homogeneous form: each row is a function x -> (X, Y, Z, w), polynomial
    of degree <= ``degree`` in x. Exact up to rounding (interpolation at
    degree + 1 nodes of a polynomial of that degree)."""
    import numpy as np
    from math import comb

    nodes = 0.5 * (1 - np.cos(np.pi * (np.arange(degree + 1) + 0.5) / (degree + 1)))  # in (0, 1)
    B = np.array([[comb(degree, j) * t**j * (1 - t) ** (degree - j) for j in range(degree + 1)] for t in nodes])
    out = []
    for row in rows:
        H = np.linalg.solve(B, np.array([row(t * L) for t in nodes]))  # homogeneous control points
        out.append((H[:, :3] / H[:, 3:4], H[:, 3]))
    return out


def _bezier_surface(rows, L):
    from OCP.collections import Array2_double, Array2_gp_Pnt
    from OCP.Geom import Geom_BezierSurface

    data = _bezier_rows(rows, L)
    nu, nv = len(data[0][1]), len(data)
    poles, weights = Array2_gp_Pnt(1, nu, 1, nv), Array2_double(1, nu, 1, nv)
    for j, (P, w) in enumerate(data):
        for i in range(nu):
            poles.SetValue(i + 1, j + 1, gp_Pnt(*P[i]))
            weights.SetValue(i + 1, j + 1, float(w[i]))
    return Geom_BezierSurface(poles, weights)


def _bezier_curve_edge(row, L):
    from OCP.collections import Array1_double, Array1_gp_Pnt
    from OCP.Geom import Geom_BezierCurve

    (P, w), = _bezier_rows([row], L)
    poles, weights = Array1_gp_Pnt(1, len(w)), Array1_double(1, len(w))
    for i in range(len(w)):
        poles.SetValue(i + 1, gp_Pnt(*P[i]))
        weights.SetValue(i + 1, float(w[i]))
    return BRepBuilderAPI_MakeEdge(Geom_BezierCurve(poles, weights)).Edge()


def twisted_wedge(r=None, L=TWISTED["L"], W=TWISTED["W"], D=TWISTED["D"], h0=TWISTED["h0"], h1=TWISTED["h1"]):
    """A wedge along the x axis whose angle changes along its sharp edge.

    At station x the cross-section is the triangle V = (0, 0), A = (W, 0),
    B = D (cos t, sin t) in (y, z), with tan(t / 2) = h(x) = h0 + (h1 - h0) x / L.
    The bottom (through V and A) is the plane z = 0; the face through V and B
    is a twisted ruled surface, exactly a polynomial patch because cos t and
    sin t are rational in h.

    With ``r`` the sharp edge is replaced by the **edge-normal** blend: in
    every plane x = const, the arc of radius r tangent to both sides of the
    triangle (centre (r / h, r)). In homogeneous form that arc's rational
    quadratic control points are polynomial in x, so the blend is an exact
    rational Bezier patch. No fillet algorithm is involved: surfaces are
    written down from the formulas and sewn into a solid.

    Because the second support twists, its normal is not in the section
    plane, so this blend is *not* the rolling-ball envelope.
    """
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
    from OCP.BRepLib import BRepLib
    from OCP.TopoDS import TopoDS

    h = lambda x: h0 + (h1 - h0) * x / L  # noqa: E731
    q = lambda x: 1 + h(x) ** 2  # noqa: E731
    # Curves along x, homogeneous (X, Y, Z, w); all polynomial in x.
    V = lambda x: (x * q(x), 0.0, 0.0, q(x))  # noqa: E731
    A = lambda x: (x * q(x), W * q(x), 0.0, q(x))  # noqa: E731
    B = lambda x: (x * q(x), D * (1 - h(x) ** 2), 2 * D * h(x), q(x))  # noqa: E731
    # The blend's three rows: contact on the bottom, the sharp edge (middle
    # control point of every arc), contact on the twisted face.
    C1 = lambda x: (x * h(x), r, 0.0, h(x))  # noqa: E731
    Vh = lambda x: (x * h(x) ** 2, 0.0, 0.0, h(x) ** 2)  # noqa: E731
    C2 = lambda x: (x * h(x) * q(x), r * (1 - h(x) ** 2), 2 * r * h(x), h(x) * q(x))  # noqa: E731

    def pt(row, x):
        X, Y, Z, w = row(x)
        return gp_Pnt(X / w, Y / w, Z / w)

    def seg(a, b):
        return BRepBuilderAPI_MakeEdge(a, b).Edge()

    def face_of(*edges):
        w = BRepBuilderAPI_MakeWire()
        for e in edges:
            w.Add(e)
        return BRepBuilderAPI_MakeFace(w.Wire(), True).Face()

    def patch(*rows):
        return BRepBuilderAPI_MakeFace(_bezier_surface(rows, L), 1e-9).Face()

    faces = [patch(A, B)]  # back
    if r is None:
        faces.append(patch(V, B))  # twisted support, from the sharp edge
        faces.append(face_of(seg(pt(V, 0), pt(V, L)), seg(pt(V, L), pt(A, L)), seg(pt(A, L), pt(A, 0)), seg(pt(A, 0), pt(V, 0))))
        for x in (0.0, L):
            faces.append(face_of(seg(pt(V, x), pt(A, x)), seg(pt(A, x), pt(B, x)), seg(pt(B, x), pt(V, x))))
    else:
        faces.append(patch(C2, B))  # twisted support, from the contact curve
        faces.append(patch(C1, Vh, C2))  # the blend
        faces.append(
            face_of(_bezier_curve_edge(C1, L), seg(pt(C1, L), pt(A, L)), seg(pt(A, L), pt(A, 0)), seg(pt(A, 0), pt(C1, 0)))
        )
        for x in (0.0, L):
            mid = gp_Pnt(x, r / h(x) - r * math.cos(math.atan(h(x))), r - r * math.sin(math.atan(h(x))))
            arc = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(pt(C1, x), mid, pt(C2, x)).Value()).Edge()
            faces.append(face_of(seg(pt(C1, x), pt(A, x)), seg(pt(A, x), pt(B, x)), seg(pt(B, x), pt(C2, x)), arc))
    sew = BRepBuilderAPI_Sewing(1e-6)
    for f in faces:
        sew.Add(f)
    sew.Perform()
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell(sew.SewedShape())).Solid()
    BRepLib.OrientClosedSolid_s(solid)
    return solid


def twisted_wedge_locator(L=TWISTED["L"]):
    return {"midpoint": [L / 2, 0.0, 0.0], "tangent": [1.0, 0.0, 0.0]}


# ---- cylinder sliced by a tilted plane: an elliptical edge, wedge angle varies ------

SLICED = dict(R=10.0, h=40.0, z=25.0, tilt=0.5)


def sliced_cylinder(R=SLICED["R"], h=SLICED["h"], z=SLICED["z"], tilt=SLICED["tilt"]):
    """Cylinder about the z axis, top cut off by the plane through (0, 0, z)
    with normal (0, sin tilt, cos tilt). The cut leaves one elliptical edge
    between a plane and a cylinder; the angle between them varies around it."""
    cyl = BRepPrimAPI_MakeCylinder(R, h).Shape()
    return cut_by_plane(cyl, (0.0, 0.0, z), (0.0, math.sin(tilt), math.cos(tilt)))


def sliced_cylinder_locator(phi=1.0, R=SLICED["R"], z=SLICED["z"], tilt=SLICED["tilt"]):
    k = math.tan(tilt)
    d = (-R * math.sin(phi), R * math.cos(phi), -k * R * math.cos(phi))
    n = math.sqrt(sum(c * c for c in d))
    return {"midpoint": [R * math.cos(phi), R * math.sin(phi), z - k * R * math.sin(phi)], "tangent": [c / n for c in d]}


# ---- fixtures the oracle review asked for (docs/oracle-review.md §3) ---------------

HALF_ROUND = dict(Rc=6.0, L=40.0)


def half_round_bar(r=None, Rc=HALF_ROUND["Rc"], L=HALF_ROUND["L"]):
    """A half-round bar along x: flat face z = 0 (here: profile coordinate 2
    = 0) under a half cylinder of radius Rc. With ``r`` the edge where the
    flat meets the round at y = +Rc is rounded by the exact arc tangent to
    both: centre (sqrt((Rc - r)^2 - r^2), r), touching the round where the
    line from the axis through the centre meets it. One support curves
    across the fillet's cross-section, so the fillet's footprint on it is
    wider than the flat-wedge estimate r / tan(alpha / 2) (review M2)."""
    if r is None:
        return profile_prism([("line", (-Rc, 0.0), (Rc, 0.0)), ("arc", (Rc, 0.0), (0.0, Rc), (-Rc, 0.0))], L)
    cx = math.sqrt((Rc - r) ** 2 - r**2)
    pc = (cx * Rc / (Rc - r), r * Rc / (Rc - r))  # contact on the round
    v = (cx / (Rc - r), r / (Rc - r) - 1.0)  # from the centre towards the arc's middle
    nv = math.hypot(*v)
    mid = (cx + r * v[0] / nv, r + r * v[1] / nv)
    am = (math.atan2(pc[1], pc[0]) + math.pi) / 2
    return profile_prism(
        [
            ("line", (-Rc, 0.0), (cx, 0.0)),
            ("arc", (cx, 0.0), mid, pc),
            ("arc", pc, (Rc * math.cos(am), Rc * math.sin(am)), (-Rc, 0.0)),
        ],
        L,
    )


def half_round_locator(Rc=HALF_ROUND["Rc"], L=HALF_ROUND["L"]):
    return {"midpoint": [L / 2, Rc, 0.0], "tangent": [1.0, 0.0, 0.0]}


END_ON_SUPPORT = dict(L=40.0, W=8.5, H=20.0, r=4.0)


def end_on_support_locators(L=END_ON_SUPPORT["L"], W=END_ON_SUPPORT["W"], H=END_ON_SUPPORT["H"]):
    """(front-top edge along x, right-back vertical edge along z). They share
    no vertex; the right face (x = L) is a support of the second and the
    face the first one's fillet ends on."""
    return (
        {"midpoint": [L / 2, 0.0, H], "tangent": [1.0, 0.0, 0.0]},
        {"midpoint": [L, W, H / 2], "tangent": [0.0, 0.0, 1.0]},
    )


def end_on_support_box(r=END_ON_SUPPORT["r"], L=END_ON_SUPPORT["L"], W=END_ON_SUPPORT["W"], H=END_ON_SUPPORT["H"]):
    """Thin box with both edges of ``end_on_support_locators`` rounded
    exactly: the box with its front-top edge rounded (an x-extruded profile)
    intersected with a z-extruded profile whose (L, W) corner is rounded.
    The two fillets don't touch (W > 2 r), but the first one ends on the
    right face within 1.25 r of the second edge (review M1)."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common

    s = math.sqrt(0.5)
    c = (L - r, W - r)

    def seg(a, b):
        return BRepBuilderAPI_MakeEdge(GC_MakeSegment(gp_Pnt(*a), gp_Pnt(*b)).Value()).Edge()

    w = BRepBuilderAPI_MakeWire()
    for e in [
        seg((-5, -5, -5), (L, -5, -5)),
        seg((L, -5, -5), (L, W - r, -5)),
        BRepBuilderAPI_MakeEdge(
            GC_MakeArcOfCircle(gp_Pnt(L, W - r, -5), gp_Pnt(c[0] + r * s, c[1] + r * s, -5), gp_Pnt(L - r, W, -5)).Value()
        ).Edge(),
        seg((L - r, W, -5), (-5, W, -5)),
        seg((-5, W, -5), (-5, -5, -5)),
    ]:
        w.Add(e)
    zprism = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(w.Wire(), True).Face(), gp_Vec(0, 0, H + 10)).Shape()
    return BRepAlgoAPI_Common(filleted_box(r, L, W, H), zprism).Shape()


def as_nurbs(shape):
    """The same geometry with every surface and curve stored as a B-spline
    (planes, cylinders, spheres and tori become rational patches)."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert

    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


# ---- bases of the stock-OCCT findings frozen in corpus/visible/rv-* ----------------


def fused_cylinders(R1=6.0, h1=40.0, z1=-20.0, R2=4.0, len2=25.0):
    """A cylinder of radius R1 about the z axis (from z1, height h1) fused
    with one of radius R2 along +x from the origin. The two intersection
    edges are free-form curves between two cylinders."""
    a = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, z1), gp_Dir(0, 0, 1)), R1, h1).Shape()
    b = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), R2, len2).Shape()
    return BRepAlgoAPI_Fuse(a, b).Shape()


PYRAMID = dict(base=20.0, height=15.0)


def square_pyramid(base=PYRAMID["base"], height=PYRAMID["height"]):
    """Square pyramid on the plane y = 0, apex at (base/2, height, base/2)."""
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeWedge

    return BRepPrimAPI_MakeWedge(base, height, base, base / 2, base / 2, base / 2, base / 2).Shape()


def square_pyramid_apex_locators(base=PYRAMID["base"], height=PYRAMID["height"]):
    out = []
    for cx, cz in ((0.0, 0.0), (base, 0.0), (base, base), (0.0, base)):
        d = (base / 2 - cx, height, base / 2 - cz)
        n = math.sqrt(sum(c * c for c in d))
        out.append({"midpoint": [(cx + base / 2) / 2, height / 2, (cz + base / 2) / 2], "tangent": [c / n for c in d]})
    return out


# ---- vertex blends: exact corners, and corners with the vertex blend missing ---------
#
# The *mitred* shapes below are wrong on purpose (docs/oracle-review-2.md N1).
# They live in the Judge's own tests only: never copy the construction into
# corpus/visible, the Atlas, or anything else a kernel session can read.


def _planar_edge_ball_line(n1, n2, r):
    """For a convex edge between planes with outward unit normals n1, n2:
    (offset x from any edge point to the ball-centre line, unit tangent T).
    x solves n1.x = n2.x = -r, T.x = 0."""
    import numpy as np

    n1, n2 = np.asarray(n1, float), np.asarray(n2, float)
    T = np.cross(n1, n2)
    T /= np.linalg.norm(T)
    return np.linalg.solve(np.array([n1, n2, T]), [-r, -r, 0.0]), T


def _half_space(point, outward, size=200.0):
    """A big box filling the half-space on the inner side of a plane."""
    ax = gp_Ax2(gp_Pnt(*map(float, point)), gp_Dir(*[-float(c) for c in outward]))
    t = gp_Trsf()
    t.SetTransformation(gp_Ax3(ax), gp_Ax3())
    return transformed(BRepPrimAPI_MakeBox(gp_Pnt(-size, -size, 0.0), gp_Pnt(size, size, 2 * size)).Shape(), t)


def rounded_wedge(p, n1, n2, r, size=200.0):
    """The wedge between two planes meeting along a line through ``p``, with
    that line rounded by the exact tangent cylinder, all of it running on to
    infinity (``size``) both ways along the edge: everything on the inner
    side of the plane through the centre line and one contact line, or of the
    other, or within r of the centre line."""
    import numpy as np

    p = np.asarray(p, float)
    x, T = _planar_edge_ball_line(n1, n2, r)
    c = p + x
    out = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(*(c - size * T)), gp_Dir(*T)), r, 2 * size).Shape()
    for n in (n1, n2):
        u = p - (c + r * np.asarray(n, float))  # from the contact line towards the sharp edge
        out = BRepAlgoAPI_Fuse(out, _half_space(c, u / np.linalg.norm(u), size)).Shape()
    return out


def mitred(base, edges, r):
    """KNOWN BAD. ``base`` with every edge of ``edges`` = [(point, n1, n2)]
    rounded on its own and its cylinder simply run on past the edge's end
    until the cylinders cut each other: no vertex blend."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common

    out = base
    for p, n1, n2 in edges:
        out = BRepAlgoAPI_Common(out, rounded_wedge(p, n1, n2, r)).Shape()
    return out


_BOX_CORNER_EDGES = (  # same order as corner_locators(): along x, y, z
    ((0, 0, 1), (0, -1, 0)),
    ((0, 0, 1), (1, 0, 0)),
    ((0, -1, 0), (1, 0, 0)),
)


def mitred_corner_box(r, which=(0, 1, 2), L=BOX[0], W=BOX[1], H=BOX[2]):
    """The box with the edges ``which`` of the (L, 0, H) corner rounded and
    run on into each other.

    All three: KNOWN BAD, the corner needs a sphere patch and has creases.
    Two of three: KNOWN GOOD. The third edge stays sharp, so the two blends
    end on each other in a crease that runs into that edge's end."""
    p = (L, 0.0, H)
    return mitred(box(L, W, H), [(p, *_BOX_CORNER_EDGES[i]) for i in which], r)


def _pyramid_faces(base, height):
    """Outward unit normals of the pyramid's four sides, in order around the
    apex; side i and side i + 1 meet in one of the apex edges."""
    k = math.hypot(height, base / 2)
    a, b = height / k, base / 2 / k
    return [(-a, b, 0.0), (0.0, b, -a), (a, b, 0.0), (0.0, b, a)]


def _pyramid_edges(base, height):
    apex = (base / 2, height, base / 2)
    n = _pyramid_faces(base, height)
    return [(apex, n[i], n[(i + 1) % 4]) for i in range(4)]


def mitred_pyramid_apex(r, base=PYRAMID["base"], height=PYRAMID["height"]):
    """KNOWN BAD: the square pyramid's four apex edges, no vertex blend."""
    return mitred(square_pyramid(base, height), _pyramid_edges(base, height), r)


def rounded_pyramid_apex(r, base=PYRAMID["base"], height=PYRAMID["height"]):
    """KNOWN GOOD: the four apex edges rounded with a sphere cap, exact.

    The ball touching all four sides has its centre r / sin(half apex angle)
    below the apex. Its cap covers exactly the directions spanned by the four
    face normals, so take the run-on cylinders and, inside that four-sided
    cone of directions at the centre, cut away everything outside the ball."""
    import numpy as np
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
    from OCP.BRepLib import BRepLib
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeSphere
    from OCP.TopoDS import TopoDS

    n = [np.array(v) for v in _pyramid_faces(base, height)]
    c = np.array([base / 2, height - r / n[0][1], base / 2])
    tips = [c + 3 * r * v for v in n]
    sew = BRepBuilderAPI_Sewing(1e-7)
    for poly in [(c, tips[i], tips[(i + 1) % 4]) for i in range(4)] + [tuple(tips)]:
        w = BRepBuilderAPI_MakePolygon()
        for q in poly:
            w.Add(gp_Pnt(*q))
        w.Close()
        sew.Add(BRepBuilderAPI_MakeFace(w.Wire(), True).Face())
    sew.Perform()
    cone = BRepBuilderAPI_MakeSolid(TopoDS.Shell(sew.SewedShape())).Solid()
    BRepLib.OrientClosedSolid_s(cone)
    # The sphere's seam and poles are turned away from the cap.
    ball = BRepPrimAPI_MakeSphere(gp_Ax2(gp_Pnt(*c), gp_Dir(1, 0, 0), gp_Dir(0, -1, 0)), r).Shape()
    return BRepAlgoAPI_Cut(mitred_pyramid_apex(r, base, height), BRepAlgoAPI_Cut(cone, ball).Shape()).Shape()


# ---- blends that run past the end of their edge (docs/oracle-review-2.md N3) -----------

OBLIQUE_WEDGE = dict(x=22.0, normal=(1.0, -0.35, -0.5))


def oblique_end_wedge(r=None):
    """``twisted_wedge`` sawn off by a plane that leans out over its sharp
    edge. The edge ends at x = 22; further from it the solid goes on, so the
    blend (still the exact edge-normal one, cut by the same plane) reaches
    about 0.6 mm past the edge's end."""
    return cut_by_plane(twisted_wedge(r), (OBLIQUE_WEDGE["x"], 0.0, 0.0), OBLIQUE_WEDGE["normal"])


def oblique_end_wedge_locator():
    return {"midpoint": [OBLIQUE_WEDGE["x"] / 2, 0.0, 0.0], "tangent": [1.0, 0.0, 0.0]}


OBLIQUE_TURNED = dict(point=(1.0, 0.0, 0.0), normal=(1.0, 0.3, 0.4))


def oblique_end_turned_part(concave_r=None):
    """``turned_part`` with a slice sawn off obliquely, so its junction circle
    is an arc with two ends and the (exact, torus) blend runs past both."""
    return cut_by_plane(turned_part(concave_r=concave_r), OBLIQUE_TURNED["point"], OBLIQUE_TURNED["normal"])


def oblique_end_turned_arc():
    """(first, last) angle of the junction arc that is left. On the circle
    of radius R at height tp the cut is a cos(phi) + b sin(phi) = q / R."""
    (a, b, c), (x0, _, _) = OBLIQUE_TURNED["normal"], OBLIQUE_TURNED["point"]
    q = a * x0 - c * TURNED["tp"]
    mid, half = math.atan2(b, a), math.acos(q / (TURNED["R"] * math.hypot(a, b)))
    return mid + half, mid - half + 2 * math.pi


def oblique_end_turned_locator():
    phi, R = sum(oblique_end_turned_arc()) / 2, TURNED["R"]
    return {"midpoint": [R * math.cos(phi), R * math.sin(phi), TURNED["tp"]], "tangent": [-math.sin(phi), math.cos(phi), 0.0]}


# ---- closed surfaces that don't say so (docs/oracle-review-2.md N4) ---------------------


def as_open_nurbs(shape):
    """``as_nurbs`` with the periodic flag taken off every surface: a full
    turn is then an ordinary B-spline patch whose two ends happen to lie on
    each other. Same geometry, same parameters. Kernels build closed blends
    this way."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopLoc import TopLoc_Location
    from OCP.TopoDS import TopoDS

    s = BRepBuilderAPI_Copy(as_nurbs(shape)).Shape()
    ex = TopExp_Explorer(s, TopAbs_FACE)
    while ex.More():
        srf = BRep_Tool.Surface_s(TopoDS.Face(ex.Current()), TopLoc_Location())
        if srf.IsUPeriodic():
            srf.SetUNotPeriodic()  # same handle, so the pcurves stay attached
        if srf.IsVPeriodic():
            srf.SetVNotPeriodic()
        ex.Next()
    return s


def turned_part_kinked(r, theta):
    """``turned_part`` with its junction blend tangent to the plate but
    meeting the boss at angle ``theta`` all the way round (an arc of radius
    r / cos(theta) in the profile, like ``tilted_arc_box``)."""
    Rp, tp, R, h = (TURNED[k] for k in ("Rp", "tp", "R", "h"))
    rho = r / math.cos(theta)
    c = (R + r, tp + rho)
    a = math.pi + theta  # the arc runs from straight down (3 pi / 2) to here
    mid = (a + 1.5 * math.pi) / 2
    end = (R, c[1] + rho * math.sin(a))
    return revolved_profile(
        [
            ("line", (0.0, 0.0), (Rp, 0.0)),
            ("line", (Rp, 0.0), (Rp, tp)),
            ("line", (Rp, tp), (R + r, tp)),
            ("arc", (R + r, tp), (c[0] + rho * math.cos(mid), c[1] + rho * math.sin(mid)), end),
            ("line", end, (R, h)),
            ("line", (R, h), (0.0, h)),
            ("line", (0.0, h), (0.0, 0.0)),
        ]
    )
