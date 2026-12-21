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
