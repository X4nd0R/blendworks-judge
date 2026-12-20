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
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Elips, gp_Pnt, gp_Trsf, gp_Vec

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
