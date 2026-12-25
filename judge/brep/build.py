"""Base solids for the case generator.

Like transform.py this *makes inputs*: plain primitives, never a fillet and
never anything a result is compared with."""

from __future__ import annotations

from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.gp import gp_Pnt


def make_box(dims):
    """The box [0, dx] x [0, dy] x [0, dz]."""
    dx, dy, dz = (float(d) for d in dims)
    if not min(dx, dy, dz) > 0:
        raise ValueError("box dimensions must be > 0")
    return BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), dx, dy, dz).Shape()
