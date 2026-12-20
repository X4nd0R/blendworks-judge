"""Known-bad result shapes, each aimed at a specific check."""

from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
from OCP.TopAbs import TopAbs_FACE, TopAbs_VERTEX
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shell, TopoDS_Solid
from OCP.gp import gp_Pnt, gp_Trsf, gp_Vec

from fixtures.builders import box, transformed


def _faces(shape):
    out, exp = [], TopExp_Explorer(shape, TopAbs_FACE)
    while exp.More():
        out.append(TopoDS.Face(exp.Current()))
        exp.Next()
    return out


def moved_vertex(shape, dx=1e-3):
    """Move one vertex off its edges without touching the edges (V1-bad).
    Topology, Euler characteristic and volume are unchanged."""
    s = BRepBuilderAPI_Copy(shape).Shape()
    v = TopoDS.Vertex(TopExp_Explorer(s, TopAbs_VERTEX).Current())
    p = BRep_Tool.Pnt_s(v)
    BRep_Builder().UpdateVertex(v, gp_Pnt(p.X() + dx, p.Y(), p.Z()), 1e-7)
    return s


def _solid_from_faces(faces):
    b = BRep_Builder()
    sh = TopoDS_Shell()
    b.MakeShell(sh)
    for f in faces:
        b.Add(sh, f)
    so = TopoDS_Solid()
    b.MakeSolid(so)
    b.Add(so, sh)
    return so


def open_box():
    """A 'solid' whose shell is missing a face (V2-bad: free edges)."""
    return _solid_from_faces(_faces(box())[:-1])


def misoriented_box():
    """Closed shell with one face flipped (V2-bad: edges used twice in the
    same direction)."""
    fs = _faces(box())
    fs[0] = TopoDS.Face(fs[0].Reversed())
    return _solid_from_faces(fs)


def two_boxes():
    """Two disjoint solids in one compound (V4-bad unless expect.solids=2)."""
    t = gp_Trsf()
    t.SetTranslation(gp_Vec(100, 0, 0))
    b = BRep_Builder()
    c = TopoDS_Compound()
    b.MakeCompound(c)
    b.Add(c, box())
    b.Add(c, transformed(box(), t))
    return c


def inside_out_box():
    """Valid topology, negative volume (V4-bad)."""
    return box().Reversed()
