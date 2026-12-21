"""Known-bad result shapes, each aimed at a specific check."""

from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
from OCP.GeomAbs import GeomAbs_Line
from OCP.ShapeFix import ShapeFix_ShapeTolerance
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_VERTEX
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shell, TopoDS_Solid
from OCP.TopLoc import TopLoc_Location
from OCP.gp import gp_Pnt, gp_Trsf, gp_Vec

from fixtures.builders import box, transformed


def _faces(shape):
    out, exp = [], TopExp_Explorer(shape, TopAbs_FACE)
    while exp.More():
        out.append(TopoDS.Face(exp.Current()))
        exp.Next()
    return out


def moved_vertex(shape, dx=1e-3, declared_tol=1e-7):
    """Move one vertex off its edges without touching the edges (V1-bad).
    Topology, Euler characteristic and volume are unchanged. With
    ``declared_tol`` >= dx the vertex *declares* a tolerance that covers the
    move, which is all OCCT's own validity check asks for."""
    s = BRepBuilderAPI_Copy(shape).Shape()
    v = TopoDS.Vertex(TopExp_Explorer(s, TopAbs_VERTEX).Current())
    p = BRep_Tool.Pnt_s(v)
    BRep_Builder().UpdateVertex(v, gp_Pnt(p.X() + dx, p.Y(), p.Z()), declared_tol)
    return s


def edge_short_of_vertex(shape, gap, declared_tol, length=None):
    """Stop one straight edge ``gap`` mm short of its end vertex and set
    every vertex tolerance to ``declared_tol``. With declared_tol > gap the
    file is "valid" by its own say-so while its corner is open by ``gap``.
    ``length`` picks the edge (default: the longest straight one)."""
    s = BRepBuilderAPI_Copy(shape).Shape()
    best, exp = None, TopExp_Explorer(s, TopAbs_EDGE)
    while exp.More():
        e = TopoDS.Edge(exp.Current())
        ad = BRepAdaptor_Curve(e)
        if ad.GetType() == GeomAbs_Line:
            n = ad.LastParameter() - ad.FirstParameter()
            if (length is None and (best is None or n > best[0])) or (length is not None and abs(n - length) < 1e-9):
                best = (n, e, ad.FirstParameter(), ad.LastParameter())
        exp.Next()
    _, e, t0, t1 = best
    BRep_Builder().Range(e, t0, t1 - gap)
    ShapeFix_ShapeTolerance().SetTolerance(s, declared_tol, TopAbs_VERTEX)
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


def slid_face_surface(shape, pick, vec):
    """Translate one face's surface by ``vec`` in place, keeping its pcurves
    and every other face. With ``vec`` along a cylinder's axis the face
    covers the same point set, but its boundary (its pcurves evaluated on
    the moved surface) no longer meets its neighbours: an F3 defect that F1,
    F2 and F5 can't see."""
    s = BRepBuilderAPI_Copy(shape).Shape()  # deep copy: geometry too
    for f in _faces(s):
        if pick(f):
            loc = TopLoc_Location()
            BRep_Tool.Surface_s(f, loc).Translate(gp_Vec(*vec))  # same handle, so pcurves stay attached
            return s
    raise ValueError("no face picked")


def dropped_pcurve_surface(shape, pick):
    """Replace one face's surface with a new handle: OCCT keys pcurves by
    surface, so the face's edges lose their pcurves. Reading this must raise
    MalformedShapeError, not crash the process."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.Geom import Geom_CylindricalSurface

    s = BRepBuilderAPI_Copy(shape).Shape()
    for f in _faces(s):
        if pick(f):
            cyl = BRepAdaptor_Surface(f, False).Cylinder()
            BRep_Builder().UpdateFace(f, Geom_CylindricalSurface(cyl), TopLoc_Location(), BRep_Tool.Tolerance_s(f))
            return s
    raise ValueError("no face picked")


def is_cylindrical(face):
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_Cylinder

    return BRepAdaptor_Surface(face).GetType() == GeomAbs_Cylinder
