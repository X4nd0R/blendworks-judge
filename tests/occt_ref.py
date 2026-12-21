"""Stock OCCT fillets, used as 'should pass, else it's a finding' inputs.

OCCT is the system under test here, not a reference: a failure of these
inputs is recorded in atlas/, never fixed by loosening a check.
"""

from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.GeomAPI import GeomAPI_ProjectPointOnCurve
from OCP.gp import gp_Pnt


def occt_fillet(shape, r, locators):
    """Fillet the edges that pass through a locator midpoint. (Selection for
    test set-up only; the Judge itself uses the geometric locator.)"""
    return occt_fillet_groups(shape, [(r, locators)])


def occt_fillet_groups(shape, groups):
    """One simultaneous fillet with per-edge radii: [(radius, locators)]."""
    mk = BRepFilletAPI_MakeFillet(shape)
    pairs = [(r, l) for r, ls in groups for l in ls]
    radii = [r for r, _ in pairs]
    want = [tuple(l["midpoint"]) for _, l in pairs]
    found = set()
    ex = TopExp_Explorer(shape, TopAbs_EDGE)
    while ex.More():
        e = TopoDS.Edge(ex.Current())
        c = BRepAdaptor_Curve(e)
        for i, w in enumerate(want):
            proj = GeomAPI_ProjectPointOnCurve(gp_Pnt(*w), BRep_Tool.Curve_s(e, 0.0, 0.0), c.FirstParameter(), c.LastParameter())
            if i not in found and proj.NbPoints() and proj.LowerDistance() < 1e-9:
                mk.Add(radii[i], e)
                found.add(i)
        ex.Next()
    assert len(found) == len(want), "test set-up: an edge wasn't found"
    return mk.Shape()
