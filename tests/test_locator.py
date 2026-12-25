import math

import numpy as np
import pytest
from OCP.gp import gp_Pnt, gp_Vec

from fixtures.builders import box, cylinder_on_plate, ellipse_arc_prism, rotation, transformed
from judge.brep import BrepModel
from judge.cases import EdgeLocator, LocatorError, locate_all, locate_edge
from judge.geom.curves import arc_length, param_at_arc_fraction

TOL = 1e-4


def L(mid, tan):
    t = np.asarray(tan, float)
    return EdgeLocator(tuple(map(float, mid)), tuple(t / np.linalg.norm(t)))


BOX_EDGES = [
    L(m, t)
    for m, t in [
        ((20, 0, 0), (1, 0, 0)), ((20, 30, 0), (1, 0, 0)), ((20, 0, 20), (1, 0, 0)), ((20, 30, 20), (1, 0, 0)),
        ((0, 15, 0), (0, 1, 0)), ((40, 15, 0), (0, 1, 0)), ((0, 15, 20), (0, 1, 0)), ((40, 15, 20), (0, 1, 0)),
        ((0, 0, 10), (0, 0, 1)), ((40, 0, 10), (0, 0, 1)), ((0, 30, 10), (0, 0, 1)), ((40, 30, 10), (0, 0, 1)),
    ]
]


def test_every_box_edge_resolves_uniquely():
    m = BrepModel(box())
    found = locate_all(m, BOX_EDGES, TOL)
    assert sorted(f.edge_index for f in found) == list(range(12))
    assert max(f.distance for f in found) < 1e-12


def test_tangent_sign_does_not_matter():
    m = BrepModel(box())
    a = locate_edge(m, L((20, 0, 20), (1, 0, 0)), TOL)
    b = locate_edge(m, L((20, 0, 20), (-1, 0, 0)), TOL)
    assert a.edge_index == b.edge_index


def test_tangent_breaks_ties_between_nearby_edges():
    m = BrepModel(box())
    # tol=23 admits the target x-edge (d=0), the z-edge at (0,0,10) (d=22.4)
    # and the parallel x-edge at (20,0,0) (d=20). The tangent rules out the
    # z-edge but can't separate the two x-edges: ambiguous, so an error.
    with pytest.raises(LocatorError, match="ambiguous"):
        locate_edge(m, L((20, 0, 20), (1, 0, 0)), 23.0)
    # (10, 7.5, 20) is 12.5 from both the x-edge midpoint (20,0,20) and the
    # y-edge midpoint (0,15,20), and nothing else is within 13: the tangent
    # alone decides.
    fx = locate_edge(m, L((10, 7.5, 20), (1, 0, 0)), 13.0)
    fy = locate_edge(m, L((10, 7.5, 20), (0, 1, 0)), 13.0)
    assert np.allclose(fx.ref_point, (20, 0, 20)) and np.allclose(fy.ref_point, (0, 15, 20))
    # Nothing parallel to y nearby: the best candidate's tangent is rejected.
    with pytest.raises(LocatorError, match="tangent"):
        locate_edge(m, L((20, 0, 20), (0, 1, 0)), 15.0)


def test_rejects_far_and_wrong_tangent():
    m = BrepModel(box())
    with pytest.raises(LocatorError, match="no edge"):
        locate_edge(m, L((20, 0, 20.001), (1, 0, 0)), TOL)
    with pytest.raises(LocatorError, match="tangent"):
        locate_edge(m, L((20, 0, 20), (0.0, 0.0, 1.0)), TOL)


def test_duplicate_locators_rejected():
    m = BrepModel(box())
    with pytest.raises(LocatorError, match="same edge"):
        locate_all(m, [BOX_EDGES[2], L((20, 0, 20), (-1, 0, 0))], TOL)


def test_survives_rigid_motion():
    tr = rotation()
    m = BrepModel(transformed(box(), tr))
    locs = []
    for loc in BOX_EDGES:
        p = gp_Pnt(*loc.midpoint).Transformed(tr)
        t = gp_Vec(*loc.tangent).Transformed(tr)
        locs.append(L((p.X(), p.Y(), p.Z()), (t.X(), t.Y(), t.Z())))
    found = locate_all(m, locs, TOL)
    assert len({f.edge_index for f in found}) == 12
    assert max(f.distance for f in found) < 1e-10


def test_closed_circular_edge_uses_any_point_on_curve():
    R = 5.0
    m = BrepModel(cylinder_on_plate(R=R))
    centre = np.array([20.0, 15.0, 4.0])
    for ang in (0.3, 2.0, 4.4):
        p = centre + R * np.array([math.cos(ang), math.sin(ang), 0.0])
        t = (-math.sin(ang), math.cos(ang), 0.0)
        e = locate_edge(m, L(p, t), TOL)
        assert m.edges[e.edge_index].closed
        assert e.distance < 1e-12


def test_open_edge_uses_arc_length_midpoint_not_parametric():
    a, b = 10.0, 4.0
    m = BrepModel(ellipse_arc_prism(a, b))
    curved = [e for e in m.edges if not e.degenerated and len(e.polyline) > 2]  # the two ellipse arcs
    assert curved, "expected elliptical edges"
    e = curved[0]
    # Brute-force arc-length midpoint from a very fine polyline
    t = np.linspace(e.t0, e.t1, 200001)
    pts = e.points(t)
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))])
    mid = pts[np.searchsorted(s, s[-1] / 2)]
    assert abs(arc_length(e) - s[-1]) < 1e-6
    tm = param_at_arc_fraction(e, 0.5)
    assert np.linalg.norm(e.points([tm])[0] - mid) < 1e-4
    # The parametric midpoint is far from it on this ellipse
    assert np.linalg.norm(e.points([(e.t0 + e.t1) / 2])[0] - mid) > 0.1
    D1 = e.eval_d2([tm])[1][0]
    found = locate_edge(m, L(e.points([tm])[0], D1), TOL)
    assert found.edge_index == e.index
