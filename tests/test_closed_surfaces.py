"""Closed free-form surfaces that aren't flagged periodic
(docs/judge-design.md D-35, docs/oracle-review-2.md N4).

The surface's parameter window has two ends that are the same curve in
space. A point next to it can be seeded on the wrong side, and the search
must not stop there: F2 used to read a normal 0.05 rad off.
"""

import numpy as np
import pytest
from OCP.BRepPrimAPI import BRepPrimAPI_MakeTorus

from fixtures.bad import is_cylindrical, slid_face_surface
from fixtures.builders import (
    as_open_nurbs,
    filleted_box,
    sliced_cylinder,
    sliced_cylinder_locator,
    turned_locator,
    turned_part,
    turned_part_kinked,
)
from fixtures.cases import context, fillet_case, single_edge_case
from judge.brep import BrepModel
from judge.checks import all_checks
from judge.checks.base import ERROR, FAIL, PASS, run_check
from judge.checks.fillet import SEAM_SAMPLES, _interior_params
from judge.checks.fillet_analysis import AnalysisError, angle_between, normals_at
from occt_ref import occt_fillet

all_checks()
R = 2.0
IDS = ["V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "F6", "F7"]


def ctx_for(result):
    return context(result, case=fillet_case(R, [turned_locator("junction")]), base_shape=turned_part())


def closed_faces(model):
    return [f for f in model.faces if f.surface.kind.startswith("sampled") and any(f.surface._closed_directions())]


# ---- F2 on exact shapes -------------------------------------------------------------


def test_exact_closed_blend_passes_everything():
    ctx = ctx_for(as_open_nurbs(turned_part(concave_r=R)))
    assert len(closed_faces(ctx.result)) == 3  # blend, boss, plate rim
    assert all(f.surface.u_period is None and f.surface.v_period is None for f in ctx.result.faces)
    res = {c: run_check(c, ctx) for c in IDS}
    assert {c: r.status for c, r in res.items()} == {c: PASS for c in IDS}
    assert res["F2"].measured["max_angle"] < 1e-9
    assert len(res["F2"].measured["contact_seams"]) == 2


def test_a_real_kink_on_a_closed_blend_still_fails_and_reads_true():
    res = run_check("F2", ctx_for(as_open_nurbs(turned_part_kinked(R, 1e-3))))
    assert res.status == FAIL
    (seam,) = res.measured["failed"]
    assert seam["max_angle"] == pytest.approx(1e-3, rel=1e-6)  # the same all round, so no sample is off


# ---- the projection itself ----------------------------------------------------------


@pytest.mark.parametrize("off", [0.0, 0.3, -0.3])
def test_projection_next_to_the_closure_matches_the_torus(off):
    """A whole torus, closed both ways and flagged neither way, against the
    closed-form torus: points on both sides of each closure and of the point
    where the two cross."""
    shape = BRepPrimAPI_MakeTorus(10.0, 3.0).Shape()
    (exact,), (patch,) = BrepModel(shape).faces, BrepModel(as_open_nurbs(shape)).faces
    assert patch.surface._closed_directions() == (True, True)
    near = np.array([-0.07, -0.02, -1e-6, 0.0, 1e-6, 0.02, 0.07])
    a, b = (x.ravel() for x in np.meshgrid(near, near))
    c = np.linspace(0.3, 6.0, len(a))
    P, N, _ = exact.outward(np.concatenate([a, a, c]), np.concatenate([b, c, b]))
    _, _, foot, d = patch.surface.project(P + off * N)
    assert np.abs(foot - P).max() < 1e-9
    assert np.abs(d - abs(off)).max() < 1e-9


def test_open_surfaces_are_not_taken_for_closed():
    for f in BrepModel(as_open_nurbs(filleted_box(4.0))).faces:
        assert f.surface._closed_directions() == (False, False)


# ---- a foot that isn't at the point is an error, not a measurement ------------------------


def test_a_normal_from_the_wrong_place_is_an_error():
    f = BrepModel(filleted_box(4.0)).faces[0]
    _, P, N = f.sample(n_min=20)
    assert np.allclose(normals_at(f, P + 1e-6 * N, 1e-5), N)
    with pytest.raises(AnalysisError, match="away from itself"):
        normals_at(f, P + 1e-3 * N, 1e-5)


def test_f2_reports_an_error_when_a_seam_is_far_off_its_face():
    # The blend's surface moved 0.1 mm sideways under its own pcurves: the
    # seam isn't on it any more. F3 fails it; F2 must not pass judgement.
    ctx = context(slid_face_surface(filleted_box(4.0), is_cylindrical, (0, 0.1, 0)), case=single_edge_case(4.0))
    assert run_check("F2", ctx).status == ERROR
    assert run_check("F3", ctx).status == FAIL


# ---- stock OCCT: is F2 reading the surface? ------------------------------------------------


def _agrees_with_pcurve_normals(r, tilt):
    """F2's angle on every contact seam, against the angle between normals
    taken through the faces' own pcurves, where no projection is involved."""
    base, loc = sliced_cylinder(tilt=tilt), sliced_cylinder_locator(tilt=tilt)
    ctx = context(occt_fillet(base, r, [loc]), case=fillet_case(r, [loc]), base_shape=base)
    seams = run_check("F2", ctx).measured["contact_seams"]
    assert len(seams) == 2
    for s in seams:
        ts = _interior_params(ctx.result.edges[s["edge"]], SEAM_SAMPLES)
        n = []
        for i in s["faces"]:
            f = ctx.result.faces[i]
            (bc,) = [b for b in f.boundary if b.edge_index == s["edge"]]
            uv, _ = bc.eval_uv(ts)
            n.append(f.outward(uv[:, 0], uv[:, 1])[1])
        assert s["max_angle"] == pytest.approx(float(angle_between(*n).max()), abs=0.2 * ctx.tol.angle_tol)


def test_stock_closed_blend_is_read_where_it_is():
    _agrees_with_pcurve_normals(1.5, 0.5)  # was 0.0497 rad


@pytest.mark.corpus
@pytest.mark.parametrize("r, tilt", [(r, 0.5) for r in (0.5, 1.0, 2.0, 2.5, 3.0, 4.0)] + [(2.0, t) for t in (0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8)])
def test_the_rest_of_the_reviews_sweep(r, tilt):
    _agrees_with_pcurve_normals(r, tilt)
