#!/usr/bin/env python3
"""Freeze the stock-OCCT findings of the oracle review into corpus/visible.

    python tools/freeze_review_cases.py            # rewrite the cases
    python tools/freeze_review_cases.py --measure  # also run stock OCCT and
                                                   # rewrite atlas/review-stock-occt.json

These cases were built by hand, not by the generator, so there is no
generator seed to record. This script is the recipe instead: every shape
comes from a deterministic builder in tests/fixtures/builders.py with the
parameters written below, and every locator is derived from the base solid.
Running it again reproduces the case directories.

Stock OCCT is run in-process (BRepFilletAPI_MakeFillet), selecting edges
with the Judge's own locator in the order the case lists them. That is the
reference runner's job in the pipeline; here it only records what the
Atlas entry says.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))

import numpy as np  # noqa: E402

from fixtures import builders as b  # noqa: E402
from judge.brep import BrepModel  # noqa: E402
from judge.brep.transform import transform_shape  # noqa: E402
from judge.cases import Case, EdgeLocator, locate_all  # noqa: E402
from judge.cases.loader import load_case, write_case  # noqa: E402
from judge.checks import SPEC_IDS, all_checks  # noqa: E402
from judge.checks import metamorphic as mm  # noqa: E402
from judge.checks.base import Context, run_check  # noqa: E402
from judge.geom.curves import param_at_arc_fraction  # noqa: E402
from judge.score.eligibility import scoring_eligibility  # noqa: E402
from judge.score.roles import role  # noqa: E402
from judge.tolerances import load_tolerances  # noqa: E402

CORPUS_VERSION = "0.1.0"
VISIBLE = ROOT / "corpus" / "visible"
MEASURED = ROOT / "atlas" / "review-stock-occt.json"


def _loc(model, edge_index, closed_fraction=0.37):
    """A locator for an edge of the base: its arc-length midpoint (any point
    of a closed edge will do; the locator handles those by closest point)."""
    e = model.edges[edge_index]
    t = e.t0 + closed_fraction * (e.t1 - e.t0) if e.closed else param_at_arc_fraction(e, 0.5)
    P, D1, _ = e.eval_d2([t])
    T = D1[0] / np.linalg.norm(D1[0])
    return {"midpoint": [float(x) for x in P[0]], "tangent": [float(x) for x in T]}


def _free_form_edges(model):
    return [e.index for e in model.edges if not e.degenerated and e.analytic is None]


def _fused_cylinder_locators():
    m = BrepModel(b.fused_cylinders())
    return [_loc(m, i) for i in _free_form_edges(m)]


def _oblique_bracket():
    T, L = b.LBRACKET["T"], b.LBRACKET["L"]
    point, normal = (L - 6.0, 0.0, 0.0), (1.0, 0.35, 0.5)
    x_end = point[0] - (normal[1] * T + normal[2] * T) / normal[0]
    return b.cut_by_plane(b.l_bracket(), point, normal), [{"midpoint": [x_end / 2, T, T], "tangent": [1.0, 0.0, 0.0]}]


def recipes():
    """id -> (class, family, params, base shape, [(radius, [locators])])."""
    ob_base, ob_locs = _oblique_bracket()
    thin = dict(L=40.0, W=8.0, H=20.0)
    return {
        "rv-sliced-cylinder-r2": (
            "single_edge", "cylinder_cut_by_tilted_plane", {**b.SLICED, "radius": 2.0},
            b.sliced_cylinder(), [(2.0, [b.sliced_cylinder_locator()])],
        ),
        "rv-fused-cylinders-r1": (
            "boolean_then_fillet", "two_fused_cylinders", {"R1": 6.0, "h1": 40.0, "z1": -20.0, "R2": 4.0, "len2": 25.0, "radius": 1.0},
            b.fused_cylinders(), [(1.0, _fused_cylinder_locators())],
        ),
        "rv-pyramid-apex-r1p5": (
            "vertex_blend", "square_pyramid_apex_4edge", {**b.PYRAMID, "radius": 1.5},
            b.square_pyramid(), [(1.5, b.square_pyramid_apex_locators())],
        ),
        "rv-lbracket-convex-concave-r2": (
            "vertex_blend", "l_bracket_convex_concave_corner", {**b.LBRACKET, "radius": 2.0},
            b.l_bracket(), [(2.0, list(b.l_bracket_locators()))],
        ),
        "rv-lbracket-oblique-end-r2": (
            "single_edge", "l_bracket_concave_oblique_end", {**b.LBRACKET, "cut_point": [34.0, 0.0, 0.0], "cut_normal": [1.0, 0.35, 0.5], "radius": 2.0},
            ob_base, [(2.0, ob_locs)],
        ),
        "rv-twisted-wedge-r2": (
            "single_edge", "twisted_wedge", {**b.TWISTED, "radius": 2.0},
            b.twisted_wedge(), [(2.0, [b.twisted_wedge_locator()])],
        ),
        "rv-thin-box-touching-fillets-r4": (
            "face_consumption", "thin_box_two_fillets_touching", {**thin, "radius": 4.0},
            b.box(thin["L"], thin["W"], thin["H"]), [(4.0, list(b.end_on_support_locators(thin["L"], thin["W"], thin["H"])))],
        ),
    }


def build_case(case_id, recipe) -> tuple[Case, object]:
    cls, family, params, base, groups = recipe
    case = Case.parse(
        {
            "id": case_id,
            "class": cls,
            "family": family,
            "params": params,
            "ops": [{"op": "fillet", "radius": r, "edges": locs} for r, locs in groups],
            "expect": {"outcome": "success", "analytic": None},
            "provenance": "hand",
            "corpus_version": CORPUS_VERSION,
        }
    )
    return case, base


def freeze():
    for case_id, recipe in recipes().items():
        case, base = build_case(case_id, recipe)
        write_case(case, VISIBLE / case_id, base)
        print("wrote", (VISIBLE / case_id).relative_to(ROOT))


# ---- measuring stock OCCT -----------------------------------------------------------


def stock_fillet(base_shape, case: Case, tol):
    """BRepFilletAPI_MakeFillet on the edges the case names, found with the
    Judge's locator and added in the case's order. Returns (shape | None, note)."""
    from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
    from OCP.TopoDS import TopoDS

    model = BrepModel(base_shape)
    mk = BRepFilletAPI_MakeFillet(base_shape)
    for op in case.ops:
        for le in locate_all(model, list(op.edges), tol.locator_tol):
            mk.Add(op.radius, TopoDS.Edge(model.edges[le.edge_index].shape))
    try:
        mk.Build()
        if not mk.IsDone():
            return None, "BRepFilletAPI_MakeFillet: not done"
        return mk.Shape(), ""
    except Exception as ex:  # OCCT raises Standard_Failure subclasses
        return None, f"BRepFilletAPI_MakeFillet raised {type(ex).__name__}"


_KEYS = {
    "V5": ["max_gap"],
    "F1": ["max_residual"],
    "F2": ["max_angle", "max_full_corner_angle"],
    "F3": ["max_gap"],
    "F5": ["kept_faces_max_distance", "far_base_max_distance"],
    "F6": ["max_radius_residual", "max_normal_angle"],
    "F7": ["max_excess", "max_closing_angle"],
    "M1": ["hausdorff_judged"],
    "M2": ["hausdorff_judged"],
    "M3": ["hausdorff_judged"],
}


def measure_case(case_dir: Path) -> dict:
    all_checks()
    tol = load_tolerances()
    loaded = load_case(case_dir)
    case = loaded.case
    from judge.brep.io import read_brep

    base_shape = read_brep(loaded.base_path)
    base = BrepModel(base_shape)
    out = {"eligibility": scoring_eligibility(case, base, tol.locator_tol).status}
    result, note = stock_fillet(base_shape, case, tol)
    if result is None:
        out["runner"] = {"status": "failed", "note": note}
        return out
    out["runner"] = {"status": "ok"}
    variants = {}
    for mid, v in mm.make_variants(case).items():
        vres, _ = stock_fillet(transform_shape(base_shape, v.matrix), v.case, tol)
        variants[mid] = mm.VariantRun(v, None if vres is None else BrepModel(vres))
    ctx = Context(case=case, base=base, result=BrepModel(result), tol=tol, variants=variants)
    checks = {}
    for cid in SPEC_IDS:
        r = run_check(cid, ctx)
        entry = {"status": r.status, "role": role(cid)}
        for k in _KEYS.get(cid, []):
            if isinstance(r.measured.get(k), (int, float)):
                entry[k] = float(f"{r.measured[k]:.3g}")
        if r.status in ("fail", "error"):
            entry["message"] = r.message[:200]
        checks[cid] = entry
    out["checks"] = checks
    out["declared_vertex_tolerance_max"] = float(f"{ctx.result.vertex_declared_tol.max():.3g}")
    return out


def measure():
    from importlib.metadata import version

    data = {"stock_occt": f"cadquery-ocp {version('cadquery-ocp')}", "cases": {}}
    for case_id in recipes():
        t0 = time.time()
        data["cases"][case_id] = measure_case(VISIBLE / case_id)
        print(f"{case_id}: {time.time() - t0:.0f}s", json.dumps(data["cases"][case_id])[:300])
    MEASURED.write_text(json.dumps(data, indent=2) + "\n")
    print("wrote", MEASURED.relative_to(ROOT))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--measure", action="store_true", help="run stock OCCT on every case and rewrite the Atlas numbers")
    args = ap.parse_args()
    freeze()
    if args.measure:
        measure()
