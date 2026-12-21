"""Fillet geometry checks F1-F5 (docs/02_JUDGE_SPEC.md §3B).

All five are measured with our own math (judge/geom) against the base
solid and the case; see judge/checks/fillet_analysis.py for the shared
set-up and docs/judge-design.md §4 for the design decisions.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np

from judge.cases.locator import TANGENT_ANGLE_TOL, candidates
from judge.checks.base import FAIL, NA, PASS, CheckResult, Context, check
from judge.checks.fillet_analysis import (
    angle_between,
    classify,
    fillet_groups,
    normals_at,
    not_applicable,
    signed_distance_to_surface,
)
from judge.checks.blend_math import in_blend_gap
from judge.geom.distance import distance_to_edge, distance_to_model

F1_SAMPLES = 2000  # spec §3B: >= 2,000 points per fillet face
SEAM_SAMPLES = 65  # parameters per result edge for F2/F3 (endpoints included for F3)
F5_SAMPLES = 400  # per face for F5
F5_FAR = 1.5  # x contact distance: base surface beyond this must be unchanged
F4_GAP_FRACTION = 0.5  # sharp edge counts as gone if >= this x ideal gap away

_MAX_LISTED = 20  # cap on per-item detail in ``measured``


def _na(cid, ctx):
    why = not_applicable(ctx)
    return CheckResult(cid, NA, message=why) if why else None


def _cap(items):
    return items[:_MAX_LISTED]


# ---- F1 rolling ball -------------------------------------------------------


@check("F1")
def f1_rolling_ball(ctx: Context) -> CheckResult:
    if (r := _na("F1", ctx)) is not None:
        return r
    an = classify(ctx)
    edges = an.edges
    tol = ctx.tol.radius_tol
    covered: set[int] = set()
    faces_out, failed = [], []
    worst = 0.0
    for fc in an.new_faces:
        rf = ctx.result.faces[fc.face]
        if not fc.near_edges:
            failed.append({"face": fc.face, "reason": "new face near no requested edge"})
            continue
        _, P, N = rf.sample(n_min=F1_SAMPLES)
        best = np.full(len(P), np.inf)
        which = np.full(len(P), -1)
        for k in fc.near_edges:
            e = edges[k]
            C = P - e.convexity * e.radius * N  # ball centre
            target = -e.convexity * e.radius
            res = np.maximum(
                np.abs(signed_distance_to_surface(ctx.base.faces[e.supports[0]], C) - target),
                np.abs(signed_distance_to_surface(ctx.base.faces[e.supports[1]], C) - target),
            )
            better = res < best
            best[better], which[better] = res[better], k
        face_max = float(best.max())
        worst = max(worst, face_max)
        info = {"face": fc.face, "samples": int(len(P)), "max_residual": face_max, "edges": fc.near_edges}
        faces_out.append(info)
        if face_max <= tol:
            covered |= set(int(k) for k in np.unique(which))
            continue
        # A new face that doesn't fit is a failure, always. Whether a case
        # with a legitimately non-rolling-ball patch counts toward the score
        # is decided in judge/score/eligibility.py from the case and the base
        # only (docs/judge-design.md D-18). ``near_mixed_kinds`` is a label
        # for the reader; it never changes the verdict.
        kinds = {(edges[k].radius, edges[k].convexity) for k in fc.near_edges}
        failed.append({**info, "frac_over_tol": float(np.mean(best > tol)), "near_mixed_kinds": len(kinds) > 1})
    missing = [e.locator_index for k, e in enumerate(edges) if k not in covered]
    measured = {
        "max_residual": worst,
        "tol": tol,
        "new_faces": _cap(faces_out),
        "failed": _cap(failed),
        "edges_without_verified_face": missing,
    }
    if failed or missing:
        msg = []
        if failed:
            msg.append(f"{len(failed)} new face(s) fail the rolling-ball test")
        if missing:
            msg.append(f"requested edge(s) {missing} have no verified fillet face")
        return CheckResult("F1", FAIL, measured, "; ".join(msg))
    return CheckResult("F1", PASS, measured)


# ---- seams -------------------------------------------------------------------


def _edge_face_uses(model):
    """edge index -> [(face index, BoundaryCurve)], one entry per pcurve."""
    uses = defaultdict(list)
    for f in model.faces:
        for bc in f.boundary:
            uses[bc.edge_index].append((f.index, bc))
    return uses


def _interior_params(edge, n, ends=False):
    s = np.linspace(0.0, 1.0, n) if ends else (np.arange(n) + 0.5) / n
    return edge.t0 + s * (edge.t1 - edge.t0)


# ---- F2 tangency -----------------------------------------------------------


@check("F2")
def f2_tangency(ctx: Context) -> CheckResult:
    if (r := _na("F2", ctx)) is not None:
        return r
    an = classify(ctx)
    edges = an.edges
    res = ctx.result
    tol = ctx.tol.angle_tol
    need = {(k, s) for k, e in enumerate(edges) for s in e.supports}
    have = set()
    checked, failed, fillet_fillet = [], [], []
    for ei, fs in res.edge_uses.items():
        fset = sorted({f for f, _ in fs})
        if len(fset) != 2 or res.edges[ei].degenerated:
            continue  # V2's business; seams inside one face are smooth by construction
        a, b = (an.face_class(i) for i in fset)
        if a.kind == b.kind == "kept":
            continue
        ts = _interior_params(res.edges[ei], SEAM_SAMPLES)
        P = res.edges[ei].points(ts)
        ang = angle_between(normals_at(res.faces[a.face], P), normals_at(res.faces[b.face], P))
        item = {"edge": ei, "faces": fset, "max_angle": float(ang.max())}
        if a.kind == b.kind == "new":
            # docs/judge-design.md D-19: reported, not scored, in Phase 1.
            fillet_fillet.append(item)
            continue
        new, kept = (a, b) if a.kind == "new" else (b, a)
        contacts = {
            (k, s) for k in new.near_edges for s in edges[k].supports if s in kept.base_faces
        }
        if not contacts:
            continue  # fillet ends against a face it doesn't roll on (e.g. an end cap)
        checked.append(item)
        if item["max_angle"] <= tol:
            have |= contacts
        else:
            failed.append(item)
    missing = sorted(need - have)
    worst = max([c["max_angle"] for c in checked], default=0.0)
    measured = {
        "max_angle": worst,
        "tol": tol,
        "contact_seams": _cap(checked),
        "failed": _cap(failed),
        "fillet_fillet_seams": _cap(fillet_fillet),
        "uncovered": [{"edge": edges[k].locator_index, "support": s} for k, s in missing],
    }
    if failed:
        return CheckResult("F2", FAIL, measured, f"{len(failed)} contact seam(s) not tangent within angle_tol")
    if missing:
        return CheckResult("F2", FAIL, measured, "requested edge(s) lack a tangent seam on a support face")
    return CheckResult("F2", PASS, measured)


# ---- F3 gaps -----------------------------------------------------------------


@check("F3")
def f3_seams_coincide(ctx: Context) -> CheckResult:
    if (r := _na("F3", ctx)) is not None:
        return r
    res = ctx.result
    tol = ctx.tol.seam_tol
    uses = _edge_face_uses(res)
    worst, over = 0.0, []
    for e in res.edges:
        if e.degenerated:
            continue
        ts = _interior_params(e, SEAM_SAMPLES, ends=True)
        reps = [e.points(ts)]
        for fi, bc in uses.get(e.index, []):
            uv, _ = bc.eval_uv(ts)
            reps.append(res.faces[fi].surface.eval(uv[:, 0], uv[:, 1])[0])
        R = np.stack(reps)  # (k, n, 3)
        gap = 0.0
        for i in range(len(R)):
            for j in range(i + 1, len(R)):
                gap = max(gap, float(np.linalg.norm(R[i] - R[j], axis=1).max()))
        worst = max(worst, gap)
        if gap > tol:
            over.append({"edge": e.index, "max_gap": gap, "faces": sorted({f for f, _ in uses[e.index]})})
    measured = {"max_gap": worst, "tol": tol, "edges_checked": sum(not e.degenerated for e in res.edges), "over_tol": _cap(over)}
    if over:
        return CheckResult("F3", FAIL, measured, f"{len(over)} edge(s) where curve and face boundaries separate by > seam_tol")
    return CheckResult("F3", PASS, measured)


# ---- F4 fillet exists ------------------------------------------------------


@check("F4")
def f4_fillet_exists(ctx: Context) -> CheckResult:
    if (r := _na("F4", ctx)) is not None:
        return r
    an = classify(ctx)
    groups = fillet_groups(ctx)
    res = ctx.result
    still_there, too_close, per_edge = [], [], []
    for k, e in enumerate(an.edges):
        loc = groups[e.locator_index][1]
        hits = [c.edge_index for c in candidates(res, loc, ctx.tol.locator_tol) if c.tangent_angle <= TANGENT_ANGLE_TOL]
        if hits:
            still_there.append({"edge": e.locator_index, "result_edges": hits})
        # Distance from the old sharp edge to the faces that could still
        # carry it: new faces, and kept faces on this edge's supports.
        fids = [
            fc.face
            for fc in an.faces
            if fc.kind == "new" or set(fc.base_faces) & set(e.supports)
        ]
        d = distance_to_model(e.points, res, face_ids=fids)
        need = F4_GAP_FRACTION * e.gaps
        ratio = float(np.min(d / e.gaps))
        per_edge.append({"edge": e.locator_index, "min_distance": float(d.min()), "min_ratio_to_gap": ratio})
        if np.any(d < need):
            too_close.append(per_edge[-1])
    measured = {"edges": _cap(per_edge), "locator_still_resolves": still_there, "too_close": too_close}
    if still_there or too_close:
        return CheckResult("F4", FAIL, measured, "a requested edge is still sharp, or its fillet is far too small")
    return CheckResult("F4", PASS, measured)


# ---- F5 nothing else changed ---------------------------------------------


def _added_by_concave_fillet(base, edges, Q, tol):
    """True for points lying in material a concave requested fillet adds:
    between the old sharp edge and the ideal fillet surface, and within the
    edge's zone of influence (the same F5_FAR x contact distance beyond
    which part (c) demands an unchanged base). Uses the base only."""
    ok = np.zeros(len(Q), bool)
    for e in edges:
        if e.convexity != -1 or ok.all():
            continue
        f1, f2 = (base.faces[i] for i in e.supports)
        todo = np.nonzero(~ok)[0]
        d, _, _ = distance_to_edge(Q[todo], base.edges[e.base_edge])
        todo = todo[d <= F5_FAR * e.contact_distance]
        if len(todo):
            ok[todo] = in_blend_gap(f1, f2, e.convexity, e.radius, Q[todo], tol)
    return ok


@check("F5")
def f5_unchanged_elsewhere(ctx: Context) -> CheckResult:
    if (r := _na("F5", ctx)) is not None:
        return r
    an = classify(ctx)
    tol = ctx.tol.meta_tol
    base, res = ctx.base, ctx.result
    # (b) every kept result face lies inside the base face(s) it sits on,
    # except where a concave requested fillet adds material: there a face
    # the fillet ends on (an end cap) correctly grows by the fillet's
    # cross-section. That region is computed from the base alone.
    kept_bad, kept_worst, added_n = [], 0.0, 0
    for fc in an.kept_faces:
        _, P, _ = res.faces[fc.face].sample(n_min=F5_SAMPLES)
        d = distance_to_model(P, base, face_ids=fc.base_faces)
        outside = np.nonzero(d > tol)[0]
        if len(outside):
            added = _added_by_concave_fillet(base, an.edges, P[outside], tol)
            d[outside[added]] = 0.0
            added_n += int(added.sum())
        m = float(d.max())
        kept_worst = max(kept_worst, m)
        if m > tol:
            kept_bad.append({"face": fc.face, "base_faces": fc.base_faces, "max_distance": m})
    # (c) base surface far from every requested edge is still there.
    far_bad, far_worst, far_n = [], 0.0, 0
    for bf in base.faces:
        _, P, _ = bf.sample(n_min=F5_SAMPLES)
        keep = np.ones(len(P), bool)
        for e in an.edges:
            d, _, _ = distance_to_edge(P, base.edges[e.base_edge])
            keep &= d > F5_FAR * e.contact_distance
        if not keep.any():
            continue
        Q = P[keep]
        far_n += len(Q)
        d = distance_to_model(Q, res)
        m = float(d.max())
        far_worst = max(far_worst, m)
        if m > tol:
            far_bad.append({"base_face": bf.index, "max_distance": m, "frac_over_tol": float(np.mean(d > tol))})
    measured = {
        "tol": tol,
        "kept_faces_max_distance": kept_worst,
        "kept_faces_outside_base": _cap(kept_bad),
        "kept_points_in_concave_fillet_material": added_n,
        "far_base_points": far_n,
        "far_base_max_distance": far_worst,
        "far_base_moved": _cap(far_bad),
    }
    if kept_bad or far_bad:
        return CheckResult("F5", FAIL, measured, "geometry away from the fillets differs from the base")
    return CheckResult("F5", PASS, measured)
