"""Fillet geometry checks F1-F6 (docs/02_JUDGE_SPEC.md §3B; F7 is in
judge/checks/creases.py).

All of them are measured with our own math (judge/geom) against the base
solid and the case; see judge/checks/fillet_analysis.py for the shared
set-up and docs/judge-design.md §4 for the design decisions.
"""

from __future__ import annotations

from collections import defaultdict

import numpy as np

from judge.cases.locator import TANGENT_ANGLE_TOL, candidates
from judge.checks.base import FAIL, NA, PASS, CheckResult, Context, check
from judge.checks.fillet_analysis import (
    CLASSIFY_COS,
    angle_between,
    classify,
    fillet_groups,
    normals_at,
    not_applicable,
    signed_distance_to_surface,
)
from judge.checks.blend_math import edge_stations, in_blend_gap, section_circle
from judge.checks.corners import base_corners, corner_of_samples
from judge.checks.creases import thin_piece_points
from judge.checks.used_up import UsedUp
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


def _ball_residuals(base, edges, near, P, N):
    """The rolling-ball residual of each sample against its best-fitting
    nearby edge: put the ball's centre at c = p - s r n and measure how far
    c is from being exactly r inside (convex) / outside (concave) both
    supports. Returns (residual, index of that edge)."""
    best = np.full(len(P), np.inf)
    which = np.full(len(P), -1)
    for k in near:
        e = edges[k]
        C = P - e.convexity * e.radius * N  # ball centre
        target = -e.convexity * e.radius
        res = np.maximum(
            np.abs(signed_distance_to_surface(base.faces[e.supports[0]], C) - target),
            np.abs(signed_distance_to_surface(base.faces[e.supports[1]], C) - target),
        )
        better = res < best
        best[better], which[better] = res[better], k
    return best, which


@check("F1")
def f1_rolling_ball(ctx: Context) -> CheckResult:
    """True rolling-ball envelope. Diagnostic since D-32: it runs on every
    case and is reported, but F6 is the scored radius check
    (judge/score/roles.py)."""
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
        best, which = _ball_residuals(ctx.base, edges, fc.near_edges, P, N)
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


# ---- F6 constant-radius tangent blend -------------------------------------------


def _section_residuals(base, e, P, N):
    """Each sample against the circular section of edge ``e`` in the plane
    normal to the base edge through the sample (blend_math.section_circle).

    Returns (radius residual | |p - C| - r | in mm, angle in radians between
    the surface normal's in-plane part and the circle's radial direction,
    valid). Invalid samples (no station, no section) get inf.
    """
    f1, f2 = (base.faces[i] for i in e.supports)
    s, r = e.convexity, e.radius
    pos = np.full(len(P), np.inf)
    ang = np.full(len(P), np.inf)
    E, T, ok = edge_stations(base.edges[e.base_edge], f1, f2, P)
    if not ok.any():
        return pos, ang, ok
    i = np.nonzero(ok)[0]
    C, _, _, _, _, conv = section_circle(f1, f2, s, r, E[i], T[i])
    d = P[i] - C
    dist = np.linalg.norm(d, axis=1)
    n_in = N[i] - np.einsum("ij,ij->i", N[i], T[i])[:, None] * T[i]
    n_len = np.linalg.norm(n_in, axis=1)
    good = conv & (dist > 0.5 * r) & (n_len > 0.5)
    radial = s * d / np.where(dist > 0, dist, 1.0)[:, None]
    a = angle_between(n_in, radial)
    pos[i] = np.where(good, np.abs(dist - r), np.inf)
    ang[i] = np.where(good, a, np.inf)
    ok[i] = good
    return pos, ang, ok


ROLLING_BALL, EDGE_NORMAL = "rolling_ball", "edge_normal_section"


def blend_face_fit(base, edges, near, P, N, rtol, atol) -> dict:
    """Which blend family the samples (P, N) of one face fit, **as a whole**.

    ``family`` is ROLLING_BALL if every sample passes the rolling-ball test,
    else EDGE_NORMAL if every sample passes the edge-normal section test,
    else None. A face whose samples each fit *some* family, but not all the
    same one, gets None and ``mixed`` = True: two correct surfaces stitched
    together inside one face are not one blend.

    The section test is only evaluated when the ball test doesn't already
    pass the whole face (it costs ~20x more), so a rolling-ball face reports
    ``fit_edge_normal_section`` = None, meaning "not measured".
    """
    ball, which_ball = _ball_residuals(base, edges, near, P, N)
    by_ball = ball <= rtol
    out = {
        "samples": int(len(P)),
        "family": None,
        "mixed": False,
        "fit_rolling_ball": int(by_ball.sum()),
        "ball_max_residual": float(ball.max()),
        "fit_edge_normal_section": None,
        "fit_neither": None,
        "no_section": None,
        "section_max_radius_residual": None,
        "section_max_normal_angle": None,
        "edges": list(near),
        "edges_fit": [],
    }
    if by_ball.all():
        return {**out, "family": ROLLING_BALL, "fit_neither": 0, "edges_fit": sorted({int(k) for k in which_ball})}
    score = np.full(len(P), np.inf)
    pos = np.full(len(P), np.inf)
    ang = np.full(len(P), np.inf)
    which_sec = np.full(len(P), -1)
    for k in near:
        pk, ak, _ = _section_residuals(base, edges[k], P, N)
        sk = np.maximum(pk / rtol, ak / atol)
        better = sk < score
        score[better], pos[better], ang[better], which_sec[better] = sk[better], pk[better], ak[better], k
    by_sec = score <= 1.0
    finite = np.isfinite(pos)
    out.update(
        fit_edge_normal_section=int(by_sec.sum()),
        fit_neither=int((~by_ball & ~by_sec).sum()),
        no_section=int((~finite).sum()),
        section_max_radius_residual=float(pos[finite].max()) if finite.any() else None,
        section_max_normal_angle=float(ang[finite].max()) if finite.any() else None,
    )
    if by_sec.all():
        out.update(family=EDGE_NORMAL, edges_fit=sorted({int(k) for k in which_sec}))
    else:
        out["mixed"] = bool((by_ball | by_sec).all())
    return out


def _samples_in_every_piece(face):
    """F1's grid, plus points in the pieces of the surface it steps over."""
    _, P, N = face.sample(n_min=F1_SAMPLES)
    uv = thin_piece_points(face, int(np.ceil(np.sqrt(F1_SAMPLES))))
    if len(uv):
        P1, N1, mag = face.outward(uv[:, 0], uv[:, 1])
        P, N = np.vstack([P, P1[mag > 1e-12]]), np.vstack([N, N1[mag > 1e-12]])
    return P, N


@check("F6")
def f6_constant_radius_blend(ctx: Context) -> CheckResult:
    """Constant-radius tangent blend: every new face is made of circular
    cross-sections of radius r that are tangent to both support faces.

    "Cross-section" needs a plane. Two families satisfy the definition
    (docs/judge-design.md D-32), and **each face must fit one of them
    throughout**:

    * **rolling ball**: the F1 test on every sample. Its sections are
      circles in planes normal to the ball-centre curve. This is also what
      a ball trapped in a corner leaves behind (the sphere patch where three
      fillets meet).
    * **edge-normal sections**: for every sample, the plane normal to the
      base edge through it. The section is the circle of radius r in that
      plane tangent to both supports' traces; the sample must be at
      distance r from its centre (``radius_tol``, a pure distance) and the
      surface normal's in-plane part must be radial (``angle_tol``).

    Every polynomial piece of the surface is sampled, however narrow.

    Different faces of one result may use different families (edge-normal
    fillets meeting in a corner sphere). Where the angle between the
    supports is constant along the edge the two coincide. Everything a
    sample is compared with comes from the case and the base.
    """
    if (r := _na("F6", ctx)) is not None:
        return r
    an = classify(ctx)
    edges = an.edges
    rtol, atol = ctx.tol.radius_tol, ctx.tol.angle_tol
    covered: set[int] = set()
    faces_out, failed = [], []
    worst_pos = worst_ang = worst_ball = 0.0
    for fc in an.new_faces:
        rf = ctx.result.faces[fc.face]
        if not fc.near_edges:
            failed.append({"face": fc.face, "reason": "new face near no requested edge"})
            continue
        P, N = _samples_in_every_piece(rf)
        info = {"face": fc.face, **blend_face_fit(ctx.base, edges, fc.near_edges, P, N, rtol, atol)}
        faces_out.append(info)
        if info["family"] is None:
            failed.append(info)
            continue
        covered |= set(info["edges_fit"])
        if info["family"] == ROLLING_BALL:
            worst_ball = max(worst_ball, info["ball_max_residual"])
        else:
            worst_pos = max(worst_pos, info["section_max_radius_residual"])
            worst_ang = max(worst_ang, info["section_max_normal_angle"])
    missing = [e.locator_index for k, e in enumerate(edges) if k not in covered]
    measured = {
        "radius_tol": rtol,
        "angle_tol": atol,
        "max_ball_residual": worst_ball,  # over faces that fit the rolling ball
        "max_radius_residual": worst_pos,  # over faces that fit edge-normal sections
        "max_normal_angle": worst_ang,
        "new_faces": _cap(faces_out),
        "failed": _cap(failed),
        "edges_without_verified_face": missing,
    }
    if failed or missing:
        msg = []
        if failed:
            mixed = sum(1 for f in failed if f.get("mixed"))
            msg.append(
                f"{len(failed)} new face(s) do not fit one radius-r tangent blend family throughout"
                + (f" ({mixed} mix the two families)" if mixed else "")
            )
        if missing:
            msg.append(f"requested edge(s) {missing} have no verified blend face")
        return CheckResult("F6", FAIL, measured, "; ".join(msg))
    return CheckResult("F6", PASS, measured)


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


def _blends_at(base, edges, near, P, N, dist_tol):
    """``out[k, j]``: sample j (point and outward normal) lies on a blend of
    requested edge k, by either family of F6. Coarse on purpose, like face
    classification: it only routes a seam to its corner. How good the blend
    is, is F6's question."""
    out = np.zeros((len(edges), len(P)), bool)
    for k in near:
        ball, _ = _ball_residuals(base, edges, [k], P, N)
        out[k] = ball <= dist_tol
        rest = np.nonzero(~out[k])[0]
        if len(rest):
            pos, ang, _ = _section_residuals(base, edges[k], P[rest], N[rest])
            out[k, rest] = (pos <= dist_tol) & (ang <= np.arccos(CLASSIFY_COS))
    return out


def _on_used_up_support(used_up, edges, P, on_a, on_b):
    """Which samples of a seam between two blend faces are abreast of a
    support that the two blends should exactly use up. Decided by the
    ideal contact lines there, not by where on the blends the seam runs: a
    crease can't be moved out of the way. A face that's a blend of nothing
    there could be either."""
    on_a = np.where(on_a.any(axis=0), on_a, True)
    on_b = np.where(on_b.any(axis=0), on_b, True)
    out = np.zeros(len(P), bool)
    for k, e in enumerate(edges):
        for m in range(k, len(edges)):
            for s in set(e.supports) & set(edges[m].supports):
                i = np.nonzero(~out & ((on_a[k] & on_b[m]) | (on_a[m] & on_b[k])))[0]
                if len(i):
                    out[i] = used_up.meets_exactly(k, m, s, P[i])
    return out


@check("F2")
def f2_tangency(ctx: Context) -> CheckResult:
    """G1 along contact seams (blend against support) and, at full corners,
    along the seams between blends.

    A seam between two blend faces is scored where it belongs to a full
    corner of the base (judge/checks/corners.py, docs/judge-design.md D-33).
    Which corners are full comes from the case and the base alone. At any
    other corner a crease can be correct: reported, not scored.

    Where correct blends exactly use up a support face, there is no contact
    seam on it. The seam between the blends is scored instead. If they would
    overlap past that, it's reported, not scored (judge/checks/used_up.py,
    D-37; from the case and the base alone).
    """
    if (r := _na("F2", ctx)) is not None:
        return r
    an = classify(ctx)
    edges = an.edges
    res = ctx.result
    tol = ctx.tol.angle_tol
    need = {(k, s) for k, e in enumerate(edges) for s in e.supports}
    have = set()
    corners = base_corners(ctx.base, edges, tol)
    used_up = ctx.memo("fillet.used_up", lambda: UsedUp(ctx.base, edges, ctx.tol.seam_tol, tol))
    checked, failed, fillet_fillet, creased = [], [], [], []
    for ei, fs in res.edge_uses.items():
        fset = sorted({f for f, _ in fs})
        if len(fset) != 2 or res.edges[ei].degenerated:
            continue  # V2's business; a crease *inside* one face is F7's
        a, b = (an.face_class(i) for i in fset)
        if a.kind == b.kind == "kept":
            continue
        ts = _interior_params(res.edges[ei], SEAM_SAMPLES)
        P = res.edges[ei].points(ts)
        na, nb = (normals_at(res.faces[f.face], P, an.classify_dist) for f in (a, b))
        ang = angle_between(na, nb)
        item = {"edge": ei, "faces": fset, "max_angle": float(ang.max())}
        if a.kind == b.kind == "new":
            on_a, on_b = (_blends_at(ctx.base, edges, f.near_edges, P, n, an.classify_dist) for f, n in ((a, na), (b, nb)))
            where = corner_of_samples(corners, len(edges), P, on_a, on_b)
            at_full = np.array([v >= 0 and corners[v].full for v in where])
            at_used_up = _on_used_up_support(used_up, edges, P, on_a, on_b)
            scored = at_full | at_used_up
            item["corners"] = sorted({int(v) for v in where if v >= 0})
            item["at_full_corner"] = bool(at_full.any())
            item["at_used_up_support"] = bool(at_used_up.any())
            item["scored"] = bool(scored.any())
            fillet_fillet.append(item)
            if item["scored"]:
                item["max_scored_angle"] = float(ang[scored].max())
                if not item["max_scored_angle"] <= tol:
                    creased.append(item)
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
    missing, waived = [], []
    for k, s in sorted(need - have):
        c = used_up.contact(k, s)
        # Where two blends should meet, the result has to be there. Whether
        # they meet tangentially is the seam's question, or F7's if they are
        # one face.
        away = 0.0
        if c.meets and not c.required:
            new = [f.face for f in an.new_faces]
            away = float(distance_to_model(c.line, res, new).max()) if new else np.inf
        if c.required or not away <= an.classify_dist:
            missing.append((k, s))
        else:
            waived.append({"edge": edges[k].locator_index, "support": s, "why": c.reasons, "meets": [edges[m].locator_index for m in c.meets]})
    worst = max([c["max_angle"] for c in checked], default=0.0)
    measured = {
        "max_angle": worst,
        "tol": tol,
        "contact_seams": _cap(checked),
        "failed": _cap(failed),
        "corners": _cap([{"vertex": c.vertex, "full": c.full, "reason": c.reason} for c in corners.values()]),
        "used_up_supports": _cap(waived),
        "max_full_corner_angle": max([s["max_scored_angle"] for s in fillet_fillet if s["scored"]], default=0.0),
        "creased_at_full_corner": _cap(creased),
        "fillet_fillet_seams": _cap(fillet_fillet),
        "uncovered": [{"edge": edges[k].locator_index, "support": s} for k, s in missing],
    }
    msg = []
    if failed:
        msg.append(f"{len(failed)} contact seam(s) not tangent within angle_tol")
    if creased:
        where = [w for w, key in (("at a full corner", "at_full_corner"), ("where they use up a support", "at_used_up_support")) if any(c[key] for c in creased)]
        msg.append(f"{len(creased)} seam(s) between blends not tangent within angle_tol {' or '.join(where)}")
    if missing:
        msg.append("requested edge(s) lack a tangent seam on a support face")
    if msg:
        return CheckResult("F2", FAIL, measured, "; ".join(msg))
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
