"""F7: no creases inside a blend face (docs/judge-design.md D-36).

F2 looks at the edges of the result. A crease can also sit inside a face,
where there is no edge to look at: on a line where two polynomial pieces of
the surface meet, or smoothed over a band so narrow that no sample of another
check lands in it.

**What is measured.** Walk across the face on lines of constant u and of
constant v. Along each line add up how far the normal turns, and take off
what a correct blend could have turned over the same length:

    excess = max over stretches of the line of
             sum(turning) - sum(limit * length)   <=  angle_tol

A crease of angle a contributes a over no length at all; smoothed over a band
w it contributes a - limit * w. Neither needs a sample to land on it: the
normals on the two sides differ however they are spaced. And because the
stretch is free, it makes no difference how finely the band is sampled.

**The limit** is how fast the normal of the *ideal* blend turns at that place
(blend_math.blend_turning_rate), from the case and the base: 1/r across the
blend, and along it whatever the bend of the edge and its supports asks for,
which can be much more than 1/r. Nothing about the result's own curvature
goes into it.

**Where the lines go** comes from the surface's structure: every piece gets
its own points and its own lines however narrow it is, both one-sided normals
are taken wherever a line crosses from one piece to the next, lines run right
up to the face's boundary, and every such crossing line is also walked along
its own length inside the face.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from judge.checks.base import FAIL, NA, PASS, CheckResult, Context, check
from judge.checks.blend_math import blend_turning_rate
from judge.checks.fillet_analysis import AnalysisError, angle_between, classify, not_applicable

LINES = 33  # lines per direction and face, at least
LINES_PER_PIECE = 3
CELLS = 64  # cells per line, at least
CELLS_PER_PIECE = 6
ON_KNOT_LINE = 17  # places at which each knot line inside the face is crossed
THIN = 3  # lines through each piece that F6's grid skips
MAX_POINTS = 400_000  # per face; beyond this the face can't be evaluated
FINE = 0.01  # rad: cells that decide a verdict are split until they turn less
SHORTEST = 1e-9  # mm: ...or are shorter than this
# A derivative on a piece of length l carries a rounding error of about
# eps * |coordinates| / l. Where that could tilt the normal by more than this
# (a collapsed side, a piece a few nm long) the point has no normal to offer
# and the walk steps over it. What the normal does across it still counts.
NORMAL_NOISE = 1e-7  # rad
STRIDE, STEADY = 8, 0.02  # where the limit is asked for; see _ask_along


# ---- lines across a face -----------------------------------------------------------


def _inside_runs(face, axis: int, fixed: float) -> list[tuple[float, float]]:
    """The stretches of the line {other parameter = fixed} that lie in the
    trimmed face, as intervals of parameter ``axis``."""
    o = 1 - axis
    a, b = face.seg_a, face.seg_b
    cross = (a[:, o] > fixed) != (b[:, o] > fixed)
    a, b = a[cross], b[cross]
    x = np.sort(a[:, axis] + (fixed - a[:, o]) * (b[:, axis] - a[:, axis]) / (b[:, o] - a[:, o]))
    return [(p, q) for p, q in zip(x[0::2], x[1::2]) if q - p > 1e-12 * max(1.0, abs(p), abs(q))]


def _between(lo, hi, breaks, per_piece):
    """``per_piece`` interior values in every piece of (lo, hi)."""
    e = np.concatenate([[lo], breaks, [hi]])
    s = (np.arange(per_piece) + 0.5) / per_piece
    return (e[:-1, None] + s * (e[1:] - e[:-1])[:, None]).ravel()


@dataclass
class _Lines:
    """Points along many lines, concatenated. ``side``: which piece each
    point is evaluated on. ``size``: that piece's width in u and v.
    ``line``: which line it is on."""

    uv: np.ndarray
    side: np.ndarray
    size: np.ndarray
    line: np.ndarray


def _lines(face, pieces) -> _Lines:
    lo, hi = np.array(face.uv_bounds)[[0, 2]], np.array(face.uv_bounds)[[1, 3]]
    breaks = [pieces.breaks(k, lo[k], hi[k]) for k in (0, 1)]
    uv, side, size, line = [], [], [], []
    ends = [np.concatenate([[lo[k]], breaks[k], [hi[k]]]) for k in (0, 1)]
    n = total = 0
    for axis in (0, 1):
        o = 1 - axis
        count = max(LINES_PER_PIECE, -(-LINES // (len(breaks[o]) + 1)))
        fixed = list(_between(lo[o], hi[o], breaks[o], count))
        # Wherever a knot line runs inside the face, cross it, however short
        # the stretch: these lines come from where it is, not from a grid.
        for k in breaks[axis]:
            for p, q in _inside_runs(face, o, k):
                fixed += list(_between(p, q, breaks[o][(breaks[o] > p) & (breaks[o] < q)], LINES_PER_PIECE))
                fixed += list(p + (np.arange(ON_KNOT_LINE) + 0.5) / ON_KNOT_LINE * (q - p))
        for c in np.unique(fixed):
            for p, q in _inside_runs(face, axis, c):
                br = breaks[axis][(breaks[axis] > p) & (breaks[axis] < q)]
                cells = max(CELLS_PER_PIECE, -(-CELLS // (len(br) + 1)))
                e = np.concatenate([[p], br, [q]])
                t = (e[:-1, None] + np.linspace(0.0, 1.0, cells + 1) * (e[1:] - e[:-1])[:, None]).ravel()
                t[cells :: cells + 1] = e[1:]
                sd = np.zeros(len(t))
                sd[0 :: cells + 1], sd[cells :: cells + 1] = 1, -1
                pt, s2 = np.empty((len(t), 2)), np.ones((len(t), 2))
                pt[:, axis], pt[:, o] = t, c
                s2[:, axis] = np.where(sd == 0, 1, sd)
                d = np.empty((len(t), 2))
                j = np.searchsorted(ends[axis], np.repeat(0.5 * (e[:-1] + e[1:]), cells + 1)) - 1
                d[:, axis] = np.diff(ends[axis])[j]
                d[:, o] = np.diff(ends[o])[np.clip(np.searchsorted(ends[o], c) - 1, 0, len(ends[o]) - 2)]
                uv.append(pt), side.append(s2), size.append(d), line.append(np.full(len(t), n))
                n += 1
                total += len(t)
                if total > MAX_POINTS:
                    raise AnalysisError(f"face {face.index} is made of too many pieces to walk across")
    if not uv:
        raise AnalysisError(f"no line crosses face {face.index}")
    return _Lines(*(np.concatenate(x) for x in (uv, side, size, line)))


def thin_piece_points(face, grid: int) -> np.ndarray:
    """(u, v) points in the pieces that a uniform grid of ``grid`` cells per
    direction puts fewer than THIN values into: THIN lines through each such
    piece, all along the face. A band where a crease was smoothed is a piece
    of its own, and past the width F7 can fail by itself it's up to F6 to see
    that the band fits no blend. It has to look there for that."""
    pieces, out = face.pieces, []
    b = face.uv_bounds
    for axis in (0, 1):
        lo, hi = b[2 * axis], b[2 * axis + 1]
        e = np.concatenate([[lo], pieces.breaks(axis, lo, hi), [hi]])
        for a, z in zip(e[:-1], e[1:]):
            if (z - a) * grid >= THIN * (hi - lo):
                continue
            for c in _between(a, z, [], THIN):
                for p, q in _inside_runs(face, 1 - axis, c):
                    uv = np.full((ON_KNOT_LINE, 2), c)
                    uv[:, 1 - axis] = _between(p, q, [], ON_KNOT_LINE)
                    out.append(uv)
    return np.concatenate(out) if out else np.zeros((0, 2))


# ---- turning against the limit ------------------------------------------------------


@dataclass
class _Walk:
    """The points of the lines that have a normal, in order."""

    uv: np.ndarray
    side: np.ndarray
    size: np.ndarray
    line: np.ndarray
    P: np.ndarray
    N: np.ndarray
    limit: np.ndarray  # rad/mm at each point

    def cells(self):
        same = self.line[1:] == self.line[:-1]
        turn = np.where(same, angle_between(self.N[:-1], self.N[1:]), 0.0)
        chord = np.where(same, np.linalg.norm(np.diff(self.P, axis=0), axis=1), 0.0)
        length = chord * np.where(turn > 1e-8, (turn / 2) / np.sin(np.maximum(turn, 1e-8) / 2), 1.0)
        return same, turn, length

    def excess(self):
        """Per line: (largest excess, first cell, last cell of that stretch)."""
        same, turn, length = self.cells()
        gain = turn - np.maximum(self.limit[:-1], self.limit[1:]) * length
        out = {}
        starts = np.concatenate([[0], np.nonzero(~same)[0] + 1, [len(self.line)]])
        for a, b in zip(starts[:-1], starts[1:]):
            if b - a < 2:
                continue
            cs = np.concatenate([[0.0], np.cumsum(gain[a : b - 1])])
            low = np.minimum.accumulate(cs)
            j = int(np.argmax(cs - low))
            i = int(np.argmin(cs[: j + 1]))
            out[int(self.line[a])] = (float(cs[j] - cs[i]), a + i, a + j - 1)
        return out, turn, length


def _evaluate(pieces, lines: _Lines, limit):
    P, Su, Sv = pieces.eval(lines.uv[:, 0], lines.uv[:, 1], lines.side[:, 0], lines.side[:, 1])
    n = np.cross(Su, Sv)
    mag = np.linalg.norm(n, axis=1)
    if not np.isfinite(mag).all():
        raise AnalysisError("surface evaluates to something that isn't a number")
    # The piece's extent at this point, across its narrower direction.
    lu, lv = np.linalg.norm(Su, axis=1), np.linalg.norm(Sv, axis=1)
    sine = mag / np.maximum(lu * lv, 1e-300)
    extent = sine * np.minimum(lu * lines.size[:, 0], lv * lines.size[:, 1])
    ok = 16 * np.finfo(float).eps * np.abs(P).max(axis=1) < NORMAL_NOISE * extent
    w = _Walk(lines.uv[ok], lines.side[ok], lines.size[ok], lines.line[ok], P[ok], n[ok] / mag[ok][:, None], np.full(int(ok.sum()), limit))
    return w, ok


def _refine(pieces, w: _Walk, limit, tol):
    """Split the cells that matter until each turns less than FINE. A coarse
    cell mistakes the arc for its chord; a real crease stays one however
    often its cell is halved."""
    for _ in range(60):
        found, turn, length = w.excess()
        mask = np.zeros(len(turn), bool)
        for e, i, j in found.values():
            if e > 0.5 * tol:
                mask[i : j + 1] = True
        mask &= (turn > FINE) & (length > SHORTEST)
        c = np.nonzero(mask)[0]
        if len(c) == 0 or len(w.line) + len(c) > MAX_POINTS:
            return w
        mid = 0.5 * (w.uv[c] + w.uv[c + 1])
        moved = (mid != w.uv[c]).any(axis=1) & (mid != w.uv[c + 1]).any(axis=1)
        c, mid = c[moved], mid[moved]
        if len(c) == 0:
            return w
        new, ok = _evaluate(pieces, _Lines(mid, np.ones_like(mid), w.size[c], w.line[c]), limit)
        at = c[ok] + 1  # a midpoint without a normal leaves its cell as it is
        if len(at) == 0:
            return w
        w = _Walk(*(np.insert(getattr(w, k), at, getattr(new, k), axis=0) for k in ("uv", "side", "size", "line", "P", "N", "limit")))
    return w


def _ask_along(w: _Walk, length, stretches, ask, asked):
    """Set the limit on stretches (first, last point) of the walk. The ideal
    blend's rate changes slowly over most of a face, so it is asked at every
    STRIDE-th point and interpolated along the line, except between two
    points whose answers differ by more than STEADY: there, at every point.
    ``asked`` goes from 0 to 1 there, and to 2 where every point was asked: a
    face only fails on those."""
    again = [np.arange(a, b + 1) for a, b in stretches if asked[a : b + 1].all()]
    stretches = [(a, b) for a, b in stretches if not asked[a : b + 1].all()]
    if again:
        i = np.unique(np.concatenate(again))
        i = i[asked[i] < 2]
        w.limit[i], asked[i] = ask(i), 2
    if not stretches:
        return
    marks = [np.unique(np.append(np.arange(a, b + 1, STRIDE), b)) for a, b in stretches]
    idx = np.unique(np.concatenate(marks))
    w.limit[idx] = ask(idx)
    rest = []
    s = np.concatenate([[0.0], np.cumsum(length)])
    for m in marks:
        for a, b in zip(m[:-1], m[1:]):
            la, lb = w.limit[a], w.limit[b]
            between = np.arange(a + 1, b)
            if max(la, lb) > (1 + STEADY) * min(la, lb):
                rest.append(between)
            elif len(between):
                f = (s[between] - s[a]) / (s[b] - s[a]) if s[b] > s[a] else 0.0
                w.limit[between] = la + f * (lb - la)
        asked[m[0] : m[-1] + 1] = np.maximum(asked[m[0] : m[-1] + 1], 1)
    if rest and len(rest := np.unique(np.concatenate(rest))):
        w.limit[rest], asked[rest] = ask(rest), 2
    asked[idx] = 2


def turning_limit(base, edges, near, P, dist_tol):
    """How fast a correct blend's normal may turn at each point of P, rad/mm.
    The fastest among the ideal blends (either family of F6) of the edges
    ``near`` that pass within ``dist_tol`` of the point. A point on none of
    them (a ball patch in a corner, or junk) gets 1/r of the smallest radius.
    """
    out = np.zeros(len(P))
    for k in near:
        e = edges[k]
        f1, f2 = (base.faces[i] for i in e.supports)
        for family in ("ball", "section"):
            rate, off = blend_turning_rate(base.edges[e.base_edge], f1, f2, e.convexity, e.radius, P, family)
            out = np.where(off <= dist_tol, np.maximum(out, rate), out)
    return np.where(out > 0, out, 1.0 / min(edges[k].radius for k in near))


def face_creases(face, base, edges, near, dist_tol, tol) -> dict:
    """Largest excess turning on any line across ``face``."""
    pieces = face.pieces
    lines = _lines(face, pieces)
    # First against the slowest limit any of the blends could have, which
    # settles most faces without asking the base anything.
    slowest = 1.0 / max(edges[k].radius for k in near)
    w, _ = _evaluate(pieces, lines, slowest)
    w = _refine(pieces, w, slowest, tol)
    found, turn, length = w.excess()
    if not found:
        raise AnalysisError(f"face {face.index} has no normals to compare")
    asked = np.zeros(len(w.line), int)
    ask = lambda idx: turning_limit(base, edges, near, w.P[idx], dist_tol)  # noqa: E731
    while True:
        todo = [(i, j + 1) for e, i, j in found.values() if e > tol and (asked[i : j + 2] < 2).any()]
        if not todo:
            break
        proven = [e for e, i, j in found.values() if e > tol and (asked[i : j + 2] == 2).all()]
        if proven and max(e for e, _, _ in found.values()) <= max(proven):
            break  # the worst line is settled, and it's a fail
        _ask_along(w, length, todo, ask, asked)
        found, turn, length = w.excess()
    worst = max(found, key=lambda n: found[n][0])
    e, i, j = found[worst]
    info = {
        "face": face.index,
        "max_excess": e,
        "lines": len(found),
        "points": int(len(w.line)),
        "largest_limit": float(w.limit.max()),
    }
    if e > tol:
        info.update(
            at=[float(x) for x in w.P[i]],
            turning=float(turn[i : j + 1].sum()),
            over_length=float(length[i : j + 1].sum()),
            limit=float(w.limit[i : j + 2].max()),
            lines_over_tol=sum(x[0] > tol for x in found.values()),
        )
    return info


def closing_seams(face, model, n: int = 65) -> float:
    """Where a face closes on itself (an edge it uses twice), the largest
    angle between its two sides. No other check looks there."""
    by_edge = {}
    for bc in face.boundary:
        by_edge.setdefault(bc.edge_index, []).append(bc)
    worst = 0.0
    for ei, bcs in by_edge.items():
        if len(bcs) != 2 or model.edges[ei].degenerated:
            continue
        e = model.edges[ei]
        t = e.t0 + (np.arange(n) + 0.5) / n * (e.t1 - e.t0)
        mid = np.array([np.mean(face.uv_bounds[:2]), np.mean(face.uv_bounds[2:])])
        normals = []
        for bc in bcs:
            uv, _ = bc.eval_uv(t)
            side = np.where(uv <= mid, 1.0, -1.0)  # from inside the face
            _, Su, Sv = face.pieces.eval(uv[:, 0], uv[:, 1], side[:, 0], side[:, 1])
            m = np.cross(Su, Sv)
            normals.append(m / np.maximum(np.linalg.norm(m, axis=1), 1e-300)[:, None])
        worst = max(worst, float(angle_between(*normals).max()))
    return worst


@check("F7")
def f7_no_hidden_creases(ctx: Context) -> CheckResult:
    """The normal of every blend face is continuous, and turns no faster than
    a correct blend's could (see the module docstring)."""
    if (why := not_applicable(ctx)) is not None:
        return CheckResult("F7", NA, message=why)
    an = classify(ctx)
    tol = ctx.tol.angle_tol
    faces, failed = [], []
    for fc in an.new_faces:
        near = fc.near_edges or list(range(len(an.edges)))
        rf = ctx.result.faces[fc.face]
        info = face_creases(rf, ctx.base, an.edges, near, an.classify_dist, tol)
        info["max_closing_angle"] = closing_seams(rf, ctx.result)
        faces.append(info)
        if not (info["max_excess"] <= tol and info["max_closing_angle"] <= tol):
            failed.append(info)
    measured = {
        "tol": tol,
        "max_excess": max([f["max_excess"] for f in faces], default=0.0),
        "max_closing_angle": max([f["max_closing_angle"] for f in faces], default=0.0),
        "faces": faces[:20],
        "failed": failed[:20],
    }
    if failed:
        return CheckResult("F7", FAIL, measured, f"{len(failed)} blend face(s) whose normal jumps, or turns faster than a correct blend's could")
    return CheckResult("F7", PASS, measured)
