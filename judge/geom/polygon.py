"""Point-in-region tests and point-to-polyline distances (numpy only)."""

from __future__ import annotations

import numpy as np


def points_in_segments_evenodd(pts: np.ndarray, seg_a: np.ndarray, seg_b: np.ndarray) -> np.ndarray:
    """Even-odd (crossing number) test of 2D points against a set of segments.

    The segments only need to form closed loops as a *set*; their order and
    direction don't matter. That suits a face's trimming boundary, which is
    the union of its edges' pcurves.

    A segment can only be crossed by the +u ray from (px, py) if
    ``min(ay, by) <= py < max(ay, by)``. Segments are bucketed by that
    v-interval so each point is tested only against segments that can cross
    its ray. The answer is identical to testing every segment.
    """
    pts = np.asarray(pts, dtype=float).reshape(-1, 2)
    inside = np.zeros(len(pts), dtype=bool)
    if len(seg_a) == 0 or len(pts) == 0:
        return inside
    ax, ay = seg_a[:, 0], seg_a[:, 1]
    bx, by = seg_b[:, 0], seg_b[:, 1]
    keep = by != ay
    ax, ay, bx, by = ax[keep], ay[keep], bx[keep], by[keep]
    if len(ax) == 0:
        return inside
    lo, hi = np.minimum(ay, by), np.maximum(ay, by)
    y0, y1 = float(lo.min()), float(hi.max())
    nb = int(min(1024, max(1, np.sqrt(len(ax)) * 2)))
    width = (y1 - y0) / nb if y1 > y0 else 1.0
    b_lo = np.clip(((lo - y0) / width).astype(np.int64), 0, nb - 1)
    b_hi = np.clip(((hi - y0) / width).astype(np.int64), 0, nb - 1)
    py_all = pts[:, 1]
    pin = (py_all >= y0) & (py_all < y1)
    pb = np.clip(((py_all - y0) / width).astype(np.int64), 0, nb - 1)
    # segment ids per bucket (CSR layout)
    counts = b_hi - b_lo + 1
    seg_ids = np.repeat(np.arange(len(ax)), counts)
    offs = np.arange(len(seg_ids)) - np.repeat(np.cumsum(counts) - counts, counts)
    bucket = np.repeat(b_lo, counts) + offs
    order = np.argsort(bucket, kind="stable")
    seg_ids, bucket = seg_ids[order], bucket[order]
    starts = np.searchsorted(bucket, np.arange(nb + 1))
    for b in np.unique(pb[pin]):
        sel = np.nonzero(pin & (pb == b))[0]
        ids = seg_ids[starts[b] : starts[b + 1]]
        if len(ids) == 0:
            continue
        sax, say, sbx, sby = ax[ids], ay[ids], bx[ids], by[ids]
        for s in range(0, len(sel), 1024):
            rows = sel[s : s + 1024]
            px = pts[rows, 0][:, None]
            py = pts[rows, 1][:, None]
            straddle = (say > py) != (sby > py)
            xint = sax + (py - say) * (sbx - sax) / (sby - say)
            inside[rows] = ((straddle & (px < xint)).sum(1) % 2) == 1
    return inside


def point_polyline_distance(P: np.ndarray, poly: np.ndarray, params: np.ndarray, block: int = 64):
    """Distance from each 3D point to a polyline, plus the polyline parameter
    (linearly interpolated from ``params``) of the closest point.

    Exact. Segments are grouped into blocks with bounding boxes; a block is
    evaluated for a point only if its box is no farther than an upper bound
    (the distance to the nearest block-start vertex)."""
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    A, B = poly[:-1], poly[1:]
    AB = B - A
    L2 = (AB * AB).sum(1)
    L2 = np.where(L2 > 0, L2, 1.0)
    ns = len(A)
    best_d = np.full(len(P), np.inf)
    best_t = np.zeros(len(P))
    if ns == 0 or len(P) == 0:
        return best_d, best_t
    starts = np.arange(0, ns, block)
    bmin = np.minimum.reduceat(np.minimum(A, B), starts, axis=0)
    bmax = np.maximum.reduceat(np.maximum(A, B), starts, axis=0)
    ub = np.full(len(P), np.inf)
    lb = np.empty((len(P), len(starts)))
    for s in range(0, len(P), 512):
        Q = P[s : s + 512, None, :]
        ub[s : s + 512] = np.linalg.norm(Q - A[starts][None], axis=-1).min(1)
        ub[s : s + 512] = np.minimum(ub[s : s + 512], np.linalg.norm(P[s : s + 512] - B[-1], axis=1))
        lb[s : s + 512] = np.linalg.norm(np.maximum(np.maximum(bmin[None] - Q, Q - bmax[None]), 0.0), axis=-1)
    for k, a in enumerate(starts):
        rows = np.nonzero(lb[:, k] <= ub)[0]
        if len(rows) == 0:
            continue
        sl = slice(a, min(a + block, ns))
        Ak, ABk, L2k = A[sl], AB[sl], L2[sl]
        Q = P[rows, None, :]
        w = np.clip(((Q - Ak[None]) * ABk[None]).sum(-1) / L2k[None], 0.0, 1.0)
        d = np.linalg.norm(Q - (Ak[None] + w[..., None] * ABk[None]), axis=-1)
        j = d.argmin(1)
        dj = d[np.arange(len(rows)), j]
        better = dj < best_d[rows]
        r, jj = rows[better], j[better] + a
        best_d[r] = dj[better]
        best_t[r] = params[jj] + w[np.arange(len(rows))[better], j[better]] * (params[jj + 1] - params[jj])
    return best_d, best_t
