"""Point-in-region tests and point-to-polyline distances (numpy only)."""

from __future__ import annotations

import numpy as np


def points_in_segments_evenodd(pts: np.ndarray, seg_a: np.ndarray, seg_b: np.ndarray) -> np.ndarray:
    """Even-odd (crossing number) test of 2D points against a set of segments.

    The segments only need to form closed loops as a *set*; their order and
    direction don't matter. That suits a face's trimming boundary, which is
    the union of its edges' pcurves.
    """
    pts = np.asarray(pts, dtype=float).reshape(-1, 2)
    inside = np.zeros(len(pts), dtype=bool)
    if len(seg_a) == 0:
        return inside
    ax, ay = seg_a[:, 0], seg_a[:, 1]
    bx, by = seg_b[:, 0], seg_b[:, 1]
    dy = by - ay
    nonflat = dy != 0
    ax, ay, bx, by, dy = ax[nonflat], ay[nonflat], bx[nonflat], by[nonflat], dy[nonflat]
    for s in range(0, len(pts), 1024):
        px = pts[s : s + 1024, 0][:, None]
        py = pts[s : s + 1024, 1][:, None]
        straddle = (ay > py) != (by > py)
        xint = ax + (py - ay) * (bx - ax) / dy
        crosses = straddle & (px < xint)
        inside[s : s + 1024] = (crosses.sum(1) % 2) == 1
    return inside


def point_polyline_distance(P: np.ndarray, poly: np.ndarray, params: np.ndarray):
    """Distance from each 3D point to a polyline, plus the polyline parameter
    (linearly interpolated from ``params``) of the closest point."""
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    A, B = poly[:-1], poly[1:]
    AB = B - A
    L2 = (AB * AB).sum(1)
    L2 = np.where(L2 > 0, L2, 1.0)
    best_d = np.full(len(P), np.inf)
    best_t = np.zeros(len(P))
    for s in range(0, len(P), 256):
        Q = P[s : s + 256, None, :]
        w = ((Q - A[None]) * AB[None]).sum(-1) / L2[None]
        w = np.clip(w, 0.0, 1.0)
        C = A[None] + w[..., None] * AB[None]
        d = np.linalg.norm(Q - C, axis=-1)
        k = d.argmin(1)
        rows = np.arange(len(k))
        best_d[s : s + 256] = d[rows, k]
        best_t[s : s + 256] = params[k] + w[rows, k] * (params[k + 1] - params[k])
    return best_d, best_t
