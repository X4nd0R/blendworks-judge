"""Ideal blend geometry, derived from the base solid alone.

Nothing here looks at a result. Given a requested edge's two support faces,
its convexity ``s`` and its radius ``r``, these functions answer "where would
a correct blend be?" for arbitrary query points, using only our own
projections onto the supports' *untrimmed* surfaces.

Conventions (as in fillet_analysis): signed distance to a support is positive
on its outward side; a ball of radius r rolling on both supports has its
centre at signed distance ``-s * r`` from each (inside the solid for a convex
edge, outside for a concave one). The locus of such centres is the
*ball-centre curve*.
"""

from __future__ import annotations

import numpy as np

from judge.geom.distance import project_to_face_surface

# Newton residuals below this (mm) count as converged: five orders below the
# tightest scoring tolerance, far above rounding on parts of ordinary size.
CONVERGED = 1e-10


def signed_distance_and_normal(face, C):
    """Signed distance from points to a face's untrimmed surface (positive on
    the outward side), and the outward unit normal at each foot."""
    C = np.asarray(C, dtype=float).reshape(-1, 3)
    uv, foot, _ = project_to_face_surface(face, C)
    _, n, mag = face.outward(uv[:, 0], uv[:, 1])
    return np.einsum("ij,ij->i", C - foot, n), n, mag


def _solve3(J, F):
    """Solve J d = -F row-wise; singular systems give d = 0 and ok = False."""
    det = np.linalg.det(J)
    ok = np.abs(det) > 1e-12
    d = np.zeros_like(F)
    if ok.any():
        d[ok] = np.linalg.solve(J[ok], -F[ok][..., None])[..., 0]
    return d, ok


def ball_centre_near(f1, f2, s: int, r: float, Q, c0=None, iters: int = 60):
    """For each query point q, the point c of the ball-centre curve of
    (f1, f2, s, r) whose normal plane contains q:

        sd1(c) = sd2(c) = -s r,     (q - c) . tau(c) = 0,

    with tau = n1 x n2 the curve's tangent. Newton from ``c0`` (default: q
    itself), using grad(sd_i) = n_i. For two planes one step is exact.

    Returns (c, n1, n2, converged). n1, n2 are the supports' outward normals
    at the feet of c, so the ball centred at c touches the supports at
    ``c + s r n_i``.
    """
    Q = np.asarray(Q, dtype=float).reshape(-1, 3)
    c = Q.copy() if c0 is None else np.asarray(c0, dtype=float).reshape(-1, 3).copy()
    target = -s * r
    alive = np.ones(len(Q), bool)
    for _ in range(iters):
        sd1, n1, m1 = signed_distance_and_normal(f1, c)
        sd2, n2, m2 = signed_distance_and_normal(f2, c)
        tau = np.cross(n1, n2)
        tn = np.linalg.norm(tau, axis=1)
        alive &= (m1 > 1e-12) & (m2 > 1e-12) & (tn > 1e-9)
        tau = tau / np.where(tn > 0, tn, 1.0)[:, None]
        F = np.column_stack([sd1 - target, sd2 - target, np.einsum("ij,ij->i", c - Q, tau)])
        if np.max(np.abs(F[alive]), initial=0.0) < CONVERGED:
            break
        d, ok = _solve3(np.stack([n1, n2, tau], axis=1), F)
        alive &= ok
        # Keep steps bounded: far from the curve the linear model is poor.
        step = np.linalg.norm(d, axis=1)
        d *= np.minimum(1.0, 4.0 * r / np.where(step > 0, step, 1.0))[:, None]
        c = c + np.where(alive[:, None], d, 0.0)
    sd1, n1, _ = signed_distance_and_normal(f1, c)
    sd2, n2, _ = signed_distance_and_normal(f2, c)
    tau = np.cross(n1, n2)
    tau = tau / np.maximum(np.linalg.norm(tau, axis=1), 1e-300)[:, None]
    F = np.column_stack([sd1 - target, sd2 - target, np.einsum("ij,ij->i", c - Q, tau)])
    return c, n1, n2, alive & (np.max(np.abs(F), axis=1) < CONVERGED)


def in_blend_gap(f1, f2, s: int, r: float, Q, tol: float) -> np.ndarray:
    """True where q lies in the gap between the sharp edge and the ideal
    blend surface: the region a convex fillet removes, or a concave fillet
    fills. In the normal plane of the ball-centre curve through q, that is
    the kite (edge, contact, centre, contact) minus the ball:

    * q is on the ball's side of both supports (inside the solid for a
      convex edge, outside for a concave one),
    * q is at least r from the centre c, and
    * q - c lies in the cone spanned by the two contact directions from c.

    ``tol`` (mm) widens each condition; points that fail to converge are
    False.
    """
    Q = np.asarray(Q, dtype=float).reshape(-1, 3)
    c, n1, n2, ok = ball_centre_near(f1, f2, s, r, Q)
    sd1, _, _ = signed_distance_and_normal(f1, Q)
    sd2, _, _ = signed_distance_and_normal(f2, Q)
    d = Q - c
    dist = np.linalg.norm(d, axis=1)
    u1, u2 = s * n1, s * n2  # unit vectors from the centre towards the contacts
    g = np.einsum("ij,ij->i", u1, u2)
    den = np.where(np.abs(1 - g * g) > 1e-12, 1 - g * g, np.nan)
    d1, d2 = np.einsum("ij,ij->i", d, u1), np.einsum("ij,ij->i", d, u2)
    a, b = (d1 - g * d2) / den, (d2 - g * d1) / den
    with np.errstate(invalid="ignore"):
        return ok & (s * sd1 <= tol) & (s * sd2 <= tol) & (dist >= r - tol) & (a >= -tol) & (b >= -tol)
