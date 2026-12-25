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

from judge.geom.distance import distance_to_edge, project_to_support

# Newton residuals below this (mm) count as converged: five orders below the
# tightest scoring tolerance, far above rounding on parts of ordinary size.
CONVERGED = 1e-10


def signed_distance_and_normal(face, C):
    """Signed distance from points to a face's untrimmed surface (positive on
    the outward side), and the outward unit normal at each foot."""
    C = np.asarray(C, dtype=float).reshape(-1, 3)
    uv, foot, _ = project_to_support(face, C)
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


def ball_centre_near(f1, f2, s: int, r: float, Q, c0=None, iters: int = 60, max_step=None):
    """For each query point q, the point c of the ball-centre curve of
    (f1, f2, s, r) whose normal plane contains q:

        sd1(c) = sd2(c) = -s r,     (q - c) . tau(c) = 0,

    with tau = n1 x n2 the curve's tangent. Newton from ``c0`` (default: q
    itself), using grad(sd_i) = n_i. For two planes one step is exact.
    ``max_step`` (scalar or one per point) bounds each step, default 4 r.

    With r = 0 the curve is the supports' own intersection, i.e. the sharp
    edge and its natural continuation past its ends.

    Returns (c, n1, n2, converged). n1, n2 are the supports' outward normals
    at the feet of c, so the ball centred at c touches the supports at
    ``c + s r n_i``.
    """
    Q = np.asarray(Q, dtype=float).reshape(-1, 3)
    c = Q.copy() if c0 is None else np.asarray(c0, dtype=float).reshape(-1, 3).copy()
    target = -s * r
    limit = np.broadcast_to(4.0 * r if max_step is None else max_step, len(Q))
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
        d *= np.minimum(1.0, limit / np.where(step > 0, step, 1.0))[:, None]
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


# ---- sections normal to the edge ------------------------------------------------


def edge_stations(edge, f1, f2, P):
    """For each point, the station of the edge whose normal plane contains it:
    the point E with (p - E) . T = 0, T the unit tangent at E.

    Between the edge's ends E is on the edge's curve. A blend can run past
    them (a fillet running out through a slanted face), so the edge has to
    continue. An edge is where its two supports f1 and f2 meet, and that is
    what continues it: past an end, E is on the intersection of the untrimmed
    supports and T = n1 x n2, whatever kind of curve the edge is stored as.
    For two planes that's the same line, for a plane across a cylinder the
    same circle.

    Returns (E, T, ok).
    """
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    lo, hi = min(edge.t0, edge.t1), max(edge.t0, edge.t1)
    spec = edge.analytic
    if spec is not None and spec[0] == "line":
        _, P0, D = spec
        t = (P - P0) @ D
        ok = np.ones(len(P), bool)
    elif spec is not None and spec[0] == "circle":
        _, C, X, Y, R = spec
        x, y = (P - C) @ X, (P - C) @ Y
        ok = np.hypot(x, y) > 1e-9 * R
        # The angle in the turn that starts at lo. Past hi, go to the nearer end.
        t = lo + np.mod(np.arctan2(y, x) - lo, 2 * np.pi)
        t = np.where(t - hi > lo + 2 * np.pi - t, t - 2 * np.pi, t)
    else:
        _, E, t = distance_to_edge(P, edge)
        D1 = edge.eval_d2(t)[1]
        T = D1 / np.linalg.norm(D1, axis=1)[:, None]
        ok = np.abs(np.einsum("ij,ij->i", P - E, T)) <= 1e-9 * (1.0 + np.linalg.norm(P - E, axis=1))
        at_end = (t == lo) | (t == hi)
        # Closest to an end without being square to it: past that end.
        t = np.where(at_end & ~ok, np.where(t == lo, lo - 1.0, hi + 1.0), t)
        ok |= at_end
    past = ok & ((t < lo) | (t > hi))
    E, D1, _ = edge.eval_d2(np.clip(t, lo, hi))
    T = D1 / np.linalg.norm(D1, axis=1)[:, None]
    if past.any():
        E[past], T[past], ok[past] = _continue_edge(f1, f2, E[past], T[past], P[past])
    return E, T, ok


def _continue_edge(f1, f2, E_end, T_end, P):
    """Stations past an edge's end, on the intersection of its supports.
    Newton from the end's tangent line."""
    along = np.einsum("ij,ij->i", P - E_end, T_end)
    reach = np.linalg.norm(P - E_end, axis=1)
    E, n1, n2, ok = ball_centre_near(f1, f2, 1, 0.0, P, c0=E_end + along[:, None] * T_end, max_step=np.maximum(reach, 1e-9))
    tau = np.cross(n1, n2)
    return E, tau / np.maximum(np.linalg.norm(tau, axis=1), 1e-300)[:, None], ok


def _trace_normal(face, x, T):
    """At the foot of x on the face: signed distance, the outward normal n,
    and m = the unit outward normal *within the plane normal to T* of the
    face's trace in that plane (n with its T-component removed)."""
    sd, n, mag = signed_distance_and_normal(face, x)
    m = n - np.einsum("ij,ij->i", n, T)[:, None] * T
    ml = np.linalg.norm(m, axis=1)
    ok = (mag > 1e-12) & (ml > 1e-6)
    return sd, n, m / np.where(ok, ml, 1.0)[:, None], ok


def section_circle(f1, f2, s: int, r: float, E, T, iters: int = 25):
    """The blend's cross-section in the plane through E normal to T.

    Cut both supports with that plane: two planar curves (the traces). The
    constant-radius section is the circle of radius r in the plane that is
    tangent to both traces, on the solid's side for a convex edge (s = +1)
    and the air side for a concave one. With x_i the tangency point on
    trace i and m_i the trace's outward in-plane unit normal there:

        x_i on support i,   (x_i - E) . T = 0,   x_1 - s r m_1 = x_2 - s r m_2  (= centre C)

    Six equations for x_1, x_2, solved by Newton. The only second-order
    information needed is how m_i turns along its trace (the trace's
    curvature), taken by a finite difference along the trace; it affects the
    convergence rate, not the solution. Started from the rolling ball's
    contacts near E, which use the base only.

    Returns (C, x1, x2, m1, m2, converged).
    """
    E = np.asarray(E, dtype=float).reshape(-1, 3)
    T = np.asarray(T, dtype=float).reshape(-1, 3)
    n_pts = len(E)
    c0, n1, n2, _ = ball_centre_near(f1, f2, s, r, E)
    x = [c0 + s * r * n1, c0 + s * r * n2]
    faces = (f1, f2)
    # An orthonormal basis (b1, b2) of each plane.
    a = np.where((np.abs(T[:, 0]) < 0.9)[:, None], np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
    b1 = np.cross(T, a)
    b1 /= np.linalg.norm(b1, axis=1)[:, None]
    b2 = np.cross(T, b1)
    h = 1e-3 * r
    alive = np.ones(n_pts, bool)
    done = np.zeros(n_pts, bool)

    def residual(x):
        parts = [_trace_normal(f, xi, T) for f, xi in zip(faces, x)]
        c = [xi - s * r * p[2] for xi, p in zip(x, parts)]
        dc = c[0] - c[1]
        F = np.column_stack(
            [
                parts[0][0],
                np.einsum("ij,ij->i", x[0] - E, T),
                parts[1][0],
                np.einsum("ij,ij->i", x[1] - E, T),
                np.einsum("ij,ij->i", dc, b1),
                np.einsum("ij,ij->i", dc, b2),
            ]
        )
        return F, parts, c

    for _ in range(iters):
        F, parts, c = residual(x)
        alive &= parts[0][3] & parts[1][3]
        done = alive & (np.max(np.abs(F), axis=1) < CONVERGED)
        if not (alive & ~done).any():
            break
        J = np.zeros((n_pts, 6, 6))
        for i, (f, xi, (sd, n, m, _ok)) in enumerate(zip(faces, x, parts)):
            w = np.cross(T, n)
            w /= np.maximum(np.linalg.norm(w, axis=1), 1e-300)[:, None]
            # How m turns along the trace.
            xh = xi + h * w
            _, _, mh, okh = _trace_normal(f, xh, T)
            dm = np.where(okh[:, None], (mh - m) / h, 0.0)
            Dc = np.eye(3)[None] - s * r * dm[:, :, None] * w[:, None, :]
            sign = 1.0 if i == 0 else -1.0
            J[:, 2 * i, 3 * i : 3 * i + 3] = n
            J[:, 2 * i + 1, 3 * i : 3 * i + 3] = T
            J[:, 4, 3 * i : 3 * i + 3] = sign * np.einsum("ij,ijk->ik", b1, Dc)
            J[:, 5, 3 * i : 3 * i + 3] = sign * np.einsum("ij,ijk->ik", b2, Dc)
        det = np.linalg.det(J)
        alive &= np.abs(det) > 1e-12
        step = np.zeros((n_pts, 6))
        go = alive & ~done
        if go.any():
            step[go] = np.linalg.solve(J[go], -F[go][..., None])[..., 0]
        size = np.linalg.norm(step, axis=1)
        step *= np.minimum(1.0, r / np.where(size > 0, size, 1.0))[:, None]
        x = [x[0] + step[:, :3], x[1] + step[:, 3:]]
    F, parts, c = residual(x)
    done = alive & parts[0][3] & parts[1][3] & (np.max(np.abs(F), axis=1) < CONVERGED)
    return 0.5 * (c[0] + c[1]), x[0], x[1], parts[0][2], parts[1][2], done


# ---- how fast the ideal blend's normal turns ------------------------------------------


def _centres_and_planes(f1, f2, s, r, edge, X, T_like, family):
    """Centre and plane normal of the blend's section through X (family
    "ball": the ball touching both supports; "section": edge-normal)."""
    if family == "ball":
        C, n1, n2, ok = ball_centre_near(f1, f2, s, r, X, c0=X)
        T = np.cross(n1, n2)
        T /= np.maximum(np.linalg.norm(T, axis=1), 1e-300)[:, None]
        E = C
    else:
        E, T, ok = edge_stations(edge, f1, f2, X)
        C = np.zeros_like(E)
        if ok.any():
            C[ok], _, _, _, _, conv = section_circle(f1, f2, s, r, E[ok], T[ok])
            ok[ok] = conv
    if T_like is not None:
        T = T * np.where(np.einsum("ij,ij->i", T, T_like) < 0, -1.0, 1.0)[:, None]
    return E, C, T, ok


def blend_turning_rate(edge, f1, f2, s: int, r: float, P, family: str):
    """For points near the ideal blend: the largest rate, in rad/mm, at which
    the ideal blend's normal turns there in any direction, and each point's
    distance from that blend (inf where there is none).

    The ideal blend is the family of section circles of radius r. Across it
    the normal turns at about 1/r. Along it the rate depends on how the
    centre curve bends, and it has no upper limit: near the inside of a tight
    bend a correct blend turns as fast as the bend is tight. So the rate is
    measured, on the ideal blend, at the point asked for. The largest rate in
    any direction is the largest singular value of the map dS -> dN, from
    central differences over neighbouring sections. Uses the base only.
    """
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    rate, off = np.zeros(len(P)), np.full(len(P), np.inf)
    E, C, T, ok = _centres_and_planes(f1, f2, s, r, edge, P, None, family)
    d = P - C
    dist = np.linalg.norm(d, axis=1)
    ok &= dist > 0.5 * r
    off[ok] = np.abs(dist - r)[ok]
    i = np.nonzero(ok)[0]
    if len(i) == 0:
        return rate, off
    E, C, T, u = E[i], C[i], T[i], d[i] / dist[i][:, None]
    h = 1e-4 * r
    secs = {0: (C, T)}
    good = np.ones(len(i), bool)
    for m in (-2, -1, 1, 2):
        _, Cm, Tm, okm = _centres_and_planes(f1, f2, s, r, edge, E + m * h * T, T, family)
        secs[m] = (Cm, Tm)
        good &= okm
    psi = 1e-4

    def frame(m):
        Tm = secs[m][1]
        a = u - np.einsum("ij,ij->i", u, Tm)[:, None] * Tm
        a /= np.linalg.norm(a, axis=1)[:, None]
        return a, np.cross(Tm, a)

    fr = {m: frame(m) for m in secs}
    S = lambda m, q: secs[m][0] + r * (np.cos(q) * fr[m][0] + np.sin(q) * fr[m][1])  # noqa: E731
    Sq = lambda m, q: r * (np.cos(q) * fr[m][1] - np.sin(q) * fr[m][0])  # noqa: E731
    St = lambda m, q: (S(m + 1, q) - S(m - 1, q)) / (2 * h)  # noqa: E731

    def normal(m, q):
        n = np.cross(Sq(m, q), St(m, q))
        return n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]

    A = np.stack([St(0, 0.0), Sq(0, 0.0)], axis=2)  # (n, 3, 2)
    B = np.stack([(normal(1, 0.0) - normal(-1, 0.0)) / (2 * h), (normal(0, psi) - normal(0, -psi)) / (2 * psi)], axis=2)
    I, III = np.einsum("nki,nkj->nij", A, A), np.einsum("nki,nkj->nij", B, B)
    det = np.linalg.det(I)
    good &= det > 1e-24
    M = np.linalg.solve(np.where(good[:, None, None], I, np.eye(2)), III)
    tr, dt = np.trace(M, axis1=1, axis2=2), np.linalg.det(M)
    top = np.sqrt(np.maximum(0.0, tr / 2 + np.sqrt(np.maximum(0.0, tr * tr / 4 - dt))))
    rate[i[good]] = top[good]
    off[i[~good]] = np.inf
    return rate, off
