"""Untrimmed surfaces in plain numpy: evaluation and closest-point projection.

Parametrisations follow OCCT's conventions exactly (so (u, v) produced here
can be tested against a face's trimming loops, which are OCCT pcurves), but
every formula below is written out independently and cross-checked against
OCCT evaluation in ``tests/test_geom_surfaces.py``.

Frames come from the surface's gp_Ax3: ``loc``, ``X``, ``Y``, ``Z``. An Ax3 can
be left-handed (Y = -(Z x X)), so Y is always taken as given, never rebuilt.

Natural normal = Su x Sv. A face's outward normal flips this when the face is
REVERSED in its shell; that is handled by ``FaceView``, not here.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np

TWO_PI = 2.0 * np.pi


def _cs(u):
    return np.cos(u)[:, None], np.sin(u)[:, None]


def _as2(u, v):
    u = np.atleast_1d(np.asarray(u, dtype=float))
    v = np.atleast_1d(np.asarray(v, dtype=float))
    u, v = np.broadcast_arrays(u, v)
    return u.ravel(), v.ravel()


@dataclass(frozen=True)
class Frame:
    loc: np.ndarray
    X: np.ndarray
    Y: np.ndarray
    Z: np.ndarray

    def local(self, P):
        d = np.asarray(P, dtype=float).reshape(-1, 3) - self.loc
        return d @ self.X, d @ self.Y, d @ self.Z


class Surface:
    kind: str = "abstract"
    u_period: float | None = None
    v_period: float | None = None

    def eval(self, u, v):  # -> P, Su, Sv, each (n, 3)
        raise NotImplementedError

    def project(self, P):  # -> u, v, foot (n,3), dist (n,)
        raise NotImplementedError

    def project_extended(self, P):
        """Like ``project``, on the surface *and its continuation* past the
        window it is stored with. Analytic surfaces have no window."""
        return self.project(P)

    def point(self, u, v):
        return self.eval(u, v)[0]


@dataclass(frozen=True)
class PlaneSurf(Surface):
    f: Frame
    kind = "plane"

    def eval(self, u, v):
        u, v = _as2(u, v)
        f = self.f
        P = f.loc + u[:, None] * f.X + v[:, None] * f.Y
        n = len(u)
        return P, np.tile(f.X, (n, 1)), np.tile(f.Y, (n, 1))

    def project(self, P):
        x, y, _ = self.f.local(P)
        foot = self.eval(x, y)[0]
        return x, y, foot, np.linalg.norm(np.asarray(P).reshape(-1, 3) - foot, axis=1)


@dataclass(frozen=True)
class CylinderSurf(Surface):
    f: Frame
    R: float
    kind = "cylinder"
    u_period = TWO_PI

    def eval(self, u, v):
        u, v = _as2(u, v)
        f = self.f
        c, s = _cs(u)
        radial = c * f.X + s * f.Y
        P = f.loc + self.R * radial + v[:, None] * f.Z
        Su = self.R * (-s * f.X + c * f.Y)
        Sv = np.tile(f.Z, (len(u), 1))
        return P, Su, Sv

    def project(self, P):
        x, y, z = self.f.local(P)
        u = np.arctan2(y, x)
        foot = self.eval(u, z)[0]
        return u, z, foot, np.linalg.norm(np.asarray(P).reshape(-1, 3) - foot, axis=1)


@dataclass(frozen=True)
class ConeSurf(Surface):
    """S(u,v) = loc + (R + v sin a)(cos u X + sin u Y) + v cos a Z."""

    f: Frame
    R: float
    alpha: float
    kind = "cone"
    u_period = TWO_PI

    def eval(self, u, v):
        u, v = _as2(u, v)
        f = self.f
        c, s = _cs(u)
        sa, ca = np.sin(self.alpha), np.cos(self.alpha)
        radial = c * f.X + s * f.Y
        rho = (self.R + v * sa)[:, None]
        P = f.loc + rho * radial + (v * ca)[:, None] * f.Z
        Su = rho * (-s * f.X + c * f.Y)
        Sv = sa * radial + ca * f.Z
        return P, Su, Sv

    def project(self, P):
        x, y, z = self.f.local(P)
        rho = np.hypot(x, y)
        th = np.arctan2(y, x)
        sa, ca = np.sin(self.alpha), np.cos(self.alpha)
        # Generator in the half-plane at angle th: (R + t sa, t ca).
        t1 = (rho - self.R) * sa + z * ca
        d1 = np.hypot(rho - (self.R + t1 * sa), z - t1 * ca)
        # Generator of the opposite half-plane (angle th + pi), seen in the
        # same (rho, z) coordinates: (-(R + t sa), t ca).
        t2 = -(rho + self.R) * sa + z * ca
        d2 = np.hypot(rho + (self.R + t2 * sa), z - t2 * ca)
        use2 = d2 < d1
        u = np.where(use2, th + np.pi, th)
        v = np.where(use2, t2, t1)
        foot = self.eval(u, v)[0]
        return u, v, foot, np.linalg.norm(np.asarray(P).reshape(-1, 3) - foot, axis=1)


@dataclass(frozen=True)
class SphereSurf(Surface):
    f: Frame
    R: float
    kind = "sphere"
    u_period = TWO_PI

    def eval(self, u, v):
        u, v = _as2(u, v)
        f = self.f
        c, s = _cs(u)
        cv, sv = np.cos(v)[:, None], np.sin(v)[:, None]
        radial = c * f.X + s * f.Y
        P = f.loc + self.R * (cv * radial + sv * f.Z)
        Su = self.R * cv * (-s * f.X + c * f.Y)
        Sv = self.R * (-sv * radial + cv * f.Z)
        return P, Su, Sv

    def project(self, P):
        x, y, z = self.f.local(P)
        u = np.arctan2(y, x)
        v = np.arctan2(z, np.hypot(x, y))
        foot = self.eval(u, v)[0]
        return u, v, foot, np.linalg.norm(np.asarray(P).reshape(-1, 3) - foot, axis=1)


@dataclass(frozen=True)
class TorusSurf(Surface):
    """S(u,v) = loc + (R + r cos v)(cos u X + sin u Y) + r sin v Z."""

    f: Frame
    R: float
    r: float
    kind = "torus"
    u_period = TWO_PI
    v_period = TWO_PI

    def eval(self, u, v):
        u, v = _as2(u, v)
        f = self.f
        c, s = _cs(u)
        cv, sv = np.cos(v)[:, None], np.sin(v)[:, None]
        radial = c * f.X + s * f.Y
        P = f.loc + (self.R + self.r * cv) * radial + self.r * sv * f.Z
        Su = (self.R + self.r * cv) * (-s * f.X + c * f.Y)
        Sv = self.r * (-sv * radial + cv * f.Z)
        return P, Su, Sv

    def project(self, P):
        x, y, z = self.f.local(P)
        u = np.arctan2(y, x)
        v = np.arctan2(z, np.hypot(x, y) - self.R)
        foot = self.eval(u, v)[0]
        return u, v, foot, np.linalg.norm(np.asarray(P).reshape(-1, 3) - foot, axis=1)


@dataclass
class SampledSurf(Surface):
    """Any other surface (B-spline, offset, revolution, ...).

    Only point/derivative *evaluation* comes from outside (``eval_fn``); the
    closest-point search is our own: nearest seed on a grid, then
    Gauss-Newton on |S(u,v) - p|^2, clamped to the parameter domain.
    """

    eval_fn: Callable[[np.ndarray, np.ndarray], tuple]
    u_range: tuple[float, float]
    v_range: tuple[float, float]
    u_period: float | None = None
    v_period: float | None = None
    kind: str = "sampled"
    seed_n: int = 41
    _seeds: tuple | None = field(default=None, repr=False)
    _closed: tuple | None = field(default=None, repr=False)

    def eval(self, u, v):
        u, v = _as2(u, v)
        return self.eval_fn(u, v)

    def _seed_grid(self):
        if self._seeds is None:
            us = np.linspace(*self.u_range, self.seed_n)
            vs = np.linspace(*self.v_range, self.seed_n)
            U, V = np.meshgrid(us, vs, indexing="ij")
            U, V = U.ravel(), V.ravel()
            self._seeds = (U, V, self.eval(U, V)[0])
        return self._seeds

    def _closed_directions(self) -> tuple[bool, bool]:
        """Whether the window's two ends in u (in v) are the same curve in
        space, measured on the seed grid: closer together than half a seed
        step. Loose on purpose. It only buys a second start; the nearer foot
        wins either way. A direction flagged periodic needs none."""
        if self._closed is None:
            G = self._seed_grid()[2].reshape(self.seed_n, self.seed_n, 3)

            def closed(A):  # A[i]: the seed row at parameter i of this direction
                gap = np.linalg.norm(A[-1] - A[0], axis=1).max()
                return bool(gap < 0.5 * np.linalg.norm(A[1] - A[0], axis=1).max())

            self._closed = (
                self.u_period is None and closed(G),
                self.v_period is None and closed(G.transpose(1, 0, 2)),
            )
        return self._closed

    def _clamp(self, u, v):
        if self.u_period is None:
            u = np.clip(u, *self.u_range)
        if self.v_period is None:
            v = np.clip(v, *self.v_range)
        return u, v

    def _newton(self, P, u, v, move, iters: int = 40):
        """Gauss-Newton on |S(u,v) - p|^2 from (u, v), one point at a time in
        effect: ``move(u, v, du, dv)`` returns the next parameters, and a
        point drops out once a step no longer moves it by more than rounding.
        From there on it would only repeat itself."""
        u, v = u.copy(), v.copy()
        tiny_u, tiny_v = (4 * np.finfo(float).eps * max(abs(a), abs(b)) for a, b in (self.u_range, self.v_range))
        todo = np.arange(len(P))
        for _ in range(iters):
            uu, vv = u[todo], v[todo]
            X, Su, Sv = self.eval(uu, vv)
            r = X - P[todo]
            a11 = (Su * Su).sum(1)
            a12 = (Su * Sv).sum(1)
            a22 = (Sv * Sv).sum(1)
            b1 = -(Su * r).sum(1)
            b2 = -(Sv * r).sum(1)
            det = a11 * a22 - a12 * a12
            ok = np.abs(det) > 1e-300
            du = np.where(ok, (b1 * a22 - b2 * a12) / np.where(ok, det, 1), 0.0)
            dv = np.where(ok, (a11 * b2 - a12 * b1) / np.where(ok, det, 1), 0.0)
            u[todo], v[todo] = move(uu, vv, du, dv)
            todo = todo[(np.abs(u[todo] - uu) > tiny_u) | (np.abs(v[todo] - vv) > tiny_v)]
            if len(todo) == 0:
                break
        return u, v

    def project(self, P):
        P = np.asarray(P, dtype=float).reshape(-1, 3)
        U, V, S = self._seed_grid()
        # nearest seed (chunked to bound memory)
        idx = np.empty(len(P), dtype=int)
        for a in range(0, len(P), 512):
            d2 = ((P[a : a + 512, None, :] - S[None, :, :]) ** 2).sum(-1)
            idx[a : a + 512] = d2.argmin(1)
        u, v = self._newton(P, U[idx], V[idx], lambda u, v, du, dv: self._clamp(u + du, v + dv))
        foot = self.eval(u, v)[0]
        d = np.linalg.norm(P - foot, axis=1)
        # On a closed surface that isn't flagged periodic, a search that runs
        # into one end of the window should carry on from the other end: the
        # same place in space. Try that and keep the nearer foot.
        (u0, u1), (v0, v1) = self.u_range, self.v_range
        cu, cv = self._closed_directions()
        for flip_u, flip_v in ((cu, False), (False, cv), (cu and cv, cu and cv)):
            if not (flip_u or flip_v):
                continue
            held = np.ones(len(P), bool)
            if flip_u:
                held &= (u <= u0) | (u >= u1)
            if flip_v:
                held &= (v <= v0) | (v >= v1)
            i = np.nonzero(held)[0]
            if len(i) == 0:
                continue
            U = np.where(u[i] <= u0, u1, u0) if flip_u else u[i]
            V = np.where(v[i] <= v0, v1, v0) if flip_v else v[i]
            U, V = self._newton(P[i], U, V, lambda u, v, du, dv: self._clamp(u + du, v + dv))
            X = self.eval(U, V)[0]
            dist = np.linalg.norm(P[i] - X, axis=1)
            j, better = i[dist < d[i]], dist < d[i]
            u[j], v[j], foot[j], d[j] = U[better], V[better], X[better], dist[better]
        return u, v, foot, d

    def project_extended(self, P):
        """Projection that may leave the parameter window.

        A plane or cylinder stored as a B-spline patch ends at the patch's
        edge; stored as itself it doesn't. Past its window ``eval_fn`` gives
        the underlying surface, and past *that* the continuation of its last
        polynomial piece, which for an exact conversion is the same plane or
        cylinder. So: project as usual, and where the foot is held at the
        window's edge, go on with Newton without the window, up to one window
        width out. A search that doesn't end square to the surface keeps the
        ordinary foot.
        """
        P = np.asarray(P, dtype=float).reshape(-1, 3)
        u, v, foot, d = self.project(P)
        (u0, u1), (v0, v1) = self.u_range, self.v_range
        held = np.zeros(len(P), bool)
        if self.u_period is None:
            held |= (u <= u0) | (u >= u1)
        if self.v_period is None:
            held |= (v <= v0) | (v >= v1)
        i = np.nonzero(held)[0]
        if len(i) == 0:
            return u, v, foot, d
        w, h = u1 - u0, v1 - v0
        U, V = self._newton(
            P[i], u[i], v[i], lambda u, v, du, dv: (u + np.clip(du, -w / 4, w / 4), v + np.clip(dv, -h / 4, h / 4))
        )
        X, Su, Sv = self.eval(U, V)
        r = P[i] - X
        dist = np.linalg.norm(r, axis=1)
        slope = [np.abs((D * r).sum(1)) / np.maximum(np.linalg.norm(D, axis=1), 1e-300) for D in (Su, Sv)]
        good = (np.maximum(*slope) <= 1e-10 * (1.0 + dist)) & (dist <= d[i])
        good &= (U >= u0 - w) & (U <= u1 + w) & (V >= v0 - h) & (V <= v1 + h)
        j = i[good]
        u[j], v[j], foot[j], d[j] = U[good], V[good], X[good], dist[good]
        return u, v, foot, d


def unit_normals(Su, Sv):
    n = np.cross(Su, Sv)
    norm = np.linalg.norm(n, axis=1)
    out = np.zeros_like(n)
    good = norm > 0
    out[good] = n[good] / norm[good, None]
    return out, norm
