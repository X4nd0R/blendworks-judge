"""B-spline evaluation in plain numpy, one polynomial piece at a time.

Written out here instead of read from OCCT because F7 needs the *one-sided*
values at a knot: the limit from the piece on the left and the one from the
piece on the right. ``side`` picks the piece (-1: the one that ends at this
parameter, +1: the one that starts there), and that piece's own polynomial is
evaluated, so nothing is nudged off the knot and no piece is too narrow to be
seen. Cross-checked against OCCT's evaluation in tests/test_creases.py.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def _span_basis(knots, p: int, span, t):
    """The p + 1 basis functions that live on knot span ``span[i]``, and their
    first derivatives, at t[i] (Cox-de Boor; t may be anywhere, the span's
    polynomial is what gets evaluated)."""
    n = len(t)
    N = np.zeros((n, p + 1))
    N[:, 0] = 1.0
    lower = N[:, :1]
    for d in range(1, p + 1):
        lower = N[:, :d].copy()
        saved = np.zeros(n)
        for j in range(d):
            hi, lo = knots[span + j + 1], knots[span + 1 - d + j]
            w = lower[:, j] / (hi - lo)
            N[:, j] = saved + (hi - t) * w
            saved = (t - lo) * w
        N[:, d] = saved
    D = np.zeros((n, p + 1))
    for j in range(p):  # from the degree p - 1 functions left in ``lower``
        w = p * lower[:, j] / (knots[span + j + 1] - knots[span + 1 - p + j])
        D[:, j] -= w
        D[:, j + 1] += w
    return N, D


@dataclass
class _Direction:
    degree: int
    knots: np.ndarray  # flat, clamped or not
    n_poles: int

    @property
    def breaks(self) -> np.ndarray:
        k = self.knots[self.degree : self.n_poles + 1]
        return np.unique(k)

    def span(self, t, side):
        """Index i with knots[i] < knots[i + 1] whose piece t belongs to."""
        k = self.knots[self.degree : self.n_poles + 1]
        right = np.searchsorted(k, t, side="right") - 1
        left = np.searchsorted(k, t, side="left") - 1
        i = np.where(np.asarray(side) < 0, left, right)
        first = np.searchsorted(k, k[0], side="right") - 1
        last = np.searchsorted(k, k[-1], side="left") - 1
        return np.clip(i, first, last) + self.degree


class BSplineSurface:
    """Rational B-spline surface from its knots, poles (nu, nv, 3) and
    weights (nu, nv). Not periodic: a periodic one is opened first."""

    def __init__(self, degree_u, degree_v, knots_u, knots_v, poles, weights):
        poles, weights = np.asarray(poles, float), np.asarray(weights, float)
        self.u = _Direction(degree_u, np.asarray(knots_u, float), poles.shape[0])
        self.v = _Direction(degree_v, np.asarray(knots_v, float), poles.shape[1])
        self._h = np.concatenate([poles * weights[..., None], weights[..., None]], axis=2)

    def eval(self, u, v, side_u, side_v):
        """Points and first derivatives, each (n, 3)."""
        iu, iv = self.u.span(u, side_u), self.v.span(v, side_v)
        p, q = self.u.degree, self.v.degree
        Nu, Du = _span_basis(self.u.knots, p, iu, u)
        Nv, Dv = _span_basis(self.v.knots, q, iv, v)
        H = self._h[(iu[:, None] - p + np.arange(p + 1))[:, :, None], (iv[:, None] - q + np.arange(q + 1))[:, None, :]]
        A = np.einsum("ni,nj,nijk->nk", Nu, Nv, H)
        Au = np.einsum("ni,nj,nijk->nk", Du, Nv, H)
        Av = np.einsum("ni,nj,nijk->nk", Nu, Dv, H)
        w = A[:, 3:]
        P = A[:, :3] / w
        return P, (Au[:, :3] - Au[:, 3:] * P) / w, (Av[:, :3] - Av[:, 3:] * P) / w
