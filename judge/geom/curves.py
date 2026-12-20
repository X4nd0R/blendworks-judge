"""Arc length on edge curves (our own quadrature over |C'(t)|)."""

from __future__ import annotations

import numpy as np

from judge.geom.quadrature import composite_nodes


def arc_length(edge, ta=None, tb=None, pieces: int = 16, order: int = 16) -> float:
    ta = edge.t0 if ta is None else ta
    tb = edge.t1 if tb is None else tb
    if ta == tb:
        return 0.0
    t, w = composite_nodes(ta, tb, pieces, order)
    _, D1, _ = edge.eval_d2(t)
    return float((np.linalg.norm(D1, axis=1) * w).sum())


def param_at_arc_fraction(edge, frac: float, tol: float = 1e-13) -> float:
    """Parameter t where arc length from t0 is ``frac`` of the total.

    Newton on s(t) - target with a bisection safeguard. Parametrisation
    independent: the result depends only on the curve's geometry.
    """
    total = arc_length(edge)
    target = frac * total
    lo, hi = edge.t0, edge.t1
    t = edge.t0 + frac * (edge.t1 - edge.t0)
    for _ in range(100):
        s = arc_length(edge, edge.t0, t)
        g = s - target
        if abs(g) <= tol * max(1.0, total):
            break
        if g > 0:
            hi = t
        else:
            lo = t
        speed = float(np.linalg.norm(edge.eval_d2([t])[1][0]))
        t_new = t - g / speed if speed > 0 else 0.5 * (lo + hi)
        if not (lo < t_new < hi):
            t_new = 0.5 * (lo + hi)
        t = t_new
    return t
