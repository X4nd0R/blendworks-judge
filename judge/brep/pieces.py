"""How a face's surface is put together: the parameter lines where one
polynomial piece ends and the next begins, and one-sided evaluation at them.

Reads knots, poles and weights from OCCT and nothing else. A surface can only
have a crease, or turn fast in a hurry, where its pieces meet or where a piece
itself does; F7 (judge/checks/creases.py) looks at both.
"""

from __future__ import annotations

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.Geom import (
    Geom_BezierCurve,
    Geom_BezierSurface,
    Geom_BSplineCurve,
    Geom_BSplineSurface,
    Geom_Conic,
    Geom_ElementarySurface,
    Geom_Line,
    Geom_OffsetCurve,
    Geom_OffsetSurface,
    Geom_RectangularTrimmedSurface,
    Geom_SurfaceOfLinearExtrusion,
    Geom_SurfaceOfRevolution,
    Geom_TrimmedCurve,
)

from judge.geom.bspline import BSplineSurface


class UnknownSurfaceError(ValueError):
    """A surface type whose pieces we can't read. Never treated as smooth."""


class SurfacePieces:
    """``breaks(axis, lo, hi)``: the piece boundaries strictly inside
    (lo, hi) in u (axis 0) or v (axis 1). ``eval(u, v, side_u, side_v)``:
    points and first derivatives, on the piece ending (-1) or starting (+1)
    at that parameter."""

    def __init__(self, breaks_u, breaks_v, period_u, period_v, eval_sided):
        self._breaks = (np.asarray(breaks_u, float), np.asarray(breaks_v, float))
        self._period = (period_u, period_v)
        self._eval = eval_sided

    def breaks(self, axis: int, lo: float, hi: float) -> np.ndarray:
        b, period = self._breaks[axis], self._period[axis]
        if period and len(b):
            k = np.arange(np.floor((lo - b[-1]) / period), np.ceil((hi - b[0]) / period) + 1)
            b = np.unique((b[None, :] + period * k[:, None]).ravel())
        eps = 1e-12 * max(1.0, abs(lo), abs(hi))
        return b[(b > lo + eps) & (b < hi - eps)]

    def eval(self, u, v, side_u, side_v):
        u, v, side_u, side_v = (np.asarray(a, float) for a in (u, v, side_u, side_v))
        return self._eval(u, v, side_u, side_v)


def _array2(a, conv):
    return np.array([[conv(a.Value(i, j)) for j in range(a.LowerCol(), a.UpperCol() + 1)] for i in range(a.LowerRow(), a.UpperRow() + 1)])


def _array1(a):
    return np.array([a.Value(i) for i in range(a.Lower(), a.Upper() + 1)], float)


def _wrap(t, side, lo, period):
    """Bring a parameter of a periodic direction into [lo, lo + period]. At
    the closure the side decides which end it is."""
    x = lo + np.mod(t - lo, period)
    at = np.minimum(x - lo, lo + period - x) <= 1e-12 * max(1.0, abs(lo) + period)
    return np.where(at, np.where(side < 0, lo + period, lo), x)


def _bspline(s) -> SurfacePieces:
    s = s.Copy()  # opened below; the shape's own surface stays as it is
    pu, pv = (s.UPeriod() if s.IsUPeriodic() else None), (s.VPeriod() if s.IsVPeriodic() else None)
    if pu:
        s.SetUNotPeriodic()
    if pv:
        s.SetVNotPeriodic()
    xyz = _array2(s.Poles(), lambda p: (p.X(), p.Y(), p.Z()))
    w = np.array([[s.Weight(i, j) for j in range(1, s.NbVPoles() + 1)] for i in range(1, s.NbUPoles() + 1)])
    b = BSplineSurface(s.UDegree(), s.VDegree(), _array1(s.UKnotSequence()), _array1(s.VKnotSequence()), xyz, w)
    ku, kv = b.u.breaks, b.v.breaks

    def ev(u, v, su, sv):
        if pu:
            u = _wrap(u, su, ku[0], pu)
        if pv:
            v = _wrap(v, sv, kv[0], pv)
        return b.eval(u, v, su, sv)

    return SurfacePieces(ku, kv, pu, pv, ev)


def _bezier(s) -> SurfacePieces:
    xyz = _array2(s.Poles(), lambda p: (p.X(), p.Y(), p.Z()))
    nu, nv = xyz.shape[:2]
    w = np.array([[s.Weight(i, j) for j in range(1, nv + 1)] for i in range(1, nu + 1)])
    b = BSplineSurface(nu - 1, nv - 1, [0.0] * nu + [1.0] * nu, [0.0] * nv + [1.0] * nv, xyz, w)
    return SurfacePieces([], [], None, None, b.eval)


def _curve_breaks(c) -> np.ndarray:
    if isinstance(c, (Geom_TrimmedCurve, Geom_OffsetCurve)):
        return _curve_breaks(c.BasisCurve())
    if isinstance(c, Geom_BSplineCurve):
        return np.array([c.Knot(i) for i in range(1, c.NbKnots() + 1)], float)
    if isinstance(c, (Geom_BezierCurve, Geom_Line, Geom_Conic)):
        return np.zeros(0)
    raise UnknownSurfaceError(f"curve type {type(c).__name__}")


def _breaks_of(s) -> tuple[np.ndarray, np.ndarray]:
    none = np.zeros(0)
    if isinstance(s, (Geom_RectangularTrimmedSurface, Geom_OffsetSurface)):
        return _breaks_of(s.BasisSurface())
    if isinstance(s, Geom_SurfaceOfLinearExtrusion):
        return _curve_breaks(s.BasisCurve()), none
    if isinstance(s, Geom_SurfaceOfRevolution):
        return none, _curve_breaks(s.BasisCurve())
    if isinstance(s, Geom_BSplineSurface):
        return tuple(np.array([k(i) for i in range(1, n + 1)], float) for k, n in ((s.UKnot, s.NbUKnots()), (s.VKnot, s.NbVKnots())))
    if isinstance(s, (Geom_BezierSurface, Geom_ElementarySurface)):
        return none, none
    raise UnknownSurfaceError(f"surface type {type(s).__name__}")


def _swept(s, surface) -> SurfacePieces:
    """Extrusions, revolutions, offsets: OCCT evaluates them. One-sided
    values are taken a millionth of a piece inside."""
    bu, bv = _breaks_of(s)
    pu, pv = (s.UPeriod() if s.IsUPeriodic() else None), (s.VPeriod() if s.IsVPeriodic() else None)

    def step(t, side, b):
        if len(b) < 2:
            return t
        near = np.abs(t[:, None] - b[None, :]).argmin(axis=1)
        other = np.clip(near + side.astype(int), 0, len(b) - 1)
        inside = 1e-6 * np.abs(b[other] - b[near])
        return np.where(np.abs(t - b[near]) < inside, b[near] + side * inside, t)

    def ev(u, v, su, sv):
        if pu and len(bu):
            u = _wrap(u, su, bu[0], pu)
        if pv and len(bv):
            v = _wrap(v, sv, bv[0], pv)
        return surface.eval(step(u, su, bu), step(v, sv, bv))

    return SurfacePieces(bu, bv, pu, pv, ev)


def pieces_of(face) -> SurfacePieces:
    """``face``: a judge.brep.model.FaceView."""
    s = BRep_Tool.Surface_s(face.shape)
    while isinstance(s, Geom_RectangularTrimmedSurface):
        s = s.BasisSurface()
    if isinstance(s, Geom_BSplineSurface):
        return _bspline(s)
    if isinstance(s, Geom_BezierSurface):
        return _bezier(s)
    if isinstance(s, Geom_ElementarySurface):
        return SurfacePieces([], [], None, None, lambda u, v, su, sv: face.surface.eval(u, v))
    return _swept(s, face.surface)
