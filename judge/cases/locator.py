"""Geometric edge locator (docs/02_JUDGE_SPEC.md §2).

An edge is named by where it is, not by its index. The algorithm, which the
runner must mirror (docs/judge-design.md D-03):

1. For every non-degenerate edge, compute a *reference point*:
   - open edge: its arc-length midpoint (geometry only, independent of
     parametrisation);
   - closed edge (first vertex == last vertex, e.g. a full circle): the
     closest point on the curve to the locator midpoint, since a closed
     edge's "midpoint" depends on where the kernel put its seam vertex.
2. Candidates are edges whose reference point is within ``locator_tol`` of
   the locator midpoint.
3. Among candidates, pick the one whose unit tangent at the reference point
   is most parallel (|dot|, direction-agnostic) to the locator tangent.
4. Errors, never guesses: no candidate; best tangent off by more than
   ``TANGENT_ANGLE_TOL``; or two candidates whose tangents both agree.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from judge.cases.schema import EdgeLocator
from judge.geom.curves import param_at_arc_fraction
from judge.geom.distance import distance_to_edge

# Max angle between the locator tangent and the matched edge's tangent. This
# validates case authoring (a case's tangent must describe the edge it names),
# it is not a scoring tolerance.
TANGENT_ANGLE_TOL = 1e-3  # rad


class LocatorError(ValueError):
    pass


@dataclass(frozen=True)
class LocatedEdge:
    edge_index: int
    distance: float
    tangent_angle: float
    ref_point: np.ndarray
    ref_tangent: np.ndarray


def _ref_point(edge, target: np.ndarray):
    if edge.closed:
        _, C, t = distance_to_edge(target[None, :], edge)
        t = float(t[0])
    else:
        t = param_at_arc_fraction(edge, 0.5)
    P, D1, _ = edge.eval_d2([t])
    tan = D1[0] / np.linalg.norm(D1[0])
    return P[0], tan


def _angle(a: np.ndarray, b: np.ndarray) -> float:
    c = abs(float(np.dot(a, b)))
    s = float(np.linalg.norm(np.cross(a, b)))
    return float(np.arctan2(s, c))


def candidates(model, loc: EdgeLocator, tol: float) -> list[LocatedEdge]:
    target = np.asarray(loc.midpoint, dtype=float)
    tan = np.asarray(loc.tangent, dtype=float)
    out = []
    for e in model.edges:
        if e.degenerated:
            continue
        # Cheap rejection: the reference point lies on the curve, and every
        # curve point is within one chord length of some polyline vertex.
        nearest_vertex = np.min(np.linalg.norm(e.polyline - target, axis=1))
        if nearest_vertex > tol + _seg_len(e):
            continue
        P, T = _ref_point(e, target)
        d = float(np.linalg.norm(P - target))
        if d <= tol:
            out.append(LocatedEdge(e.index, d, _angle(T, tan), P, T))
    return out


def _seg_len(e) -> float:
    if len(e.polyline) < 2:
        return 0.0
    return float(np.max(np.linalg.norm(np.diff(e.polyline, axis=0), axis=1)))


def locate_edge(model, loc: EdgeLocator, tol: float) -> LocatedEdge:
    cands = candidates(model, loc, tol)
    if not cands:
        raise LocatorError(f"no edge within locator_tol={tol:g} of {list(loc.midpoint)}")
    cands.sort(key=lambda c: c.tangent_angle)
    best = cands[0]
    if best.tangent_angle > TANGENT_ANGLE_TOL:
        raise LocatorError(
            f"edge near {list(loc.midpoint)} has tangent off by {best.tangent_angle:.3g} rad"
        )
    if len(cands) > 1 and cands[1].tangent_angle <= TANGENT_ANGLE_TOL:
        raise LocatorError(f"ambiguous locator {list(loc.midpoint)}: {len(cands)} matching edges")
    return best


def locate_all(model, locators, tol: float) -> list[LocatedEdge]:
    """Locate every locator; two locators naming the same edge is an error."""
    found = [locate_edge(model, loc, tol) for loc in locators]
    idx = [f.edge_index for f in found]
    if len(set(idx)) != len(idx):
        raise LocatorError("two locators resolve to the same edge")
    return found
