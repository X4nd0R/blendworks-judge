"""Closed-form answers for A1 (docs/02_JUDGE_SPEC.md §3C).

The generator writes these into ``case.expect.analytic``; A1 compares them
with the volume change our own integrator measures. Pure math: no geometry
library, no kernel.

Notation: a rolling ball of radius ``r`` in a wedge of opening ``alpha``
(the angle between the two support faces, measured on the side the ball is
in) touches each face ``r / tan(alpha/2)`` from the edge. The region the
fillet removes (convex edge) or adds (concave edge) has the cross-section
of a *spandrel*: the kite (edge, contact, centre, contact) minus the circular
sector of angle ``pi - alpha`` at the ball centre.
"""

from __future__ import annotations

import math


def spandrel_area(r: float, alpha: float) -> float:
    """Cross-section area between the two faces and the fillet arc:
    ``r^2 (cot(alpha/2) - (pi - alpha)/2)``. At alpha = pi/2 this is
    ``r^2 (1 - pi/4)``."""
    _check(r, alpha)
    return r * r * (1.0 / math.tan(alpha / 2) - (math.pi - alpha) / 2)


def spandrel_centroid(r: float, alpha: float) -> float:
    """Distance from the sharp edge to the spandrel's centroid, along the
    wedge bisector (towards the ball centre)."""
    _check(r, alpha)
    h = alpha / 2
    d_centre = r / math.sin(h)  # edge -> ball centre
    kite = r * r / math.tan(h)
    # The kite is two congruent right triangles (edge, contact, centre); the
    # centroid of each, projected on the bisector, is a third of the way from
    # each vertex: (0 + contact_proj + d_centre) / 3 with contact_proj =
    # (r / tan h) * cos h.
    kite_c = (r / math.tan(h) * math.cos(h) + d_centre) / 3
    beta = (math.pi - alpha) / 2  # half-angle of the sector at the centre
    sector = r * r * beta
    # A sector's centroid sits 2 r sin(beta) / (3 beta) from its apex, here
    # pointing from the centre back towards the edge.
    sector_c = d_centre - 2 * r * math.sin(beta) / (3 * beta)
    return (kite * kite_c - sector * sector_c) / (kite - sector)


def straight_edge_volume(r: float, alpha: float, length: float) -> float:
    """Volume between the faces and the fillet along a straight edge whose
    ends are cut square by faces perpendicular to it (prism-like)."""
    return spandrel_area(r, alpha) * length


def box_corner_volume_removed(r: float, lengths) -> float:
    """Volume removed by an equal-radius fillet of the three edges at one
    box corner, where each edge's other end is a sharp box corner:
    ``r^2 (1 - pi/4) (L1 + L2 + L3 - 3 r) + r^3 (1 - pi/6)``.

    Along each edge, away from the corner, the removed cross-section is the
    90-degree spandrel. In the r-cube at the corner the solid keeps exactly
    the ball octant (the points within r of the inset corner), so the cube
    loses ``r^3 - pi r^3 / 6``.
    """
    L1, L2, L3 = lengths
    if min(L1, L2, L3) < r:
        raise ValueError("edges shorter than r: formula doesn't apply")
    return spandrel_area(r, math.pi / 2) * (L1 + L2 + L3 - 3 * r) + r**3 * (1 - math.pi / 6)


def revolved_edge_volume(r: float, alpha: float, corner_rho: float, bisector_rho: float) -> float:
    """Pappus: volume swept by the spandrel of a circular edge (an edge that
    is a full circle of radius ``corner_rho`` about an axis, between two
    faces of revolution). ``bisector_rho`` is the radial component of the
    unit wedge bisector in the profile plane (+ away from the axis)."""
    rho_c = corner_rho + spandrel_centroid(r, alpha) * bisector_rho
    if rho_c <= 0:
        raise ValueError("spandrel crosses the axis")
    return 2 * math.pi * rho_c * spandrel_area(r, alpha)


def _check(r, alpha):
    if not r > 0:
        raise ValueError("radius must be > 0")
    if not 0 < alpha < math.pi:
        raise ValueError("wedge angle must be in (0, pi)")
