"""Shared analysis for the fillet-geometry checks F1-F5.

Everything here is computed from the *case* and the *base* solid, plus
sampling of the result. Nothing asks the kernel what it did. Concretely:

* each requested edge is located on the base (geometric locator), and we
  derive its two support faces, its convexity and its wedge angle from base
  geometry alone;
* each result face is classified as either lying on a base surface
  ("kept") or "new" (a fillet face, or junk). Classification is coarse on
  purpose: it only decides *which* strict test a face gets, it never passes
  anything by itself.

Conventions
-----------
``alpha`` is the opening angle of the wedge the rolling ball sits in:
``pi - angle(n1, n2)`` for outward normals n1, n2 of the two supports. A
ball of radius r touching both supports has its centre ``r / sin(alpha/2)``
from the edge and touches each support ``r / tan(alpha/2)`` from the edge.

``s`` is +1 for a convex edge (material removed, ball centre inside the
solid) and -1 for a concave edge (material added, centre outside). A
rolling-ball fillet point p with outward normal n has its ball centre at
``c = p - s * r * n`` and that centre has signed distance ``-s * r`` to both
supports (signed distance is positive on the outward side).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from judge.cases.locator import locate_all
from judge.checks.base import Context
from judge.geom.curves import param_at_arc_fraction
from judge.geom.distance import distance_to_edge, project_to_face_surface, project_to_support

# Arc-length fractions at which a requested edge's local geometry
# (convexity, wedge angle) is sampled.
EDGE_FRACTIONS = np.linspace(0.1, 0.9, 9)

# Face classification: a result face is "kept" (lies on a base surface) if
# every sample is within CLASSIFY_DIST of that surface and its outward normal
# is within CLASSIFY_COS of the base face's. Coarse on purpose: F5 then
# measures kept faces strictly against meta_tol.
CLASSIFY_ABS = 10.0  # x meta_tol
CLASSIFY_REL = 1e-3  # x smallest requested radius
CLASSIFY_COS = 0.999

# A new face is attributed to every requested edge some sample of it lies
# within PROXIMITY x contact distance of.
PROXIMITY = 1.25

# Samples per face used for classification (F1 resamples at >= 2000).
CLASSIFY_SAMPLES = 200


class AnalysisError(RuntimeError):
    """The case can't be analysed (the Judge's problem, reported as error)."""


@dataclass
class RequestedEdge:
    locator_index: int
    base_edge: int
    radius: float
    supports: tuple[int, int]  # base face indices
    convexity: int  # +1 convex, -1 concave
    alpha_min: float  # smallest wedge angle along the edge
    alpha_max: float
    points: np.ndarray  # base-edge points at EDGE_FRACTIONS
    alphas: np.ndarray  # wedge angle at each of those points

    @property
    def contact_distance(self) -> float:
        """Largest distance from the edge to a ball contact line."""
        return self.radius / np.tan(self.alpha_min / 2)

    @property
    def gaps(self) -> np.ndarray:
        """Distance from the old sharp edge to the ideal fillet surface, at
        each of ``points``."""
        return self.radius / np.sin(self.alphas / 2) - self.radius


@dataclass
class FaceClass:
    face: int
    kind: str  # "kept" | "new"
    base_faces: list[int] = field(default_factory=list)  # kept: base faces whose surface it lies on
    near_edges: list[int] = field(default_factory=list)  # new: RequestedEdge indices nearby


@dataclass
class FilletAnalysis:
    edges: list[RequestedEdge]
    faces: list[FaceClass]
    classify_dist: float

    @property
    def new_faces(self) -> list[FaceClass]:
        return [f for f in self.faces if f.kind == "new"]

    @property
    def kept_faces(self) -> list[FaceClass]:
        return [f for f in self.faces if f.kind == "kept"]

    def face_class(self, i: int) -> FaceClass:
        return self.faces[i]


def not_applicable(ctx: Context) -> str | None:
    """Why F-checks don't apply to this case, or None. Decided from the case."""
    if ctx.case.expect.outcome != "success":
        return f"expected outcome is {ctx.case.expect.outcome!r}"
    return None


def fillet_groups(ctx: Context) -> list[tuple[float, object]]:
    """Every requested edge with its radius, in case order.

    docs/judge-design.md D-05 (settled): ``ops`` are radius groups of ONE
    simultaneous fillet operation, not a sequence. All edges are located on
    the base solid; an edge named in two groups is a case error.
    """
    return ctx.case.all_edges


# ---- requested edges ------------------------------------------------------


def _outward_at(face, P):
    uv, foot, _ = project_to_face_surface(face, P)
    _, n, mag = face.outward(uv[:, 0], uv[:, 1])
    if np.any(mag < 1e-12):
        raise AnalysisError(f"singular normal on face {face.index}")
    return uv, foot, n


def _inward_direction(face, P, n, T, delta):
    """Unit direction at P, tangent to ``face`` and perpendicular to the edge
    tangent T, that points into the face. Decided by our own trimming test."""
    d = np.cross(n, T)
    d /= np.linalg.norm(d, axis=1, keepdims=True)

    def inside(Q):
        # A probe that left the surface altogether (the edge is the natural
        # boundary of a patch, so there is no surface under it) projects back
        # onto the boundary from ~delta away: that is "outside", whatever the
        # trimming test says about the boundary point. A probe along a curved
        # surface is only O(delta^2) off it.
        uv, _, dist = project_to_face_surface(face, Q)
        return face.contains_uv(uv) & (dist < 0.5 * delta)

    plus = inside(P + delta * d)
    minus = inside(P - delta * d)
    if np.any(plus == minus):
        raise AnalysisError(f"can't tell which side of the edge face {face.index} is on")
    return np.where(plus[:, None], d, -d)


def analyse_edge(base, located, radius: float, locator_index: int) -> RequestedEdge:
    ei = located.edge_index
    edge = base.edges[ei]
    sup = base.faces_of_edge(ei)
    if len(sup) != 2:
        raise AnalysisError(f"requested edge {locator_index} has {len(sup)} distinct faces, need 2")
    ts = np.array([param_at_arc_fraction(edge, f) for f in EDGE_FRACTIONS])
    P, D1, _ = edge.eval_d2(ts)
    T = D1 / np.linalg.norm(D1, axis=1, keepdims=True)
    f1, f2 = base.faces[sup[0]], base.faces[sup[1]]
    _, _, n1 = _outward_at(f1, P)
    _, _, n2 = _outward_at(f2, P)
    delta = max(1e-3 * radius, 1e-5)
    t1 = _inward_direction(f1, P, n1, T, delta)
    # Convex iff the second face's outward normal points away from the first
    # face's interior (box edge: top n1=+z, t1=+y into the top; front n2=-y).
    conv = -np.sign(np.einsum("ij,ij->i", n2, t1))
    if np.any(conv == 0) or np.any(conv != conv[0]):
        raise AnalysisError(f"requested edge {locator_index} is tangent or changes convexity")
    cosang = np.clip(np.einsum("ij,ij->i", n1, n2), -1.0, 1.0)
    alpha = np.pi - np.arctan2(np.linalg.norm(np.cross(n1, n2), axis=1), cosang)
    if np.any(alpha < 1e-6) or np.any(alpha > np.pi - 1e-6):
        raise AnalysisError(f"requested edge {locator_index} has a degenerate wedge")
    return RequestedEdge(
        locator_index=locator_index,
        base_edge=ei,
        radius=float(radius),
        supports=(sup[0], sup[1]),
        convexity=int(conv[0]),
        alpha_min=float(alpha.min()),
        alpha_max=float(alpha.max()),
        points=P,
        alphas=alpha,
    )


def requested_edges(ctx: Context) -> list[RequestedEdge]:
    def build():
        groups = fillet_groups(ctx)
        located = locate_all(ctx.base, [loc for _, loc in groups], ctx.tol.locator_tol)
        return [analyse_edge(ctx.base, le, r, i) for i, (le, (r, _)) in enumerate(zip(located, groups))]

    return ctx.memo("fillet.requested_edges", build)


# ---- result face classification ------------------------------------------


def _kept_on(base, P, N, dist_tol):
    """Base faces whose untrimmed surface carries all samples P with
    matching outward normals."""
    out = []
    for bf in base.faces:
        uv, foot, d = project_to_face_surface(bf, P)
        if np.max(d) > dist_tol:
            continue
        _, n, mag = bf.outward(uv[:, 0], uv[:, 1])
        if np.any(mag < 1e-12):
            continue
        if np.min(np.einsum("ij,ij->i", n, N)) < CLASSIFY_COS:
            continue
        out.append(bf.index)
    return out


def classify(ctx: Context) -> FilletAnalysis:
    def build():
        edges = requested_edges(ctx)
        r_min = min(e.radius for e in edges)
        dist_tol = max(CLASSIFY_ABS * ctx.tol.meta_tol, CLASSIFY_REL * r_min)
        faces = []
        for rf in ctx.result.faces:
            _, P, N = rf.sample(n_min=CLASSIFY_SAMPLES)
            if len(P) == 0:
                raise AnalysisError(f"result face {rf.index} has no interior samples")
            on = _kept_on(ctx.base, P, N, dist_tol)
            if on:
                faces.append(FaceClass(rf.index, "kept", base_faces=on))
                continue
            near = []
            for k, e in enumerate(edges):
                d, _, _ = distance_to_edge(P, ctx.base.edges[e.base_edge])
                if np.min(d) <= PROXIMITY * e.contact_distance:
                    near.append(k)
            faces.append(FaceClass(rf.index, "new", near_edges=near))
        return FilletAnalysis(edges=edges, faces=faces, classify_dist=dist_tol)

    return ctx.memo("fillet.analysis", build)


# ---- shared helpers for checks ---------------------------------------------


def signed_distance_to_surface(face, C):
    """Signed distance from points to a face's *untrimmed* surface, positive
    on the outward side."""
    uv, foot, _ = project_to_support(face, C)
    _, n, _ = face.outward(uv[:, 0], uv[:, 1])
    return np.einsum("ij,ij->i", C - foot, n)


def normals_at(face, P, on_face_within: float):
    """Outward unit normals of a face at points of its own boundary.

    Such a point is on the surface, so its projection must come back to it.
    If the foot is farther away than ``on_face_within``, the normal there
    says nothing about the point: either the boundary is that far off the
    face or our projection went wrong. Raises AnalysisError, so the check
    reports ``error``, never a verdict based on the wrong place."""
    _, foot, n = _outward_at(face, P)
    off = float(np.linalg.norm(np.asarray(P, dtype=float).reshape(-1, 3) - foot, axis=1).max())
    if not off <= on_face_within:
        raise AnalysisError(f"boundary point of face {face.index} projects {off:.3g} mm away from itself")
    return n


def angle_between(a, b):
    """Angle between unit vectors, accurate near 0."""
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.einsum("ij,ij->i", a, b))


__all__ = [
    "AnalysisError",
    "FaceClass",
    "FilletAnalysis",
    "RequestedEdge",
    "angle_between",
    "classify",
    "fillet_groups",
    "normals_at",
    "not_applicable",
    "requested_edges",
    "signed_distance_to_surface",
]
