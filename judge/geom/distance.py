"""Distances from points to trimmed faces, edges and whole shapes.

Everything is our own math on top of evaluation:

* untrimmed surface: closed-form projection (analytic types) or Gauss-Newton
  (``SampledSurf``);
* trimming: the projected (u, v) is tested against the face's pcurve
  polygon (3D sagitta <= 1e-7 mm);
* if the foot falls outside the face, the distance to the face is the
  distance to its boundary edges: polyline seed, then Newton on the edge
  curve.

The distance to the untrimmed surface is a lower bound on the distance to
the trimmed face, which ``distance_to_model`` uses to prune faces.
"""

from __future__ import annotations

import numpy as np

from judge.geom.polygon import point_polyline_distance


def distance_to_edge(P: np.ndarray, edge, newton_iters: int = 30):
    """Exact distance from points to an edge curve (clamped to its range).

    Returns (dist, closest points, parameters).
    """
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    if edge.degenerated:
        raise ValueError("degenerated edge")
    _, t = point_polyline_distance(P, edge.polyline, edge.params)
    lo, hi = min(edge.t0, edge.t1), max(edge.t0, edge.t1)
    for _ in range(newton_iters):
        C, D1, D2 = edge.eval_d2(t)
        r = C - P
        f = (D1 * r).sum(1)
        fp = (D1 * D1).sum(1) + (D2 * r).sum(1)
        step = np.where(np.abs(fp) > 1e-300, f / np.where(fp != 0, fp, 1), 0.0)
        # A non-positive f' means we're near a maximum: don't take the step.
        step = np.where(fp > 0, step, 0.0)
        t_new = np.clip(t - step, lo, hi)
        if np.max(np.abs(t_new - t)) < 1e-15:
            t = t_new
            break
        t = t_new
    C = edge.points(t)
    return np.linalg.norm(P - C, axis=1), C, t


def project_to_face_surface(face, P):
    """Projection onto the face's untrimmed surface.

    Returns uv (n,2) wrapped into the face's window, foot (n,3), dist (n,)."""
    u, v, foot, d = face.surface.project(P)
    u, v = face.wrap_uv(u, v)
    return np.column_stack([u, v]), foot, d


def project_to_support(face, P):
    """Projection onto the surface a blend rolls on: the face's surface with
    its natural continuation past the face, the same however it is stored
    (``Surface.project_extended``). Returns uv (n,2), foot (n,3), dist (n,)."""
    u, v, foot, d = face.surface.project_extended(P)
    u, v = face.wrap_uv(u, v)
    return np.column_stack([u, v]), foot, d


def distance_to_face(P: np.ndarray, face, edges) -> np.ndarray:
    """Exact distance from points to a trimmed face."""
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    uv, _, d_surf = project_to_face_surface(face, P)
    inside = face.contains_uv(uv)
    d = np.where(inside, d_surf, np.inf)
    out = ~inside
    if out.any():
        Q = P[out]
        best = np.full(len(Q), np.inf)
        for ei in face.edge_ids:
            e = edges[ei]
            if e.degenerated:
                continue
            de, _, _ = distance_to_edge(Q, e)
            best = np.minimum(best, de)
        d[out] = best
    return d


def distance_to_model(P: np.ndarray, model, face_ids=None) -> np.ndarray:
    """Exact distance from points to the boundary of a model (a set of faces).

    Faces are visited in order of their untrimmed-surface distance, which is
    a lower bound, so most points resolve against one or two faces.
    """
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    faces = [model.faces[i] for i in (face_ids if face_ids is not None else range(len(model.faces)))]
    if not faces:
        return np.full(len(P), np.inf)
    lower = np.column_stack([project_to_face_surface(f, P)[2] for f in faces])
    order = np.argsort(lower, axis=1)
    best = np.full(len(P), np.inf)
    for rank in range(len(faces)):
        fi = order[:, rank]
        lb = lower[np.arange(len(P)), fi]
        todo = lb < best
        if not todo.any():
            break
        for k in np.unique(fi[todo]):
            sel = todo & (fi == k)
            best[sel] = np.minimum(best[sel], distance_to_face(P[sel], faces[k], model.edges))
    return best
