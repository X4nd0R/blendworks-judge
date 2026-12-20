"""Two-way Hausdorff distance between B-rep boundaries, by sampling.

Samples come from every face (UV grid inside our trimming polygon), every
edge (its polyline, which is within 1e-6 of the curve, then snapped onto the
curve by evaluation) and every vertex; distances are exact trimmed
distances (judge/geom/distance.py). A transform maps one model's samples
into the other's frame first.
"""

from __future__ import annotations

import numpy as np

from judge.geom.distance import distance_to_model

FACE_SAMPLES = 200
EDGE_SAMPLES = 64


def boundary_samples(model, face_samples: int = FACE_SAMPLES, edge_samples: int = EDGE_SAMPLES) -> np.ndarray:
    pts = [model.vertices.reshape(-1, 3)]
    for f in model.faces:
        _, P, _ = f.sample(n_min=face_samples)
        pts.append(P)
    for e in model.edges:
        if e.degenerated:
            continue
        ts = e.t0 + (np.arange(edge_samples) + 0.5) / edge_samples * (e.t1 - e.t0)
        pts.append(e.points(ts))
    return np.concatenate(pts)


def apply(M: np.ndarray, P: np.ndarray) -> np.ndarray:
    M = np.asarray(M, dtype=float)
    return P @ M[:3, :3].T + M[:3, 3]


def directed(P: np.ndarray, model) -> float:
    """max over points of the distance to ``model``'s boundary."""
    return float(distance_to_model(P, model).max()) if len(P) else 0.0


def hausdorff(a, b, M_b_to_a: np.ndarray | None = None) -> dict:
    """Two-way Hausdorff distance between ``a`` and ``b`` in ``a``'s frame.

    ``M_b_to_a`` maps ``b``'s coordinates into ``a``'s (identity if None).
    """
    I = np.eye(4)
    Mba = I if M_b_to_a is None else np.asarray(M_b_to_a, dtype=float)
    if Mba.shape == (3, 4):
        Mba = np.vstack([Mba, [0, 0, 0, 1]])
    Mab = np.linalg.inv(Mba)
    Pa = boundary_samples(a)
    Pb = boundary_samples(b)
    # a -> b is measured in b's frame, then scaled back into a's units.
    scale_ab = np.cbrt(abs(np.linalg.det(Mba[:3, :3])))
    d_ab = directed(apply(Mab, Pa), b) * scale_ab
    d_ba = directed(apply(Mba, Pb), a)
    return {"a_to_b": d_ab, "b_to_a": d_ba, "hausdorff": max(d_ab, d_ba), "samples": [len(Pa), len(Pb)]}
