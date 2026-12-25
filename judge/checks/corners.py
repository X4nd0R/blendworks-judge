"""Full corners: where a base vertex forces the blends to be smooth.

A **full corner** is a vertex of the *base* where every sharp edge is
requested, all with one radius and one convexity (docs/judge-design.md
D-33). There the correct result is what a ball of that radius leaves behind
when it is pushed into the corner (from inside for convex edges, from
outside for concave ones), and the boundary of such a set has a tangent
plane everywhere: the blends must meet each other, and any patch between
them, without a crease.

Leave one sharp edge out and that stops being true. The unrequested edge has
to stay sharp right up to the corner, so the blends of its neighbours end on
each other in a crease. Same with two radii or two convexities. Those
corners are listed here too, with the reason they aren't full.

Everything in this module is computed from the case and the base. No
function here takes a result.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from judge.checks.fillet_analysis import EDGE_FRACTIONS, AnalysisError, RequestedEdge, angle_between


@dataclass(frozen=True)
class BaseCorner:
    vertex: int  # base vertex index
    point: np.ndarray
    requested: tuple[int, ...]  # indices into the RequestedEdge list
    sharp: tuple[int, ...]  # base edge indices
    full: bool
    reason: str = ""  # why it isn't full


def edge_crease(base, edge_index: int) -> float:
    """Largest angle between the outward normals on the two sides of a base
    edge, over ``EDGE_FRACTIONS`` of its parameter range. Each side is taken
    through its own pcurve, so an edge used twice by one face (a cylinder's
    seam) is measured like any other. An edge without exactly two sides is
    never smooth: inf."""
    edge = base.edges[edge_index]
    uses = [(f, bc) for f in base.faces for bc in f.boundary if bc.edge_index == edge_index]
    if len(uses) != 2:
        return float("inf")
    normals = []
    for face, bc in uses:
        uv, _ = bc.eval_uv(edge.t0 + EDGE_FRACTIONS * (edge.t1 - edge.t0))
        _, n, mag = face.outward(uv[:, 0], uv[:, 1])
        if np.any(mag < 1e-12):
            raise AnalysisError(f"singular normal on face {face.index} along base edge {edge_index}")
        normals.append(n)
    return float(angle_between(*normals).max())


def base_corners(base, edges: list[RequestedEdge], angle_tol: float) -> dict[int, BaseCorner]:
    """Every base vertex a requested edge ends at, and whether it is a full
    corner. A base edge is sharp if its two sides are more than ``angle_tol``
    apart, the Judge's own threshold for "not tangent"."""
    at: dict[int, list[int]] = {}
    for k, e in enumerate(edges):
        be = base.edges[e.base_edge]
        for v in {be.v_start, be.v_end} - {-1}:
            at.setdefault(v, []).append(k)
    requested = {e.base_edge for e in edges}
    out = {}
    for v, ks in sorted(at.items()):
        incident = [b.index for b in base.edges if not b.degenerated and v in (b.v_start, b.v_end)]
        sharp = [i for i in incident if i in requested or edge_crease(base, i) > angle_tol]
        left_out = [i for i in sharp if i not in requested]
        kinds = {(edges[k].radius, edges[k].convexity) for k in ks}
        reason = ""
        if left_out:
            reason = f"{len(left_out)} sharp edge(s) not requested"
        elif len(kinds) > 1:
            reason = "mixed radius or convexity"
        out[v] = BaseCorner(v, base.vertices[v], tuple(ks), tuple(sharp), not reason, reason)
    return out


def corner_of_samples(corners: dict[int, BaseCorner], n_edges: int, P, on_a, on_b) -> np.ndarray:
    """Which base vertex each sample of a seam between two blend faces
    belongs to, or -1.

    ``on_a[k, j]``: at sample j, the first face is a blend of requested edge
    k (same for ``on_b`` and the second face). The blends of two *different*
    edges can only meet at a vertex both edges end at, so that is the
    sample's corner, however far from the vertex the seam runs. If a face is
    a blend of nothing there (a free-form patch), it could belong to any
    corner of the other face's edges. If more than one vertex remains, the
    nearest one is taken.

    -1: the two faces are blends of one and the same edge, or of edges that
    share no vertex.
    """
    P = np.asarray(P, dtype=float).reshape(-1, 3)
    on_a = np.where(on_a.any(axis=0), on_a, True)
    on_b = np.where(on_b.any(axis=0), on_b, True)
    best = np.full(len(P), np.inf)
    out = np.full(len(P), -1)
    for v, c in corners.items():
        ends = np.zeros((n_edges, 1), bool)
        ends[list(c.requested)] = True
        a, b = on_a & ends, on_b & ends
        na, nb, nab = a.sum(axis=0), b.sum(axis=0), (a & b).sum(axis=0)
        two_edges = (na > 0) & (nb > 0) & ~((na == 1) & (nb == 1) & (nab == 1))
        d = np.linalg.norm(P - c.point, axis=1)
        take = two_edges & (d < best)
        best[take], out[take] = d[take], v
    return out
