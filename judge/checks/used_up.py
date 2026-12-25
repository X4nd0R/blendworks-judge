"""Used-up support faces: when a correct blend leaves no contact seam
(docs/02_JUDGE_SPEC.md "Used-up support faces", docs/judge-design.md D-37).

A blend of edge k touches each of its supports along a **contact line**.
Where that line runs over the support, the correct result has a seam there,
and F2 asks for it. The line can also be gone:

* **covered**: it lies in the strip that another requested blend (or the
  far side of the same one) takes off the support. If the two contact lines
  *coincide*, the support is exactly used up and the blends must meet each
  other tangentially there. If they overlap, the blends cross in a crease.
* **beyond the border**: the support ends at a sharp convex edge before the
  line is reached, and the blend runs out through the face behind it.

Everything here is computed from the case and the base. No function takes a
result; ``meets_exactly`` takes positions only, to know which station along
the edges it is being asked about.

A seam is only waived if the whole contact line is accounted for by these
two. Anything else (a line we can't compute, a border that is concave,
smooth or not understood) keeps the seam required.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from judge.checks.blend_math import ball_centre_near, edge_stations, section_circle, signed_distance_and_normal
from judge.checks.corners import edge_crease
from judge.checks.fillet_analysis import RequestedEdge
from judge.geom.distance import distance_to_edge, project_to_face_surface, project_to_support

STATIONS = 65  # along the edge, and as many past each open end
PEAKS = 4  # places where a contact line comes closest to being open, refined
FAMILIES = ("ball", "section")
NEARBY = 1e-2  # x r: contact lines that coincide still do this much further on


@dataclass
class Contact:
    """One edge's blend on one support."""

    edge: int
    support: int
    required: bool
    open_by: float  # mm: how far the line gets inside what's left of the support (<= 0: never)
    reasons: list = field(default_factory=list)
    meets: list = field(default_factory=list)  # edges whose contact line coincides with this one
    line: np.ndarray = field(default_factory=lambda: np.zeros((0, 3)))  # ...and where


class UsedUp:
    """``base``: BrepModel. ``edges``: the RequestedEdge list. ``hair``: mm,
    below which a gap is no gap (seam_tol). ``angle_tol``: rad."""

    def __init__(self, base, edges: list[RequestedEdge], hair: float, angle_tol: float):
        self.base, self.edges, self.hair, self.angle_tol = base, edges, hair, angle_tol
        self._contacts = {}

    # ---- where a blend touches ------------------------------------------------

    def _families(self, k):
        """The two families are the same blend where the wedge is constant."""
        e = self.edges[k]
        return FAMILIES[:1] if e.alpha_max - e.alpha_min < 1e-9 else FAMILIES

    def _touch(self, k, s, Q, family):
        """At the stations of edge k abreast of the points Q: the edge point
        E, whether it's within the edge, the contact point X on support s,
        the unit direction t across the contact line, away from the edge and
        tangent to the support, and whether all of that exists."""
        e = self.edges[k]
        be = self.base.edges[e.base_edge]
        f1, f2 = (self.base.faces[i] for i in e.supports)
        E, T, ok = edge_stations(be, f1, f2, Q)
        inside = ok & (distance_to_edge(E, be)[0] <= 1e-9 * (1 + np.abs(E).max(initial=0.0)))
        i = e.supports.index(s)
        X = np.zeros_like(E)
        todo = ok.copy()
        if family == "ball" and todo.any():
            c, n1, n2, conv = ball_centre_near(f1, f2, e.convexity, e.radius, E[todo])
            X[todo] = c + e.convexity * e.radius * (n1, n2)[i]
            # A ball centred on a support's own axis (r = the edge's radius)
            # has no single foot there. The section is the same circle where
            # the wedge is constant, and it does.
            todo[todo] = ~conv if len(self._families(k)) == 1 else False
            if len(self._families(k)) > 1:
                ok[ok] = conv
        if todo.any():
            _, x1, x2, _, _, conv = section_circle(f1, f2, e.convexity, e.radius, E[todo], T[todo])
            X[todo] = (x1, x2)[i]
            ok[todo] = conv
        _, n, _ = signed_distance_and_normal(self.base.faces[s], X)
        t = np.cross(n, T)
        t /= np.maximum(np.linalg.norm(t, axis=1), 1e-300)[:, None]
        t *= np.where(np.einsum("ij,ij->i", t, X - E) < 0, -1.0, 1.0)[:, None]
        return E, T, inside, X, t, ok

    def _into_face(self, s, X):
        """Signed distance to the border of support s: positive inside."""
        face = self.base.faces[s]
        uv, foot, off = project_to_face_surface(face, X)
        d = np.full(len(X), np.inf)
        for ei in face.edge_ids:
            if not self.base.edges[ei].degenerated:
                d = np.minimum(d, distance_to_edge(X, self.base.edges[ei])[0])
        return np.where(face.contains_uv(uv) & (off <= self.hair), d, -d)

    def _strip(self, m, s, X, t, family, own: bool):
        """How deep the points X of support s lie in the strip blend m takes
        off it (negative: short of it by that much), and whether X and m's
        contact line face each other, given X's own direction t.

        ``own``: X is on the contact line of m itself. Then the question is
        about the far side of the same blend, if the edge comes back round:
        look from a little further on."""
        e = self.edges[m]
        step = 1e-4 * e.radius if own else 0.0
        E, _, inside, Xm, tm, ok = self._touch(m, s, X + step * t, family)
        toward = np.einsum("ij,ij->i", t, tm)
        depth = np.einsum("ij,ij->i", Xm - X, tm)
        ok &= np.einsum("ij,ij->i", X - E, tm) >= -self.hair  # not behind the edge
        # Past its ends a blend only goes on where the support does too, and
        # the edge doesn't (D-34).
        if (past := ok & ~inside).any():
            ok[past] = self._into_face(s, E[past]) < -self.hair
        if own:
            ok &= toward < 0
        for f in np.linspace(0.1, 0.9, 5):  # the strip is one piece from the edge to X
            i = np.nonzero(ok & inside)[0]
            if len(i):
                ok[i] = self._into_face(s, self._on(s, E[i] + f * (X[i] - E[i]))) >= -self.hair
        return np.where(ok, depth, -np.inf), toward < 0

    def _on(self, s, Y):
        return project_to_support(self.base.faces[s], Y)[1]

    # ---- is there a seam to ask for? -------------------------------------------

    def _stations(self, k, s):
        """Points along edge k, then along its continuation past open ends.
        Along the edge also abreast of every corner of support s, where its
        border changes, and halfway between those. The third value marks the
        ones abreast of a corner or at an open end: there the way across the
        support can run along its border instead of across it."""
        e = self.base.edges[self.edges[k].base_edge]
        ends = [v for i in self.base.faces[s].edge_ids for v in (self.base.edges[i].v_start, self.base.edges[i].v_end) if v >= 0]
        corners = np.sort(distance_to_edge(self.base.vertices[sorted(set(ends))], e)[2]) if ends else np.zeros(0)
        t = np.unique(np.concatenate([np.linspace(e.t0, e.t1, STATIONS), corners, 0.5 * (corners[1:] + corners[:-1])]))
        t = t if e.t1 > e.t0 else t[::-1]
        P, D1, _ = e.eval_d2(t)
        along = np.isin(t, corners) | (not e.closed) & np.isin(t, (e.t0, e.t1))
        if e.closed:
            return P, np.zeros((0, 3)), along
        T = D1 / np.linalg.norm(D1, axis=1)[:, None]
        V = self.base.vertices
        reach = np.linalg.norm(np.ptp(V, axis=0)) if len(V) else 0.0
        far = reach * np.linspace(0.0, 1.0, STATIONS)[1:, None] ** 2
        if e.analytic is not None and e.analytic[0] == "circle":
            gap = 2 * np.pi - abs(e.t1 - e.t0)
            a = 0.5 * gap * np.linspace(0.0, 1.0, STATIONS)[1:]
            sg = np.sign(e.t1 - e.t0)
            return P, np.vstack([e.points(e.t0 - sg * a), e.points(e.t1 + sg * a)]), along
        return P, np.vstack([P[0] - far * T[0], P[-1] + far * T[-1]]), along

    def _openness(self, k, s, Q, family):
        """At the stations abreast of Q: how far edge k's contact point is
        inside what the other blends leave of support s. Also the parts, for
        the reasons."""
        E, _, inside, X, t, ok = self._touch(k, s, Q, family)
        room = np.where(ok, self._into_face(s, X), -np.inf)
        cover = np.full(len(Q), -np.inf)
        for m, em in enumerate(self.edges):
            if s not in em.supports:
                continue
            cover = np.maximum(cover, self._strip(m, s, X, t, family, own=m == k)[0])
        live = ok & (inside | (self._into_face(s, E) < -self.hair))
        return np.where(live, np.minimum(room, -cover), -np.inf), room, cover, (E, X, inside, ok)

    def _runs_out(self, k, s, E, X):
        """The way from E to X across support s (and a little further, for a
        line right on the border) leaves it through a sharp convex border,
        or one that is itself requested."""
        face, d = self.base.faces[s], X - E
        d = d * (1 + NEARBY * self.edges[k].radius / np.linalg.norm(d))
        line = self._on(s, E + np.linspace(0.0, 1.0, 65)[:, None] * d)
        out = self._into_face(s, line) < -self.hair
        if not out.any():
            return False
        own = self.edges[k].base_edge
        borders = [i for i in face.edge_ids if i != own and not self.base.edges[i].degenerated]
        if not borders:
            return False
        # Between the last point inside and the first outside: the nearest border.
        first = int(np.argmax(out))
        a, b = line[max(first - 1, 0)], line[first]
        near = [min(distance_to_edge((1 - g) * a + g * b, self.base.edges[i])[0][0] for g in np.linspace(0, 1, 9)) for i in borders]
        ei = borders[int(np.argmin(near))]
        if any(e.base_edge == ei for e in self.edges):
            return True
        other = [i for i in self.base.faces_of_edge(ei) if i != s]
        if len(other) != 1 or not np.isfinite(c := edge_crease(self.base, ei)) or c <= self.angle_tol:
            return False
        foot = distance_to_edge(b, self.base.edges[ei])[1]
        _, n, _ = signed_distance_and_normal(self.base.faces[other[0]], foot)
        return bool(n[0] @ d > 0)

    def _contact(self, k, s, family) -> Contact:
        P, past, along = self._stations(k, s)
        few = self._openness(k, s, P[:: (STATIONS - 1) // 8], family)[0]
        if few.max() > self.hair:  # the usual case, settled at a glance
            return Contact(k, s, True, float(few.max()))
        Q = np.vstack([P, past])
        gap, room, cover, (E, X, inside, ok) = self._openness(k, s, Q, family)
        # A narrow opening between two stations: climb the highest places.
        best = float(gap.max())
        if best <= self.hair:
            for lo, hi in ((0, len(P)), (len(P), len(P) + len(past) // 2), (len(P) + len(past) // 2, len(Q))):
                g = gap[lo:hi]
                if hi - lo < 3 or not np.isfinite(g).any():
                    continue
                for j in np.argsort(-g)[:PEAKS]:
                    j0, j1 = max(j - 1, 0), min(j + 1, hi - lo - 1)
                    if np.ptp(g[j0 : j1 + 1]) <= self.hair:
                        continue  # level here: there's nothing to climb
                    a, b = Q[lo + j0], Q[lo + j1]
                    for _ in range(3):
                        w = np.linspace(0, 1, 17)[:, None]
                        L = (1 - w) * a + w * b
                        gl = self._openness(k, s, L, family)[0]
                        best = max(best, float(gl.max()))
                        i = int(np.argmax(gl))
                        a, b = L[max(i - 1, 0)], L[min(i + 1, 16)]
        c = Contact(k, s, best > self.hair, best)
        if c.required:
            return c
        n = len(P)
        covered = cover[:n] >= -self.hair
        for j in np.nonzero(~covered & ~along)[0]:
            if not ok[j] or not self._runs_out(k, s, E[j], X[j]):
                c.required = True
                c.reasons.append("not accounted for: " + ("no contact point" if not ok[j] else "the support doesn't end at a sharp convex edge"))
                return c
        if covered.any():
            c.reasons.append("covered by another blend")
        if not covered.all():
            c.reasons.append("beyond the support's border")
        for m, em in enumerate(self.edges):
            if s in em.supports and (at := self.meets_exactly(k, m, s, P) & ok[:n]).any():
                c.meets.append(m)
                c.line = np.vstack([c.line, X[:n][at]])
        return c

    def contact(self, k: int, s: int) -> Contact:
        """Whether F2 may ask edge k's blend for a seam on support s. Only
        waived if neither family of blends has one."""
        if (k, s) not in self._contacts:
            found = [self._contact(k, s, f) for f in self._families(k)]
            c = max(found, key=lambda c: c.open_by)
            c.required = all(x.required for x in found)
            c.meets, c.line = sorted({m for x in found for m in x.meets}), np.vstack([x.line for x in found])
            self._contacts[k, s] = c
        return self._contacts[k, s]

    # ---- do two blends meet tangentially? -----------------------------------------

    def _depths(self, k, m, s, Q, family):
        E, T, _, X, t, ok = self._touch(k, s, Q, family)
        depth, facing = self._strip(m, s, X, t, family, own=m == k)
        return np.where(ok & facing, depth, -np.inf), E, T

    def meets_exactly(self, k: int, m: int, s: int, Q) -> np.ndarray:
        """At the stations of edge k abreast of Q: the contact lines of k and
        m on support s face each other and coincide, there and a little
        further on in at least one direction (crossing in a point isn't
        meeting).

        Coincide: apart by no more than ``hair``, or overlapping by so little
        that the ideal blends, two arcs tangent to the support, cross at no
        more than ``angle_tol``: depth / sqrt(r_k r_m). If the two families
        disagree about which side of that line this is, it counts."""
        Q = np.asarray(Q, dtype=float).reshape(-1, 3)
        rk, rm = self.edges[k].radius, self.edges[m].radius
        most = max(self.hair, self.angle_tol * np.sqrt(rk * rm))
        exact, short, over = [], [], []
        for f in max(self._families(k), self._families(m), key=len):
            d, E, T = self._depths(k, m, s, Q, f)
            near = lambda x: (x >= -self.hair) & (x <= most)  # noqa: E731
            here = near(d)
            if (i := np.nonzero(here)[0]).size:
                step = NEARBY * rk * T[i]
                here[i] = np.any([near(self._depths(k, m, s, E[i] + g * step, f)[0]) for g in (-1, 1)], axis=0)
            exact.append(here)
            short.append(np.isfinite(d) & (d < -self.hair))
            over.append(d > most)
        return np.any(exact, axis=0) | (np.any(short, axis=0) & np.any(over, axis=0))


__all__ = ["Contact", "UsedUp"]
