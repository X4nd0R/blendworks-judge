"""Parts whose correct fillets use up a support face, exactly or past it
(docs/judge-design.md D-37). Every arc is written down from its centre and
radius; the only booleans are plane cuts of finished parts."""

from __future__ import annotations

import math

from fixtures.builders import cut_by_plane, profile_prism, revolved_profile, turned_locator, turned_part
from fixtures.cases import context, groups_case

L, H = 40.0, 20.0


def _poly(points):
    return [("line", a, b) for a, b in zip(points, points[1:] + points[:1])]


def _arc(c, r, a, b):
    at = lambda q: (c[0] + r * math.cos(q), c[1] + r * math.sin(q))  # noqa: E731
    return ("arc", at(a), at((a + b) / 2), at(b))


def _chain(*arcs, rest):
    """Arcs one after the other, closed by straight lines through ``rest``."""
    out, first = [], arcs[0][1]
    for a in arcs:
        if out and math.dist(out[-1][3], a[1]) > 1e-12:
            out.append(("line", out[-1][-1], a[1]))
        out.append(a)
    pts = [out[-1][-1], *rest, first]
    return out + [("line", a, b) for a, b in zip(pts, pts[1:])]


def _x(y, z):
    return {"midpoint": [L / 2, y, z], "tangent": [1.0, 0.0, 0.0]}


# ---- a rib: two long edges on one narrow top --------------------------------------


def rib_base(W):
    return profile_prism(_poly([(0.0, 0.0), (W, 0.0), (W, H), (0.0, H)]), L)


def rib_result(W, r1, r2, c1=(0.0, 0.0), c2=(0.0, 0.0), merged=False):
    """Arcs of radius r1 and r2 about their exact centres, moved by c1 and
    c2, up to where they meet (or with the flat between them)."""
    a, b = (r1 + c1[0], H - r1 + c1[1]), (W - r2 + c2[0], H - r2 + c2[1])
    dx, dz = b[0] - a[0], b[1] - a[1]
    d = math.hypot(dx, dz)
    rest = [(W, 0.0), (0.0, 0.0)]
    if merged:
        assert r1 == r2 and d < 1e-12
        return profile_prism(_chain(_arc(a, r1, math.pi, 0.0), rest=rest), L)
    if dx > 0 and abs(dz + r2 - r1) < 1e-15:  # both reach the top: the flat is left
        return profile_prism(_chain(_arc(a, r1, math.pi, math.pi / 2), _arc(b, r2, math.pi / 2, 0.0), rest=rest), L)
    if dx == 0 and abs(dz + r2 - r1) < 1e-12:
        q = (math.pi / 2, math.pi / 2)
    else:  # the upper intersection of the two circles
        t = (d * d + r1 * r1 - r2 * r2) / (2 * d)
        h = math.sqrt(r1 * r1 - t * t)
        ux, uz = dx / d, dz / d
        p = max(((a[0] + t * ux - s * h * uz, a[1] + t * uz + s * h * ux) for s in (1, -1)), key=lambda p: p[1])
        q = tuple(math.atan2(p[1] - c[1], p[0] - c[0]) for c in (a, b))
    return profile_prism(_chain(_arc(a, r1, math.pi, q[0]), _arc(b, r2, q[1], 0.0), rest=rest), L)


def rib(W, r1, r2, result=None, **kw):
    """Context: both top edges of a rib of width W."""
    groups = [(r1, [_x(0.0, H)]), (r2, [_x(W, H)])] if r1 != r2 else [(r1, [_x(0.0, H), _x(W, H)])]
    return context(result or rib_result(W, r1, r2, **kw), case=groups_case(groups, case_class="face_consumption"), base_shape=rib_base(W))


# ---- a step: a convex and a concave edge on one riser --------------------------------


def step(h, r1, r2):
    """The riser (y = 15) is h high. Convex r1 on top, concave r2 below."""
    zt, zb, y = H, H - h, 15.0
    base = profile_prism(_poly([(0.0, 0.0), (30.0, 0.0), (30.0, zt), (y, zt), (y, zb), (0.0, zb)]), L)
    arcs = _arc((y + r1, zt - r1), r1, math.pi / 2, math.pi), _arc((y - r2, zb + r2), r2, 0.0, -math.pi / 2)
    res = profile_prism(_chain(*arcs, rest=[(0.0, zb), (0.0, 0.0), (30.0, 0.0), (30.0, zt)]), L)
    return context(res, case=groups_case([(r1, [_x(y, zt)]), (r2, [_x(y, zb)])], case_class="face_consumption"), base_shape=base)


# ---- one edge that uses up a support by itself ------------------------------------------


def narrow_top(W, r):
    """One top edge of a rib of width W <= r."""
    end = math.pi - math.acos((r - W) / r)
    arc = _arc((r, H - r), r, math.pi, end)
    res = profile_prism(_chain(arc, rest=[(W, 0.0), (0.0, 0.0)]), L)
    return context(res, case=groups_case([(r, [_x(0.0, H)])], case_class="face_consumption"), base_shape=rib_base(W))


def dome():
    """The turned part with its boss rounded into a half ball: r = R = 5."""
    q = 5 * math.sqrt(0.5)
    pts = [(0.0, 0.0), (15.0, 0.0), (15.0, 4.0), (5.0, 4.0), (5.0, 7.0)]
    return revolved_profile([("line", a, b) for a, b in zip(pts, pts[1:])] + [("arc", (5.0, 7.0), (q, 7.0 + q), (0.0, 12.0)), ("line", (0.0, 12.0), (0.0, 0.0))])


def slot_top(half_width, r, length=20.0):
    """Base only: a rib with round ends, all four top edges requested."""
    a, w = length / 2, half_width
    segs = [("line", (-a, -w), (a, -w)), ("arc", (a, -w), (a + w, 0.0), (a, w)), ("line", (a, w), (-a, w)), ("arc", (-a, w), (-a - w, 0.0), (-a, -w))]
    base = profile_prism(segs, H)  # profile in (y, z), extruded along x
    ends = [((0.0, -w), (1.0, 0.0)), ((a + w, 0.0), (0.0, 1.0)), ((0.0, w), (1.0, 0.0)), ((-a - w, 0.0), (0.0, 1.0))]
    locs = [{"midpoint": [H, *p], "tangent": [0.0, *t]} for p, t in ends]
    return context(base, case=groups_case([(r, locs)], case_class="face_consumption"), base_shape=base)


def trapezoid_top(w0, w1, r):
    """Base only: a rib whose top narrows from w0 to w1. Both long edges."""
    pts = [(0.0, 0.0), (L, 0.0), (L, w1), (0.0, w0)]
    base = profile_prism(_poly(pts), H)
    t = (w1 - w0) / math.hypot(L, w1 - w0), L / math.hypot(L, w1 - w0)
    locs = [{"midpoint": [H, L / 2, 0.0], "tangent": [0.0, 1.0, 0.0]}, {"midpoint": [H, L / 2, (w0 + w1) / 2], "tangent": [0.0, t[1], t[0]]}]
    return context(base, case=groups_case([(r, locs)], case_class="face_consumption"), base_shape=base)


def rim(r, result_r=None, cut=None, normal=(1.0, 0.3, 0.4)):
    """The turned part's top rim, whole or with a slice sawn off through
    ``cut`` on the x axis."""
    base, rr = turned_part(), result_r or r
    res = dome() if rr == 5.0 else turned_part(convex_r=rr)
    loc = turned_locator("rim")
    if cut is not None:
        base, res = (cut_by_plane(s, (cut, 0.0, 0.0), normal) for s in (base, res))
        phi = math.atan2(normal[1], normal[0]) + math.pi
        loc = {"midpoint": [5 * math.cos(phi), 5 * math.sin(phi), 12.0], "tangent": [-math.sin(phi), math.cos(phi), 0.0]}
    return context(res, case=groups_case([(r, [loc])], case_class="face_consumption"), base_shape=base)


def tabbed_top(depth, r, at=17.3, width=0.05):
    """Base only: a top narrower than r, except for one thin tab that
    reaches ``depth`` from the edge."""
    w = r / 2
    pts = [(0.0, 0.0), (L, 0.0), (L, w), (at + width, w), (at + width, depth), (at, depth), (at, w), (0.0, w)]
    base = profile_prism(_poly(pts), H)
    loc = {"midpoint": [H, L / 2, 0.0], "tangent": [0.0, 1.0, 0.0]}
    return context(base, case=groups_case([(r, [loc])], case_class="face_consumption"), base_shape=base)
