"""Used-up support faces (docs/judge-design.md D-37)."""

import inspect

import pytest

from fixtures.builders import as_nurbs, box, corner_locators, profile_prism, turned_locator, turned_part
from fixtures.cases import context, groups_case
from fixtures.used_up import narrow_top, rib, rib_base, rim, slot_top, step, tabbed_top, trapezoid_top
from judge.checks import all_checks
from judge.checks.base import run_check
from judge.checks.fillet_analysis import requested_edges
from judge.checks.used_up import UsedUp
from judge.tolerances import load_tolerances

all_checks()
TOL = load_tolerances()
OTHERS = ["V1", "V2", "V3", "V4", "V5", "F1", "F3", "F4", "F5", "F6", "F7"]


def others(ctx):
    return {i for i in OTHERS if run_check(i, ctx).status != "pass"}


# ---- exactly used up: the seam between the blends is scored ---------------------------

EXACT = {
    "rib, two faces": (lambda: rib(8.0, 4.0, 4.0), 1),
    "rib, one face": (lambda: rib(8.0, 4.0, 4.0, merged=True), 0),
    "rib, two radii": (lambda: rib(8.0, 2.0, 6.0), 1),
    "step, convex into concave": (lambda: step(7.0, 4.0, 3.0), 1),
    "boss into a half ball": (lambda: rim(5.0), 0),
}


@pytest.mark.parametrize("make,seams", EXACT.values(), ids=EXACT)
def test_blends_that_exactly_use_up_a_support_pass(make, seams):
    ctx = make()
    assert not others(ctx)
    res = run_check("F2", ctx)
    assert res.status == "pass", res.message
    m = res.measured
    assert m["used_up_supports"] and all(u["meets"] for u in m["used_up_supports"])
    assert [s["scored"] for s in m["fillet_fillet_seams"]] == [True] * seams
    assert m["max_full_corner_angle"] < 1e-9


def test_a_crease_where_the_support_was_fails_and_only_f2_sees_it():
    # The second blend sits 9e-6 mm low. Every sample is within radius_tol,
    # but the two arcs now cross at 2.4e-3 rad instead of touching.
    ctx = rib(8.0, 2.0, 6.0, c2=(0.0, -9e-6))
    assert not others(ctx)
    res = run_check("F2", ctx)
    assert res.status == "fail"
    (seam,) = res.measured["creased_at_full_corner"]
    assert seam["at_used_up_support"] and seam["max_scored_angle"] == pytest.approx(2.45e-3, rel=0.01)


# ---- past it: reported, not scored -----------------------------------------------------


def test_a_ridge_between_overlapping_blends_is_reported_and_not_scored():
    ctx = rib(7.0, 4.0, 4.0)
    assert not others(ctx)
    res = run_check("F2", ctx)
    assert res.status == "pass"
    (seam,) = res.measured["fillet_fillet_seams"]
    assert not seam["scored"] and seam["max_angle"] == pytest.approx(0.2507, abs=1e-3)
    assert [u["meets"] for u in res.measured["used_up_supports"]] == [[], []]


@pytest.mark.parametrize("make", [lambda: rim(2.0, cut=1.0), lambda: narrow_top(4.0, 4.0), lambda: narrow_top(3.0, 4.0)], ids=["rim (1, .3, .4)", "top as wide as r", "top narrower than r"])
def test_a_support_that_ends_before_the_contact_line_needs_no_seam(make):
    ctx = make()
    assert not others(ctx)
    res = run_check("F2", ctx)
    assert res.status == "pass"
    (u,) = res.measured["used_up_supports"]
    assert u["why"] == ["beyond the support's border"]


# ---- supports that should have survived --------------------------------------------------


def test_a_support_with_something_left_keeps_its_seams():
    for ctx in (rib(8.5, 4.0, 4.0), rim(2.0, cut=6.0), rim(4.9)):
        assert run_check("F2", ctx).status == "pass"
        assert run_check("F2", ctx).measured["used_up_supports"] == []


@pytest.mark.parametrize(
    "make,edges,seen_by",
    [
        (lambda: rib(8.5, 4.0, 4.0, c1=(0.25, 0.0), c2=(-0.25, 0.0)), 2, {"F1", "F5", "F6"}),
        # 1.6e-5 mm of the top should be left. Nothing else can tell.
        (lambda: rib(8.0 + 1.6e-5, 4.0, 4.0, c1=(0.8e-5, 0.0), c2=(-0.8e-5, 0.0)), 2, set()),
        (lambda: rim(2.0, result_r=5.0, cut=6.0), 1, {"F1", "F5", "F6"}),
    ],
    ids=["rib, 0.5 mm", "rib, 1.6e-5 mm", "rim"],
)
def test_losing_a_support_that_should_have_stayed_fails(make, edges, seen_by):
    ctx = make()
    assert others(ctx) == seen_by
    res = run_check("F2", ctx)
    assert res.status == "fail" and res.measured["used_up_supports"] == []
    top = max(range(len(ctx.base.faces)), key=lambda i: ctx.base.faces[i].sample(n_min=20)[1][:, 2].mean())
    assert sum(u["support"] == top for u in res.measured["uncovered"]) == edges


# ---- the decision itself, on bases alone ----------------------------------------------------


def _tops(ctx):
    """[(required, edges it meets)] for each requested edge on the support
    that the most edges share."""
    edges = requested_edges(ctx)
    u = UsedUp(ctx.base, edges, TOL.seam_tol, TOL.angle_tol)
    shared = [s for e in edges for s in e.supports]
    s = max(shared, key=lambda s: (shared.count(s), s))
    return [((c := u.contact(k, s)).required, c.meets) for k in range(len(edges))]


def _wall():
    pts = [(0.0, 0.0), (30.0, 0.0), (30.0, 30.0), (3.0, 30.0), (3.0, 20.0), (0.0, 20.0)]
    s = profile_prism([("line", a, b) for a, b in zip(pts, pts[1:] + pts[:1])], 40.0)
    return context(s, case=groups_case([(4.0, [{"midpoint": [20.0, 0.0, 20.0], "tangent": [1.0, 0.0, 0.0]}])]), base_shape=s)


def _bare(shape, r, locs):
    return context(shape, case=groups_case([(r, locs)]), base_shape=shape)


def test_it_decides_from_the_base_and_the_edges():
    assert list(inspect.signature(UsedUp).parameters) == ["base", "edges", "hair", "angle_tol"]


def test_a_taper_is_required_as_soon_as_any_of_it_survives():
    assert [r for r, _ in _tops(trapezoid_top(9.0, 7.0, 4.0))] == [True, True]
    # Crossing contact lines meet in a point. That isn't "exactly used up".
    assert _tops(trapezoid_top(8.0, 7.0, 4.0)) == [(False, []), (False, [])]


def test_a_thin_tab_that_reaches_the_contact_line_keeps_the_seam():
    # 0.05 mm wide on a 40 mm edge: narrower than the stations are apart.
    for depth, required in ((4.1, True), (3.9, False)):
        ctx = tabbed_top(depth, 4.0)
        u = UsedUp(ctx.base, requested_edges(ctx), TOL.seam_tol, TOL.angle_tol)
        (e,) = requested_edges(ctx)
        assert sorted(u.contact(0, s).required for s in e.supports) == [required, True]


def test_a_wall_in_the_way_is_no_excuse():
    # The top ends 3 mm from the edge at a rising wall, not at a drop. A ball
    # of radius 4 doesn't fit; nothing about that seam is waived.
    ctx = _wall()
    u = UsedUp(ctx.base, (edges := requested_edges(ctx)), TOL.seam_tol, TOL.angle_tol)
    assert all(u.contact(0, s).required for s in edges[0].supports)


def test_neighbouring_edges_of_a_box_use_nothing_up():
    ctx = _bare(box(), 4.0, corner_locators())
    edges = requested_edges(ctx)
    u = UsedUp(ctx.base, edges, TOL.seam_tol, TOL.angle_tol)
    assert all(u.contact(k, s).required for k, e in enumerate(edges) for s in e.supports)


@pytest.mark.corpus
def test_a_top_with_round_ends():
    assert not any(r for r, _ in _tops(slot_top(4.0, 4.0)))
    assert all(r for r, _ in _tops(slot_top(4.00002, 4.0)))
    assert not any(r or m for r, m in _tops(slot_top(3.0, 4.0)))


@pytest.mark.corpus
def test_b_spline_bases_decide_the_same():
    x = lambda y: {"midpoint": [20.0, y, 20.0], "tangent": [1.0, 0.0, 0.0]}  # noqa: E731
    assert _tops(_bare(as_nurbs(rib_base(8.0)), 4.0, [x(0.0), x(8.0)])) == [(False, [1]), (False, [0])]
    assert all(r for r, _ in _tops(_bare(as_nurbs(rib_base(8.00002)), 4.0, [x(0.0), x(8.00002)])))
    ctx = _bare(as_nurbs(turned_part()), 5.0, [turned_locator("rim")])
    edges = requested_edges(ctx)
    u = UsedUp(ctx.base, edges, TOL.seam_tol, TOL.angle_tol)
    assert sorted(u.contact(0, s).required for s in edges[0].supports) == [False, True]
