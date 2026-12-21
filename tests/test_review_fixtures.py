"""The fixtures the oracle review found missing (docs/oracle-review.md §3).

Three of the six came with the fixes for H1-H3 (tests/test_fillet.py,
test_concave_end.py, test_vertex_coincidence.py). The other three are here.
They are known-good shapes, exact by construction, and two of them still
trip a check: those assertions are strict xfails naming the open review
finding (M1, M2, M3), so they turn into errors the day the finding is fixed
and nobody can forget to flip them.
"""

import math

import pytest

from fixtures.builders import (
    BOX,
    END_ON_SUPPORT,
    as_nurbs,
    box,
    box_edge_locator,
    corner_locators,
    end_on_support_box,
    end_on_support_locators,
    filleted_box,
    half_round_bar,
    half_round_locator,
    l_bracket,
    l_bracket_locators,
    rounded_corner_box,
    turned_locator,
    turned_part,
)
from fixtures.cases import context, fillet_case, groups_case
from judge.cases import Case
from judge.checks import all_checks
from judge.checks.base import ERROR, FAIL, NA, PASS, run_check
from judge.oracles.analytic import box_corner_volume_removed, straight_edge_volume
from judge.score.eligibility import DIAGNOSTIC, SCORED, scoring_eligibility
from occt_ref import occt_fillet

all_checks()
R = 4.0
L, W, H = BOX
SINGLE = ["V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "F6", "A1"]


def run(result, case, base):
    ctx = context(result, case=case, base_shape=base)
    return {c: run_check(c, ctx) for c in SINGLE}


def statuses(res, skip=()):
    return {c: r.status for c, r in res.items() if c not in skip}


def with_volume(case, volume):
    obj = case.to_json()
    obj["expect"]["analytic"] = {"volume_removed": volume}
    return Case.parse(obj)


# ---- M1: a fillet ending on another requested edge's support ----------------------


def _end_on_support(result=None):
    base = box(END_ON_SUPPORT["L"], END_ON_SUPPORT["W"], END_ON_SUPPORT["H"])
    case = groups_case([(END_ON_SUPPORT["r"], list(end_on_support_locators()))], case_class="edge_chain")
    return (result if result is not None else end_on_support_box()), case, base


def test_end_on_support_is_a_scored_case_and_everything_but_f2_passes():
    result, case, base = _end_on_support()
    assert scoring_eligibility(case, context(result, case=case, base_shape=base).base, 1e-4).status == SCORED
    res = run(result, case, base)
    assert statuses(res, skip=("F2", "A1")) == {c: PASS for c in SINGLE if c not in ("F2", "A1")}
    assert res["A1"].status == NA


@pytest.mark.xfail(strict=True, reason="oracle review M1: F2 scores the end-cap seam on the other edge's support as a contact seam")
def test_end_on_support_exact_result_passes_f2():
    assert run(*_end_on_support())["F2"].status == PASS


def test_end_on_support_f2_failure_is_exactly_the_two_end_cap_seams():
    # Pins what M1 looks like today, so a fix can be seen to remove these and nothing else.
    res = run(*_end_on_support())["F2"]
    assert res.status == FAIL
    assert len(res.measured["failed"]) == 2
    assert all(s["max_angle"] == pytest.approx(math.pi / 2, abs=1e-9) for s in res.measured["failed"])


@pytest.mark.xfail(strict=True, reason="oracle review M1 (same seams on stock OCCT's result)")
def test_end_on_support_stock_occt_passes_f2():
    _, case, base = _end_on_support()
    stock = occt_fillet(base, END_ON_SUPPORT["r"], list(end_on_support_locators()))
    res = run(stock, case, base)
    assert statuses(res, skip=("F2", "A1")) == {c: PASS for c in SINGLE if c not in ("F2", "A1")}  # holds today
    assert res["F2"].status == PASS


# ---- M2: a support that curves across the fillet's cross-section -------------------


@pytest.mark.parametrize("r", [1.0, 2.0])
def test_half_round_bar_small_fillets_pass_everything(r):
    res = run(half_round_bar(r), fillet_case(r, [half_round_locator()]), half_round_bar())
    assert statuses(res, skip=("A1",)) == {c: PASS for c in SINGLE if c != "A1"}
    assert res["F6"].measured["max_radius_residual"] < 1e-9 and res["F1"].measured["max_residual"] < 1e-9


@pytest.mark.parametrize("r", [2.1, 2.5])
def test_half_round_bar_larger_fillets_pass_everything_but_f5(r):
    res = run(half_round_bar(r), fillet_case(r, [half_round_locator()]), half_round_bar())
    assert statuses(res, skip=("F5", "A1")) == {c: PASS for c in SINGLE if c not in ("F5", "A1")}


@pytest.mark.parametrize("r", [2.1, 2.5])
@pytest.mark.xfail(strict=True, reason="oracle review M2: F5's far zone uses the flat-wedge contact distance; on the round the footprint is wider")
def test_half_round_bar_larger_fillets_pass_f5(r):
    assert run(half_round_bar(r), fillet_case(r, [half_round_locator()]), half_round_bar())["F5"].status == PASS


# ---- M3: exact shapes stored as NURBS; a degenerate triangular patch ----------------


def _nurbs_cases():
    edge = with_volume(fillet_case(R, [box_edge_locator()]), straight_edge_volume(R, math.pi / 2, L))
    corner = with_volume(fillet_case(R, list(corner_locators()), case_class="vertex_blend"), box_corner_volume_removed(R, BOX))
    return {
        "box_edge": (as_nurbs(filleted_box(R)), edge, box()),
        "box_edge_on_a_nurbs_base": (as_nurbs(filleted_box(R)), edge, as_nurbs(box())),
        "torus_fillet": (as_nurbs(turned_part(concave_r=2.0)), fillet_case(2.0, [turned_locator("junction")]), turned_part()),
        "corner_with_degenerate_patch": (as_nurbs(rounded_corner_box(R)), corner, box()),
        "stock_occt_corner": (as_nurbs(occt_fillet(box(), R, list(corner_locators()))), corner, box()),
    }


NURBS = _nurbs_cases()


@pytest.mark.parametrize("name", list(NURBS))
def test_exact_shapes_stored_as_nurbs_pass_everything(name):
    result, case, base = NURBS[name]
    ctx = context(result, case=case, base_shape=base)
    assert {f.surface.kind.split(":")[0] for f in ctx.result.faces} == {"sampled"}  # nothing analytic left
    res = {c: run_check(c, ctx) for c in SINGLE}
    assert all(r.status in (PASS, NA) for r in res.values()), statuses(res)
    assert res["A1"].status == (PASS if case.expect.analytic else NA)
    # Same geometry, different storage: residuals stay at conversion noise
    # (worst seen 3e-9), orders below the 1e-5 tolerances.
    assert res["F1"].measured["max_residual"] < 1e-7
    assert res["F3"].measured["max_gap"] < 1e-7
    assert res["V5"].measured["max_gap"] < 1e-7


def test_the_nurbs_corner_really_has_a_degenerate_triangular_patch():
    ctx = context(NURBS["corner_with_degenerate_patch"][0])
    degenerate = [e for e in ctx.result.edges if e.degenerated]
    assert len(degenerate) == 1  # the sphere octant's collapsed side
    (face,) = [f for f in ctx.result.faces if degenerate[0].index in f.edge_ids]
    assert len(face.boundary) == 4 and face.surface.kind.startswith("sampled")


def _l_bracket_both():
    base = l_bracket()
    locs = list(l_bracket_locators())
    return occt_fillet(base, 2.0, locs), groups_case([(2.0, locs)], case_class="vertex_blend"), base


def test_stock_occt_convex_plus_concave_corner_is_diagnostic():
    result, case, base = _l_bracket_both()
    assert scoring_eligibility(case, context(result, case=case, base_shape=base).base, 1e-4).status == DIAGNOSTIC


@pytest.mark.xfail(strict=True, reason="oracle review M3: projection sticks at the collapsed corner of stock OCCT's vertex patch, F2 errors")
def test_f2_can_evaluate_stock_occts_degenerate_vertex_patch():
    result, case, base = _l_bracket_both()
    assert run_check("F2", context(result, case=case, base_shape=base)).status != ERROR
