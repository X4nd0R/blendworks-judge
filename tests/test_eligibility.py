"""D-18: which cases count toward the score. Decided from the case and the
base only; the function never sees a result."""

import inspect

import pytest

from fixtures.builders import (
    BOX,
    LBRACKET,
    PARALLEL_MIXED,
    box,
    box_edge_locator,
    corner_locators,
    l_bracket,
    l_bracket_locators,
    parallel_mixed_locators,
)
from fixtures.cases import fillet_case, groups_case
from judge.brep import BrepModel
from judge.cases.locator import LocatorError
from judge.score.eligibility import DIAGNOSTIC, SCORED, scoring_eligibility

L, W, H = BOX
TOL = 1e-4
BASE = BrepModel(box())
C = corner_locators()
BACK_BOTTOM = {"midpoint": [L / 2, W, 0.0], "tangent": [1.0, 0.0, 0.0]}  # shares no vertex with the front-top edge


@pytest.mark.parametrize(
    "case, expected",
    [
        (fillet_case(4.0, [box_edge_locator()]), SCORED),
        (fillet_case(4.0, C, case_class="vertex_blend"), SCORED),
        (groups_case([(4.0, C[:2]), (4.0, C[2:])]), SCORED),  # equal radii split across groups
        (groups_case([(4.0, [box_edge_locator()]), (2.0, [BACK_BOTTOM])]), SCORED),  # mixed, but apart
        (groups_case([(4.0, C[:1]), (3.0, C[1:2]), (2.0, C[2:])]), DIAGNOSTIC),
        (groups_case([(4.0, C[:2]), (2.0, C[2:])]), DIAGNOSTIC),
    ],
    ids=["single", "corner_one_group", "corner_equal_groups", "mixed_apart", "corner_432", "corner_442"],
)
def test_mixed_radius_corners_are_diagnostic_only(case, expected):
    e = scoring_eligibility(case, BASE, TOL)
    assert e.status == expected
    assert e.scored == (expected == SCORED)
    if expected == DIAGNOSTIC:
        assert "D-18" in e.reason


def test_parallel_mixed_radii_without_a_shared_vertex_stay_scored():
    """Review H1, gap A: close together, different radii, no shared vertex.
    A correct result has no patch that needs excusing."""
    pm = PARALLEL_MIXED
    top, bottom = parallel_mixed_locators()
    case = groups_case([(pm["r_top"], [top]), (pm["r_bottom"], [bottom])])
    assert scoring_eligibility(case, BrepModel(box(pm["L"], pm["W"], pm["H"])), TOL).status == SCORED


def test_same_radius_convex_and_concave_at_a_vertex_is_diagnostic():
    """Review H1, gap B: one radius, but a convex and a concave edge meeting
    at a vertex need a transition patch that is a blend of neither."""
    concave, convex = l_bracket_locators()
    base = BrepModel(l_bracket())
    e = scoring_eligibility(groups_case([(2.0, [concave, convex])]), base, TOL)
    assert e.status == DIAGNOSTIC and "concave" in e.reason and "convex" in e.reason
    # each on its own is an ordinary single-edge case
    assert scoring_eligibility(fillet_case(2.0, [concave]), base, TOL).status == SCORED
    assert scoring_eligibility(fillet_case(2.0, [convex]), base, TOL).status == SCORED


def test_same_kind_edges_at_a_vertex_stay_scored():
    """Two convex edges of one radius on the L-bracket's end face."""
    T, Wd, Hh, Lx = (LBRACKET[k] for k in "TWHL")
    a = {"midpoint": [Lx, Wd / 2, 0.0], "tangent": [0.0, 1.0, 0.0]}
    b = {"midpoint": [Lx, Wd, T / 2], "tangent": [0.0, 0.0, 1.0]}
    assert scoring_eligibility(groups_case([(2.0, [a, b])]), BrepModel(l_bracket()), TOL).status == SCORED


def test_eligibility_never_sees_a_result():
    assert list(inspect.signature(scoring_eligibility).parameters) == ["case", "base", "locator_tol"]


def test_unlocatable_case_is_an_error_not_scored():
    bad = groups_case([(4.0, [{"midpoint": [L / 2, 1.0, H], "tangent": [1.0, 0.0, 0.0]}]), (2.0, [BACK_BOTTOM])])
    with pytest.raises(LocatorError):
        scoring_eligibility(bad, BASE, TOL)
