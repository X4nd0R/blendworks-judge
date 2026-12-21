"""D-18: mixed-radius corners run, but don't count toward the score."""

import pytest

from fixtures.builders import BOX, box, box_edge_locator, corner_locators
from fixtures.cases import fillet_case, groups_case
from judge.brep import BrepModel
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
