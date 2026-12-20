"""A1 and the closed-form oracle.

Three independent things must agree on every known-good fixture: the closed
form (judge/oracles/analytic.py), our volume integrator, and geometry built
by construction. Stock OCCT fillets are checked the same way.
"""

import math

import pytest

import judge.checks.analytic  # noqa: F401  (registers A1)
from fixtures.builders import (
    BOX,
    TURNED,
    arc_radius_box,
    box,
    corner_locators,
    rounded_corner_box,
    turned_locator,
    turned_part,
    wedge_prism,
)
from fixtures.cases import context, fillet_case
from judge.cases import Case
from judge.checks.base import ERROR, FAIL, NA, PASS, run_check
from judge.oracles.analytic import (
    box_corner_volume_removed,
    revolved_edge_volume,
    spandrel_area,
    spandrel_centroid,
    straight_edge_volume,
)
from occt_ref import occt_fillet

L, W, H = BOX
R = 4.0
FRONT = {"midpoint": [L / 2, 0.0, H], "tangent": [1.0, 0.0, 0.0]}
S = math.sqrt(0.5)


def case_with(r, locs, volume, **kw):
    obj = fillet_case(r, locs, **kw).to_json()
    obj["expect"]["analytic"] = {"volume_removed": volume}
    return Case.parse(obj)


def a1(result, base, r, locs, volume, **kw):
    return run_check("A1", context(result, case=case_with(r, locs, volume, **kw), base_shape=base))


# ---- oracle -----------------------------------------------------------------


def test_spandrel_closed_forms_at_right_angle():
    assert spandrel_area(R, math.pi / 2) == pytest.approx(R * R * (1 - math.pi / 4), rel=1e-15)
    # textbook centroid of a quarter-circle spandrel: r (10 - 3 pi) / (3 (4 - pi)) from each face
    assert spandrel_centroid(R, math.pi / 2) * S == pytest.approx(R * (10 - 3 * math.pi) / (3 * (4 - math.pi)), rel=1e-14)


@pytest.mark.parametrize("bad", [dict(r=0.0, alpha=1.0), dict(r=1.0, alpha=0.0), dict(r=1.0, alpha=math.pi)])
def test_oracle_rejects_degenerate_input(bad):
    with pytest.raises(ValueError):
        spandrel_area(**bad)


# ---- A1 known-good: constructed and stock OCCT -------------------------------


def _good_cases():
    out = {}
    for deg in (60, 90, 120):
        a = math.radians(deg)
        out[f"wedge_{deg}"] = dict(
            make=lambda a=a: wedge_prism(a, R), base=wedge_prism(a), r=R, locs=[FRONT], volume=straight_edge_volume(R, a, L)
        )
    out["corner_3_edges"] = dict(
        make=lambda: rounded_corner_box(R), base=box(), r=R, locs=corner_locators(),
        volume=box_corner_volume_removed(R, BOX), case_class="vertex_blend",
    )
    # concave junction adds material: volume_removed is negative
    out["concave_circle"] = dict(
        make=lambda: turned_part(concave_r=2.0), base=turned_part(), r=2.0, locs=[turned_locator("junction")],
        volume=-revolved_edge_volume(2.0, math.pi / 2, TURNED["R"], S),
    )
    out["convex_circle"] = dict(
        make=lambda: turned_part(convex_r=1.5), base=turned_part(), r=1.5, locs=[turned_locator("top")],
        volume=revolved_edge_volume(1.5, math.pi / 2, TURNED["R"], -S),
    )
    return out


GOOD = _good_cases()


@pytest.mark.parametrize("source", ["constructed", "occt"])
@pytest.mark.parametrize("name", list(GOOD))
def test_a1_known_good(name, source):
    g = dict(GOOD[name])
    make = g.pop("make")
    result = make() if source == "constructed" else occt_fillet(g["base"], g["r"], g["locs"])
    res = a1(result, **g)
    assert res.status == PASS, res.message
    assert res.measured["rel_error"] < 1e-12


# ---- A1 known-bad ------------------------------------------------------------


def test_a1_wrong_radius_fails():
    res = a1(arc_radius_box(1.001 * R), box(), R, [FRONT], straight_edge_volume(R, math.pi / 2, L))
    assert res.status == FAIL
    assert res.measured["rel_error"] == pytest.approx(2e-3, rel=0.01)  # volume ~ r^2


@pytest.mark.parametrize("rel_dr, expected", [(1e-6, FAIL), (2.5e-7, PASS)])
def test_a1_resolves_volume_errors_at_volume_rel_tol(rel_dr, expected):
    """dV/V ~ 2 dr/r, so dr = 1e-6 r gives 2e-6 (fail) and 2.5e-7 r gives
    5e-7 (pass). At r = 4 that's dr = 4e-6, which F1 (radius_tol 1e-5)
    accepts: A1 is the sharper test of radius on prism-like families."""
    res = a1(arc_radius_box(R * (1 + rel_dr)), box(), R, [FRONT], straight_edge_volume(R, math.pi / 2, L))
    assert res.status == expected
    assert res.measured["rel_error"] == pytest.approx(2 * rel_dr, rel=0.01)


def test_a1_sign_matters():
    """A concave fillet adds material; a case claiming it removes the same
    amount must fail."""
    g = dict(GOOD["concave_circle"])
    make = g.pop("make")
    g["volume"] = -g["volume"]
    assert a1(make(), **g).status == FAIL


def test_a1_unfilleted_result_fails():
    assert a1(box(), box(), R, [FRONT], straight_edge_volume(R, math.pi / 2, L)).status == FAIL


# ---- applicability -------------------------------------------------------------


def test_a1_na_without_closed_form():
    assert run_check("A1", context(box(), case=fillet_case(R, [FRONT]))).status == NA


def test_a1_na_for_infeasible():
    assert run_check("A1", context(box(), case=case_with(R, [FRONT], 1.0, outcome="infeasible"))).status == NA


def test_a1_error_on_zero_expectation():
    assert run_check("A1", context(box(), case=case_with(R, [FRONT], 0.0))).status == ERROR
