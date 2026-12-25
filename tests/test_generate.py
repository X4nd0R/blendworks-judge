"""Generator family box_corner_3edge: with equal radii the closed-form
volume is always there, so A1 checks it (docs/judge-design.md D-26)."""

import itertools

import pytest

from fixtures.builders import BOX, mitred_corner_box, rounded_corner_box
from fixtures.cases import context
from judge.brep import BrepModel
from judge.cases import load_case, locate_all, write_case
from judge.checks import all_checks
from judge.checks.base import FAIL, PASS, run_check
from judge.generate.box_corner import box_corner_case
from judge.geom.integrals import solid_volume
from judge.score.eligibility import DIAGNOSTIC, SCORED, scoring_eligibility
from occt_ref import occt_fillet_groups

all_checks()
R = 4.0
V = "0.1.0"


def gen(dims=BOX, radii=R, **kw):
    return box_corner_case("gen-test", dims, radii, corpus_version=V, **kw)


def test_equal_radii_fill_in_the_closed_form():
    case, _ = gen()
    # r^2 (1 - pi/4)(L1 + L2 + L3 - 3r) + r^3 (1 - pi/6), by hand for r = 4 and 40 x 30 x 20
    assert case.expect.analytic == {"volume_removed": pytest.approx(298.3127704417, abs=1e-9)}
    assert case.family == "box_corner_3edge" and case.provenance == "generated"
    assert gen(radii=(R, R, R))[0] == case  # however the equal radii are written


@pytest.mark.parametrize("corner", list(itertools.product((0, 1), repeat=3)))
def test_every_corner_is_a_real_scored_corner_and_a1_agrees_with_stock_occt(corner):
    dims, r = (17.0, 23.0, 11.0), 3.25
    case, base = gen(dims, r, corner=corner)
    model = BrepModel(base)
    located = locate_all(model, [e for _, e in case.all_edges], 1e-4)
    ends = [{model.edges[le.edge_index].v_start, model.edges[le.edge_index].v_end} for le in located]
    (v,) = set.intersection(*ends)
    assert model.vertices[v].tolist() == [c * d for c, d in zip(corner, dims)]
    assert scoring_eligibility(case, model, 1e-4).status == SCORED
    locs = [e.to_json() for _, e in case.all_edges]
    res = run_check("A1", context(occt_fillet_groups(base, [(r, locs)]), case=case, base_shape=base))
    assert res.status == PASS and res.measured["rel_error"] < 1e-11


def test_a1_passes_the_exact_corner_and_fails_one_without_a_vertex_blend():
    case, base = gen()
    good = run_check("A1", context(rounded_corner_box(R), case=case, base_shape=base))
    assert good.status == PASS and good.measured["rel_error"] < 1e-11
    bad = context(mitred_corner_box(R), case=case, base_shape=base)
    res = run_check("A1", bad)
    assert res.status == FAIL and res.measured["rel_error"] > 1e-2
    assert run_check("F2", bad).status == FAIL  # and F2 sees it on its own (D-33)


@pytest.mark.parametrize("rel_dr, expected", [(1e-7, PASS), (1e-5, FAIL)])
def test_a1_resolves_radius_errors_on_this_family(rel_dr, expected):
    # Volume goes as r^2 and more: a relative error e in r is about 2e in volume.
    case, base = gen()
    assert run_check("A1", context(rounded_corner_box(R * (1 + rel_dr)), case=case, base_shape=base)).status == expected


@pytest.mark.parametrize("radii, n_ops", [((4.0, 3.0, 2.0), 3), ((4.0, 4.0, 2.0), 2)])
def test_unequal_radii_have_no_closed_form(radii, n_ops):
    case, base = gen(radii=radii)
    assert case.expect.analytic is None and len(case.ops) == n_ops
    assert sorted(r for r, _ in case.all_edges) == sorted(radii)
    assert scoring_eligibility(case, BrepModel(base), 1e-4).status == DIAGNOSTIC


def test_never_emits_an_area_delta():
    # D-27: not until A2 exists.
    for radii in (R, (4.0, 3.0, 2.0)):
        assert "area_delta" not in (gen(radii=radii)[0].expect.analytic or {})


@pytest.mark.parametrize(
    "kw",
    [dict(radii=20.0), dict(radii=25.0), dict(radii=0.0), dict(radii=(4.0, 3.0)), dict(dims=(1.0, 0.0, 3.0), radii=0.1), dict(corner=(1, 0, 2))],
    ids=["r_equals_smallest_dim", "r_too_large", "r_zero", "two_radii", "flat_box", "bad_corner"],
)
def test_refuses_parameters_it_has_no_answer_for(kw):
    with pytest.raises(ValueError):
        gen(**kw)


def test_round_trips_through_a_case_directory(tmp_path):
    case, base = gen(seed=7)
    write_case(case, tmp_path / "gen-test", base)
    loaded = load_case(tmp_path / "gen-test")
    assert loaded.case == case and loaded.case.seed == 7
    assert solid_volume(loaded.load_base()) == pytest.approx(BOX[0] * BOX[1] * BOX[2], rel=1e-14)
