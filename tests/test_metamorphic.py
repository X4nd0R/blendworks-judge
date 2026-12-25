"""M1-M3: variant generation, and the comparison on known-good / known-bad
variant results.

Variant results stand in for the runner: exact constructions transformed
into the variant frame (known-good), defective ones (known-bad), and stock
OCCT run on the materialized variant inputs (should pass, else a finding).
"""

import numpy as np
import pytest

import judge.checks.metamorphic as mm
from fixtures.builders import BOX, box, corner_locators, filleted_box, rounded_corner_box
from fixtures.cases import fillet_case, groups_case
from judge.brep import BrepModel
from judge.brep.transform import transform_shape
from judge.cases import load_case, locate_all
from judge.checks.base import ERROR, FAIL, NA, PASS, Context, run_check
from judge.tolerances import load_tolerances
from occt_ref import occt_fillet, occt_fillet_groups

L, W, H = BOX
R = 4.0
FRONT = {"midpoint": [L / 2, 0.0, H], "tangent": [1.0, 0.0, 0.0]}
SINGLE = fillet_case(R, [FRONT])
CORNER = fillet_case(R, corner_locators(), case_class="vertex_blend")


def renamed(case, new_id):
    return case.parse({**case.to_json(), "id": new_id})


def locs_of(case):
    return [{"midpoint": list(e.midpoint), "tangent": list(e.tangent)} for e in case.ops[0].edges]


def ctx_for(case, base, result, variants):
    return Context(
        case=case,
        base=BrepModel(base),
        result=None if result is None else BrepModel(result),
        tol=load_tolerances(),
        variants={k: mm.VariantRun(v, None if r is None else BrepModel(r)) for k, (v, r) in variants.items()},
    )


def check(mid, case, base, result, variant_result):
    v = mm.make_variants(case)[mid]
    return run_check(mid, ctx_for(case, base, result, {mid: (v, variant_result)}))


# ---- variant generation ----------------------------------------------------


def test_variants_are_deterministic_and_well_formed():
    a, b = mm.make_variants(CORNER), mm.make_variants(CORNER)
    assert set(a) == {"M1", "M2", "M3"}
    for k in a:
        assert np.array_equal(a[k].matrix, b[k].matrix) and a[k].permutation == b[k].permutation
    R1 = a["M1"].matrix[:3, :3]
    assert np.allclose(R1.T @ R1, np.eye(3), atol=1e-14) and np.linalg.det(R1) == pytest.approx(1.0)
    assert np.abs(R1).max() <= mm.ROT_MAX_ENTRY
    k = a["M2"].scale
    assert 0.5 <= k <= 4.0 and abs(np.log2(k) - round(np.log2(k))) >= 0.1
    assert a["M2"].case.ops[0].radius == pytest.approx(R * k)
    assert a["M3"].permutation != (0, 1, 2) and sorted(a["M3"].permutation) == [0, 1, 2]
    # different cases get different transforms
    other = mm.make_variants(renamed(CORNER, "another-case"))
    assert not np.allclose(other["M1"].matrix, a["M1"].matrix)


def test_m3_is_na_for_single_edge_cases():
    assert "M3" not in mm.make_variants(SINGLE)
    assert run_check("M3", ctx_for(SINGLE, box(), filleted_box(R), {})).status == NA


MIXED = groups_case([(4.0, corner_locators()[:1]), (3.0, corner_locators()[1:2]), (2.0, corner_locators()[2:])])


def _radii(case):
    return [r for r, _ in case.all_edges]


@pytest.mark.parametrize("case", [CORNER, MIXED], ids=["one_group", "three_groups"])
@pytest.mark.parametrize("mid", ["M1", "M2", "M3"])
def test_variant_locators_name_the_image_of_the_original_edges(mid, case):
    """Variant edge j is the image of original edge permutation[j], with the
    same radius (scaled by k for M2)."""
    v = mm.make_variants(case)[mid]
    base, vbase = BrepModel(box()), BrepModel(transform_shape(box(), v.matrix))
    orig = locate_all(base, [l for _, l in case.all_edges], 1e-4)
    var = locate_all(vbase, [l for _, l in v.case.all_edges], 1e-4 * v.scale)
    perm = v.permutation or tuple(range(3))
    for j, le in enumerate(var):
        expect = (v.matrix[:3, :3] @ orig[perm[j]].ref_point) + v.matrix[:3, 3]
        assert np.linalg.norm(le.ref_point - expect) < 1e-9 * max(1, v.scale)
        assert _radii(v.case)[j] == pytest.approx(_radii(case)[perm[j]] * v.scale)


def test_m3_shuffles_groups_and_edges_within_groups():
    v = mm.make_variants(MIXED)["M3"]
    assert v.permutation != (0, 1, 2)
    assert len(v.case.ops) == 3 and sorted(op.radius for op in v.case.ops) == [2.0, 3.0, 4.0]
    two_groups = groups_case([(4.0, corner_locators()[:2]), (2.0, corner_locators()[2:])])
    for case_id in ("a", "b", "c", "d", "e"):
        c = two_groups.parse({**two_groups.to_json(), "id": f"gc-{case_id}"})
        v = mm.make_variants(c)["M3"]
        # each group keeps its own edges, whatever the order
        for op in v.case.ops:
            assert {tuple(e.midpoint) for e in op.edges} == {
                tuple(e.midpoint) for o in c.ops if o.radius == op.radius for e in o.edges
            }


@pytest.mark.parametrize("mid", ["M1", "M2", "M3"])
def test_stock_occt_mixed_radius_corner_is_consistent(mid, tmp_path):
    from judge.brep import read_brep

    v = mm.make_variants(MIXED)[mid]
    lc = load_case(mm.materialize(v, box(), tmp_path / v.case.id))
    vgroups = [(op.radius, [{"midpoint": list(e.midpoint), "tangent": list(e.tangent)} for e in op.edges]) for op in lc.case.ops]
    ogroups = [(op.radius, [{"midpoint": list(e.midpoint), "tangent": list(e.tangent)} for e in op.edges]) for op in MIXED.ops]
    res = check(mid, MIXED, box(), occt_fillet_groups(box(), ogroups), occt_fillet_groups(read_brep(lc.base_path), vgroups))
    assert res.status == PASS, res.message


def test_analytic_expectations_scale_with_the_variant():
    obj = SINGLE.to_json()
    obj["expect"]["analytic"] = {"volume_removed": 10.0, "area_delta": 3.0}
    v = mm.make_variants(SINGLE.parse(obj))["M2"]
    assert v.case.expect.analytic["volume_removed"] == pytest.approx(10.0 * v.scale**3)
    assert v.case.expect.analytic["area_delta"] == pytest.approx(3.0 * v.scale**2)


def test_materialize_writes_a_loadable_variant(tmp_path):
    v = mm.make_variants(SINGLE)["M1"]
    d = mm.materialize(v, box(), tmp_path / v.case.id)
    lc = load_case(d)
    assert lc.case == v.case
    (le,) = locate_all(lc.load_base(), lc.case.ops[0].edges, 1e-4)
    assert le.distance < 1e-9


# ---- known-good ------------------------------------------------------------------


@pytest.mark.parametrize("mid", ["M1", "M2", "M3"])
def test_exact_variant_results_pass(mid):
    v = mm.make_variants(CORNER)[mid]
    res = check(mid, CORNER, box(), rounded_corner_box(R), transform_shape(rounded_corner_box(R), v.matrix))
    assert res.status == PASS, res.message
    assert res.measured["hausdorff"] < 1e-12


@pytest.mark.parametrize("mid", ["M1", "M2", "M3"])
def test_stock_occt_as_runner_passes(mid, tmp_path):
    """Full loop: materialize the variant, 'run' stock OCCT on it, compare."""
    v = mm.make_variants(CORNER)[mid]
    lc = load_case(mm.materialize(v, box(), tmp_path / v.case.id))
    from judge.brep import read_brep

    vresult = occt_fillet(read_brep(lc.base_path), lc.case.ops[0].radius, locs_of(lc.case))
    res = check(mid, CORNER, box(), occt_fillet(box(), R, corner_locators()), vresult)
    assert res.status == PASS, res.message


def test_both_runs_failing_is_consistent():
    assert check("M1", SINGLE, box(), None, None).status == PASS


# ---- known-bad -------------------------------------------------------------------


def test_m1_different_radius_in_the_rotated_run_fails():
    v = mm.make_variants(SINGLE)["M1"]
    res = check("M1", SINGLE, box(), filleted_box(R), transform_shape(filleted_box(1.01 * R), v.matrix))
    assert res.status == FAIL
    assert res.measured["hausdorff"] > 1e-3


@pytest.mark.parametrize("dz, expected", [(2e-5, FAIL), (5e-6, PASS)])
def test_m1_resolves_differences_at_meta_tol(dz, expected):
    v = mm.make_variants(SINGLE)["M1"]
    res = check("M1", SINGLE, box(), filleted_box(R), transform_shape(filleted_box(R, z0=dz), v.matrix))
    assert res.status == expected
    assert res.measured["hausdorff"] == pytest.approx(dz, rel=1e-6)


def test_m2_unscaled_radius_fails():
    """The box was scaled but the radius wasn't."""
    v = mm.make_variants(SINGLE)["M2"]
    k = v.scale
    res = check("M2", SINGLE, box(), filleted_box(R), filleted_box(R, L * k, W * k, H * k))
    assert res.status == FAIL


@pytest.mark.parametrize("eps, expected", [(2e-5, FAIL), (5e-6, PASS)])
def test_m2_judges_differences_in_the_larger_frame(eps, expected):
    """A defect of eps in the (larger) variant frame shrinks to eps / k in
    the original frame; M2 scales it back before comparing with meta_tol."""
    v = mm.make_variants(SINGLE)["M2"]
    k = v.scale
    assert k > 1  # this case's deterministic k; the test relies on it
    res = check("M2", SINGLE, box(), filleted_box(R), filleted_box(k * R, L * k, W * k, H * k, z0=eps))
    assert res.status == expected
    assert res.measured["hausdorff_judged"] == pytest.approx(eps, rel=1e-6)


def test_m3_order_dependent_result_fails():
    """Shuffled edge order, and the runner dropped one edge."""
    res = check("M3", CORNER, box(), rounded_corner_box(R), occt_fillet(box(), R, corner_locators()[:2]))
    assert res.status == FAIL


def test_outcome_mismatch_fails():
    res = check("M1", SINGLE, box(), filleted_box(R), None)
    assert res.status == FAIL and "variant" in res.measured["outcome"]
    res = check("M1", SINGLE, box(), None, filleted_box(R))
    assert res.status == FAIL and "original" in res.measured["outcome"]


def test_missing_or_mismatched_variant_run_is_an_error():
    assert run_check("M1", ctx_for(SINGLE, box(), filleted_box(R), {})).status == ERROR
    wrong = mm.make_variants(renamed(SINGLE, "another-case"))["M1"]  # another case's transform
    res = run_check("M1", ctx_for(SINGLE, box(), filleted_box(R), {"M1": (wrong, filleted_box(R))}))
    assert res.status == ERROR


def test_registry_has_exactly_the_implemented_spec_checks():
    from judge.checks import SPEC_IDS, all_checks
    from judge.checks.base import CHECKS

    assert list(all_checks()) == list(SPEC_IDS)
    assert set(CHECKS) == set(SPEC_IDS)
