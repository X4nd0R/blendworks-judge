"""The stock-OCCT findings frozen in corpus/visible/rv-* (atlas/review-findings-stock-occt.md).

Fast tests: the frozen cases are well-formed and are exactly what
tools/freeze_review_cases.py builds. ``pytest -m corpus``: stock OCCT still
behaves as the Atlas entry says, check by check.
"""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

import freeze_review_cases as frz  # noqa: E402
from judge.brep import BrepModel  # noqa: E402
from judge.brep.io import read_brep  # noqa: E402
from judge.cases import locate_all  # noqa: E402
from judge.cases.loader import iter_cases, load_case  # noqa: E402
from judge.geom.integrals import solid_volume  # noqa: E402
from judge.score.eligibility import scoring_eligibility  # noqa: E402
from judge.tolerances import load_tolerances  # noqa: E402

MEASURED = json.loads(frz.MEASURED.read_text())
RECIPES = frz.recipes()
IDS = list(RECIPES)


def test_every_recipe_is_frozen_and_measured_and_nothing_else_is():
    on_disk = sorted(lc.case.id for lc in iter_cases(frz.VISIBLE) if lc.case.id.startswith("rv-"))
    assert on_disk == sorted(IDS) == sorted(MEASURED["cases"])


@pytest.mark.parametrize("case_id", IDS)
def test_frozen_case_is_what_the_recipe_builds(case_id):
    loaded = load_case(frz.VISIBLE / case_id)
    case, base_shape = frz.build_case(case_id, RECIPES[case_id])
    assert not loaded.hidden and loaded.case.provenance == "hand"
    assert loaded.case.to_json() == case.to_json()
    frozen, rebuilt = BrepModel(read_brep(loaded.base_path)), BrepModel(base_shape)
    assert (len(frozen.faces), len(frozen.edges), len(frozen.vertices)) == (len(rebuilt.faces), len(rebuilt.edges), len(rebuilt.vertices))
    assert solid_volume(frozen) == pytest.approx(solid_volume(rebuilt), rel=1e-12)


@pytest.mark.parametrize("case_id", IDS)
def test_frozen_case_locators_resolve_and_eligibility_is_as_recorded(case_id):
    tol = load_tolerances()
    loaded = load_case(frz.VISIBLE / case_id)
    base = loaded.load_base()
    located = locate_all(base, [e for _, e in loaded.case.all_edges], tol.locator_tol)
    assert len({le.edge_index for le in located}) == len(loaded.case.all_edges)
    assert scoring_eligibility(loaded.case, base, tol.locator_tol).status == MEASURED["cases"][case_id]["eligibility"]


def test_every_frozen_case_records_a_stock_occt_failure():
    # That's why they're in the corpus: the runner gave up, or a check failed.
    for case_id, m in MEASURED["cases"].items():
        if m["runner"]["status"] != "ok":
            continue
        assert any(c["status"] in ("fail", "error") for c in m["checks"].values()), case_id


@pytest.mark.corpus
@pytest.mark.parametrize("case_id", IDS)
def test_stock_occt_still_behaves_as_recorded(case_id):
    now, then = frz.measure_case(frz.VISIBLE / case_id), MEASURED["cases"][case_id]
    assert now["eligibility"] == then["eligibility"]
    assert now["runner"]["status"] == then["runner"]["status"]
    if then["runner"]["status"] == "ok":
        assert {c: v["status"] for c, v in now["checks"].items()} == {c: v["status"] for c, v in then["checks"].items()}
