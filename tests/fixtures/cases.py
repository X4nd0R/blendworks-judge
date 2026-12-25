"""Programmatic cases + contexts for tests."""

from judge.brep import BrepModel
from judge.cases import Case
from judge.checks.base import Context
from judge.tolerances import load_tolerances

from fixtures.builders import BOX, box, box_edge_locator


def single_edge_case(r=4.0, loc=None, analytic=None, **expect):
    return Case.parse(
        {
            "id": "se-test",
            "class": "single_edge",
            "family": "box_edge",
            "params": {"box": list(BOX), "radius": r},
            "ops": [{"op": "fillet", "radius": r, "edges": [loc or box_edge_locator()]}],
            "expect": {"outcome": "success", "analytic": analytic, **expect},
            "provenance": "hand",
            "corpus_version": "0.0.0",
        }
    )


def context(result_shape, case=None, base_shape=None):
    return Context(
        case=case or single_edge_case(),
        base=BrepModel(base_shape if base_shape is not None else box()),
        result=BrepModel(result_shape),
        tol=load_tolerances(),
    )


def fillet_case(r, locs, case_class="single_edge", outcome="success", n_ops=1):
    return Case.parse(
        {
            "id": "fc-test",
            "class": case_class,
            "family": "test",
            "params": {},
            "ops": [{"op": "fillet", "radius": r, "edges": list(locs)} for _ in range(n_ops)],
            "expect": {"outcome": outcome, "analytic": None},
            "provenance": "hand",
            "corpus_version": "0.0.0",
        }
    )


def groups_case(groups, case_class="vertex_blend", case_id="gc-test"):
    """``groups``: [(radius, [locator, ...]), ...], one simultaneous fillet
    (docs/judge-design.md D-05)."""
    return Case.parse(
        {
            "id": case_id,
            "class": case_class,
            "family": "test",
            "params": {},
            "ops": [{"op": "fillet", "radius": r, "edges": list(ls)} for r, ls in groups],
            "expect": {"outcome": "success", "analytic": None},
            "provenance": "hand",
            "corpus_version": "0.0.0",
        }
    )
