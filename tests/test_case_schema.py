import copy
import json

import pytest

from judge.cases import Case, CaseError, load_case, write_case
from fixtures.builders import box

SPEC_EXAMPLE = {
    "id": "vb-0042",
    "class": "vertex_blend",
    "family": "box_corner_3edge",
    "params": {"box": [40, 30, 20], "radius": 4.0},
    "ops": [
        {
            "op": "fillet",
            "radius": 4.0,
            "edges": [
                {"midpoint": [20, 0, 20], "tangent": [1, 0, 0]},
                {"midpoint": [40, 15, 20], "tangent": [0, 1, 0]},
                {"midpoint": [40, 0, 10], "tangent": [0, 0, 1]},
            ],
        }
    ],
    "expect": {"outcome": "success", "analytic": None},
    "provenance": "generated",
    "corpus_version": "0.1.0",
}


def test_spec_example_parses_and_roundtrips():
    c = Case.parse(SPEC_EXAMPLE)
    assert c.id == "vb-0042" and c.case_class == "vertex_blend"
    assert len(c.ops[0].edges) == 3 and c.ops[0].radius == 4.0
    assert c.expect.solids == 1 and c.expect.genus is None
    assert Case.parse(json.loads(json.dumps(c.to_json()))) == c


def _mut(path, value):
    d = copy.deepcopy(SPEC_EXAMPLE)
    cur = d
    for k in path[:-1]:
        cur = cur[k]
    if value is KeyError:
        del cur[path[-1]]
    else:
        cur[path[-1]] = value
    return d


BAD = [
    (("bogus",), 1),
    (("id",), "VB 42"),
    (("class",), "nope"),
    (("ops", 0, "radius"), 0.0),
    (("ops", 0, "radius"), -1.0),
    (("ops", 0, "radius"), {"law": "linear", "start": 1, "end": 2}),
    (("ops", 0, "radius"), float("nan")),
    (("ops", 0, "op"), "chamfer"),
    (("ops", 0, "edges"), []),
    (("ops", 0, "edges", 0, "tangent"), [1, 1, 0]),
    (("ops", 0, "edges", 0, "midpoint"), [1, 2]),
    (("ops", 0, "edges", 0, "extra"), 1),
    (("expect", "outcome"), "maybe"),
    (("expect", "analytic"), {"volume": 1.0}),
    (("expect", "analytic"), {}),
    (("expect", "genus"), -1),
    (("expect",  "analytic"), KeyError),
    (("provenance",), "internet"),
    (("corpus_version",), "1.0"),
    (("seed",), 1.5),
    (("timeout_s",), 0),
]


@pytest.mark.parametrize("path,value", BAD)
def test_rejects(path, value):
    with pytest.raises(CaseError):
        Case.parse(_mut(path, value))


def test_loader_roundtrip_and_hidden_flag(tmp_path):
    c = Case.parse(SPEC_EXAMPLE)
    d = write_case(c, tmp_path / "corpus" / "hidden" / c.id, base_shape=box())
    lc = load_case(d)
    assert lc.case == c and lc.hidden
    d2 = write_case(c, tmp_path / "corpus" / "visible" / c.id, base_shape=box())
    assert not load_case(d2).hidden
    assert len(lc.load_base().faces) == 6


def test_loader_rejects_dirname_mismatch(tmp_path):
    d = write_case(Case.parse(SPEC_EXAMPLE), tmp_path / "other-name", base_shape=box())
    with pytest.raises(CaseError):
        load_case(d)


def test_loader_requires_base(tmp_path):
    d = write_case(Case.parse(SPEC_EXAMPLE), tmp_path / "vb-0042")
    with pytest.raises(CaseError):
        load_case(d)
