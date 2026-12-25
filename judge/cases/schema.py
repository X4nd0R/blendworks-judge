"""Case format (docs/02_JUDGE_SPEC.md §2), validated strictly.

Unknown keys are errors, not warnings: a typo in a case file must not
silently turn a check off.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Any

CASE_CLASSES = (
    "single_edge",
    "edge_chain",
    "vertex_blend",
    "face_consumption",
    "variable_radius",
    "boolean_then_fillet",
    "seeds",
)
OUTCOMES = ("success", "infeasible")
PROVENANCES = ("generated", "seed", "hand")
ANALYTIC_KEYS = ("volume_removed", "area_delta")

ID_RE = re.compile(r"^[a-z0-9]+(?:-[a-z0-9]+)*$")
SEMVER_RE = re.compile(r"^\d+\.\d+\.\d+$")

# Locator tangents are directions; a case whose tangent isn't unit length to
# this precision was written carelessly and is rejected rather than fixed up.
TANGENT_NORM_TOL = 1e-9


class CaseError(ValueError):
    pass


def _check_keys(obj: dict, required: set, optional: set, where: str):
    if not isinstance(obj, dict):
        raise CaseError(f"{where}: expected an object")
    missing = required - obj.keys()
    extra = obj.keys() - required - optional
    if missing:
        raise CaseError(f"{where}: missing keys {sorted(missing)}")
    if extra:
        raise CaseError(f"{where}: unknown keys {sorted(extra)}")


def _num(x, where: str) -> float:
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x):
        raise CaseError(f"{where}: expected a finite number, got {x!r}")
    return float(x)


def _vec3(x, where: str) -> tuple[float, float, float]:
    if not isinstance(x, list) or len(x) != 3:
        raise CaseError(f"{where}: expected [x, y, z]")
    return tuple(_num(c, f"{where}[{i}]") for i, c in enumerate(x))  # type: ignore[return-value]


@dataclass(frozen=True)
class EdgeLocator:
    midpoint: tuple[float, float, float]
    tangent: tuple[float, float, float]

    @staticmethod
    def parse(obj: Any, where: str) -> "EdgeLocator":
        _check_keys(obj, {"midpoint", "tangent"}, set(), where)
        mid = _vec3(obj["midpoint"], f"{where}.midpoint")
        tan = _vec3(obj["tangent"], f"{where}.tangent")
        norm = math.sqrt(sum(c * c for c in tan))
        if abs(norm - 1.0) > TANGENT_NORM_TOL:
            raise CaseError(f"{where}.tangent: must be a unit vector (|t| = {norm!r})")
        return EdgeLocator(mid, tan)

    def to_json(self) -> dict:
        return {"midpoint": list(self.midpoint), "tangent": list(self.tangent)}


@dataclass(frozen=True)
class FilletOp:
    """One radius group. A case's ``ops`` are radius groups of a single
    simultaneous fillet operation, not a sequence (docs/judge-design.md
    D-05); every locator resolves on the base solid."""

    radius: float
    edges: tuple[EdgeLocator, ...]
    op: str = "fillet"

    @staticmethod
    def parse(obj: Any, where: str) -> "FilletOp":
        _check_keys(obj, {"op", "radius", "edges"}, set(), where)
        if obj["op"] != "fillet":
            raise CaseError(f"{where}.op: only 'fillet' is supported, got {obj['op']!r}")
        if isinstance(obj["radius"], dict):
            # Variable-radius laws are not in runner contract 1 yet; see
            # docs/judge-design.md (D-07). Refuse rather than guess semantics.
            raise CaseError(f"{where}.radius: radius laws are not supported in contract 1")
        r = _num(obj["radius"], f"{where}.radius")
        if not r > 0:
            raise CaseError(f"{where}.radius: must be > 0")
        if not isinstance(obj["edges"], list) or not obj["edges"]:
            raise CaseError(f"{where}.edges: expected a non-empty list")
        edges = tuple(EdgeLocator.parse(e, f"{where}.edges[{i}]") for i, e in enumerate(obj["edges"]))
        return FilletOp(radius=r, edges=edges)

    def to_json(self) -> dict:
        return {"op": self.op, "radius": self.radius, "edges": [e.to_json() for e in self.edges]}


@dataclass(frozen=True)
class Expect:
    outcome: str
    analytic: dict[str, float] | None = None
    genus: int | None = None  # None: same genus as the base solid
    solids: int = 1

    @staticmethod
    def parse(obj: Any, where: str) -> "Expect":
        _check_keys(obj, {"outcome", "analytic"}, {"genus", "solids"}, where)
        if obj["outcome"] not in OUTCOMES:
            raise CaseError(f"{where}.outcome: expected one of {OUTCOMES}")
        analytic = obj["analytic"]
        if analytic is not None:
            _check_keys(analytic, set(), set(ANALYTIC_KEYS), f"{where}.analytic")
            if not analytic:
                raise CaseError(f"{where}.analytic: use null instead of an empty object")
            analytic = {k: _num(v, f"{where}.analytic.{k}") for k, v in analytic.items()}
        genus = obj.get("genus")
        if genus is not None and (not isinstance(genus, int) or isinstance(genus, bool) or genus < 0):
            raise CaseError(f"{where}.genus: expected an integer >= 0")
        solids = obj.get("solids", 1)
        if not isinstance(solids, int) or isinstance(solids, bool) or solids < 1:
            raise CaseError(f"{where}.solids: expected an integer >= 1")
        return Expect(outcome=obj["outcome"], analytic=analytic, genus=genus, solids=solids)

    def to_json(self) -> dict:
        out: dict[str, Any] = {"outcome": self.outcome, "analytic": self.analytic}
        if self.genus is not None:
            out["genus"] = self.genus
        if self.solids != 1:
            out["solids"] = self.solids
        return out


@dataclass(frozen=True)
class Case:
    id: str
    case_class: str
    family: str
    params: dict
    ops: tuple[FilletOp, ...]
    expect: Expect
    provenance: str
    corpus_version: str
    seed: int | None = None
    timeout_s: float | None = None
    extra: dict = field(default_factory=dict)  # reserved; always empty today

    @staticmethod
    def parse(obj: Any) -> "Case":
        where = "case"
        _check_keys(
            obj,
            {"id", "class", "family", "params", "ops", "expect", "provenance", "corpus_version"},
            {"seed", "timeout_s"},
            where,
        )
        cid = obj["id"]
        if not isinstance(cid, str) or not ID_RE.match(cid):
            raise CaseError(f"case.id: expected a lowercase slug like 'vb-0042', got {cid!r}")
        if obj["class"] not in CASE_CLASSES:
            raise CaseError(f"case.class: expected one of {CASE_CLASSES}")
        if not isinstance(obj["family"], str) or not obj["family"]:
            raise CaseError("case.family: expected a non-empty string")
        if not isinstance(obj["params"], dict):
            raise CaseError("case.params: expected an object")
        if not isinstance(obj["ops"], list) or not obj["ops"]:
            raise CaseError("case.ops: expected a non-empty list")
        ops = tuple(FilletOp.parse(o, f"case.ops[{i}]") for i, o in enumerate(obj["ops"]))
        expect = Expect.parse(obj["expect"], "case.expect")
        if obj["provenance"] not in PROVENANCES:
            raise CaseError(f"case.provenance: expected one of {PROVENANCES}")
        cv = obj["corpus_version"]
        if not isinstance(cv, str) or not SEMVER_RE.match(cv):
            raise CaseError("case.corpus_version: expected semver 'MAJOR.MINOR.PATCH'")
        seed = obj.get("seed")
        if seed is not None and (not isinstance(seed, int) or isinstance(seed, bool)):
            raise CaseError("case.seed: expected an integer")
        timeout = obj.get("timeout_s")
        if timeout is not None:
            timeout = _num(timeout, "case.timeout_s")
            if not timeout > 0:
                raise CaseError("case.timeout_s: must be > 0")
        return Case(
            id=cid,
            case_class=obj["class"],
            family=obj["family"],
            params=obj["params"],
            ops=ops,
            expect=expect,
            provenance=obj["provenance"],
            corpus_version=cv,
            seed=seed,
            timeout_s=timeout,
        )

    def to_json(self) -> dict:
        out = {
            "id": self.id,
            "class": self.case_class,
            "family": self.family,
            "params": self.params,
            "ops": [o.to_json() for o in self.ops],
            "expect": self.expect.to_json(),
            "provenance": self.provenance,
            "corpus_version": self.corpus_version,
        }
        if self.seed is not None:
            out["seed"] = self.seed
        if self.timeout_s is not None:
            out["timeout_s"] = self.timeout_s
        return out

    @property
    def all_edges(self) -> list[tuple[float, EdgeLocator]]:
        return [(op.radius, e) for op in self.ops for e in op.edges]
