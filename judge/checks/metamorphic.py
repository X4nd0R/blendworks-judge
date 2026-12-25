"""Metamorphic checks M1-M3 (docs/02_JUDGE_SPEC.md §3D).

The pipeline runs the runner on each variant made by ``make_variants`` (via
``materialize``) and hands the results to the checks in
``Context.variants``. Each check maps the variant's result back into the
original frame and compares it with the original result by a two-way
Hausdorff distance on sampled boundaries (judge/geom/hausdorff.py).

Variants are deterministic per case id, so a re-run sees the same
transforms; they are not derivable from anything the runner sees except the
variant inputs themselves.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from judge.cases.schema import Case
from judge.checks.base import ERROR, FAIL, NA, PASS, CheckResult, Context, check
from judge.geom.hausdorff import hausdorff

M_IDS = ("M1", "M2", "M3")

# A "random non-axis-aligned rotation": no matrix entry this close to +-1
# (so no axis maps near onto an axis), and a rotation angle at least this big.
ROT_MAX_ENTRY = 0.95
ROT_MIN_ANGLE = 0.3  # rad
# Scale factor range, staying away from powers of two (dyadic scales are
# exact in floating point and would hide scale-dependent bugs).
SCALE_RANGE = (0.5, 4.0)
SCALE_MIN_LOG2_DIST = 0.1


@dataclass(frozen=True)
class Variant:
    mid: str
    case: Case
    matrix: np.ndarray  # 4x4, original frame -> variant frame
    scale: float
    # M3: variant edge j (in case.all_edges order) is original edge permutation[j]
    permutation: tuple[int, ...] | None = None


@dataclass
class VariantRun:
    variant: Variant
    result: Any  # BrepModel of the variant's result, or None if the runner produced none


def _rng(case: Case, mid: str) -> np.random.Generator:
    h = hashlib.sha256(f"blendworks-judge/{mid}/{case.id}".encode()).digest()
    return np.random.default_rng(int.from_bytes(h[:8], "little"))


def random_rotation(rng: np.random.Generator) -> np.ndarray:
    while True:
        q = rng.normal(size=4)
        w, x, y, z = q / np.linalg.norm(q)
        R = np.array(
            [
                [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
                [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
                [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
            ]
        )
        angle = np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))
        if np.abs(R).max() <= ROT_MAX_ENTRY and angle >= ROT_MIN_ANGLE:
            return R


def scale_factor(rng: np.random.Generator) -> float:
    while True:
        k = float(rng.uniform(*SCALE_RANGE))
        l2 = np.log2(k)
        if abs(l2 - round(l2)) >= SCALE_MIN_LOG2_DIST:
            return k


def not_applicable(case: Case, mid: str) -> str | None:
    if mid == "M3" and len(case.all_edges) < 2:
        return "single edge: nothing to reorder"
    return None


def _variant_case(case: Case, mid: str, M: np.ndarray, k: float, order=None) -> Case:
    """``order``: None, or a list of (original op index, [edge indices]) giving
    the variant's op order and each op's edge order (M3)."""
    R = M[:3, :3] / k
    obj = case.to_json()
    obj["id"] = f"{case.id}-{mid.lower()}"
    ops = []
    for op in obj["ops"]:
        edges = []
        for e in op["edges"]:
            p = M[:3, :3] @ np.asarray(e["midpoint"], float) + M[:3, 3]
            t = R @ np.asarray(e["tangent"], float)
            edges.append({**e, "midpoint": [float(v) for v in p], "tangent": [float(v) for v in t / np.linalg.norm(t)]})
        ops.append({**op, "radius": op["radius"] * k, "edges": edges})
    if order is not None:
        ops = [{**ops[oi], "edges": [ops[oi]["edges"][i] for i in idx]} for oi, idx in order]
    obj["ops"] = ops
    an = obj["expect"].get("analytic")
    if an:
        scaled = {}
        for key, v in an.items():
            scaled[key] = v * (k**3 if key == "volume_removed" else k**2)
        obj["expect"] = {**obj["expect"], "analytic": scaled}
    return Case.parse(obj)


def make_variants(case: Case) -> dict[str, Variant]:
    """The applicable variants of a case, deterministic in ``case.id``."""
    out: dict[str, Variant] = {}
    R = random_rotation(_rng(case, "M1"))
    M = np.eye(4)
    M[:3, :3] = R
    out["M1"] = Variant("M1", _variant_case(case, "M1", M, 1.0, None), M, 1.0)
    k = scale_factor(_rng(case, "M2"))
    M = np.eye(4)
    M[:3, :3] *= k
    out["M2"] = Variant("M2", _variant_case(case, "M2", M, k, None), M, k)
    if not_applicable(case, "M3") is None:
        # D-05: ops are radius groups of one operation, so "shuffle the edge
        # list" shuffles the groups and the edges within each group.
        rng = _rng(case, "M3")
        sizes = [len(op.edges) for op in case.ops]
        starts = np.concatenate([[0], np.cumsum(sizes)[:-1]])
        n = sum(sizes)
        perm = tuple(range(n))
        while perm == tuple(range(n)):
            order = [(int(oi), [int(i) for i in rng.permutation(sizes[oi])]) for oi in rng.permutation(len(sizes))]
            perm = tuple(int(starts[oi] + i) for oi, idx in order for i in idx)
        out["M3"] = Variant("M3", _variant_case(case, "M3", np.eye(4), 1.0, order), np.eye(4), 1.0, perm)
    return out


def materialize(variant: Variant, base_shape, out_dir: str | Path) -> Path:
    """Write the variant's case.json and transformed base.brep for the runner."""
    from judge.brep.transform import transform_shape
    from judge.cases.loader import write_case

    return write_case(variant.case, out_dir, transform_shape(base_shape, variant.matrix))


def _m_check(mid: str, ctx: Context) -> CheckResult:
    why = not_applicable(ctx.case, mid)
    if why:
        return CheckResult(mid, NA, message=why)
    variants = getattr(ctx, "variants", None) or {}
    run = variants.get(mid)
    if run is None:
        return CheckResult(mid, ERROR, message="variant was not run")
    expected = make_variants(ctx.case)[mid]
    if not np.array_equal(run.variant.matrix, expected.matrix) or run.variant.permutation != expected.permutation:
        return CheckResult(mid, ERROR, message="variant run doesn't match the case's variant")
    orig, var = ctx.result, run.result
    if orig is None and var is None:
        return CheckResult(mid, PASS, {"outcome": "no result in either run"})
    if (orig is None) != (var is None):
        which = "variant" if var is None else "original"
        return CheckResult(mid, FAIL, {"outcome": f"only the {which} run failed"}, "outcome differs between original and variant")
    h = hausdorff(orig, var, np.linalg.inv(expected.matrix))
    # Measured in the original frame; for M2 a disagreement of e in the
    # variant frame shows up as e / k here, so judge it in the larger frame.
    h_eff = h["hausdorff"] * max(1.0, expected.scale)
    tol = ctx.tol.meta_tol
    measured = {**h, "scale": expected.scale, "hausdorff_judged": h_eff, "tol": tol}
    if expected.permutation is not None:
        measured["permutation"] = list(expected.permutation)
    if h_eff > tol:
        return CheckResult(mid, FAIL, measured, f"variant differs from original by {h_eff:.3g} > meta_tol")
    return CheckResult(mid, PASS, measured)


@check("M1")
def check_m1(ctx: Context) -> CheckResult:
    return _m_check("M1", ctx)


@check("M2")
def check_m2(ctx: Context) -> CheckResult:
    return _m_check("M2", ctx)


@check("M3")
def check_m3(ctx: Context) -> CheckResult:
    return _m_check("M3", ctx)
