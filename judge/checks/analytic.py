"""A1: volume change matches the closed form (docs/02_JUDGE_SPEC.md §3C).

``expect.analytic.volume_removed`` is written by the generator from
``judge/oracles/analytic.py``. It is *signed*: positive when the fillet
removes material (convex edges), negative when it adds material (concave
edges). Both volumes come from our own integrator (judge/geom/integrals.py),
never from the kernel.
"""

from __future__ import annotations

from judge.checks.base import ERROR, FAIL, NA, PASS, CheckResult, Context, check
from judge.geom.integrals import solid_volume


@check("A1")
def check_a1(ctx: Context) -> CheckResult:
    analytic = ctx.case.expect.analytic or {}
    if ctx.case.expect.outcome != "success":
        return CheckResult("A1", NA, message="expected outcome is not success")
    if "volume_removed" not in analytic:
        return CheckResult("A1", NA, message="no closed-form volume for this family")
    expected = float(analytic["volume_removed"])
    if expected == 0.0:
        return CheckResult("A1", ERROR, message="expected volume change is 0: the relative tolerance is undefined")
    base_vol = ctx.memo("base_volume", lambda: solid_volume(ctx.base))
    res_vol = solid_volume(ctx.result)
    delta = base_vol - res_vol
    rel = abs(delta - expected) / abs(expected)
    tol = ctx.tol.volume_rel_tol
    measured = {
        "base_volume": base_vol,
        "result_volume": res_vol,
        "volume_removed": delta,
        "expected": expected,
        "rel_error": rel,
        "tol": tol,
    }
    if rel > tol:
        return CheckResult("A1", FAIL, measured, f"volume removed {delta:.9g} vs expected {expected:.9g} (rel err {rel:.2e})")
    return CheckResult("A1", PASS, measured)
