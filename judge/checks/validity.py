"""A. Validity checks V1-V4 (docs/02_JUDGE_SPEC.md §3A)."""

from __future__ import annotations

from collections import Counter

from judge.brep.occ_validity import occt_analyzer_valid
from judge.checks.base import ERROR, FAIL, PASS, CheckResult, Context, check
from judge.geom.integrals import solid_volume


@check("V1")
def check_v1(ctx: Context) -> CheckResult:
    ok = occt_analyzer_valid(ctx.result.shape)
    return CheckResult("V1", PASS if ok else FAIL, {"brepcheck_valid": ok}, "" if ok else "BRepCheck_Analyzer: invalid")


def edge_use_defects(model) -> dict[str, int]:
    """Count edges violating 'closed, consistently oriented 2-manifold':
    every non-degenerate edge used exactly twice, once in each direction.
    A seam edge counts its two uses in the same face."""
    free = nonmanifold = misoriented = 0
    for e in model.edges:
        if e.degenerated:
            continue
        uses = model.edge_uses[e.index]
        if len(uses) < 2:
            free += 1
        elif len(uses) > 2:
            nonmanifold += 1
        elif Counter(o for _, o in uses) != Counter({"F": 1, "R": 1}):
            misoriented += 1
    return {"free_edges": free, "nonmanifold_edges": nonmanifold, "misoriented_edges": misoriented}


@check("V2")
def check_v2(ctx: Context) -> CheckResult:
    if not ctx.result.faces:
        return CheckResult("V2", FAIL, {"faces": 0}, "no faces")
    d = edge_use_defects(ctx.result)
    bad = sum(d.values())
    return CheckResult("V2", PASS if bad == 0 else FAIL, d, "" if bad == 0 else f"{bad} edges not shared by exactly 2 faces with opposite orientation")


def shell_genera(model) -> list[float]:
    """Genus per shell from Euler-Poincare for B-reps:

        V - E + F - (L - F) = 2 (1 - g)    per closed shell

    with L the number of loops (wires). Degenerated edges (sphere poles) are
    not edges of the cell complex and are excluded from E; their vertices
    are real and stay in V. Returns a float so non-integers show up as
    failures rather than being rounded away.
    """
    out = []
    for sh in model.shells:
        V = len(sh["vertices"])
        E = sum(1 for e in sh["edges"] if not model.edges[e].degenerated)
        F = len(sh["faces"])
        L = sh["loops"]
        out.append((2 - (V - E + 2 * F - L)) / 2.0)
    return out


def total_genus(model):
    gs = shell_genera(model)
    if any(g < 0 or g != int(g) for g in gs):
        return None, gs
    return int(sum(gs)), gs


@check("V3")
def check_v3(ctx: Context) -> CheckResult:
    g, per_shell = total_genus(ctx.result)
    if ctx.case.expect.genus is not None:
        expected, source = ctx.case.expect.genus, "case"
    else:
        expected, base_shells = total_genus(ctx.base)
        source = "base"
        if expected is None:
            return CheckResult("V3", ERROR, {"base_shell_genera": base_shells}, "base solid has non-integer genus")
    m = {"genus": g, "shell_genera": per_shell, "expected": expected, "expected_from": source}
    if g is None:
        return CheckResult("V3", FAIL, m, "Euler characteristic is not that of closed orientable shells")
    return CheckResult("V3", PASS if g == expected else FAIL, m, "" if g == expected else f"genus {g} != expected {expected}")


@check("V4")
def check_v4(ctx: Context) -> CheckResult:
    n = len(ctx.result.solids)
    want = ctx.case.expect.solids
    vol = solid_volume(ctx.result)
    base_vol = ctx.memo("base_volume", lambda: solid_volume(ctx.base))
    floor = ctx.tol.volume_rel_tol * abs(base_vol)
    m = {"solids": n, "expected_solids": want, "volume": vol, "base_volume": base_vol, "min_volume": floor}
    if n != want:
        return CheckResult("V4", FAIL, m, f"{n} solids, expected {want}")
    if not vol > floor:
        return CheckResult("V4", FAIL, m, f"volume {vol:.6g} not positive (floor {floor:.3g})")
    return CheckResult("V4", PASS, m)
