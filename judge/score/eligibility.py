"""Which cases count toward the score (docs/judge-design.md D-18).

Decided from the case and the base solid only, never from a result, so a
runner can't move a case in or out of scoring by what it produces. This is
the ONLY place where "this case contains a patch we can't verify yet" is
allowed to matter: the checks themselves have no leniency. Ineligible cases
still run every check; their results are reported for diagnostics and kept
out of pass rates and regressions.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

from judge.cases.locator import locate_all
from judge.checks.fillet_analysis import analyse_edge

SCORED, DIAGNOSTIC = "scored", "diagnostic"


@dataclass(frozen=True)
class Eligibility:
    status: str  # SCORED | DIAGNOSTIC
    reason: str = ""

    @property
    def scored(self) -> bool:
        return self.status == SCORED


def scoring_eligibility(case, base, locator_tol: float) -> Eligibility:
    """D-18: where two requested edges of different *kind* share a vertex of
    the base, the blend patch at that vertex isn't a constant-radius blend of
    either edge. No check can verify it until the SDF oracle (O1) lands, so
    such cases are diagnostic only.

    An edge's kind is ``(radius, convexity)``. Convexity counts: a convex and
    a concave edge of the same radius meeting at a vertex need the same kind
    of transition patch as two radii do. Both are read from the case and the
    base (``analyse_edge``), never from a result.

    Raises ``LocatorError`` / ``AnalysisError`` if the case can't be analysed
    on its base. That is a case error; the scorer must not treat it as
    ``scored``.
    """
    groups = case.all_edges
    if len(groups) < 2:
        return Eligibility(SCORED)
    located = locate_all(base, [loc for _, loc in groups], locator_tol)
    kinds = [(r, analyse_edge(base, le, r, i).convexity) for i, (le, (r, _)) in enumerate(zip(located, groups))]
    if len(set(kinds)) < 2:
        return Eligibility(SCORED)
    for (i, a), (j, b) in combinations(enumerate(located), 2):
        if kinds[i] == kinds[j]:
            continue
        ea, eb = base.edges[a.edge_index], base.edges[b.edge_index]
        if ({ea.v_first, ea.v_last} & {eb.v_first, eb.v_last}) - {-1}:
            return Eligibility(
                DIAGNOSTIC,
                f"requested edges {i} ({_kind(kinds[i])}) and {j} ({_kind(kinds[j])}) meet at a vertex: "
                "mixed-kind corner, unscored until O1 (D-18)",
            )
    return Eligibility(SCORED)


def _kind(k) -> str:
    return f"r={k[0]:g}, {'convex' if k[1] > 0 else 'concave'}"
