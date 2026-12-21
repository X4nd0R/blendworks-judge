"""Which cases count toward the score (docs/judge-design.md D-18).

Decided from the case and the base solid only, never from a result, so a
runner can't move a case in or out of scoring by what it produces.
Ineligible cases still run every check; their results are reported for
diagnostics and kept out of pass rates and regressions.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

from judge.cases.locator import locate_all

SCORED, DIAGNOSTIC = "scored", "diagnostic"


@dataclass(frozen=True)
class Eligibility:
    status: str  # SCORED | DIAGNOSTIC
    reason: str = ""

    @property
    def scored(self) -> bool:
        return self.status == SCORED


def scoring_eligibility(case, base, locator_tol: float) -> Eligibility:
    """D-18: requested edges of *different* radii that share a vertex of the
    base make a blend patch that isn't a rolling-ball surface. F1 can't
    check it and nothing else independent does until the SDF oracle (O1)
    lands, so such cases are diagnostic only. Follow-up: promote them once
    O1 can check the patch.
    """
    groups = case.all_edges
    if len({r for r, _ in groups}) < 2:
        return Eligibility(SCORED)
    located = locate_all(base, [loc for _, loc in groups], locator_tol)
    for (i, a), (j, b) in combinations(enumerate(located), 2):
        if groups[i][0] == groups[j][0]:
            continue
        ea, eb = base.edges[a.edge_index], base.edges[b.edge_index]
        if ({ea.v_first, ea.v_last} & {eb.v_first, eb.v_last}) - {-1}:
            return Eligibility(
                DIAGNOSTIC,
                f"requested edges {i} (r={groups[i][0]:g}) and {j} (r={groups[j][0]:g}) meet at a vertex: "
                "mixed-radius corner, unscored until O1 (D-18)",
            )
    return Eligibility(SCORED)
