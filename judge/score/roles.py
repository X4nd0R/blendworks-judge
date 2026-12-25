"""Which checks count toward a case's verdict.

Every check in ``judge.checks.SPEC_IDS`` runs on every case and is reported.
A *diagnostic* check is reported but does not decide pass/fail; a *scored*
check does. The table lives here, in code under review, so it cannot be
changed by a case file or by anything a runner produces.

F1 (true rolling-ball envelope) is diagnostic since docs/judge-design.md
D-32: the scored radius check is F6 (constant-radius tangent blend), which
accepts the rolling ball and the edge-normal construction alike. F1's
verdict still tells the reader which of the two a kernel builds.

Not to be confused with ``judge.score.eligibility``, which says whether a
whole *case* is scored or diagnostic.
"""

from __future__ import annotations

from judge.checks import SPEC_IDS

SCORED_ROLE, DIAGNOSTIC_ROLE = "scored", "diagnostic"

DIAGNOSTIC_CHECKS = frozenset({"F1"})
SCORED_CHECKS = tuple(c for c in SPEC_IDS if c not in DIAGNOSTIC_CHECKS)

assert DIAGNOSTIC_CHECKS <= set(SPEC_IDS)


def role(check_id: str) -> str:
    if check_id not in SPEC_IDS:
        raise KeyError(f"unknown check {check_id!r}")
    return DIAGNOSTIC_ROLE if check_id in DIAGNOSTIC_CHECKS else SCORED_ROLE


def case_passes(results) -> bool:
    """True iff every scored check passed or was not applicable.

    ``results`` maps check id -> CheckResult. Every scored check must be
    present: a caller that ran only some of them gets an error, not a pass.
    Diagnostic checks are ignored here whether they passed, failed or are
    missing.
    """
    missing = [c for c in SCORED_CHECKS if c not in results]
    if missing:
        raise ValueError(f"scored checks not run: {missing}")
    return all(results[c].ok for c in SCORED_CHECKS)
