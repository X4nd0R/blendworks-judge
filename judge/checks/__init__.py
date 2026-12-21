"""Checks V1–V4, F1–F5, A1, M1–M3 (docs/02_JUDGE_SPEC.md §3), plus V5
(vertex coincidence; added after the oracle review, not yet in the spec:
docs/judge-design.md D-31).

``all_checks()`` imports every check module and returns the registry, so a
scorer can't silently run a subset.
"""

SPEC_IDS = ("V1", "V2", "V3", "V4", "V5", "F1", "F2", "F3", "F4", "F5", "A1", "M1", "M2", "M3")


def all_checks():
    from judge.checks import analytic, fillet, metamorphic, validity  # noqa: F401
    from judge.checks.base import CHECKS

    return {k: CHECKS[k] for k in SPEC_IDS}
