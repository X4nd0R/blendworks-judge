"""Scoring roles: F1 is reported but does not decide a case (D-32)."""

import pytest

from judge.checks import SPEC_IDS
from judge.checks.base import ERROR, FAIL, NA, PASS, CheckResult
from judge.score.roles import DIAGNOSTIC_CHECKS, SCORED_CHECKS, case_passes, role


def _results(**overrides):
    return {c: CheckResult(c, overrides.get(c, PASS)) for c in SPEC_IDS}


def test_f1_is_the_only_diagnostic_check_and_still_runs():
    assert DIAGNOSTIC_CHECKS == {"F1"}
    assert "F1" in SPEC_IDS  # still in the registry: it runs on every case
    assert role("F1") == "diagnostic"
    assert [c for c in SPEC_IDS if role(c) == "scored"] == list(SCORED_CHECKS)
    assert "F6" in SCORED_CHECKS and len(SCORED_CHECKS) == len(SPEC_IDS) - 1


def test_f1_failure_does_not_fail_the_case():
    assert case_passes(_results())
    assert case_passes(_results(F1=FAIL))
    assert case_passes(_results(F1=ERROR))


@pytest.mark.parametrize("cid", SCORED_CHECKS)
@pytest.mark.parametrize("status", [FAIL, ERROR])
def test_any_scored_check_failing_or_erroring_fails_the_case(cid, status):
    assert not case_passes(_results(**{cid: status}))


def test_not_applicable_counts_as_ok():
    assert case_passes(_results(A1=NA, M3=NA))


def test_a_missing_scored_check_is_an_error_not_a_pass():
    res = _results()
    del res["F6"]
    with pytest.raises(ValueError, match="F6"):
        case_passes(res)
    res = _results()
    del res["F1"]  # diagnostic: its absence can't change the verdict
    assert case_passes(res)


def test_unknown_check_has_no_role():
    with pytest.raises(KeyError):
        role("F9")
