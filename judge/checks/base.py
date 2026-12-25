"""Shared check plumbing: result type, context, registry, runner."""

from __future__ import annotations

import traceback
from dataclasses import dataclass, field
from typing import Any, Callable

from judge.cases.schema import Case
from judge.tolerances import Tolerances

PASS, FAIL, ERROR, NA = "pass", "fail", "error", "n/a"


@dataclass
class CheckResult:
    """``status`` is pass | fail | error | n/a.

    ``n/a`` means the check doesn't apply to this case (e.g. A1 when the
    family has no closed form). It is decided from the *case*, never from
    the result, so a bad result can't make a check go away. ``error`` means
    the Judge couldn't evaluate; scoring treats it as not-pass.
    """

    id: str
    status: str
    measured: dict[str, Any] = field(default_factory=dict)
    message: str = ""

    @property
    def ok(self) -> bool:
        return self.status in (PASS, NA)


@dataclass
class Context:
    case: Case
    base: Any  # BrepModel of base.brep
    result: Any  # BrepModel of result.brep (None only for M-checks: the runner produced no result)
    tol: Tolerances
    cache: dict = field(default_factory=dict)
    variants: dict = field(default_factory=dict)  # M-check id -> metamorphic.VariantRun

    def memo(self, key: str, fn: Callable[[], Any]):
        if key not in self.cache:
            self.cache[key] = fn()
        return self.cache[key]


CHECKS: dict[str, Callable[[Context], CheckResult]] = {}


def check(check_id: str):
    def deco(fn):
        CHECKS[check_id] = fn
        fn.check_id = check_id
        return fn

    return deco


def run_check(check_id: str, ctx: Context) -> CheckResult:
    try:
        res = CHECKS[check_id](ctx)
    except Exception as e:  # a crash in the Judge is never a pass
        return CheckResult(check_id, ERROR, message=f"{type(e).__name__}: {e}", measured={"trace": traceback.format_exc(limit=3)})
    assert res.id == check_id and res.status in (PASS, FAIL, ERROR, NA), res
    return res


def run_checks(ctx: Context, ids=None) -> list[CheckResult]:
    return [run_check(i, ctx) for i in (ids or list(CHECKS))]
