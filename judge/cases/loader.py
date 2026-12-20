"""Load a case directory: ``case.json`` + ``base.brep``."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from judge.cases.schema import Case, CaseError


@dataclass(frozen=True)
class LoadedCase:
    case: Case
    dir: Path
    base_path: Path
    hidden: bool  # lives under corpus/hidden: never echo its id/params/logs

    def load_base(self):
        from judge.brep import load_model

        return load_model(self.base_path)


def _is_hidden(path: Path) -> bool:
    parts = path.resolve().parts
    return any(a == "corpus" and b == "hidden" for a, b in zip(parts, parts[1:]))


def load_case(case_dir: str | Path) -> LoadedCase:
    case_dir = Path(case_dir)
    cj = case_dir / "case.json"
    if not cj.is_file():
        raise CaseError(f"{case_dir}: no case.json")
    try:
        raw = json.loads(cj.read_text())
    except json.JSONDecodeError as e:
        raise CaseError(f"{cj}: invalid JSON ({e})") from None
    case = Case.parse(raw)
    if case.id != case_dir.name:
        raise CaseError(f"{case_dir}: directory name must equal case id {case.id!r}")
    base = case_dir / "base.brep"
    if not base.is_file():
        raise CaseError(f"{case_dir}: no base.brep")
    return LoadedCase(case=case, dir=case_dir, base_path=base, hidden=_is_hidden(case_dir))


def iter_cases(root: str | Path):
    """Every case directory under root, sorted by id for determinism."""
    root = Path(root)
    for cj in sorted(root.rglob("case.json")):
        yield load_case(cj.parent)


def write_case(case: Case, case_dir: str | Path, base_shape=None) -> Path:
    case_dir = Path(case_dir)
    case_dir.mkdir(parents=True, exist_ok=True)
    (case_dir / "case.json").write_text(json.dumps(case.to_json(), indent=2, sort_keys=False) + "\n")
    if base_shape is not None:
        from judge.brep import write_brep

        write_brep(base_shape, case_dir / "base.brep")
    return case_dir
