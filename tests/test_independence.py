"""Only judge/brep may import OCP. Checks must rest on our own math."""

import ast
from pathlib import Path

JUDGE = Path(__file__).resolve().parents[1] / "judge"


def _imports(path: Path):
    tree = ast.parse(path.read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            yield from (a.name for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            yield node.module


def test_no_ocp_outside_brep():
    offenders = []
    for py in JUDGE.rglob("*.py"):
        if (JUDGE / "brep") in py.parents:
            continue
        for mod in _imports(py):
            if mod == "OCP" or mod.startswith("OCP.") or mod.startswith("cadquery"):
                offenders.append(f"{py.relative_to(JUDGE.parent)}: {mod}")
    assert not offenders, offenders
