"""Load the locked tolerance file. Strict: every key required, no extras."""

from __future__ import annotations

import hashlib
import tomllib
from dataclasses import dataclass, fields
from pathlib import Path

DEFAULT_PATH = Path(__file__).with_name("tolerances.toml")


@dataclass(frozen=True)
class Tolerances:
    locator_tol: float
    radius_tol: float
    angle_tol: float
    seam_tol: float
    meta_tol: float
    sdf_tol: float
    volume_rel_tol: float


def load_tolerances(path: str | Path = DEFAULT_PATH) -> Tolerances:
    path = Path(path)
    data = tomllib.loads(path.read_text())
    names = {f.name for f in fields(Tolerances)}
    missing = names - data.keys()
    extra = data.keys() - names
    if missing or extra:
        raise ValueError(f"tolerances.toml: missing={sorted(missing)} unexpected={sorted(extra)}")
    for k, v in data.items():
        if not isinstance(v, (int, float)) or isinstance(v, bool) or not v > 0:
            raise ValueError(f"tolerances.toml: {k} must be a positive number, got {v!r}")
    return Tolerances(**{k: float(v) for k, v in data.items()})


def tolerances_sha256(path: str | Path = DEFAULT_PATH) -> str:
    """What the server compares against TOLERANCES_SHA256."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
