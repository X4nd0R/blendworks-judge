"""Read and write OCCT BREP text files."""

from __future__ import annotations

from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepTools import BRepTools
from OCP.TopoDS import TopoDS_Shape


class BrepReadError(Exception):
    pass


def read_brep(path: str | Path) -> TopoDS_Shape:
    path = Path(path)
    if not path.is_file():
        raise BrepReadError(f"BREP file not found: {path}")
    shape = TopoDS_Shape()
    ok = BRepTools.Read_s(shape, str(path), BRep_Builder())
    if not ok or shape.IsNull():
        raise BrepReadError(f"could not read BREP: {path}")
    return shape


def write_brep(shape: TopoDS_Shape, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not BRepTools.Write_s(shape, str(path)):
        raise OSError(f"could not write BREP: {path}")
