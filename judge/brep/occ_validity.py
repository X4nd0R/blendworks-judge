"""V1: OCCT's own validity analyzer.

The spec defines V1 as "BRepCheck_Analyzer reports the solid valid". This is
the one place where the Judge asks OCCT for a verdict, on purpose: it catches
representation faults (curve-on-surface deviation beyond tolerance, bad
wires, self-intersecting pcurves) that are OCCT-specific. V2-V4 back it with
independent checks.
"""

from __future__ import annotations

from OCP.BRepCheck import BRepCheck_Analyzer


def occt_analyzer_valid(shape) -> bool:
    return bool(BRepCheck_Analyzer(shape).IsValid())
