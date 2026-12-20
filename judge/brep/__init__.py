"""B-rep *reading* layer.

This is the only package in the Judge that imports OCP (stock OCCT bindings).
It exposes topology (which faces/edges/vertices exist and how they connect)
and evaluators (surface/curve points and derivatives). It never decides
whether a result is correct: all of that math lives in ``judge.geom`` and
``judge.checks``, in plain numpy.

The one deliberate exception is :func:`judge.brep.occ_validity.occt_analyzer_valid`
(check V1), which the spec defines as "BRepCheck_Analyzer says valid". It is
kept in its own module so it is easy to audit.

``tests/test_independence.py`` enforces that nothing outside this package
imports OCP.
"""

from judge.brep.model import BrepModel, EdgeView, FaceView, MalformedShapeError, load_model  # noqa: F401
from judge.brep.io import read_brep, write_brep  # noqa: F401
