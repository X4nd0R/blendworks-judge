"""Apply a similarity transform to a shape (metamorphic variant inputs).

This *makes inputs* for the runner. Comparisons happen in numpy on sample
points (judge/geom/hausdorff.py), never by asking OCCT whether two shapes
match.
"""

from __future__ import annotations

import numpy as np
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.gp import gp_Trsf


def transform_shape(shape, M: np.ndarray):
    """``M`` is a 3x4 or 4x4 matrix of the form [k R | t] with R a rotation
    and k > 0. Returns a transformed deep copy."""
    M = np.asarray(M, dtype=float)
    A = M[:3, :3]
    k = np.cbrt(np.linalg.det(A))
    if not k > 0 or not np.allclose(A.T @ A, k * k * np.eye(3), atol=1e-12 * max(1.0, k * k)):
        raise ValueError("not a proper similarity transform")
    tr = gp_Trsf()
    tr.SetValues(*M[0, :4], *M[1, :4], *M[2, :4])
    return BRepBuilderAPI_Transform(shape, tr, True).Shape()
