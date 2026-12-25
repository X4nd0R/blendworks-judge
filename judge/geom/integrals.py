"""Exact surface integrals over trimmed faces, and solid volume.

Volume by the divergence theorem with the field x/3:

    V = 1/3 * sum_faces  sigma_f * integral_D  S . (S_u x S_v)  du dv

where D is the face's trimmed parameter domain and sigma_f = -1 for faces
REVERSED in their shell (outward normal = sigma * S_u x S_v).

A double integral over a trimmed domain becomes a boundary integral by
Green's theorem:

    integral_D f du dv  =  loop_integral_{dD}  F(u, v) dv,
    F(u, v) = integral_{u0}^{u} f(s, v) ds

with dD traversed with the domain on the left, which is how OCCT orients a
FORWARD face's pcurves. Both integrals use composite Gauss-Legendre, so no
tessellation is involved: for analytic faces the result is exact to ~1e-12
relative. Only pcurve and surface *evaluation* comes from OCCT.
"""

from __future__ import annotations

import numpy as np

from judge.geom.quadrature import composite_nodes, composite_nodes_batch

# Quadrature resolution. Integrands on analytic faces are trig polynomials of
# low degree; 8x12 nodes per boundary curve and 6x12 per inner line integrate
# them to round-off. tests/test_volume.py checks this against closed forms.
T_PIECES, T_ORDER = 8, 12
U_PIECES, U_ORDER = 6, 12


def _flux_integrand(P, Su, Sv):
    return np.einsum("ij,ij->i", P, np.cross(Su, Sv))


def _area_integrand(P, Su, Sv):
    return np.linalg.norm(np.cross(Su, Sv), axis=1)


def face_integral(face, integrand) -> float:
    """integral over the trimmed UV domain of integrand(P, Su, Sv) du dv."""
    u0 = face.uv_bounds[0]
    total = 0.0
    for bc in face.boundary:
        t, w = composite_nodes(bc.t0, bc.t1, T_PIECES, T_ORDER)
        uv, duv = bc.eval_uv(t)
        if not np.any(duv[:, 1]):
            continue  # dv = 0 along this curve: no contribution
        s, ws = composite_nodes_batch(np.full(len(t), u0), uv[:, 0], U_PIECES, U_ORDER)
        vv = np.repeat(uv[:, 1], s.shape[1])
        P, Su, Sv = face.surface.eval(s.ravel(), vv)
        F = (integrand(P, Su, Sv).reshape(s.shape) * ws).sum(axis=1)
        contrib = float((F * duv[:, 1] * w).sum())
        total += -contrib if bc.reversed else contrib
    return total


def face_area(face) -> float:
    return face_integral(face, _area_integrand)


def solid_volume(model, face_ids=None) -> float:
    ids = range(len(model.faces)) if face_ids is None else face_ids
    return sum(model.faces[i].sign * face_integral(model.faces[i], _flux_integrand) for i in ids) / 3.0


def surface_area(model) -> float:
    return sum(face_area(f) for f in model.faces)
