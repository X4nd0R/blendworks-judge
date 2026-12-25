"""Family ``box_corner_3edge``: the three edges that meet at one corner of a
box, filleted together."""

from __future__ import annotations

from judge.brep.build import make_box
from judge.cases.schema import Case
from judge.oracles.analytic import box_corner_volume_removed

FAMILY = "box_corner_3edge"


def box_corner_case(case_id: str, dims, radii, *, corpus_version: str, corner=(1, 0, 1), seed: int | None = None):
    """Returns ``(case, base_shape)``.

    ``dims``: box size along x, y, z. ``radii``: one radius, or one per edge
    in the order x, y, z (the axis each edge runs along). ``corner``: 0 or 1
    per axis, which end of the box the corner is at.

    With three equal radii the volume removed has a closed form, and it is
    always written to ``expect.analytic`` so that A1 checks it (D-26). Every
    condition of the formula holds by construction: the corner and the far
    ends of its edges are square box corners, nothing else is filleted, and
    each edge is longer than r. With unequal radii there is no closed form
    and ``analytic`` is null.

    Radii at or above the smallest box dimension are refused. There a face
    is used up, and what the expected outcome should be is undecided (oracle
    review M4).
    """
    dims = tuple(float(d) for d in dims)
    radii = (float(radii),) * 3 if isinstance(radii, (int, float)) else tuple(float(r) for r in radii)
    if len(dims) != 3 or len(radii) != 3:
        raise ValueError("need three box dimensions and one or three radii")
    if len(corner) != 3 or any(c not in (0, 1) for c in corner):
        raise ValueError(f"corner must be three values, each 0 or 1, got {corner!r}")
    if not (min(radii) > 0 and max(radii) < min(dims)):
        raise ValueError(f"radii {radii} must be > 0 and below the smallest box dimension {min(dims)}")
    edges = []
    for axis in range(3):
        mid = [c * d for c, d in zip(corner, dims)]
        mid[axis] = dims[axis] / 2
        edges.append({"midpoint": mid, "tangent": [1.0 if i == axis else 0.0 for i in range(3)]})
    # One op per distinct radius (D-05: ops are radius groups of one fillet).
    groups = {r: [e for e, q in zip(edges, radii) if q == r] for r in dict.fromkeys(radii)}
    equal = len(groups) == 1
    obj = {
        "id": case_id,
        "class": "vertex_blend",
        "family": FAMILY,
        "params": {"box": list(dims), "corner": list(corner), **({"radius": radii[0]} if equal else {"radii": list(radii)})},
        "ops": [{"op": "fillet", "radius": r, "edges": es} for r, es in groups.items()],
        "expect": {
            "outcome": "success",
            "analytic": {"volume_removed": box_corner_volume_removed(radii[0], dims)} if equal else None,
        },
        "provenance": "generated",
        "corpus_version": corpus_version,
    }
    if seed is not None:
        obj["seed"] = seed
    return Case.parse(obj), make_box(dims)
