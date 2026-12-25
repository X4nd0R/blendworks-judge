import math

import pytest
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus

from fixtures.builders import box, box_with_hole, filleted_box, rotation, transformed
from judge.brep import BrepModel
from judge.geom.integrals import solid_volume, surface_area

CASES = {
    "box": (box, 40 * 30 * 20),
    "cylinder": (lambda: BRepPrimAPI_MakeCylinder(4, 9).Shape(), math.pi * 16 * 9),
    "sphere": (lambda: BRepPrimAPI_MakeSphere(5).Shape(), 4 / 3 * math.pi * 125),
    "torus": (lambda: BRepPrimAPI_MakeTorus(10, 3).Shape(), 2 * math.pi**2 * 10 * 9),
    "cone": (lambda: BRepPrimAPI_MakeCone(5, 2, 7).Shape(), math.pi * 7 / 3 * (25 + 10 + 4)),
    "filleted_box": (lambda: filleted_box(4.0), 24000 - 16 * (1 - math.pi / 4) * 40),
    "box_with_hole": (box_with_hole, 24000 - math.pi * 16 * 20),
}


@pytest.mark.parametrize("rotated", [False, True])
@pytest.mark.parametrize("name", CASES)
def test_volume_matches_closed_form(name, rotated):
    build, exact = CASES[name]
    sh = build()
    if rotated:
        sh = transformed(sh, rotation())
    v = solid_volume(BrepModel(sh))
    assert abs(v - exact) <= 1e-12 * exact


def test_area_of_sphere_and_box():
    assert abs(surface_area(BrepModel(BRepPrimAPI_MakeSphere(5).Shape())) - 100 * math.pi) < 1e-11
    assert abs(surface_area(BrepModel(box())) - 2 * (1200 + 800 + 600)) < 1e-10


def test_reversed_solid_has_negative_volume():
    assert solid_volume(BrepModel(box().Reversed())) == pytest.approx(-24000, rel=1e-14)
