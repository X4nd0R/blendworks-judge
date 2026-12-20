import pytest

from judge.tolerances import load_tolerances, tolerances_sha256

SPEC = dict(
    locator_tol=1e-4, radius_tol=1e-5, angle_tol=1e-4, seam_tol=1e-5,
    meta_tol=1e-5, sdf_tol=1e-4, volume_rel_tol=1e-6,
)


def test_values_match_spec_section_6():
    t = load_tolerances()
    assert {k: getattr(t, k) for k in SPEC} == SPEC


def test_sha256_is_stable_hex():
    h = tolerances_sha256()
    assert len(h) == 64 and int(h, 16) >= 0


@pytest.mark.parametrize(
    "text",
    [
        "\n".join(f"{k} = {v}" for k, v in SPEC.items() if k != "seam_tol"),  # missing
        "\n".join(f"{k} = {v}" for k, v in SPEC.items()) + "\nextra_tol = 1.0",  # extra
        "\n".join(f"{k} = {v if k != 'radius_tol' else -1}" for k, v in SPEC.items()),  # negative
    ],
)
def test_strict(tmp_path, text):
    p = tmp_path / "t.toml"
    p.write_text(text)
    with pytest.raises(ValueError):
        load_tolerances(p)
