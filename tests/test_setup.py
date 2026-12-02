"""test_setup.py tests the correct setup of topotherm."""

from pytest import approx


def test_import():
    import topotherm
    assert topotherm


def test_functionality():
    from topotherm.models.calc import annuity

    assert annuity(rate=0.01, lifetime=10) == approx(0.1055820766, rel=1e-2)
