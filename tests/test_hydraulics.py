"""Test the hydraulic precalculation module."""

import pytest
from pytest import approx
from scipy import stats

from topotherm import hydraulic
from topotherm.settings import Settings, Temperatures

# fresh Temperatures instance: mutating the default one would leak into other tests
settings = Settings(temperatures=Temperatures(ambient=-20, supply=90, return_=55))


def test_regression(thermal_capacity, heat_loss):
    """Test thermal capacity and thermal losses regression over all diameters"""
    a, b = hydraulic.regression_thermal_capacity(settings, thermal_capacity)
    assert a == approx(0.01736, rel=0.01)
    assert b == approx(1154.0, rel=0.01)

    # heat loss regression
    a, b = hydraulic.regression_heat_losses(thermal_capacity, heat_loss)
    assert a == approx(1.341e-07, rel=0.01)
    assert b == approx(0.02624, rel=0.01)