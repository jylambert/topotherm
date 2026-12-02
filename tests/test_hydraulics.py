"""Test the hydraulic precalculation module."""

import pytest
from pytest import approx
from scipy import stats
import numpy as np

from topotherm import hydraulic
from topotherm.settings import Ground, Settings, Temperatures

# fresh instances: mutating the shared default ones would leak into other tests
settings = Settings(
    ground=Ground(temperature=10),
    temperatures=Temperatures(supply=90, return_=55),
)


@pytest.fixture(scope="module")
def thermal_capacity():
    """Maximal power flow per pipe diameter (W)."""
    return hydraulic.calc_power_flow(settings)["power_flow_max"]


@pytest.fixture(scope="module")
def heat_loss():
    """Heat loss per pipe diameter at design conditions (W/m)."""
    return hydraulic.calc_heat_loss(settings)["heat_loss"]


def test_regression(thermal_capacity, heat_loss):
    """Test thermal capacity and thermal losses regression over all diameters"""
    a, b = hydraulic.regression_thermal_capacity(settings, thermal_capacity)
    assert a == approx(0.01736, rel=0.01)
    assert b == approx(1154.0, rel=0.01)

    # heat loss regression, supply 90 °C against ground 10 °C
    a, b = hydraulic.regression_heat_losses(thermal_capacity, heat_loss)
    assert a == approx(9.753e-08, rel=0.01)
    assert b == approx(0.01908, rel=0.01)


def test_regression_default_is_full_range(thermal_capacity, heat_loss):
    """Omitting idx_min/idx_max is the same as passing the full range"""
    n = len(thermal_capacity)
    assert hydraulic.regression_thermal_capacity(
        settings, thermal_capacity
    ) == hydraulic.regression_thermal_capacity(settings, thermal_capacity, 0, n - 1)
    assert hydraulic.regression_heat_losses(
        thermal_capacity, heat_loss
    ) == hydraulic.regression_heat_losses(thermal_capacity, heat_loss, 0, n - 1)


def test_regression_subrange(thermal_capacity, heat_loss):
    """Regression on a subset of diameters matches a direct linregress"""
    n = len(thermal_capacity)
    idx_min, idx_max = 1, n - 2
    sel = slice(idx_min, idx_max + 1)
    power_kw = thermal_capacity[sel] / 1000

    # thermal capacity
    a, b = hydraulic.regression_thermal_capacity(
        settings, thermal_capacity, idx_min, idx_max
    )
    expected = stats.linregress(power_kw, settings.piping.cost[sel])
    assert a == approx(expected.slope, abs=1e-8)
    assert b == approx(expected.intercept, abs=1e-4)

    # heat losses
    a, b = hydraulic.regression_heat_losses(
        thermal_capacity, heat_loss, idx_min, idx_max
    )
    expected = stats.linregress(power_kw, heat_loss[sel] / 1000)
    assert a == approx(expected.slope, abs=1e-10)
    assert b == approx(expected.intercept, abs=1e-6)


def test_regression_invalid_range(thermal_capacity, heat_loss):
    """Invalid index ranges raise a ValueError"""
    n = len(thermal_capacity)
    for idx_min, idx_max in [(-1, n - 1), (2, 2), (3, 1), (0, n)]:
        with pytest.raises(ValueError, match="Invalid regression range"):
            hydraulic.regression_thermal_capacity(
                settings, thermal_capacity, idx_min, idx_max
            )
        with pytest.raises(ValueError, match="Invalid regression range"):
            hydraulic.regression_heat_losses(
                thermal_capacity, heat_loss, idx_min, idx_max
            )


def test_heat_loss_pipe():
    """Heat loss is coefficient times temperature difference"""
    assert hydraulic.heat_loss_pipe(90, 0.2, 10) == approx(16.0)


def test_u_value():
    """Linear coefficient divided by reference circumference"""
    assert hydraulic.u_value(np.pi * 0.1, 0.1) == approx(1.0)


def test_max_flow_velocity():
    """DN100 at 250 Pa/m"""
    v = hydraulic.max_flow_velocity(
        0.1071,
        settings.piping.roughness,
        settings.piping.max_pr_loss,
        settings.water,
    ).item()
    assert v == approx(1.967, rel=0.01)


def test_hydraulics_from_power_roundtrip(thermal_capacity):
    """Maximal power of each standard pipe maps back to its inner diameter"""
    power_flow = hydraulic.calc_power_flow(settings)
    m_dot, d, vel = hydraulic.calculate_hydraulics_from_power(
        thermal_capacity / 1000, settings  # W -> kW
    )
    assert m_dot == approx(power_flow["mass_flow_max"], rel=1e-6)
    assert d == approx(settings.piping.inner, rel=1e-3)
    assert vel == approx(power_flow["velocity_max"], rel=1e-3)
