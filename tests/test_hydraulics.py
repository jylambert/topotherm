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


# precomputed once for the whole module
THERMAL_CAPACITY = hydraulic.calc_power_flow(settings)["power_flow_max"]
HEAT_LOSS = hydraulic.calc_heat_loss(settings)["heat_loss"]


def test_regression():
    """Test thermal capacity and thermal losses regression over all diameters"""
    a, b = hydraulic.regression_thermal_capacity(settings, THERMAL_CAPACITY)
    assert a == approx(0.01736, rel=0.01)
    assert b == approx(1154.0, rel=0.01)

    # heat loss regression, supply 90 °C against ground 10 °C
    a, b = hydraulic.regression_heat_losses(THERMAL_CAPACITY, HEAT_LOSS)
    assert a == approx(1.033e-07, rel=0.01)
    assert b == approx(0.01955, rel=0.01)


def test_regression_default_is_full_range():
    """Omitting idx_min/idx_max is the same as passing the full range"""
    n = len(THERMAL_CAPACITY)
    assert hydraulic.regression_thermal_capacity(
        settings, THERMAL_CAPACITY
    ) == hydraulic.regression_thermal_capacity(settings, THERMAL_CAPACITY, 0, n - 1)
    assert hydraulic.regression_heat_losses(
        THERMAL_CAPACITY, HEAT_LOSS
    ) == hydraulic.regression_heat_losses(THERMAL_CAPACITY, HEAT_LOSS, 0, n - 1)


def test_regression_subrange():
    """Regression on a subset of diameters matches a direct linregress"""
    n = len(THERMAL_CAPACITY)
    idx_min, idx_max = 1, n - 2
    sel = slice(idx_min, idx_max + 1)
    power_kw = THERMAL_CAPACITY[sel] / 1000

    # thermal capacity
    a, b = hydraulic.regression_thermal_capacity(
        settings, THERMAL_CAPACITY, idx_min, idx_max
    )
    expected = stats.linregress(power_kw, settings.piping.cost[sel])
    assert a == approx(expected.slope, abs=1e-8)
    assert b == approx(expected.intercept, abs=1e-4)

    # heat losses
    a, b = hydraulic.regression_heat_losses(
        THERMAL_CAPACITY, HEAT_LOSS, idx_min, idx_max
    )
    expected = stats.linregress(power_kw, HEAT_LOSS[sel] / 1000)
    assert a == approx(expected.slope, abs=1e-10)
    assert b == approx(expected.intercept, abs=1e-6)


def test_regression_invalid_range():
    """Invalid index ranges raise a ValueError"""
    n = len(THERMAL_CAPACITY)
    for idx_min, idx_max in [(-1, n - 1), (2, 2), (3, 1), (0, n)]:
        with pytest.raises(ValueError, match="Invalid regression range"):
            hydraulic.regression_thermal_capacity(
                settings, THERMAL_CAPACITY, idx_min, idx_max
            )
        with pytest.raises(ValueError, match="Invalid regression range"):
            hydraulic.regression_heat_losses(
                THERMAL_CAPACITY, HEAT_LOSS, idx_min, idx_max
            )


def test_heat_loss_pipe():
    """Heat loss is coefficient times temperature difference"""
    assert hydraulic.heat_loss_pipe(90, 0.2, 10) == approx(16.0)


def test_thermal_resistance_exact_solution():
    """Ground term matches the exact solution arcosh(2h/D) of a buried pipe"""
    outer = np.array(settings.piping.outer)
    jacket = np.array(settings.piping.jacket)
    depth = settings.piping.depth
    resistance = (
        np.log(jacket / outer) / settings.piping.thermal_conductivity
        + np.arccosh(2 * depth / jacket) / settings.ground.thermal_conductivity
    ) / (2 * np.pi)

    result = hydraulic.thermal_resistance(outer, jacket / outer, depth, settings)
    assert result == approx(1 / resistance, rel=1e-3)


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


def test_hydraulics_from_power_roundtrip():
    """Maximal power of each standard pipe maps back to its inner diameter"""
    power_flow = hydraulic.calc_power_flow(settings)
    m_dot, d, vel = hydraulic.calculate_hydraulics_from_power(
        THERMAL_CAPACITY / 1000,
        settings,  # W -> kW
    )
    assert m_dot == approx(power_flow["mass_flow_max"], rel=1e-6)
    assert d == approx(settings.piping.inner, rel=1e-3)
    assert vel == approx(power_flow["velocity_max"], rel=1e-3)
