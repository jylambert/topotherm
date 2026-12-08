"""
This module contains functions for the thermo-hydraulic precalculation of the
district heating network.
"""

from typing import Tuple

import numpy as np
from scipy import stats
from scipy.optimize import root

from topotherm.settings import Settings, Water

__all__ = [
    "calc_heat_loss",
    "calc_power_flow",
    "calculate_hydraulics_from_power",
    "diameter_and_velocity",
    "heat_loss_pipe",
    "mass_flow",
    "max_flow_velocity",
    "pipe_power",
    "regression_heat_losses",
    "regression_thermal_capacity",
    "thermal_resistance",
    "u_value",
]


def max_flow_velocity(
    diameter: float,
    roughness: float,
    max_spec_pressure_loss: float,
    water_parameters: Water,
    vel_init: float = 0.5,
) -> np.ndarray:
    """
    Calculate the maximal flow velocity in a pipe based on the maximal
    specific pressure loss (Darcy-Weisbach with Haaland friction factor).
    All inputs must be non-negative real numbers.

    Parameters
    ----------
    diameter : float
        Inner diameter of the pipe (m).
    roughness : float
        Roughness of the pipe (m).
    max_spec_pressure_loss : float
        Maximal specific pressure loss (Pa/m).
    water_parameters : Water
        Water properties (density, dynamic viscosity).
    vel_init : float, optional
        Initial guess for the velocity (m/s).

    Returns
    -------
    np.ndarray
        Maximal flow velocity (m/s) as an array of shape (1,); use ``.item()``
        for a float.

    Raises
    ------
    ValueError
        If the solver does not converge.
    """

    def vel_calculation(var):
        """Function to calculate the maximal flow velocity in the pipe"""
        vel = var
        # Calculate Reynolds number
        re: float = (
            water_parameters.density * vel.squeeze() * diameter
        ) / water_parameters.dynamic_viscosity
        # Calculate friction factor f (from Haaland equation for turbulent flow)
        f = (-1.8 * np.log10((roughness / (3.7 * diameter)) ** 1.11 + 6.9 / re)) ** -2
        # Determine max. Velocity according to pressure loss and diameter
        eq = vel - np.sqrt(
            (2 * max_spec_pressure_loss * diameter) / (f * water_parameters.density)
        )
        return eq

    sol = root(vel_calculation, vel_init, method="lm")
    if sol.success:
        vel_max = sol.x
    else:
        raise ValueError("Failed to calculate maximal flow velocity")

    return vel_max


def mass_flow(velocity: float, diameter: float, density_water: float) -> float:
    """
    Calculate the maximal mass flow in the pipe.

    Parameters
    ----------
    velocity : float
        Velocity in the pipe (m/s).
    diameter : float
        Diameter of the pipe (m).
    density_water : float
        Density of water (kg/m³).

    Returns
    -------
    float
        Maximal mass flow (kg/s).
    """
    mdot = density_water * velocity * (np.pi / 4) * diameter**2
    return mdot


def pipe_power(
    mass_flow: float,
    temperature_supply: float,
    temperature_return: float,
    cp_water: float,
) -> float:
    """
    Calculate the maximal heat flow in the pipe.

    Parameters
    ----------
    mass_flow : float
        Mass flow in the pipe (kg/s).
    temperature_supply : float
        Supply temperature (°C or K).
    temperature_return : float
        Return temperature (°C or K).
    cp_water : float
        Specific heat capacity of water (J/kg·K).

    Returns
    -------
    float
        Heat flow in the pipe (W).
    Examples
    --------
    >>> pipe_power(mass_flow=2.0,
    ...               temperature_supply=80,
    ...               temperature_return=60,
    ...               cp_water=4180)
    167200.0
    """
    p = mass_flow * cp_water * (temperature_supply - temperature_return)
    return p


def thermal_resistance(
    diameter: float, diameter_ratio: float, depth: float, settings: Settings
) -> float:
    """
    Calculate the linear heat transfer coefficient of a buried single pipe,
    neglecting the mutual influence of supply and return pipes.

    References
    ----------
    Handbook on Planning of District Heating Networks, ch. 7.1.2 (2020).

    Parameters
    ----------
    diameter : float
        Outer diameter of the steel pipe (m).
    diameter_ratio : float
        Jacket diameter divided by outer steel pipe diameter (-).
    depth : float
        Laying depth, from ground surface to pipe axis (m).
    settings : Settings
        Settings instance.

    Returns
    -------
    float
        Linear heat transfer coefficient of the pipe (W/(m·K)).
    """
    outer_diameter = diameter * diameter_ratio
    thermal_resistance_ground = (
        np.log(8 * depth / outer_diameter) / settings.ground.thermal_conductivity
    )
    thermal_resistance_insulation = (
        np.log(diameter_ratio) / settings.piping.thermal_conductivity
    )
    thermal_resistance_pipe = (2 * np.pi) / (
        thermal_resistance_insulation + thermal_resistance_ground
    )
    return thermal_resistance_pipe


def heat_loss_pipe(
    temperature_in: float, heat_transfer_coefficient: float, ground_temperature: float
) -> float:
    """
    Calculate the heat loss of a buried pipe per meter.

    Parameters
    ----------
    temperature_in : float
        Medium temperature in the pipe (°C or K).
    heat_transfer_coefficient : float
        Linear heat transfer coefficient of the pipe (W/(m·K)), see
        ``thermal_resistance``.
    ground_temperature : float
        Mean undisturbed ground temperature (°C or K).

    Returns
    -------
    float
        Heat loss of the pipe (W/m).
    """

    return heat_transfer_coefficient * (temperature_in - ground_temperature)


def calc_power_flow(
    settings: Settings,
) -> dict:
    """Calculate the maximal power flow through each pipe diameter for the
    allowable specific pressure loss, the supply/return temperature difference
    and the material properties of piping and water.

    Parameters
    ----------
    settings : Settings
        settings object detailing all necessary boundary conditions

    Returns
    -------
    dict
        Dictionary with:

        - ``velocity_max`` : np.ndarray
            Maximal flow velocity of each pipe (m/s).
        - ``mass_flow_max`` : np.ndarray
            Maximal mass flow of each pipe (kg/s).
        - ``power_flow_max`` : np.ndarray
            Maximal thermal power of each pipe (W).
    """
    r = {}  # results of the regression

    r["velocity_max"] = np.zeros(settings.piping.number_diameters)  # initialize array
    # iterate over all diameters
    for i, diam in enumerate(settings.piping.inner):
        r["velocity_max"][i] = max_flow_velocity(
            diam,
            settings.piping.roughness,
            settings.piping.max_pr_loss,
            settings.water,
        ).item()

    r["mass_flow_max"] = mass_flow(
        r["velocity_max"], np.array(settings.piping.inner), settings.water.density
    )

    r["power_flow_max"] = np.zeros([settings.piping.number_diameters])  # init

    r["power_flow_max"] = pipe_power(
        r["mass_flow_max"],
        settings.temperatures.supply,
        settings.temperatures.return_,
        settings.water.heat_capacity_cp,
    )
    return r


def regression_thermal_capacity(
    settings: Settings,
    thermal_capacity: np.ndarray,
    idx_min: int | None = None,
    idx_max: int | None = None,
) -> Tuple[float, float]:
    """
    Calculate the regression factors for the linearization of the pipe
    investment costs as a function of their maximal thermal capacity.

    The regression is restricted to the pipe diameters between ``idx_min`` and
    ``idx_max`` (both inclusive).

    Parameters
    ----------
    settings : Settings
        topotherm.settings.Settings object with the pipe costs.
    thermal_capacity : np.ndarray
        Maximal thermal power per pipe diameter (W), e.g. ``power_flow_max``
        from ``calc_power_flow``.
    idx_min : int, optional
        Index of the first (smallest) diameter included in the regression.
        Defaults to 0.
    idx_max : int, optional
        Index of the last (largest) diameter included in the regression
        (inclusive). Defaults to the last diameter.

    Returns
    -------
    tuple of float
        Slope ``a`` (€/(m·kW)) and intercept ``b`` (€/m).
    """

    n = len(thermal_capacity)
    idx_min = 0 if idx_min is None else idx_min
    idx_max = n - 1 if idx_max is None else idx_max

    if not (0 <= idx_min < idx_max < n):
        raise ValueError(
            f"Invalid regression range: need 0 <= idx_min < idx_max < {n}, "
            f"got idx_min={idx_min}, idx_max={idx_max}."
        )

    # restrict the regression to the selected set of diameters
    sel = slice(idx_min, idx_max + 1)
    power_kw = thermal_capacity[sel] / 1000
    cost = np.array(settings.piping.cost)[sel]

    regression = stats.linregress(power_kw, cost)

    a = np.round(regression.slope, 8)
    b = np.round(regression.intercept, 4)

    return a, b


def calc_heat_loss(settings: Settings) -> dict:
    """Calculate the heat losses of each pipe diameter at design conditions
    (supply temperature against ground temperature).

    Parameters
    ----------
    settings : Settings
        settings object detailing all necessary boundary conditions

    Returns
    -------
    dict
        Dictionary with:

        - ``ratio`` : np.ndarray
            Jacket diameter divided by outer steel pipe diameter (-).
        - ``thermal_resistance`` : np.ndarray
            Linear heat transfer coefficient of each pipe (W/(m·K)).
        - ``heat_loss`` : np.ndarray
            Heat loss of each pipe (W/m).
    """
    r = {}

    r["ratio"] = np.array(settings.piping.jacket) / np.array(settings.piping.outer)
    r["thermal_resistance"] = thermal_resistance(
        settings.piping.outer, r["ratio"], settings.piping.depth, settings
    )

    r["heat_loss"] = heat_loss_pipe(
        settings.temperatures.supply,
        r["thermal_resistance"],
        settings.ground.temperature,
    )
    return r


def regression_heat_losses(
    thermal_capacity: np.ndarray,
    heat_loss: np.ndarray,
    idx_min: int | None = None,
    idx_max: int | None = None,
) -> Tuple[float, float]:
    """
    Calculate the regression factors for the linearization of the heat losses
    of the pipes as a function of their maximal thermal capacity.

    The regression is restricted to the pipe diameters between ``idx_min`` and
    ``idx_max`` (both inclusive).

    Parameters
    ----------
    thermal_capacity : np.ndarray
        Maximal thermal power per pipe diameter (W), e.g. ``power_flow_max``
        from ``calc_power_flow``.
    heat_loss : np.ndarray
        Heat loss per pipe diameter at design conditions (W/m), e.g.
        ``heat_loss`` from ``calc_heat_loss``.
    idx_min : int, optional
        Index of the first (smallest) diameter included in the regression.
        Defaults to 0.
    idx_max : int, optional
        Index of the last (largest) diameter included in the regression
        (inclusive). Defaults to the last diameter.

    Returns
    -------
    tuple of float
        Slope ``a`` (kW/m per kW) and intercept ``b`` (kW/m).
    """

    n = len(thermal_capacity)
    idx_min = 0 if idx_min is None else idx_min
    idx_max = n - 1 if idx_max is None else idx_max

    if not (0 <= idx_min < idx_max < n):
        raise ValueError(
            f"Invalid regression range: need 0 <= idx_min < idx_max < {n}, "
            f"got idx_min={idx_min}, idx_max={idx_max}."
        )

    # restrict the regression to the selected set of diameters
    sel = slice(idx_min, idx_max + 1)
    power_kw = thermal_capacity[sel] / 1000

    regression = stats.linregress(power_kw, heat_loss[sel] / 1000)

    a = np.round(regression.slope, 10)
    b = np.round(regression.intercept, 6)

    return a, b


def diameter_and_velocity(
    v: Tuple[float, float], mass_lin: float, settings: Settings
) -> list[float]:
    """
    Residuals of the system of equations for the velocity and diameter of a
    pipe carrying a given mass flow at the maximal specific pressure loss.
    Used as the objective for ``scipy.optimize.root``.

    Parameters
    ----------
    v : tuple of float
        Current guess ``(velocity, diameter)`` in (m/s, m).
    mass_lin : float
        Mass flow of the pipe (kg/s).
    settings : Settings
        Settings object containing water and piping parameters.

    Returns
    -------
    list of float
        Residuals ``[eq1, eq2]``:

        - ``eq1`` : pressure-loss condition (Darcy-Weisbach with Haaland
          friction factor) (m/s).
        - ``eq2`` : mass-flow continuity (kg/s).
    """
    vel, d = v
    reynolds = (settings.water.density * vel * d) / settings.water.dynamic_viscosity
    # friction factor (Haaland)
    f = (
        -1.8
        * np.log10((settings.piping.roughness / (3.7 * d)) ** 1.11 + 6.9 / reynolds)
    ) ** -2
    # pressure-loss condition
    eq1 = vel - np.sqrt(
        (2 * settings.piping.max_pr_loss * d) / (f * settings.water.density)
    )
    # mass-flow continuity
    eq2 = mass_lin - settings.water.density * vel * (np.pi / 4) * d**2
    return [eq1, eq2]


def calculate_hydraulics_from_power(
    power: np.ndarray, settings: Settings
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Calculate mass flow, diameter, and velocity for each pipe given the
    installed thermal power and the supply/return temperatures from ``settings``.
    The diameter is the continuous one at which the maximal specific pressure
    loss is reached.

    Parameters
    ----------
    power : np.ndarray
        Installed thermal power for each pipe (kW).
    settings : Settings
        Settings object containing temperature setpoints and water properties.

    Returns
    -------
    tuple of np.ndarray
        Tuple containing:

        - ``mass_flow`` : np.ndarray
            Mass flow for each pipe (kg/s).
        - ``diameter`` : np.ndarray
            Inner pipe diameter (m); NaN where the solver did not converge
            (e.g. zero power).
        - ``velocity`` : np.ndarray
            Flow velocity (m/s); NaN where the solver did not converge.
    """

    delta_t = settings.temperatures.supply - settings.temperatures.return_

    # Compute mass flow rate for all pipes m = P / (cp * deltaT)
    m_dot = power * 1e3 / (settings.water.heat_capacity_cp * delta_t)

    # helper function for solving per pipe
    def solve_per_pipe(m):
        sol = root(
            lambda v: diameter_and_velocity(v, m, settings), (0.5, 0.02), method="lm"
        )
        return sol.x if sol.success else (np.nan, np.nan)

    # Vectorized solving
    results = np.array([solve_per_pipe(m) for m in m_dot])
    vel, d = results.T

    return m_dot, d, vel


def u_value(u_linear, diameter):
    """Convert a linear heat transfer coefficient to an area-related U-value.

    Parameters
    ----------
    u_linear : np.ndarray
        Linear heat transfer coefficient in W/(m·K), see ``thermal_resistance``.
    diameter : np.ndarray
        Diameter of the reference surface in m (e.g. inner diameter for a
        U-value referenced to the inner surface).

    Returns
    -------
    np.ndarray
        U-value in W/(m²·K), referenced to the surface of ``diameter``.
    """
    return u_linear / (np.pi * diameter)