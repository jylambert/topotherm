"""Regenerate ``regression.png`` for the methodology page.

Uses the default ``topotherm.settings.Settings``. Rerun after changing the
default pipe catalogue, temperatures or hydraulic functions::

    pip install matplotlib
    python docs/img/regression.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from topotherm.hydraulic import (  # noqa: E402
    calc_heat_loss,
    calc_power_flow,
    regression_heat_losses,
    regression_thermal_capacity,
)
from topotherm.settings import Settings  # noqa: E402

settings = Settings()
power = calc_power_flow(settings)["power_flow_max"]  # W
heat_loss = calc_heat_loss(settings)["heat_loss"]  # W/m
cost = np.array(settings.piping.cost)  # €/m

# regression results are per kW; convert to per MW (and kW/m to W/m)
loss_a, loss_b = regression_heat_losses(power, heat_loss)
cost_a, cost_b = regression_thermal_capacity(settings, power)
panels = [
    ("Heat losses in W/m", heat_loss, loss_a * 1e6, loss_b * 1e3, "{:.2f}", "{:.1f}"),
    ("Investment costs in €/m", cost, cost_a * 1e3, cost_b, "{:.1f}", "{:.0f}"),
]

power_mw = power / 1e6
x = np.array([0, power_mw.max() * 1.04])
fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), layout="constrained")
for ax, (label, y, a, b, fmt_a, fmt_b) in zip(axes, panels):
    ax.plot(x, a * x + b, color="#6b6b6b", lw=2, label="Linear regression")
    ax.scatter(
        power_mw,
        y,
        s=42,
        color="#2a78d6",
        edgecolor="white",
        linewidth=1,
        zorder=3,
        label="Nominal diameters",
    )
    ax.set_title(f"y = {fmt_a.format(a)} x + {fmt_b.format(b)}", fontsize=10)
    ax.set_xlabel("Thermal capacity in MW")
    ax.set_ylabel(label)
    ax.set_xlim(-2, x[1])
    ax.set_ylim(0, max(y.max(), a * x[1] + b) * 1.08)
    ax.grid(color="#e6e6e6", lw=0.8)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="lower right", frameon=False)

fig.savefig(Path(__file__).with_name("regression.png"), dpi=200)
