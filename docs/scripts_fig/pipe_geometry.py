"""Regenerate ``pipe_geometry.png`` for the methodology page.

Schematic (not to scale) of the diameters, radii and laying depth used in
``topotherm.hydraulic.thermal_resistance``::

    pip install matplotlib
    python docs/img/pipe_geometry.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, Rectangle  # noqa: E402

INK, GRID = "#222222", "#8a8a8a"
SOIL, WATER, STEEL = "#efe6d8", "#cfe2f7", "#5f6b78"
INSULATION, JACKET = "#fbe3a1", "#2f2f2f"
R_I, R_O, R_M = 1.0, 1.25, 2.4  # schematic radii


def pipe(ax, x, y, scale=1.0):
    """Draw the concentric layers of a pre-insulated pipe."""
    for radius, color in [
        (R_M, JACKET),
        (R_M - 0.07, INSULATION),
        (R_O, STEEL),
        (R_I, WATER),
    ]:
        ax.add_patch(Circle((x, y), radius * scale, facecolor=color, lw=0, zorder=3))


def arrow(ax, start, end, style="<|-|>"):
    """Draw a dimension arrow."""
    ax.annotate(
        "",
        xy=end,
        xytext=start,
        arrowprops=dict(
            arrowstyle=style, color=INK, lw=1.2, shrinkA=0, shrinkB=0, mutation_scale=11
        ),
        zorder=6,
    )


fig, (left, right) = plt.subplots(
    1, 2, figsize=(10, 5.2), width_ratios=[1, 2.1], layout="constrained"
)

# (a) laying depth
left.add_patch(Rectangle((-2, -5), 4, 5, facecolor=SOIL, lw=0))
left.plot([-2, 2], [0, 0], color=INK, lw=2)
left.text(-1.9, 0.12, "Ground surface", va="bottom")
pipe(left, 0.5, -3.4, scale=0.36)
left.plot([-1.25, 0.5], [-3.4, -3.4], color=GRID, lw=1, ls="--", zorder=5)
left.plot(0.5, -3.4, "o", color=INK, ms=4, zorder=6)
arrow(left, (-1.05, 0), (-1.05, -3.4))
left.text(-0.93, -1.6, "$h$  laying depth\n(to pipe axis)\npiping.depth", va="center")
left.text(-1.9, -4.75, "Ground: $T_{ground}$, $k_g$", va="center")
left.set(xlim=(-2, 2), ylim=(-5, 0.6))
left.set_title("(a) Buried pipe", fontsize=11)

# (b) cross-section
pipe(right, 0, 0)
right.plot(0, 0, "o", color=INK, ms=4, zorder=6)
for y, radius, label in [
    (-3.0, R_I, "$d_i$  piping.diameters[].inner"),
    (-3.75, R_O, "$d_o$  piping.diameters[].outer"),
    (-4.5, R_M, r"$D = r \cdot d_o$  piping.diameters[].jacket"),
]:
    for side in (-radius, radius):
        right.plot([side, side], [0, y - 0.12], color=GRID, lw=0.8, ls=":", zorder=5)
    arrow(right, (-radius, y), (radius, y))
    right.text(R_M + 0.25, y, label, va="center")

# radii as used in the handbook: angles 60 and 120 degrees
for radius, dx, label, pos, align in [
    (R_O, 0.5, "$r_R = d_o / 2$", (2.65, 2.75), "left"),
    (R_M, -0.5, "$r_M = D / 2$", (-1.3, 2.55), "right"),
]:
    tip = (radius * dx, radius * 0.866)
    arrow(right, (0, 0), tip, style="-|>")
    if radius == R_O:
        right.plot([tip[0], 2.55], [tip[1], pos[1]], color=GRID, lw=0.9, zorder=5)
    right.text(*pos, label, ha=align, va="center")

for point, y, label in [
    ((0.55, -0.1), -0.1 - 1.6, "Water: $T_{supply}$"),
    ((1.12, -0.1), -0.1 - 0.7, "Steel pipe (resistance neglected)"),
    ((1.8, 0.2), 0.3, "Insulation: $k_{insul}$"),
    ((2.21, 0.9), 1.3, "Jacket pipe (resistance neglected)"),
]:
    right.plot([point[0], 2.9], [point[1], y], color=INK, lw=0.8, zorder=6)
    right.plot(*point, "o", color=INK, ms=3, zorder=6)
    right.text(3.0, y, label, va="center")
right.set(xlim=(-3.4, 7.6), ylim=(-4.9, 3.1))
right.set_title("(b) Pipe cross-section", fontsize=11)

for ax in (left, right):
    ax.set_aspect("equal")
    ax.axis("off")

fig.savefig(Path(__file__).with_name("pipe_geometry.png"), dpi=200, bbox_inches="tight")
