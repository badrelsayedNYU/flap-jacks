"""Wind speed behind the 3 x 3 box-fan wall (Case 5, run C5-b-hi), from the side and at the rotor plane.

usage: python fan_wall_wind_speed.py
The full fields aren't exported to this repo, so both panels reuse the colour field of the published
figures in cfd/Case5_fan_wall/screenshots, with new axes and colour bars. Pixel positions are read off
the tick marks of those figures.
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import BoundaryNorm

HERE = Path(__file__).resolve().parent
AERO = HERE.parents[1]
SHOTS = AERO / "cfd/Case5_fan_wall/screenshots"
sys.path.insert(0, str(AERO / "plot_style"))
import house_style as hs

hs.use("web")
plt.rcParams.update({"axes.grid": False, "axes.linewidth": 0.8})


def panel(ax, name, x0, z0, ppm, box, levels):
    """Show the part of a published field inside box = (left, right, bottom, top), in metres."""
    im = plt.imread(SHOTS / name)[..., :3]
    c = [round(x0 + x * ppm) for x in box[:2]]
    r = [round(z0 - z * ppm) for z in box[2:]]
    ax.imshow(im[r[1]:r[0], c[0]:c[1]], extent=box, interpolation="lanczos", aspect="equal")
    cmap = plt.get_cmap("magma", len(levels) - 1)
    cb = fig.colorbar(ScalarMappable(BoundaryNorm(levels, cmap.N), cmap), ax=ax, ticks=[0, 1, 2, 3, 4], pad=0.02)
    cb.set_label("Axial wind speed, m/s")


fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.3), width_ratios=[1.62, 1], layout="compressed")
panel(a, "C5_U_midplane_C5-b-hi.png", 206.5, 1415.5, 460.1, (0.12, 4.0, 0.02, 2.1), np.arange(-0.6, 4.41, 0.2))
a.set(xlabel="Distance from the fans, m", ylabel="Height above the floor, m", xticks=[1, 2, 3, 4], yticks=[0.5, 1, 1.5, 2])
a.set_title("a) Side view", loc="left", fontweight="normal")
panel(b, "C5_U_rotorplane_C5-b-hi_1p5m.png", 1420.5, 965.0 + 0.9 * 489.8, 489.8, (-1.15, 1.15, 0.02, 2.1), np.arange(-0.15, 4.21, 0.15))
b.set(xlabel="Across the wall, m", xticks=[-1, 0, 1], yticks=[0.5, 1, 1.5, 2])
b.set_title("b) At the rotor plane, 1.5 m", loc="left", fontweight="normal")
hs.save(fig, HERE / "fan_wall_wind_speed.png", "web")
