"""Flap authority (steady CFD, BEM, first assumption) and flap step response (moving-flap CFD).

usage: python flap_authority_and_step.py
Reads the CSVs in this repository and writes flap_authority_and_step.png next to this script.
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
AERO = HERE.parents[1]
sys.path.insert(0, str(AERO / "plot_style"))
import house_style as hs

hs.use("web")
plt.rcParams.update({"axes.grid": False, "axes.linewidth": 0.8})
BLUE, RED = "#2166AC", "#B2182B"
fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.5), layout="constrained")

# a) steady flap gain, about r = 0.060 m for the CFD and the rotor axis for BEM
rm = pd.read_csv(AERO / "cfd/Case1_steady_rotor/data/C1_root_moments.csv").set_index("run").M_oop_Nm
cfd = np.array([rm["C1-3"], rm["C1-1"], rm["C1-2"]]) - rm["C1-1"]
assert round((cfd[2] - cfd[0]) / 20, 4) == 0.0354
bem = pd.read_csv(AERO / "bem/results/bem_flap_sweep.csv")
bem = bem[bem.iloc[:, 0].str.startswith("E D7")].sort_values("flap_deg")
dbem = bem.M_oop_Nm - bem.M_oop_Nm[bem.flap_deg == 0].iloc[0]
a.axhline(0, color="#BBBBBB", lw=0.8, zorder=0)
a.plot([-10, 0, 10], cfd, "o-", color=BLUE, lw=1.4, ms=5, label="CFD, 0.035 N·m/deg")
a.plot(bem.flap_deg, dbem, "--", color=RED, lw=1.4, label="BEM, 0.021 N·m/deg")
a.plot([-10, 10], [-0.115, 0.115], ":", color="black", lw=1.4, label="First assumed, 0.0115 N·m/deg")
a.legend(loc="upper left", frameon=False)
a.set(xlim=(-11, 11), ylim=(-0.45, 0.62), xticks=[-10, -5, 0, 5, 10], xlabel="Flap angle, deg", ylabel="Change in root moment, N·m")
a.set_title("a) Flap authority", loc="left", fontweight="normal")

# b) 0 to 10 degree flap step
D = AERO / "cfd/Case2_moving_flap/data"
ts = pd.read_csv(D / "C2_timeseries_C2-1.csv")
s = pd.read_csv(D / "C2_step_metrics.csv").iloc[0]
i0 = int(np.flatnonzero(ts.delta_deg.values > 0)[0]) - 1
t = 1e3 * (ts.t_s - ts.t_s[i0]).values
y = (ts.M_oop_Nm - s.baseline_M_oop_Nm).values
level = 0.9 * s.final_dM_Nm
k = np.flatnonzero((t > 0) & (y >= level))[0]
t90 = np.interp(level, y[k - 1:k + 1], t[k - 1:k + 1])
assert abs(t90 - s.t90_ms) < 0.05
b.plot(t, y, color=BLUE, lw=1.4)
b.plot([t90], [level], "s", color=RED, mfc="white", mew=1.4, ms=6, zorder=5)
b.annotate(f"90% of settled change at {t90:.1f} ms\n(one rotor revolution: 113 ms)", (t90, level), (10, 0.17), va="center",
           arrowprops=dict(arrowstyle="-", lw=0.8, shrinkA=2, shrinkB=4))
b.set(xlim=(-5, 60), ylim=(-0.03, 0.47), xlabel="Time from flap step, ms", ylabel="Change in root moment, N·m")
b.set_title("b) Response to a 0 to 10° flap step", loc="left", fontweight="normal")
hs.save(fig, HERE / "flap_authority_and_step.png", "web")
