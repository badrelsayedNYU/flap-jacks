r"""Review R6 follow-up (8 Dec 2026): post-process C5-d, the 4x4 fan wall (run on 8 Dec).

Run: case5_run.py --mesh case5\mesh\c5_4x4.msh --plan 4x4 --q4 0.8166792663194737 (1730 CFM per fan = C5-b-hi operating
point, the 3x3 high-velocity fan; the 4x4 operating point on the fan curve was NOT re-solved, so this is the same flow per
fan as C5-b-hi, not a fan-curve match). 824,500 cells, k-omega SST, 300 iterations.
Reads case5\runs\C5-d\{planes.csv, run.json} and, for comparison, C5-b-hi (3x3, same flow per fan).
Statistics use post_case5.plane_stats (disc r < 0.63 m about the rotor hub at z = 0.90 m): disc-mean u, max / std
deviation, TI, core diameter (+-10 %). The 4x4 wall centre is at z = 1.15 m (fan grid), so the disc stats are also given
about z = 1.15 m (sensitivity: rotor raised to the wall centre).
Outputs: results\review\R6_rig\data\R6_C5-d_summary.csv; figure R6_C5-d_rotor_plane.png
"""
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from pathlib import Path  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
import post_case5 as P  # noqa: E402

C5 = r"C:\FlapJacks_CFD\case5\runs"
OUT = r"C:\FlapJacks_CFD\results\review\R6_rig"


def main():
    rows, st_keep = [], {}
    for rid, xs in (("C5-d", (1.6, 2.1)), ("C5-b-hi", (1.6, 2.1))):
        info = json.load(open(os.path.join(C5, rid, "run.json")))
        df = P.read_csv(os.path.join(C5, rid, "planes.csv"))
        for zh in (0.90, 1.15):
            P.ZH = zh
            for x0, lab in zip(xs, ("1.5 m", "2.0 m")):
                st = P.plane_stats(df, x0)
                st_keep[(rid, zh, lab)] = st
                rows.append(dict(run=rid, fans="4x4" if rid == "C5-d" else "3x3", flow_per_fan_CFM=info["q_cfm"],
                                 disc_centre_z_m=zh, plane=lab, U_mean_m_s=st["U"], uniformity_max_pct=st["uni_max_pct"],
                                 uniformity_std_pct=st["uni_std_pct"], TI_pct=st["TI_pct"], core_diameter_m=st["core_d"],
                                 fan_dp_static_Pa=info["fan_exit_static_Pa"], iterations=info["iters"],
                                 wall_time_min=info["wall_s"] / 60, source="CFD"))
    P.ZH = 0.90
    S = pd.DataFrame(rows); S.to_csv(os.path.join(OUT, "data", "R6_C5-d_summary.csv"), index=False)
    pd.set_option("display.width", 250); print(S.drop(columns=["source"]).round(3).to_string())

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(12, 5.2))
    for a_, rid in zip(ax, ("C5-b-hi", "C5-d")):
        st = st_keep[(rid, 0.90, "1.5 m")]
        tc = a_.tricontourf(st["y"], st["z"], st["u"], levels=np.linspace(0, 4.5, 19), cmap="magma")
        a_.add_patch(plt.Circle((0, 0.90), 0.63, fill=False, color="w", lw=1.5))
        a_.set_aspect("equal"); a_.set_xlim(-1.4, 1.4); a_.set_ylim(0, 2.3)
        a_.set_xlabel("y, m"); a_.set_ylabel("z, m")
        a_.set_title("%s (%s), 1.5 m:\ndisc mean %.2f m/s, core %.2f m" % (rid, "3×3" if rid == "C5-b-hi" else "4×4", st["U"], st["core_d"]),
                     fontsize="medium")
    fig.colorbar(tc, ax=ax, label="u, m/s", shrink=0.85)
    fig.suptitle("R6 / C5-d: rotor-plane axial velocity, 3×3 vs 4×4 fan wall at 1730 CFM per fan (white = rotor disc, hub 0.90 m)",
                 fontsize="medium")
    fig.text(0.01, 0.01, "CFD (k-ω SST RANS), coarse mesh, Ansys Student licence; same flow per fan in both (not a fan-curve match "
             "for 4×4)", fontsize="x-small", style="italic")
    fig.savefig(os.path.join(OUT, "figures", "R6_C5-d_rotor_plane.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
