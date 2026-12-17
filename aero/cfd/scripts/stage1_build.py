r"""Stage 1: build the clean blade variants, export named-surface STL (R3 hub frame, mm) and the checkpoint 1
figures (render with flap 0 / +10 / -10, section at mid-flap, flap sign mapping).

Run: .venv\Scripts\python.exe scripts\stage1_build.py [--twist-sense 1|-1]
"""
import argparse
import json
import os
import sys

import numpy as np
import matplotlib
import matplotlib.colors
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from pathlib import Path  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blade_geometry as bg  # noqa: E402

OUT = r"C:\FlapJacks_CFD\geometry\blade"
FIG = r"C:\FlapJacks_CFD\results\course\Stage1_geometry\figures"
NOTE = "Clean CFD blade from station table + SD7062 on the R3 pitch axis; sealed hinge (course track)"


def write_stl(b, path, scale=1000.0):
    with open(path, "w") as f:
        for z in np.unique(b["zones"]):
            f.write("solid %s\n" % z)
            for t in b["tris"][b["zones"] == z]:
                p = b["nodes"][t] * scale
                n = np.cross(p[1] - p[0], p[2] - p[0]); n /= (np.linalg.norm(n) + 1e-30)
                f.write(" facet normal %e %e %e\n  outer loop\n" % tuple(n))
                for q in p:
                    f.write("   vertex %.6f %.6f %.6f\n" % tuple(q))
                f.write("  endloop\n endfacet\n")
            f.write("endsolid %s\n" % z)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--twist-sense", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True); os.makedirs(FIG, exist_ok=True)
    variants = {"d0": dict(delta_deg=0), "dp10": dict(delta_deg=10), "dm10": dict(delta_deg=-10),
                "p1p5": dict(pitch_deg=1.5), "p2": dict(pitch_deg=2), "p4": dict(pitch_deg=4)}
    rep = {}
    blades = {}
    for k, kw in variants.items():
        b = bg.build_blade(twist_sense=a.twist_sense, **kw)
        blades[k] = b
        rep[k] = bg.blade_report(b)
        write_stl(b, os.path.join(OUT, "blade_%s_ts%+d.stl" % (k, a.twist_sense)))
    json.dump(rep, open(os.path.join(OUT, "blade_report_ts%+d.json" % a.twist_sense), "w"), indent=1)
    print(json.dumps(rep, indent=1))

    # render: planform (top view, looking along -Z) + perspective of the outer span seen from the trailing edge
    colors = {"blade_main": "0.75", "flap": "#E69F00", "cove": "#D55E00", "flap_ends": "#D55E00",
              "tip": "0.5", "root": "0.5"}
    fig, (ax0, ax) = plt.subplots(2, 1, figsize=hs.fs(12, 6.75), gridspec_kw=dict(height_ratios=[1, 1.2]))
    b = blades["d0"]
    for z in ("blade_main", "flap", "cove", "flap_ends", "tip", "root"):
        T = b["tris"][b["zones"] == z]
        ax0.tripcolor(b["nodes"][:, 1] * 1000, b["nodes"][:, 0] * 1000, T, facecolors=np.ones(len(T)),
                      cmap=matplotlib.colors.ListedColormap([colors[z]]), edgecolors="none")
    ax0.axhline(0, color="k", lw=0.8, ls="--"); ax0.text(140, -3, "pitch axis (x = 0)", fontsize="medium")
    ax0.set_ylabel("x, mm (LE at -x)", fontsize="medium")
    ax0.set_title("Planform (top view): flap orange, sealed hinge cove / flap ends red")
    ax0.set_aspect("equal"); ax0.invert_yaxis(); ax0.set_xlim(120, 640)
    for k, col, lab in (("dm10", "#0072B2", "flap -10 deg"), ("d0", "k", "flap 0"), ("dp10", "#D55E00", "flap +10 deg")):
        b = blades[k]
        ys, zs = [], []
        for i, sec in enumerate(b["secs"]):
            q = sec[np.argmax((sec - (bg.R3["P0"] + b["s"][i] * b["e_s"])) @ b["e_x"])]
            ys.append(q[1] * 1000); zs.append(q[2] * 1000)
        ax.plot(ys, zs, color=col, lw=1.8, label=lab)
    ax.axvspan(459, 573, color="#E69F00", alpha=0.12, label="flap span (R3)")
    ax.set_xlim(120, 640); ax.grid(alpha=0.3)
    ax.set_xlabel("y (span), mm", fontsize="medium"); ax.set_ylabel("TE height z (shaft axis), mm", fontsize="medium")
    ax.set_title("Trailing-edge height vs span: +10 deg (aero) moves the TE toward -Z (pressure side, upwind)")
    ax.legend(fontsize="medium", ncol=4, loc="upper right")
    fig.suptitle("Clean CFD blade (station table + SD7062 on the R3 pitch axis), twist sense %+d  |  geometry, not CFD" % a.twist_sense)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "S1_blade_render_flaps.png"), dpi=300)
    plt.close(fig)    # section at mid-flap
    s_mid = 0.516
    fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
    for k, col in (("dm10", "#0072B2"), ("d0", "k"), ("dp10", "#D55E00")):
        b = blades[k]
        i = np.argmin(abs(b["s"] - s_mid))
        P = b["secs"][i] - (bg.R3["P0"] + b["s"][i] * b["e_s"])
        X, N = P @ b["e_x"], P @ b["e_n"]
        ax.plot(np.append(X, X[0]) * 1000, np.append(N, N[0]) * 1000, color=col,
                label="flap %+d deg (aero)" % {"dm10": -10, "d0": 0, "dp10": 10}[k])
    ax.plot(0, 0, "k+", ms=12, label="pitch axis")
    ax.set_aspect("equal"); ax.grid(alpha=0.3)
    ax.set_xlabel("x in rotor plane, mm (R3 hub frame; LE at -x leads, rotation about +Z)", fontsize="large")
    ax.set_ylabel("n along shaft axis, mm", fontsize="large")
    ax.set_title("Section at r = %.0f mm (mid-flap), twist sense %+d" % (s_mid * 1000, a.twist_sense))
    ax.legend(fontsize="medium")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "S1_section_midflap_flaps.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()


