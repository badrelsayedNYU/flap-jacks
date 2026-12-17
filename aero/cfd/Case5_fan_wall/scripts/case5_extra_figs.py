r"""Case 5 extra deliverables: C5_model_BC.png (labelled domain sketch), C5_mesh.png (mesh lines on the vertical
mid-plane and on the fan plane, cell count in the title), Case5_inflow\README.md.
Rebuilds the grid lines exactly as scripts\case5_make_mesh.py does (3 x 3 wall)."""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from pathlib import Path  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
from matplotlib.patches import Circle, Rectangle  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import case5_make_mesh as cm  # noqa: E402
from fluent_hexmesh import join, stretch, uniform  # noqa: E402

OUT = r"C:\FlapJacks_CFD\results\course\Case5_fan_wall"
INF = r"C:\FlapJacks_CFD\results\course\Case5_inflow"
NOTE = "coarse mesh, Ansys Student licence; room, fan curve, straightener and screen are assumed defaults"


def grid(ngrid=3, h=0.035):
    g = cm.geometry(ngrid)
    ymax, zmax, xmax = g["y1"] + 1.75, g["z1"] + 1.6, cm.X_PLANES[1] + 4.4
    ycore, zcore, xcore = g["y1"] + 0.25, g["z1"] + 0.25, cm.X_PLANES[1] + 0.5
    x = join(uniform(0.0, cm.L_STR, 0.02), uniform(cm.L_STR, xcore, h), stretch(xcore, xmax, h, 1.15))
    yh = join(uniform(0.0, ycore, h), stretch(ycore, ymax, h, 1.18))
    y = np.concatenate([-yh[::-1], yh[1:]])
    z = join(stretch(0.0, 0.03, 0.01, 1.2), uniform(0.03, zcore, h), stretch(zcore, zmax, h, 1.18))
    return g, x, y, z


def foot(fig, extra=""):
    fig.text(0.01, 0.01, "CFD model, " + NOTE + extra, fontsize="small", color="0.35")


def main():
    g, x, y, z = grid()
    meta = json.load(open(r"C:\FlapJacks_CFD\case5\mesh\c5_3x3_meta.json"))
    ncell = meta["summary"]["cells"]
    os.makedirs(os.path.join(OUT, "screenshots"), exist_ok=True)

    # --- mesh figure
    fig, ax = plt.subplots(1, 2, figsize=(14, 6.2), gridspec_kw=dict(width_ratios=[1.5, 1]))
    a = ax[0]
    for xx in x:
        a.plot([xx, xx], [z[0], z[-1]], color="0.3", lw=0.25)
    for zz in z:
        a.plot([x[0], x[-1]], [zz, zz], color="0.3", lw=0.25)
    a.add_patch(Rectangle((0, g["z0"]), cm.L_STR, g["H"], color="#E69F00", alpha=0.5, label="straightener + screen (porous)"))
    for xp in cm.X_PLANES:
        a.axvline(xp, color="#D55E00", lw=1.2)
    a.set_xlabel("x from fan exit, m"); a.set_ylabel("z above floor, m"); a.set_aspect("equal")
    a.set_title("Vertical mid-plane y = 0 (rotor planes red)"); a.legend(loc="upper right", fontsize="small")
    b = ax[1]
    sel_y = y[(y > -1.4) & (y < 1.4)]; sel_z = z[z < 2.2]
    for yy in sel_y:
        b.plot([yy, yy], [sel_z[0], sel_z[-1]], color="0.3", lw=0.3)
    for zz in sel_z:
        b.plot([sel_y[0], sel_y[-1]], [zz, zz], color="0.3", lw=0.3)
    for (cy, cz) in g["centres"]:
        b.add_patch(Circle((cy, cz), cm.R_TIP, fill=False, color="#0072B2", lw=1.5))
        b.add_patch(Circle((cy, cz), cm.R_HUB, color="0.2"))
    b.add_patch(Rectangle((g["y0"], g["z0"]), g["W"], g["H"], fill=False, color="k", lw=1.2))
    b.set_xlim(-1.4, 1.4); b.set_ylim(0, 2.2); b.set_aspect("equal")
    b.set_xlabel("y, m"); b.set_ylabel("z above floor, m")
    b.set_title("Fan plane x = 0 (fan annuli blue, hubs dark)")
    fig.suptitle("Case 5 mesh: structured hex, %s cells (cap 1,048,576)" % format(ncell, ","))
    foot(fig); fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(os.path.join(OUT, "screenshots", "C5_mesh.png"), dpi=300); plt.close(fig)

    # --- boundary-condition sketch
    fig, ax = plt.subplots(1, 2, figsize=(14, 6.2), gridspec_kw=dict(width_ratios=[1.6, 1]))
    a = ax[0]
    X1, Z1 = x[-1], z[-1]
    a.add_patch(Rectangle((0, 0), X1, Z1, fill=False, lw=1.5))
    a.add_patch(Rectangle((0, g["z0"]), cm.L_STR, g["H"], color="#E69F00", alpha=0.6))
    a.plot([0, 0], [g["z0"], g["z1"]], color="#0072B2", lw=4)
    a.plot([0, 0], [0, g["z0"]], color="#009E73", lw=3); a.plot([0, 0], [g["z1"], Z1], color="#009E73", lw=3)
    for xp, lab in zip(cm.X_PLANES, ("rotor plane 1.5 m", "rotor plane 2.0 m")):
        a.plot([xp, xp], [cm.Z_HUB - 0.63, cm.Z_HUB + 0.63], color="#D55E00", lw=2.5)
        a.text(xp + 0.05, cm.Z_HUB - 0.68, lab, color="#D55E00", fontsize="small", rotation=90, va="bottom")
    a.text(0.2, g["z1"] + 0.75, "fan wall: 9 velocity inlets\n(+ hub walls), straightener +\nscreen porous zone (orange)", fontsize="small", color="#0072B2")
    a.text(-0.15, Z1 * 0.85, "behind-wall\nopening\n(pressure inlet)", fontsize="small", color="#009E73", ha="right")
    a.text(X1 / 2, -0.25, "floor: no-slip wall", ha="center", fontsize="medium")
    a.text(X1 / 2, Z1 + 0.08, "top: opening (pressure outlet)", ha="center", fontsize="medium")
    a.text(X1 + 0.08, Z1 / 2, "outlet\n(pressure\noutlet)", fontsize="medium", va="center")
    a.set_xlim(-1.0, X1 + 1.0); a.set_ylim(-0.5, Z1 + 0.4); a.set_aspect("equal")
    a.set_xlabel("x, m"); a.set_ylabel("z, m"); a.set_title("Side view (sides are openings, pressure outlet)")
    b = ax[1]
    for (cy, cz) in g["centres"]:
        b.add_patch(Circle((cy, cz), cm.R_TIP, color="#0072B2", alpha=0.5))
        b.add_patch(Circle((cy, cz), cm.R_HUB, color="0.2"))
    b.add_patch(Rectangle((g["y0"], g["z0"]), g["W"], g["H"], fill=False, color="k", lw=1.5))
    b.add_patch(Circle((0, cm.Z_HUB), 0.63, fill=False, color="#D55E00", lw=2, ls="--"))
    b.text(0, g["z1"] + 0.06, "wall %.3f x %.3f m, hub height %.2f m" % (g["W"], g["H"], cm.Z_HUB), ha="center", fontsize="small")
    b.text(0, g["z0"] - 0.15, "red dashed: 1.26 m rotor disc", ha="center", color="#D55E00", fontsize="small")
    b.set_xlim(-1.3, 1.3); b.set_ylim(-0.1, 2.0); b.set_aspect("equal"); b.set_xlabel("y, m"); b.set_ylabel("z, m")
    b.set_title("Front view of the fan wall (3 x 3)")
    fig.suptitle("Case 5 model and boundary conditions")
    foot(fig); fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(os.path.join(OUT, "screenshots", "C5_model_BC.png"), dpi=300); plt.close(fig)

    # --- inflow README
    ti = open(os.path.join(INF, "TI_at_rotor_plane.txt")).read().strip() if os.path.exists(os.path.join(INF, "TI_at_rotor_plane.txt")) else "see TI_at_rotor_plane.txt"
    open(os.path.join(INF, "README.md"), "w", encoding="utf-8").write(
        "# Case 5 inflow for Case 1 run 9\n\n"
        "- `inflow_profile.csv`: z_m (height above the floor), u_m_s (axial), k_m2_s2, omega_1_s on the vertical line "
        "through the disc centre at the 1.5 m rotor plane (y = 0). Units SI. Source: CFD, Case 5, run C5-c-5p00 "
        "(flow per fan set so the disc mean is 5.0 m/s at 1.5 m).\n"
        "- `TI_at_rotor_plane.txt`: the single TI value for Case 1 run 9.\n\n"
        "Frame: x along the jet from the fan exit; z up from the floor; the rotor hub is at z = 0.90 m.\n\n"
        "Defaults used (all assumed, see `..\\Case5_fan_wall\\data\\C5_assumptions.csv`): room (floor + open sides/top), "
        "fan curve (linear, shut-off bracket), straightener K 0.5 and screen K 1.0 as one porous zone, fan-exit TI 10 %%, "
        "length scale 0.05 m.\n\n"
        "**Match the TI at the rotor plane, not at the Case 1 inlet** (it decays between the inlet and the rotor). "
        "RANS turbulence intensity is indicative until the anemometer survey. Coarse mesh, Ansys Student licence.\n\n"
        "TI file content: %s\n" % ti)
    print("written")


if __name__ == "__main__":
    main()
