r"""Review R2.2 (7 Dec 2026 brief): Cp overlay at r = 0.516 m, alpha 4.09 deg (CFD section alpha with BEM inflow, D7).

Inputs
  panel  : results\review\R2_drag\data\R2_panel_app_cp_r516.csv - Bebo's vortex-panel app, digitised from its plot
           (the app has no Cp export; see the file header).
  XFOIL  : results\review\R2_drag\data\R2_xfoil_cp_r516.csv (review_R2_xfoil.py): inviscid, Ncrit 9, forced x/c 0.05,
           Ncrit 1.2; Re 69.9k.
  CFD    : results\review\R1_bubble\data\R1_section_C1-1_r516.csv (Transition SST) and R1_section_C1-6_r516.csv
           (fully turbulent SST), chordwise-binned Cp (coarse mesh, Ansys Student licence).
Departure from inviscid: suction-side Cp at x/c 0.95 (trailing-edge recovery)
  and the mean suction-side difference over x/c 0.02-0.95.
Outputs: results\review\R2_drag\data\R2_cp_departure.csv; figures\R2_cp_overlay_r516.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
O = ROOT + r"\results\review\R2_drag"
R1 = ROOT + r"\results\review\R1_bubble\data"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def split(x, cp):
    x, cp = np.asarray(x, float), np.asarray(cp, float)
    ok = ~np.isnan(x); x, cp = x[ok], cp[ok]
    i = int(np.argmin(x))
    su = (x[:i + 1][::-1], cp[:i + 1][::-1]); pr = (x[i:], cp[i:])
    return su, pr


def main():
    pa = pd.read_csv(O + r"\data\R2_panel_app_cp_r516.csv", comment="#")
    xf = pd.read_csv(O + r"\data\R2_xfoil_cp_r516.csv")
    cfd = {k: pd.read_csv(R1 + r"\R1_section_%s_r516.csv" % k) for k in ("C1-1", "C1-6")}
    curves = {}
    curves["XFOIL inviscid"] = split(xf.x_inv, xf.Cp_inviscid_XFOIL)
    for lab in ("Ncrit 9", "forced x/c 0.05", "Ncrit 1.2"):
        curves["XFOIL " + lab] = split(xf["x_" + lab], xf["Cp_" + lab])
    for k, d in cfd.items():
        curves["CFD " + k] = ((d.x_over_c.values, d.Cp_suction.values), (d.x_over_c.values, d.Cp_pressure.values))

    xs = np.linspace(0.02, 0.95, 187); ref = np.interp(xs, pa.x_over_c, pa.Cp_suction_panel)
    rows = []
    for k, (su, pr) in curves.items():
        g = ~np.isnan(su[1]); o = np.argsort(su[0][g]); c = np.interp(xs, su[0][g][o], su[1][g][o]); dif = c - ref
        dep = float(np.interp(0.95, xs, c))
        rows.append(dict(curve=k, Cp_suction_at_0p95=dep, mean_dCp_suction_0p02_0p95=dif.mean(),
                         Cp_min_suction=np.nanmin(su[1]), source=k.split()[0]))
    rows.append(dict(curve="panel app", Cp_suction_at_0p95=float(np.interp(0.95, pa.x_over_c, pa.Cp_suction_panel)), mean_dCp_suction_0p02_0p95=0.0,
                     Cp_min_suction=pa.Cp_suction_panel.min(), source="panel"))
    R = pd.DataFrame(rows); R.to_csv(O + r"\data\R2_cp_departure.csv", index=False); print(R.round(3).to_string())

    fig, ax = plt.subplots(figsize=(10, 6))
    ax.plot(pa.x_over_c, pa.Cp_suction_panel, "k-", lw=2.2, label="panel (Bebo's app, inviscid)")
    ax.plot(pa.x_over_c, pa.Cp_pressure_panel, "k-", lw=2.2)
    sty = {"XFOIL inviscid": ("#7f7f7f", ":", 1.4), "XFOIL Ncrit 9": ("#1f5fa8", "-", 1.3),
           "XFOIL forced x/c 0.05": ("#5b9bd5", "--", 1.3), "CFD C1-1": ("#c0392b", "-", 1.6), "CFD C1-6": ("#e67e22", "--", 1.6)}
    for k, (col, ls, lw) in sty.items():
        su, pr = curves[k]
        mk = "o" if k.startswith("CFD") else None
        ax.plot(*su, ls, color=col, lw=lw, marker=mk, ms=3, label=k + (" (Transition SST)" if k == "CFD C1-1" else
                                                                         " (fully turbulent SST)" if k == "CFD C1-6" else ""))
        ax.plot(*pr, ls, color=col, lw=lw, marker=mk, ms=3)
    ax.invert_yaxis(); ax.set_xlabel("x/c"); ax.set_ylabel("Cp"); ax.grid(alpha=0.3); ax.legend(fontsize=8.5, loc="lower right")
    ax.set_title("R2.2: SD7062 at r = 0.516 m, α = 4.09° (D7 section α, BEM inflow), Re 69.9k", fontsize=11)
    fig.text(0.99, 0.006, "panel = Bebo's vortex-panel app (digitised from its plot); XFOIL 6.99; CFD C1-1 / C1-6 M2 "
             "(coarse mesh, Ansys Student licence)", ha="right", fontsize=6.5, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(O + r"\figures\R2_cp_overlay_r516.png", dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
