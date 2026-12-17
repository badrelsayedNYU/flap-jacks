r"""Case 5 post-processing from saved exports (no Fluent session needed).

Run: .venv\Scripts\python.exe scripts\post_case5.py
Reads  case5\runs\<ID>\{planes,mid,fans}.csv, run.json, case5\runs\plan_3x3.json, case5\mesh\*_meta.json,
       case5\logs\case5_*.trn (residual history)
Writes results\course\Case5_fan_wall\{figures,screenshots,data}\ and results\course\Case5_inflow\
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
from matplotlib.patches import Circle, Rectangle  # noqa: E402
from scipy.interpolate import griddata  # noqa: E402

ROOT = r"C:\FlapJacks_CFD\case5"
OUT = r"C:\FlapJacks_CFD\results\course\Case5_fan_wall"
INF = r"C:\FlapJacks_CFD\results\course\Case5_inflow"
for d in ("figures", "screenshots", "data", "scripts"):
    os.makedirs(os.path.join(OUT, d), exist_ok=True)
os.makedirs(INF, exist_ok=True)
CFM = 0.000471947443
ZH, RD = 0.90, 0.63
FOOT = ("CFD (k-omega SST RANS), coarse mesh, Ansys Student licence. Defaults: room (floor, open sides/top), "
        "fan curve, straightener/screen losses assumed. RANS TI is indicative until the anemometer survey.")


def foot(fig):
    fig.text(0.01, 0.005, FOOT, fontsize="small", color="0.35", ha="left", va="bottom", wrap=True)


def read_csv(f):
    df = pd.read_csv(f, skipinitialspace=True)
    df.columns = [c.strip() for c in df.columns]
    return df


def plane_stats(df, x0):
    p = df[np.isclose(df["x-coordinate"], x0, atol=1e-6)].copy()
    y, z = p["y-coordinate"].values, p["z-coordinate"].values
    u, v, w, k = (p[c].values for c in ("x-velocity", "y-velocity", "z-velocity", "turb-kinetic-energy"))
    r = np.hypot(y, z - ZH)
    disc = r < RD
    U = u[disc].mean()
    TI = np.sqrt(2 * k / 3) / U * 100
    vt = (y * w - (z - ZH) * v) / np.maximum(r, 1e-9)     # tangential about +x through the disc centre
    swirl = np.degrees(np.arctan2(vt, u))
    dev = np.abs(u / U - 1)
    # usable core: largest radius R such that every point with r < R is within +-10 % of the disc mean
    order = np.argsort(r)
    bad = dev[order] > 0.10
    rcore = r[order][np.argmax(bad)] if bad.any() else r.max()
    return dict(U=U, uni_max_pct=float(dev[disc].max() * 100), uni_std_pct=float(u[disc].std() / U * 100),
                TI_pct=float(TI[disc].mean()), swirl_deg=float(np.mean(np.abs(swirl[disc]))),
                core_d=float(2 * rcore), y=y, z=z, u=u, v=v, w=w, k=k, TI=TI, swirl=swirl, disc=disc)


def residuals():
    """Parse every case5 transcript: residual rows 'iter cont x y z k omega time iter-left'."""
    rows = []
    for f in sorted(glob.glob(os.path.join(ROOT, "logs", "case5_2*.trn"))):
        for ln in open(f, errors="ignore"):
            m = re.match(r"^\s*(\d+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+\d+:\d\d:\d\d\s+\d+", ln)
            if m:
                rows.append([int(m.group(1))] + [float(m.group(i)) for i in range(2, 8)])
    return pd.DataFrame(rows, columns=["iter", "continuity", "x-velocity", "y-velocity", "z-velocity", "k", "omega"])


def main():
    meta = json.load(open(os.path.join(ROOT, "mesh", "c5_3x3_meta.json")))
    plan = json.load(open(os.path.join(ROOT, "runs", "plan_3x3.json")))
    X1, X2 = meta["X_PLANES"]
    runs = {}
    for d in sorted(glob.glob(os.path.join(ROOT, "runs", "C5-*"))):
        if os.path.exists(os.path.join(d, "run.json")):
            runs[os.path.basename(d)] = json.load(open(os.path.join(d, "run.json")))
    summ, grids = [], []
    stats = {}
    for rid, info in runs.items():
        df = read_csv(os.path.join(ROOT, "runs", rid, "planes.csv"))
        fan_opt = "a" if "-a" in rid or rid == "C5-cal" else ("b" if "-b" in rid else ("c" if "-c" in rid else "d"))
        for x0, lab in ((X1, "1p5m"), (X2, "2p0m")):
            st = plane_stats(df, x0)
            stats[(rid, lab)] = st
            # power-law exponent of u(z) on the vertical centreline inside the disc (|y|<0.05)
            m = (np.abs(st["y"]) < 0.05) & st["disc"]
            zz, uu = st["z"][m], st["u"][m]
            try:
                alpha = float(np.polyfit(np.log(zz / ZH), np.log(uu / np.interp(ZH, np.sort(zz), uu[np.argsort(zz)])), 1)[0])
            except Exception:  # noqa: BLE001
                alpha = np.nan
            summ.append(dict(run=rid, fan_option=fan_opt, n_fans=9 if fan_opt != "d" else 16,
                             swirl_setting=info["swirl"], fanexit_TI_pct=info["ti"] * 100,
                             fan_dp_static_Pa=info["fan_exit_static_Pa"], fan_dp_total_Pa=info["fan_exit_total_Pa"],
                             flow_per_fan_CFM=info["q_cfm"], plane_m=1.5 if lab == "1p5m" else 2.0,
                             U_mean_m_s=st["U"], uniformity_max_pct=st["uni_max_pct"],
                             uniformity_std_pct=st["uni_std_pct"], TI_pct=st["TI_pct"],
                             swirl_deg_mean=st["swirl_deg"], core_diameter_m=st["core_d"],
                             shear_exponent=alpha, iterations=info["iters"], monitor_converged=info["converged_monitor"],
                             wall_time_min=info["wall_s"] / 60))
            # 5 x 5 grid inside the disc (inscribed square, corners on the disc edge)
            g = np.linspace(-RD / np.sqrt(2), RD / np.sqrt(2), 5)
            GY, GZ = np.meshgrid(g, ZH + g, indexing="xy")
            pts = np.column_stack([st["y"], st["z"]])
            gi = {q: griddata(pts, st[q], (GY, GZ), method="linear") for q in ("u", "v", "w", "TI", "swirl")}
            gdf = pd.DataFrame(dict(y_m=GY.ravel(), z_m=GZ.ravel(), u_m_s=gi["u"].ravel(), v_m_s=gi["v"].ravel(),
                                    w_m_s=gi["w"].ravel(), TI_pct=gi["TI"].ravel(), swirl_deg=gi["swirl"].ravel()))
            gdf.to_csv(os.path.join(OUT, "data", "C5_grid_%s_%s.csv" % (rid, lab)), index=False)
            # 5x5 figure
            fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
            ax.add_patch(Circle((0, ZH), RD, fill=False, lw=1.5, color="k"))
            ax.add_patch(Circle((0, ZH), st["core_d"] / 2, fill=False, lw=1.2, ls="--", color="#009E73"))
            sc = ax.scatter(GY, GZ, c=gi["u"], s=900, cmap="magma", vmin=np.nanmin(gi["u"]) * 0.95, vmax=np.nanmax(gi["u"]) * 1.02)
            for yy, zz2, uu2 in zip(GY.ravel(), GZ.ravel(), gi["u"].ravel()):
                ax.text(yy, zz2, "%.2f" % uu2, ha="center", va="center", fontsize="small", color="k" if sc.norm(uu2) > 0.6 else "w")  # dark text on the pale end of magma
            cb = fig.colorbar(sc, ax=ax); cb.set_label("axial velocity u, m/s (CFD)")
            ax.set_aspect("equal"); ax.set_xlabel("y (lateral), m"); ax.set_ylabel("z (height above floor), m")
            ax.set_title("%s, %s m: disc mean %.2f m/s, core (±10%%, dashed) %.2f m" % (rid, lab[0] + "." + lab[2], st["U"], st["core_d"]))
            foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
            fig.savefig(os.path.join(OUT, "figures", "C5_core_velocity_%s_%s.png" % (rid, lab)), dpi=300); plt.close(fig)
            # rotor-plane contour "screenshots" (matplotlib from exported field data)
            for q, cl, fn in (("u", "axial velocity u, m/s", "C5_U_rotorplane"), ("TI", "turbulence intensity, % of disc mean", "C5_TI_rotorplane"),
                              ("swirl", "swirl angle, deg", "C5_swirl")):
                if fn != "C5_U_rotorplane" and lab != "1p5m":
                    continue
                if fn == "C5_swirl" and info["swirl"] == 0:
                    continue
                fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
                m2 = (np.abs(st["y"]) < 2.0) & (st["z"] < 2.8)
                tc = ax.tricontourf(st["y"][m2], st["z"][m2], st[q][m2], 30, cmap="magma")
                cb = fig.colorbar(tc, ax=ax); cb.set_label(cl + " (CFD)")
                ax.add_patch(Circle((0, ZH), RD, fill=False, lw=1.5, color="w"))
                if q == "u":
                    ax.add_patch(Circle((0, ZH), st["core_d"] / 2, fill=False, lw=1.2, ls="--", color="#D55E00"))
                ax.add_patch(Rectangle((meta["wall"]["y0"], meta["wall"]["z0"]), meta["wall"]["W"], meta["wall"]["H"],
                                       fill=False, lw=0.8, ls=":", color="w"))
                ax.set_aspect("equal"); ax.set_xlabel("y, m"); ax.set_ylabel("z above floor, m")
                ax.set_title("%s, rotor plane %s m from straightener, looking downstream" % (rid, lab[0] + "." + lab[2]))
                foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
                fig.savefig(os.path.join(OUT, "screenshots", "%s_%s_%s.png" % (fn, rid, lab)), dpi=300); plt.close(fig)
        # vertical profile figure + CSV
        fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
        prof = {}
        for lab, col in (("1p5m", "#0072B2"), ("2p0m", "#D55E00")):
            st = stats[(rid, lab)]
            m = np.abs(st["y"]) < 0.02
            o = np.argsort(st["z"][m])
            zz, uu = st["z"][m][o], st["u"][m][o]
            prof[lab] = (zz, uu)
            ax.plot(uu, zz, color=col, label="CFD, %s m" % (lab[0] + "." + lab[2]))
        ax.axhspan(ZH - RD, ZH + RD, color="0.9", label="rotor disc")
        ax.set_xlabel("axial velocity u, m/s"); ax.set_ylabel("z above floor, m"); ax.legend()
        ax.set_title("%s: vertical profile through the disc centre (y = 0)" % rid); ax.grid(alpha=0.3)
        foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
        fig.savefig(os.path.join(OUT, "figures", "C5_profile_vertical_%s.png" % rid), dpi=300); plt.close(fig)
        pd.DataFrame({"z_m": prof["1p5m"][0], "u_1p5m_m_s": prof["1p5m"][1]}).to_csv(
            os.path.join(OUT, "data", "C5_profiles_%s_1p5m.csv" % rid), index=False)
        pd.DataFrame({"z_m": prof["2p0m"][0], "u_2p0m_m_s": prof["2p0m"][1]}).to_csv(
            os.path.join(OUT, "data", "C5_profiles_%s_2p0m.csv" % rid), index=False)
        # mid-plane contour
        mid = read_csv(os.path.join(ROOT, "runs", rid, "mid.csv"))
        mm = np.isclose(mid["y-coordinate"], 0.0, atol=1e-6) & (mid["x-coordinate"] < 5.0) & (mid["z-coordinate"] < 3.0)
        if mm.sum() > 100:
            fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
            tc = ax.tricontourf(mid["x-coordinate"][mm], mid["z-coordinate"][mm], mid["x-velocity"][mm], 30, cmap="magma")
            cb = fig.colorbar(tc, ax=ax); cb.set_label("axial velocity u, m/s (CFD)")
            for xp in (X1, X2):
                ax.plot([xp, xp], [ZH - RD, ZH + RD], "w-", lw=2)
            ax.add_patch(Rectangle((0, meta["wall"]["z0"]), meta["L_STR"], meta["wall"]["H"], fill=False, color="#D55E00", lw=1))
            ax.set_aspect("equal"); ax.set_xlabel("x downstream of fan exit, m"); ax.set_ylabel("z above floor, m")
            ax.set_title("%s: vertical mid-plane y = 0 (rotor discs at 1.5 and 2.0 m in white)" % rid)
            foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
            fig.savefig(os.path.join(OUT, "screenshots", "C5_U_midplane_%s.png" % rid), dpi=300); plt.close(fig)
    S = pd.DataFrame(summ)
    S.to_csv(os.path.join(OUT, "data", "C5_summary.csv"), index=False)

    # ---- option comparison figures
    opts = [r for r in ("C5-a-lo", "C5-a-hi", "C5-b-lo", "C5-b-hi") if r in runs]
    if opts:
        s15 = S[(S.plane_m == 1.5) & S.run.isin(opts)].set_index("run").loc[opts]
        s20 = S[(S.plane_m == 2.0) & S.run.isin(opts)].set_index("run").loc[opts]
        lbl = ["9 x standard\nshut-off 20 Pa", "9 x standard\nshut-off 40 Pa", "9 x high-vel.\nshut-off 29 Pa", "9 x high-vel.\nshut-off 57 Pa"][:len(opts)]
        xx = np.arange(len(opts))
        fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
        ax.bar(xx - 0.2, s15.U_mean_m_s, 0.4, label="CFD, rotor at 1.5 m")
        ax.bar(xx + 0.2, s20.U_mean_m_s, 0.4, label="CFD, rotor at 2.0 m")
        ax.axhline(5.0, color="k", ls="--", label="design 5.0 m/s"); ax.axhline(5.66, color="k", ls=":", label="rated 5.66 m/s")
        ax.axhline(3.3, color="tab:gray", ls="-.", lw=1, label="hand calc 3.3 m/s (9 x 2000 CFM free air)")
        ax.axhline(3.9, color="tab:gray", ls=(0, (1, 3)), lw=1.5, label="hand calc 3.9 m/s (9 x 2390 CFM free air)")
        ax.set_xticks(xx); ax.set_xticklabels(lbl); ax.set_ylabel("disc-mean axial speed, m/s")
        ax.set_title("Achievable mean speed over the 1.26 m rotor disc"); ax.set_ylim(0, 7.6); ax.legend(fontsize="small", loc="upper left", ncol=2); ax.grid(axis="y", alpha=0.3)
        foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
        fig.savefig(os.path.join(OUT, "figures", "C5_speed_vs_option.png"), dpi=300); plt.close(fig)
        fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
        ax.bar(xx - 0.2, s15.core_diameter_m, 0.4, label="CFD, 1.5 m"); ax.bar(xx + 0.2, s20.core_diameter_m, 0.4, label="CFD, 2.0 m")
        ax.axhline(1.26, color="k", ls="--", label="rotor diameter 1.26 m")
        ax.set_xticks(xx); ax.set_xticklabels(lbl); ax.set_ylabel("usable core diameter (±10 % of disc mean), m")
        ax.set_title("Usable core diameter"); ax.legend(); ax.grid(axis="y", alpha=0.3)
        foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
        fig.savefig(os.path.join(OUT, "figures", "C5_core_diameter.png"), dpi=300); plt.close(fig)
    creq = [r for r in ("C5-c-5p00", "C5-c-5p66") if r in runs]
    if creq:
        fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
        q = [runs[r]["q_cfm"] for r in creq]
        ax.bar(range(len(creq)), q, color="#CC79A7", label="CFD required flow per fan (delivered)")
        for i, r in enumerate(creq):
            ax.text(i, q[i] * 1.01, "%.0f CFM\nfan static rise %.0f Pa" % (q[i], runs[r]["fan_exit_static_Pa"]), ha="center", fontsize="medium")
        ax.axhline(2000, color="k", ls="--", label="standard box fan, rated free air 2000 CFM")
        ax.axhline(2390, color="k", ls=":", label="high-velocity fan, rated free air 2390 CFM")
        ax.set_xticks(range(len(creq))); ax.set_xticklabels(["5.0 m/s at 1.5 m", "5.66 m/s at 1.5 m"][:len(creq)])
        ax.set_ylabel("flow per fan, CFM"); ax.set_title("Flow per fan needed (9-fan wall) vs rated free-air flow")
        ax.legend(fontsize="small", loc="lower right"); ax.set_ylim(0, max(q) * 1.25); ax.grid(axis="y", alpha=0.3)
        foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
        fig.savefig(os.path.join(OUT, "figures", "C5_flow_required.png"), dpi=300); plt.close(fig)
    if "C5-a-hi-TI20" in runs and "C5-a-hi" in runs:
        fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
        vals = [S[(S.run == r) & (S.plane_m == p)].TI_pct.iloc[0] for r in ("C5-a-hi", "C5-a-hi-TI20") for p in (1.5, 2.0)]
        ax.bar([0, 1, 3, 4], vals, color=["#0072B2", "#D55E00"] * 2)
        ax.set_xticks([0, 1, 3, 4]); ax.set_xticklabels(["fan exit 10 %\n1.5 m", "fan exit 10 %\n2.0 m", "fan exit 20 %\n1.5 m", "fan exit 20 %\n2.0 m"])
        ax.axhline(10, color="k", ls="--", label="target <= 10 %")
        for xx_, v in zip([0, 1, 3, 4], vals):
            ax.text(xx_, v + 0.2, "%.1f %%" % v, ha="center")
        ax.set_ylabel("disc-mean TI at rotor plane, % (CFD, indicative)"); ax.set_title("Turbulence intensity at the rotor: fan-exit TI brackets (C5-a, 40 Pa)")
        ax.legend(); foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
        fig.savefig(os.path.join(OUT, "figures", "C5_TI_brackets.png"), dpi=300); plt.close(fig)
    # convergence
    res = residuals()
    if len(res):
        res.to_csv(os.path.join(OUT, "data", "C5_residuals_all_runs.csv"), index=False)
        fig, ax = plt.subplots(1, 2, figsize=hs.fs(12, 5.6))
        for c in ("continuity", "x-velocity", "y-velocity", "z-velocity", "k", "omega"):
            ax[0].semilogy(np.arange(len(res)), res[c], label=c, lw=0.8)
        ax[0].set_xlabel("cumulative iteration (all chained runs)"); ax[0].set_ylabel("scaled residual"); ax[0].legend(fontsize="small"); ax[0].grid(alpha=0.3)
        for i_, (rid, info) in enumerate(runs.items()):
            h = np.array(info["monitor_hist"])
            ax[1].plot(h[:, 0], h[:, 1], "o-" if i_ < 7 else "s--", label=rid)  # palette has 7 colours
        ax[1].set_xlabel("iteration within run"); ax[1].set_ylabel("disc-mean u at 1.5 m, m/s"); ax[1].legend(fontsize="x-small"); ax[1].grid(alpha=0.3)
        fig.suptitle("Case 5 convergence: residuals and disc-velocity monitor")
        foot(fig); fig.tight_layout(rect=(0, 0.04, 1, 1))
        fig.savefig(os.path.join(OUT, "figures", "C5_convergence.png"), dpi=300); plt.close(fig)
    # assumptions
    A = [("fan model", "velocity inlet on each fan annulus (r 0.06-0.254 m); operating point = CFD system curve x linear fan curve", "assumed (no fan curve available)"),
         ("standard fan rated free-air flow", "2000 CFM", "project plan §0.4 (rating, 20-in box fan)"),
         ("high-velocity fan rated free-air flow", "2390 CFM", "project plan §0.4 (Lasko 20-in Wind Tunnel)"),
         ("shut-off static pressure, standard fan", "20 Pa / 40 Pa bracket", "assumed"),
         ("shut-off static pressure, high-velocity fan", "28.6 Pa / 57.1 Pa (fan law x (2390/2000)^2)", "assumed"),
         ("motor-hub blockage radius", "0.06 m", "assumed"),
         ("straightener", "egg-crate, 0.10 m deep, K = 0.5, transverse resistance x1000 (removes swirl)", "assumed, literature range 0.2-0.5"),
         ("screen", "one screen, K = 1.0, lumped into the straightener zone", "assumed"),
         ("room", "floor (no-slip wall) + open sides/top (pressure openings) >= 1.5 m from the jet edge; behind-wall open", "project plan §10.1 default"),
         ("fan-exit turbulence", "TI 10 % (bracket 20 %), length scale 0.05 m", "project plan §10.2"),
         ("swirl when on", "constant tangential velocity = 0.4 x axial (about 22 deg), all fans same sense (+x right-hand)", "assumed"),
         ("wall position", "3 x 3, 1.562 x 1.657 m, centred on hub height 0.90 m; rotor planes 1.5 and 2.0 m from straightener exit", "project plan §0.4 / 5.6")]
    pd.DataFrame(A, columns=["item", "value", "source"]).to_csv(os.path.join(OUT, "data", "C5_assumptions.csv"), index=False)
    # inflow file for Case 1 run 9 (from C5-c-5p00 at 1.5 m: the run with a 5.0 m/s disc mean, as Case 1 uses)
    INF_RUN = "C5-c-5p00" if "C5-c-5p00" in runs else "C5-a-hi"
    if INF_RUN in runs:
        df = read_csv(os.path.join(ROOT, "runs", INF_RUN, "planes.csv"))
        p = df[np.isclose(df["x-coordinate"], X1, atol=1e-6) & (np.abs(df["y-coordinate"]) < 0.02)].sort_values("z-coordinate")
        pd.DataFrame({"z_m": p["z-coordinate"], "u_m_s": p["x-velocity"], "k_m2_s2": p["turb-kinetic-energy"],
                      "omega_1_s": p["specific-diss-rate"]}).to_csv(os.path.join(INF, "inflow_profile.csv"), index=False)
        ti = S[(S.run == INF_RUN) & (S.plane_m == 1.5)].TI_pct.iloc[0]
        open(os.path.join(INF, "TI_at_rotor_plane.txt"), "w").write(
            "TI at the rotor plane (1.5 m), disc mean: %.2f %% (CFD k-omega SST, run %s: 9 fans at the flow per fan "
            "that gives a 5.0 m/s disc mean, fan-exit TI 10 %%, no swirl). Bracket with fan-exit TI 20 %%: see C5_summary.csv "
            "(run C5-a-hi-TI20). Indicative only until the anemometer survey.\n" % (ti, INF_RUN))
    print(S[S.plane_m == 1.5][["run", "flow_per_fan_CFM", "fan_dp_static_Pa", "U_mean_m_s", "uniformity_max_pct",
                               "TI_pct", "swirl_deg_mean", "core_diameter_m"]].to_string())


if __name__ == "__main__":
    main()
