r"""2-D section study, step 5: post-processing of the URANS runs against XFOIL, UIUC and the 3-D CFD.

Per run (cfd2d\runs\<RUN>):
- forces.out (every time step): mean and rms of Cl, Cd over the last quarter of the run (Cl creeps up with a time
  constant of about 3 c/W after the steady start), the drift between the two halves of that window, and the dominant shedding frequency (Strouhal number on chord);
- airfoil_NN.csv snapshots, averaged: Cp, skin friction along the surface, separation and reattachment on the
  suction side, the hinge moment about x/c 0.794 at mid-thickness (flap part of the surface, pressure + shear) and Cm
  about c/4. The wall integrals are checked against the force reports.
The same hinge-moment integral is applied to XFOIL's Cp (pressure only) so the two are like for like.
Outputs: cfd2d\results\data\sec2d_summary.csv, sec2d_cp_<RUN>.csv; figures sec2d_cp.png, sec2d_cf.png,
         sec2d_history.png, sec2d_mesh_study.png
"""
import glob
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
from scipy.spatial import cKDTree  # noqa: E402

ROOT = r"C:\FlapJacks_CFD\cfd2d"
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import sec2d_mesh as sm  # noqa: E402

DATA = os.path.join(ROOT, "results", "data")
FIG = os.path.join(ROOT, "results", "figures")
C1 = r"C:\FlapJacks_CFD\results\course\Case1_steady_rotor\data"
HINGE_X = 0.794
DELTA = {"00": 0.0, "p10": 10.0, "m10": -10.0}
C1_RUN = {"00": "C1-1", "p10": "C1-2", "m10": "C1-3"}
# reference section values at r 0.516 m, alpha 4.09 deg (comparison\AERO_COMPARISON.md, xfoil\XFOIL_report.md)
REF = dict(cfd3d_Cl=0.888, cfd3d_Cd=0.063, uiuc60k_Cl=0.528, uiuc60k_Cd=0.0578)


def hinge_point():
    xy = np.loadtxt(os.path.join(ROOT, "geometry", "sd7062_f00.dat"), skiprows=1)
    i = int(np.argmin(xy[:, 0]))
    up, lo = xy[:i + 1][::-1], xy[i:]
    return np.array([HINGE_X, 0.5 * (np.interp(HINGE_X, up[:, 0], up[:, 1]) + np.interp(HINGE_X, lo[:, 0], lo[:, 1]))])


HP = hinge_point()


def unflap(p, delta):
    """Rotate flap points back by delta about the hinge (delta > 0 is trailing edge down, i.e. clockwise)."""
    a = np.radians(delta); d = p - HP
    return HP + np.column_stack([d[:, 0] * np.cos(a) - d[:, 1] * np.sin(a), d[:, 0] * np.sin(a) + d[:, 1] * np.cos(a)])


def integrate(P, p, tau, delta, alpha):
    """P: ordered closed contour (unit chord, in the frame given), p: pressure coefficient at nodes, tau: (N,2) shear
    coefficient vectors (force on the wall per unit area / q) or None. Returns Fx, Fy (per q c), Cm about c/4 and the
    hinge moment coefficient (nose-up positive, / q c^2), hinge and c/4 points given in the same frame."""
    seg = np.diff(P, axis=0); ds = np.hypot(*seg.T)
    area = 0.5 * np.sum(P[:-1, 0] * P[1:, 1] - P[1:, 0] * P[:-1, 1])
    nrm = np.column_stack([seg[:, 1], -seg[:, 0]]) / ds[:, None] * (1 if area > 0 else -1)  # outward
    pm = 0.5 * (p[1:] + p[:-1]); mid = 0.5 * (P[1:] + P[:-1])
    dF = -pm[:, None] * nrm * ds[:, None]
    if tau is not None:
        dF = dF + 0.5 * (tau[1:] + tau[:-1]) * ds[:, None]
    qc = sm.rotate(np.array([[0.25, 0.0]]), alpha)[0]
    hp = sm.rotate(HP[None], alpha)[0]
    flap = unflap(sm.rotate(mid, -alpha), delta)[:, 0] >= HINGE_X
    mz = lambda c, m: np.sum((mid[m, 0] - c[0]) * dF[m, 1] - (mid[m, 1] - c[1]) * dF[m, 0])  # noqa: E731
    allm = np.ones(len(mid), bool)
    return dict(Fx=dF[:, 0].sum(), Fy=dF[:, 1].sum(), Cm=-mz(qc, allm), Ch=-mz(hp, flap))


def read_export(f):
    d = pd.read_csv(f, skipinitialspace=True)
    d.columns = [c.strip() for c in d.columns]
    return d


def order_nodes(xy_unit_rot, shape, meta, alpha):
    """Order exported wall nodes along the contour lower TE -> LE -> upper TE, using the mesh's own surface points."""
    ref = sm.rotate(sm.surface(sm.load_shape(shape), meta["cells_per_side"], meta["ds_le_c"], meta["ds_te_c"]), alpha)
    _, idx = cKDTree(xy_unit_rot).query(ref)
    return idx, ref


def process_run(rd):
    run = json.load(open(os.path.join(rd, "run.json")))
    name = run["run"]; mesh = run["mesh"]
    meta = json.load(open(os.path.join(ROOT, "mesh", mesh + ".json")))
    shape, alpha = meta["shape"], meta["alpha"]
    W, c = run["W"], run["chord"]; q = 0.5 * run["rho"] * W ** 2
    # force history
    rows = []
    for ln in open(os.path.join(rd, "forces.out")).read().splitlines():
        t = ln.split()
        if len(t) < 3:
            continue
        try:
            rows.append([float(x) for x in t[:3]])
        except ValueError:
            continue
    h = np.array(rows); st = h[:, 0]; Cd = h[:, 1] / (q * c); Cl = h[:, 2] / (q * c)
    spc = round(c / W / (run.get("dt") or (c / W / 50)))
    n_end = st.max(); w0 = 0.75 * n_end  # last quarter: Cl still creeps up (time constant ~3 c/W) early on
    m = st >= w0; m1 = m & (st < (w0 + n_end) / 2); m2 = st >= (w0 + n_end) / 2
    f = np.fft.rfftfreq(m.sum(), d=1.0); P = np.abs(np.fft.rfft(Cl[m] - Cl[m].mean())) ** 2
    k = int(np.argmax(P[1:]) + 1) if len(P) > 2 else 0
    St = f[k] * 50 if k else np.nan  # per step -> per convective time (50 steps per c/W)
    res = dict(run=name, mesh=mesh, cells=meta["cells"], cells_per_side=meta["cells_per_side"], shape=shape,
               flap_deg=DELTA[shape], Re=run["Re"], tu=run.get("tu"), tvr=run.get("tvr"), status=run["status"],
               steps=int(n_end), Cl=Cl[m].mean(), Cd=Cd[m].mean(), Cl_rms=Cl[m].std(), Cd_rms=Cd[m].std(),
               Cl_drift=Cl[m2].mean() - Cl[m1].mean(), Cd_drift=Cd[m2].mean() - Cd[m1].mean(), St_chord=St)
    # snapshots
    snaps = sorted(glob.glob(os.path.join(rd, "airfoil_*.csv")))
    n_all = len(snaps)  # snapshot i (1-based) is at step n_end/2 + i * (n_end/2) / n_all
    snaps = [f_ for i_, f_ in enumerate(snaps, 1) if n_end / 2 + i_ * (n_end / 2) / n_all >= w0 - 1e-9]
    if snaps:
        D = [read_export(s) for s in snaps]
        X = D[0][["x-coordinate", "y-coordinate"]].to_numpy() / c
        idx, ref = order_nodes(X, shape, meta, alpha)
        Pn = X[idx]
        cp = np.mean([d["pressure"].to_numpy() for d in D], 0)[idx] / q
        tau = np.mean([d[["x-wall-shear", "y-wall-shear"]].to_numpy() for d in D], 0)[idx] / q
        # shear sign: pick the convention that reproduces the force report on the last snapshot
        d_last = D[-1]
        cp_l = d_last["pressure"].to_numpy()[idx] / q
        tau_l = d_last[["x-wall-shear", "y-wall-shear"]].to_numpy()[idx] / q
        Fx_rep = Cd[-1]
        sgn = min((+1, -1), key=lambda s_: abs(integrate(Pn, cp_l, s_ * tau_l, DELTA[shape], alpha)["Fx"] - Fx_rep))
        tau = sgn * tau
        I = integrate(Pn, cp, tau, DELTA[shape], alpha)
        Ip = integrate(Pn, cp, None, DELTA[shape], alpha)
        res.update(Cl_wall=I["Fy"], Cd_wall=I["Fx"], Cd_pressure=Ip["Fx"], Cd_friction=I["Fx"] - Ip["Fx"],
                   Cm_c4=I["Cm"], Ch_hinge=I["Ch"], Ch_hinge_pressure_only=Ip["Ch"], shear_sign=sgn,
                   n_snapshots=len(snaps))
        # suction-side skin friction along the contour (unrotated x)
        xu = sm.rotate(Pn, -alpha)
        nside = meta["cells_per_side"]
        up = slice(nside, None)  # LE -> upper TE
        tvec = np.gradient(Pn[up], axis=0); tvec /= np.hypot(*tvec.T)[:, None]
        cf_up = np.sum(tau[up] * tvec, 1)
        lo = slice(nside, None, -1)  # LE -> lower TE
        tl = np.gradient(Pn[lo], axis=0); tl /= np.hypot(*tl.T)[:, None]
        cf_lo = np.sum(tau[lo] * tl, 1)
        xs = xu[up, 0]
        sep = reat = np.nan
        neg = np.where((cf_up < 0) & (xs > 0.02))[0]
        if len(neg):
            sep = xs[neg[0]]
            after = np.where((cf_up > 0) & (np.arange(len(xs)) > neg[0]))[0]
            reat = xs[after[0]] if len(after) else np.nan
        res.update(x_sep=sep, x_reatt=reat)
        pd.DataFrame(dict(x=xu[:, 0], y=xu[:, 1], Cp=cp)).to_csv(os.path.join(DATA, "sec2d_cp_%s.csv" % name),
                                                                index=False)
        pd.DataFrame(dict(x_upper=xs, Cf_upper=cf_up)).to_csv(os.path.join(DATA, "sec2d_cf_%s.csv" % name),
                                                              index=False)
        res["_cp"] = (xu[:, 0], cp); res["_cf"] = (xs, cf_up, xu[lo, 0], cf_lo)
    pr = os.path.join(rd, "probe.csv")
    if os.path.exists(pr):
        d = read_export(pr)
        ti = [col for col in d.columns if "turb" in col.lower()]
        if ti and len(d) > 2:
            xx = d["x-coordinate"].to_numpy() / c; o = np.argsort(xx)
            res["Tu_0p5c_ahead"] = float(np.interp(-0.5 + 0.0, xx[o], d[ti[0]].to_numpy()[o]))
    res["_hist"] = (st / spc, Cl, Cd)
    return res


def xfoil_hinge():
    out = []
    pts = pd.read_csv(os.path.join(DATA, "xfoil_points.csv"))
    for _, r in pts.iterrows():
        tag = "%s_%dk_n%g" % (r["shape"], round(r.Re / 1000), r.ncrit)
        f = os.path.join(DATA, "xfoil_cp_%s.csv" % tag)
        if not os.path.exists(f):
            continue
        d = pd.read_csv(f)
        P = d[["x", "y"]].to_numpy()
        P = np.vstack([P, P[:1]]); cp = np.append(d.Cp.to_numpy(), d.Cp.iloc[0])
        I = integrate(P, cp, None, r.flap_deg, 0.0)
        # the contour is in the airfoil frame; express Fx, Fy in wind axes
        a = np.radians(r.alpha)
        out.append(dict(shape=r["shape"], Re=r.Re, ncrit=r.ncrit, Ch_hinge_pressure_only=I["Ch"], Cm_c4_check=I["Cm"],
                        Cl_check=I["Fy"] * np.cos(a) - I["Fx"] * np.sin(a)))
    return pd.DataFrame(out)


def main():
    os.makedirs(DATA, exist_ok=True)
    res = []
    for rd in sorted(glob.glob(os.path.join(ROOT, "runs", "R*"))):
        if os.path.exists(os.path.join(rd, "run.json")) and os.path.exists(os.path.join(rd, "forces.out")):
            try:
                res.append(process_run(rd))
            except Exception as e:  # noqa: BLE001
                print("skip", rd, e)
    xf = pd.read_csv(os.path.join(DATA, "xfoil_points.csv"))
    xf = xf[[c for c in xf.columns if not c.startswith(("Ch_hinge", "Cm_c4_check", "Cl_check"))]]
    xh = xfoil_hinge()
    xf = xf.merge(xh, on=["shape", "Re", "ncrit"], how="left")
    xf.to_csv(os.path.join(DATA, "xfoil_points.csv"), index=False)
    S = pd.DataFrame([{k: v for k, v in r.items() if not k.startswith("_")} for r in res])
    S["source"] = "CFD 2-D (Fluent URANS, Transition SST)"
    S.to_csv(os.path.join(DATA, "sec2d_summary.csv"), index=False)
    pd.set_option("display.width", 250)
    print(S.drop(columns=["source"]).round(4).T.to_string())
    print(xf.round(4).to_string())

    # ---- figures
    R = {r["run"]: r for r in res}
    # stacked panels with one legend in plain names (three side by side were too small at README width)
    fig, ax = plt.subplots(3, 1, figsize=hs.fs(8, 10.5), sharex=True, sharey=True)
    for a_, shp in zip(ax, ("00", "p10", "m10")):
        for rn, col, name in (("R70_%s_fine" % ("f" + shp), "#0072B2", "2-D CFD, Re 70k, fine mesh"),
                              ("R70_f00_coarse" if shp == "00" else "", "#7fa7d6", "2-D CFD, Re 70k, coarse mesh (flap 0° only)"),
                              ("R47_%s_fine" % ("f" + shp), "#E69F00", "2-D CFD, Re 47k, fine mesh")):
            if rn in R and "_cp" in R[rn]:
                a_.plot(*R[rn]["_cp"], color=col, lw=1.2, label=name)
        for n_, ls in ((9.0, "--"), (1.2, ":")):
            f = os.path.join(DATA, "xfoil_cp_%s_70k_n%g.csv" % (shp, n_))
            if os.path.exists(f):
                d = pd.read_csv(f); a_.plot(d.x, d.Cp, ls, color="k", lw=0.9, label="XFOIL, Re 70k, Ncrit %g" % n_)
        f = os.path.join(C1, "C1_surface_cp_%s_r516.csv" % C1_RUN[shp])
        if os.path.exists(f):
            d = pd.read_csv(f)
            a_.plot(d.x_over_c, d.Cp_upper, "o", ms=3, color="#D55E00", label="3-D rotor CFD at r = 0.516 m (filled: upper, open: lower)")
            a_.plot(d.x_over_c, d.Cp_lower, "o", ms=3, color="#D55E00", mfc="none")
        a_.axvline(HINGE_X, color="0.6", lw=0.6, ls=":")
        a_.set_title("flap %+.0f°" % DELTA[shp]); a_.grid(alpha=0.3); a_.set_ylabel("Cp")
    ax[0].invert_yaxis(); ax[-1].set_xlabel("x/c (dotted line: flap hinge)")
    h, lab = ax[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=2, fontsize="small")
    fig.suptitle("SD7062 at r 0.516 m, α 4.09°: time-averaged 2-D CFD vs XFOIL vs 3-D CFD")
    fig.tight_layout(rect=(0, 0.075, 1, 1)); fig.savefig(os.path.join(FIG, "sec2d_cp.png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(figsize=hs.fs(8, 4.2))
    for rn, col in (("R70_f00_coarse", "#7fa7d6"), ("R70_f00_fine", "#0072B2"), ("R70_f00_xfine", "#0b2e59"),
                    ("R47_f00_fine", "#E69F00")):
        if rn in R and "_cf" in R[rn]:
            ax.plot(R[rn]["_cf"][0], R[rn]["_cf"][1], color=col, lw=1.1, label="CFD 2-D %s (suction side)" % rn)
    for n_, ls in ((9.0, "--"), (1.2, ":")):
        f = os.path.join(DATA, "xfoil_bl_00_70k_n%g.csv" % n_)
        if os.path.exists(f):
            d = pd.read_csv(f); d = d[(d.s < d.s.iloc[0] + 2) & (d.y >= 0)]
            i = int(np.argmin(pd.read_csv(f).x.to_numpy()[:200])) if False else None  # noqa: F841
            ax.plot(d.x, d.Cf, ls, color="k", lw=0.9, label="XFOIL Re 70k Ncrit %g (upper)" % n_)
    ax.axhline(0, color="0.5", lw=0.6); ax.set_xlabel("x/c"); ax.set_ylabel("Cf"); ax.set_ylim(-0.01, 0.03)
    ax.grid(alpha=0.3); ax.legend(fontsize="x-small"); ax.set_title("Suction-side skin friction, flap 0°")
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "sec2d_cf.png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(2, 1, figsize=hs.fs(9, 5.5), sharex=True)
    for i_, (rn, r) in enumerate(R.items()):
        tc, cl, cd = r["_hist"]
        ls_ = "-" if i_ < 7 else "--"  # palette has 7 colours
        ax[0].plot(tc, cl, lw=0.8, ls=ls_, label=rn); ax[1].plot(tc, cd, lw=0.8, ls=ls_)
    ax[0].set_ylabel("Cl"); ax[1].set_ylabel("Cd"); ax[1].set_xlabel("time, convective units c/W")
    ax[0].legend(fontsize="x-small", ncol=4); [a_.grid(alpha=0.3) for a_ in ax]
    ax[1].set_ylim(0, 0.15)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "sec2d_history.png"), dpi=200); plt.close(fig)

    ms = S[(S["shape"] == "00") & (S.Re > 60000)].sort_values("cells")
    if len(ms):
        fig, ax = plt.subplots(1, 2, figsize=hs.fs(10, 3.8))
        ax[0].plot(ms.cells_per_side, ms.Cl, "o-", label="CFD 2-D"); ax[1].plot(ms.cells_per_side, ms.Cd, "o-")
        for a_, key, x9 in ((ax[0], "Cl", "CL"), (ax[1], "Cd", "CD")):
            a_.axhline(REF["cfd3d_" + key], color="#D55E00", ls="--", lw=0.9, label="CFD 3-D section (r 0.516)")
            a_.axhline(xf[(xf["shape"] == "00") & (xf.Re > 60000) & (xf.ncrit == 9)][x9].iloc[0], color="k", ls="--",
                       lw=0.9, label="XFOIL Ncrit 9")
            a_.axhline(REF["uiuc60k_" + key], color="#009E73", ls=":", lw=0.9, label="UIUC tunnel, Re 60k")
            a_.set_xlabel("cells per surface side"); a_.set_ylabel(key); a_.grid(alpha=0.3)
        ax[0].legend(fontsize="x-small")
        fig.suptitle("Mesh study, flap 0°, Re 70k (45 per side ≈ the 3-D mesh M2)")
        fig.tight_layout(); fig.savefig(os.path.join(FIG, "sec2d_mesh_study.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
