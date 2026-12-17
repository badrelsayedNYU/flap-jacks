r"""BEM study, steps 4-5 (9 Dec 2026), on inputs\flapjacks_bem.py (imported, unchanged).

Step 4, thrust overshoot: collective pitch 0 to +3 deg in 0.5 deg steps at TSR 7 for
   A  original setup (5.7 m/s, table blade, Nov 30 polars 50k + 70k)  -> the case the plan's "Ct 0.853" comes from
   E  D7, CFD blade (hub 0.130 m, +0.19 deg), XFOIL set 30k-85k Ncrit 5       (bem_steps_1to3.py case E)
   F  RIG 3.3 m/s, same blade and polars, TSR 7 (350 rpm)
   Pass = Ct in 0.692-0.846 and Cp >= 0.30. dCt at +1.5 deg is compared with CFD C1-4 (-11.0 %).
Step 5, flap model: flapped XFOIL polars (hinge x/c 0.794) on the flap elements, clean polars elsewhere. Flap -10..+10 deg
   in 2.5 deg steps. Flap span 73-91 % R (r 0.46-0.57 m, the CFD/R3 flap; updated 9 Dec); an element is
   flapped if its mid-point is inside. RIG also at 320 rpm (TSR 6.4, the controls cases). D7 uses the Ncrit 5 set (30k-85k); RIG uses the Ncrit 1 rig set (20k-50k), both
   at TSR 7. Output: root out-of-plane (flapwise) moment per blade about the rotor axis, M = sum(dT/B * r), and its slope.
   How the per-element polar is chosen: flapjacks_bem.solve_element is wrapped (it receives r), the solver is unchanged.
Air rho 1.225 (matches the CFD; 9 Dec), nu 1.5e-5.
Outputs: bem\results\bem_pitch_sweep.csv, bem_flap_sweep.csv, bem_flap_gain.csv; figures\bem_pitch_sweep.png, bem_flap_gain.png
"""
import glob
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

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "inputs"))
import flapjacks_bem as fb  # noqa: E402

RES = os.path.join(ROOT, "bem", "results")
BLADE = os.path.join(ROOT, "inputs", "FlapJacks_blade_stations_from_qpr.csv")
POLS = os.path.join(ROOT, "xfoil", "2 - XFOIL polars")
OLD_POL = [os.path.join(ROOT, "inputs", "sd7062_re50k.pol"), os.path.join(ROOT, "inputs", "sd7062_re70k.pol")]
N5 = sorted(glob.glob(os.path.join(POLS, "sd7062_re*k.pol")))
N1 = sorted(glob.glob(os.path.join(POLS, "sd7062_re*k_n1.pol")))
RHO, NU, B, NEL, TSR = 1.225, 1.5e-5, 3, 60, 7.0
TSR_320 = 320 * 2 * np.pi / 60 * 0.63 / 3.3     # RIG controls point, 320 rpm at 3.3 m/s
SPANS = {"73-91 % R (CFD flap, r 0.46-0.57 m)": (0.46, 0.57)}
DELTAS = [-10, -7.5, -5, -2.5, 0, 2.5, 5, 7.5, 10]
CFD_GAIN, SIL_GAIN = 0.0354, 0.0115
CFD_M0 = 2.128   # CFD C1-1 root M_oop per blade, N*m (rho 1.225)

_orig_solve = fb.solve_element


def blade(hub=None, off=0.0):
    r, c, tw, R, Rhub = fb.read_blade(BLADE, None, hub)
    return r, c, tw + off, R, Rhub


def pset(files, r, c, R, Rhub):
    AR = min((R - Rhub) / np.mean(c), 50.0); cdmax = 1.11 + 0.018 * AR
    ps = []
    for f in files:
        a, cl, cd, Re = fb.read_polar(f, None)
        ps.append(fb.Polar360(a, cl, cd, Re, cdmax, os.path.basename(f)))
    return fb.PolarSet(ps)


def run(bl, polars, V, pitch=0.0, flap=None, tsr=TSR):
    """flap = (r0, r1, PolarSet) puts the flapped polar set on elements with r0 <= r <= r1."""
    r, c, tw, R, Rhub = bl
    if flap is not None:
        r0, r1, fp = flap

        def solve(ri, *a):
            a = list(a)
            if r0 <= ri <= r1:
                a[7] = fp          # polar argument of solve_element(r, c, theta, V, Om, B, R, Rhub, polar, ...)
            return _orig_solve(ri, *a)
        fb.solve_element = solve
    try:
        s = fb.run_rotor(r, c, tw, R, Rhub, polars, V, tsr, pitch, B, RHO, NU, NEL, True, True)
    finally:
        fb.solve_element = _orig_solve
    sp = pd.DataFrame(s["span"])
    s["M_oop"] = float((sp.dT / B * sp.r).sum())
    s["n_flap_el"] = 0 if flap is None else int(((sp.r >= flap[0]) & (sp.r <= flap[1])).sum())
    return s


def flapped_files(suffix, d):
    tag = "f_%s%04.1f" % ("p" if d >= 0 else "m", abs(d))
    return sorted(glob.glob(os.path.join(POLS, "flapped", "sd7062_re*k%s_%s.pol" % (suffix, tag))))


def spanwise_check(bl, ps):
    """Where the flap gain comes from: dFn/d(delta) along the span, BEM (+10 vs -10, CFD flap span) vs CFD C1-2 vs C1-3."""
    D = os.path.join(ROOT, "results", "course", "Case1_steady_rotor", "data")
    c0 = pd.read_csv(os.path.join(D, "C1_spanwise_C1-3.csv")); c1 = pd.read_csv(os.path.join(D, "C1_spanwise_C1-2.csv"))
    r = c0.r_m.values; dF_cfd = (c1.Fn_N_per_m - c0.Fn_N_per_m).values / 20
    R, Rh = bl[3], bl[4]; dr = np.diff(Rh + (R - Rh) * np.sin(np.linspace(0, np.pi / 2, NEL + 1)))
    sp = {}
    for d in (-10, 10):
        s = run(bl, ps, 5.0, 0.0, (0.46, 0.57, pset(flapped_files("", d), *bl[:2], *bl[3:])))
        sp[d] = pd.DataFrame(s["span"])
    rb = sp[10].r.values; dF_bem = (sp[10].dT - sp[-10].dT).values / B / dr / 20
    S = pd.DataFrame(dict(r_m=r, dFn_ddelta_CFD=dF_cfd, dFn_ddelta_BEM=np.interp(r, rb, dF_bem)))
    S["source"] = "CFD C1-2/C1-3 spanwise Fn (coarse mesh, Student licence); BEM interpolated to the CFD bins"
    S.to_csv(os.path.join(RES, "bem_vs_cfd_flap_spanwise.csv"), index=False)
    ins = (r >= 0.46) & (r <= 0.57)
    m_c = np.trapezoid(dF_cfd * r, r); m_cin = np.trapezoid(np.where(ins, dF_cfd * r, 0), r)
    m_b = float(((sp[10].dT - sp[-10].dT) / B * sp[10].r).sum() / 20)
    print("Spanwise: CFD dM/ddelta %.4f (on the flap span %.4f, %.0f %%); BEM %.4f; on-flap dFn/ddelta mean CFD %.3f, BEM %.3f N/m/deg; "
          "BEM alpha change across +-10 on the flap %.2f deg" % (m_c, m_cin, 100 * m_cin / m_c, m_b, dF_cfd[ins].mean(),
          dF_bem[(rb >= 0.46) & (rb <= 0.57)].mean(), (sp[10].alpha - sp[-10].alpha)[(rb >= 0.46) & (rb <= 0.57)].mean()))


def main():
    os.makedirs(os.path.join(RES, "figures"), exist_ok=True)
    tab = blade(); cfdb = blade(0.130, 0.19)
    cases = {"A original (5.7 m/s, table, 50k+70k)": (tab, pset(OLD_POL, *tab[:2], *tab[3:]), 5.7),
             "E D7 (5.0 m/s, CFD blade, set 30k-85k Ncrit 5)": (cfdb, pset(N5, *cfdb[:2], *cfdb[3:]), 5.0),
             "F RIG (3.3 m/s, CFD blade, set 30k-85k Ncrit 5)": (cfdb, pset(N5, *cfdb[:2], *cfdb[3:]), 3.3),
             "F1 RIG (3.3 m/s, CFD blade, rig set Ncrit 1)": (cfdb, pset(N1, *cfdb[:2], *cfdb[3:]), 3.3)}

    # ---- step 4
    rows = []
    for name, (bl, ps, V) in cases.items():
        for p in np.arange(0, 3.01, 0.5):
            s = run(bl, ps, V, p)
            rows.append(dict(case=name, V=V, pitch_deg=p, rpm=s["rpm"], Cp=s["Cp"], Ct=s["Ct"], power_W=s["P"], thrust_N=s["T"],
                             Ct_pass=0.692 <= s["Ct"] <= 0.846, Cp_pass=s["Cp"] >= 0.30, source="BEM"))
    P = pd.DataFrame(rows); P["both_pass"] = P.Ct_pass & P.Cp_pass
    P["dCt_pct_vs_0"] = P.groupby("case").Ct.transform(lambda x: 100 * (x / x.iloc[0] - 1))
    P["dCp_pct_vs_0"] = P.groupby("case").Cp.transform(lambda x: 100 * (x / x.iloc[0] - 1))
    P.to_csv(os.path.join(RES, "bem_pitch_sweep.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 50)
    print(P.drop(columns="source").round(4).to_string())
    for name in cases:
        q = P[(P.case == name) & P.both_pass]
        print("%-50s smallest passing pitch: %s" % (name, "%.1f deg" % q.pitch_deg.min() if len(q) else "none in 0-3 deg"))

    # ---- step 5
    frows = []
    for cname, suffix, (bl, ps, V), tsr in (("E D7 (TSR 7, 530.5 rpm)", "", cases["E D7 (5.0 m/s, CFD blade, set 30k-85k Ncrit 5)"], TSR),
                                            ("F1 RIG Ncrit 1 (TSR 7, 350 rpm)", "_n1", cases["F1 RIG (3.3 m/s, CFD blade, rig set Ncrit 1)"], TSR),
                                            ("F1 RIG Ncrit 1 (TSR 6.4, 320 rpm)", "_n1", cases["F1 RIG (3.3 m/s, CFD blade, rig set Ncrit 1)"], TSR_320)):
        fsets = {d: (ps if d == 0 else pset(flapped_files(suffix, d), *bl[:2], *bl[3:])) for d in DELTAS}
        for sname, (r0, r1) in SPANS.items():
            for d in DELTAS:
                s = run(bl, ps, V, 0.0, (r0, r1, fsets[d]), tsr)
                frows.append(dict(case=cname, V=V, TSR=tsr, rpm=s["rpm"], span=sname, flap_deg=d, n_flap_elements=s["n_flap_el"], M_oop_Nm=s["M_oop"],
                                  Cp=s["Cp"], Ct=s["Ct"], power_W=s["P"], thrust_N=s["T"], source="BEM"))
    F = pd.DataFrame(frows); F.to_csv(os.path.join(RES, "bem_flap_sweep.csv"), index=False)
    g = []
    for (cname, sname), q in F.groupby(["case", "span"], sort=False):
        q = q.set_index("flap_deg")
        k = np.polyfit(q.index, q.M_oop_Nm, 1)[0]
        g.append(dict(case=cname, span=sname, M0_Nm=q.M_oop_Nm[0], gain_fit_Nm_per_deg=k,
                      gain_plus_side=(q.M_oop_Nm[10] - q.M_oop_Nm[0]) / 10, gain_minus_side=(q.M_oop_Nm[0] - q.M_oop_Nm[-10]) / 10,
                      ratio_CFD_over_BEM=CFD_GAIN / k, ratio_BEM_over_SIL=k / SIL_GAIN,
                      dPower_pct_plus10=100 * (q.power_W[10] / q.power_W[0] - 1), dPower_pct_minus10=100 * (q.power_W[-10] / q.power_W[0] - 1),
                      n_flap_elements=q.n_flap_elements[0], source="BEM"))
    G = pd.DataFrame(g); G.to_csv(os.path.join(RES, "bem_flap_gain.csv"), index=False)
    print(F.drop(columns="source").round(4).to_string()); print(G.drop(columns="source").round(4).to_string())

    spanwise_check(cfdb, cases["E D7 (5.0 m/s, CFD blade, set 30k-85k Ncrit 5)"][1])

    # ---- figures
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(12, 4.6))
    cols = {"A": "0.5", "E": "#0072B2", "F": "#E69F00"}
    for name in cases:
        q = P[P.case == name]; col = cols[name[0]]; ls = "--" if name.startswith("F1") else "-"
        ax[0].plot(q.pitch_deg, q.Ct, "o" + ls, color=col, ms=4, label=name)
        ax[1].plot(q.pitch_deg, q.Cp, "o" + ls, color=col, ms=4, label=name)
    ax[0].axhspan(0.692, 0.846, color="#009E73", alpha=0.08, label="Ct target 0.692–0.846")
    ax[1].axhline(0.30, color="#009E73", ls=":", label="Cp ≥ 0.30")
    ax[0].set_ylabel("Ct at TSR 7"); ax[1].set_ylabel("Cp at TSR 7")
    for a in ax:
        a.set_xlabel("collective pitch, deg"); a.grid(alpha=0.3); a.legend(fontsize="x-small")
    fig.suptitle("BEM step 4: collective pitch sweep at TSR 7 (BEM)")
    fig.text(0.01, 0.01, "BEM flapjacks_bem.py, 60 elements, ρ 1.225. CFD C1-4 (+1.5°) gave ΔCt −11.0 %.", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(RES, "figures", "bem_pitch_sweep.png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(figsize=hs.fs(7.5, 4.8))
    for (cname, sname), q in F.groupby(["case", "span"], sort=False):
        col = "#0072B2" if cname.startswith("E") else "#E69F00"; ls = "--" if "320" in cname else "-"
        k = G[(G.case == cname) & (G.span == sname)].gain_fit_Nm_per_deg.iloc[0]
        ax.plot(q.flap_deg, q.M_oop_Nm - q.M_oop_Nm[q.flap_deg == 0].iloc[0], "o" + ls, color=col, ms=4,
                label="BEM %s: %.4f N·m/deg" % (cname, k))
    d = np.array([-10, 10])
    ax.plot(d, CFD_GAIN * d, "k-", lw=1.5, label="CFD Case 1 steady (D7): 0.0354 N·m/deg")
    ax.plot([-10, 0, 10], [1.755 - CFD_M0, 0, 2.462 - CFD_M0], "k^", ms=7, label="CFD C1-3 / C1-1 / C1-2 (coarse mesh, Student licence)")
    ax.plot(d, SIL_GAIN * d, color="0.5", ls=":", label="SIL/controls model 0.0115 N·m/deg (assumed)")
    ax.set_xlabel("flap δ, deg (+ = TE down)"); ax.set_ylabel("Δ root out-of-plane moment per blade, N·m")
    ax.grid(alpha=0.3); ax.legend(fontsize="x-small", loc="upper left")
    ax.set_title("BEM step 5: flap authority, root M_oop vs flap angle (flap 73–91 % R)")
    fig.text(0.01, 0.01, "BEM with XFOIL flapped polars (hinge x/c 0.794) on the flap elements (r 0.46–0.57 m); ρ 1.225 (BEM and CFD).", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(RES, "figures", "bem_flap_gain.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
