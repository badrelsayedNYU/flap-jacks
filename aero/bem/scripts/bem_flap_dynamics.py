r"""Flap dynamics with the unsteady BEM (10 Dec 2026): flap step and 1P flap motion, collective and cyclic.

Two uses:
- R4.7 (in place of an OpenFAST check): collective flap step 0 -> +10 deg, fitted with the same lead-lag model as the
  CFD C2-1 long run (scripts\case2_post.py), so K_ss, b and tau_i can be compared.
- R4.3 (cyclic plant without the full-rotor CFD run C2-3): 1P gain for collective flap (all blades in phase) and for
  cyclic flap (delta_b = A cos psi_b, fixed in space, the IPC case), compared with the Pitt-Peters strip model of the
  8 Dec review (results\review\R4_plant\data\R4_model_summary.csv) and the CFD C2-2 collective 1P gain.

Model: bem_unsteady.py's rotor (CFD blade, 30 elements, steady BEM induction tables, Oye two-time-constant dynamic
inflow), plus:
- flapped XFOIL polars (hinge x/c 0.794; -10..+10 deg in 2.5 deg steps) on the elements whose mid-point lies in
  r 0.46-0.57 m, interpolated linearly in delta; induction tables per delta on those elements;
- the dynamic-inflow filter in the fixed frame: each annulus's quasi-steady induced velocity is split into multiblade
  (Coleman) components, mean + cos psi + sin psi (exact for 3 blades), each filtered with Oye's tau1/tau2, then
  rebuilt per blade. A load pattern fixed in space (cyclic flap) then builds a fixed tilt of the inflow, as the real
  wake does. The per-blade (rotating-frame) filter of bem_unsteady.py is run too, for comparison.
Not modelled: shed-wake lag (Theodorsen; the CFD's fast lag of ~1 ms), dynamic stall, hinge gaps.
Azimuth step 1 deg. Operating points D7 (5.0 m/s, 530.5 rpm, Ncrit 5 polars), RIG 350 and 320 rpm (3.3 m/s, Ncrit 1).
Outputs: bem\results\bem_flap_step_fits.csv, bem_flap_1P_gains.csv, timeseries\bem_flapstep_<op>.csv,
         figures\bem_flap_step.png, bem_flap_1P.png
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
from scipy.optimize import least_squares  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "inputs"))
sys.path.insert(0, os.path.join(ROOT, "bem", "scripts"))
import flapjacks_bem as fb  # noqa: E402
import bem_unsteady as bu  # noqa: E402

RES = os.path.join(ROOT, "bem", "results")
POLS = os.path.join(ROOT, "xfoil", "2 - XFOIL polars", "flapped")
FLAP_SPAN = (0.46, 0.57)
DELTAS = np.arange(-10.0, 10.01, 2.5)
DPSI = np.radians(1.0)
NEL, B = bu.NEL, bu.B
OPS = {"D7": dict(bu.OPS["D7"], suffix=""), "RIG350": dict(bu.OPS["RIG350"], suffix="_n1"),
       "RIG320": dict(bu.OPS["RIG320"], suffix="_n1")}
# CFD references (C2-1 long refit, C2-2) and the review's Pitt-Peters model (R4_model_summary.csv)
CFD = dict(K_ss=0.0325, b=0.27, tau_i=0.078, initial=0.0414, fopdt_K=0.0340, G1P_C21=0.0410, G1P_C22=0.0457,
           phase_C22=-0.64)


def flapped_files(suffix, d):
    tag = "f_%s%04.1f" % ("p" if d >= 0 else "m", abs(d))
    return sorted(glob.glob(os.path.join(POLS, "sd7062_re*k%s_%s.pol" % (suffix, tag))))


class FlapRotor(bu.Rotor):
    def __init__(self, op):
        super().__init__(op)
        self.fl = (self.r >= FLAP_SPAN[0]) & (self.r <= FLAP_SPAN[1])
        jf = np.where(self.fl)[0]
        R, Rh = self.R, self.Rh
        AR = min((R - Rh) / np.mean(self.c), 50.0); cdmax = 1.11 + 0.018 * AR
        nd = len(DELTAS)
        self.cl_d = np.repeat(self.cl[None], nd, 0); self.cd_d = np.repeat(self.cd[None], nd, 0)
        self.a_d = np.repeat(self.a_t[None], nd, 0); self.ap_d = np.repeat(self.ap_t[None], nd, 0)
        for m, d in enumerate(DELTAS):
            if d == 0:
                continue
            files = flapped_files(op["suffix"], d)
            ps = []
            for f in files:
                a, cl, cd, Re = fb.read_polar(f, None); ps.append(fb.Polar360(a, cl, cd, Re, cdmax, f))
            pset = fb.PolarSet(ps)
            for j in jf:
                for k, a in enumerate(self.ag):
                    self.cl_d[m, j, k], self.cd_d[m, j, k] = pset(a, self.Re[j])
                for i, un in enumerate(self.un_g):
                    for k, ut in enumerate(self.ut_g):
                        Om_eff = (self.Om * self.r[j] + ut) / self.r[j]
                        q = fb.solve_element(self.r[j], self.c[j], self.th[j], un, Om_eff, B, R, Rh, pset, self.Re[j],
                                             True, True)
                        self.a_d[m, j, i, k], self.ap_d[m, j, i, k] = (q["a"], q["ap"]) if q else (0.0, 0.0)
        # the 30 sine-spaced elements are wider than the flap edges allow: weight each flapped element's tables by the
        # fraction of its width inside r 0.46-0.57 m (without this the flapped span is 0.14 m instead of 0.11 m)
        e0, e1 = self.r - self.dr / 2, self.r + self.dr / 2
        self.frac = np.clip((np.minimum(e1, FLAP_SPAN[1]) - np.maximum(e0, FLAP_SPAN[0])) / self.dr, 0, 1)
        for T in (self.cl_d, self.cd_d, self.a_d, self.ap_d):
            f = self.frac.reshape((1, NEL) + (1,) * (T.ndim - 2))
            T[:] = (1 - f) * T[DELTAS.tolist().index(0.0)][None] + f * T
        self.n_flap_el = len(jf)
        self.flap_span_eff = float((self.frac * self.dr).sum())

    def _dinterp(self, delta):
        """delta (B,) -> lower table index and weight."""
        f = np.clip((delta - DELTAS[0]) / 2.5, 0, len(DELTAS) - 1.0001)
        m0 = f.astype(int)
        return m0, f - m0

    def qs_flap(self, un, ut, delta):
        m0, w = self._dinterp(delta)
        fi = np.clip((un - self.un_g[0]) / (self.un_g[1] - self.un_g[0]), 0, len(self.un_g) - 1.001)
        fk = np.clip((ut - self.ut_g[0]) / (self.ut_g[1] - self.ut_g[0]), 0, len(self.ut_g) - 1.001)
        i0 = fi.astype(int); k0 = fk.astype(int); wi = fi - i0; wk = fk - k0
        J = np.broadcast_to(np.arange(NEL), un.shape)
        M = np.broadcast_to(m0[:, None], un.shape); Wd = w[:, None]
        out = []
        for T in (self.a_d, self.ap_d):
            def bil(mm):
                return (T[mm, J, i0, k0] * (1 - wi) * (1 - wk) + T[mm, J, i0 + 1, k0] * wi * (1 - wk)
                        + T[mm, J, i0, k0 + 1] * (1 - wi) * wk + T[mm, J, i0 + 1, k0 + 1] * wi * wk)
            out.append(bil(M) * (1 - Wd) + bil(M + 1) * Wd)
        return out

    def polar_flap(self, alpha, delta):
        m0, w = self._dinterp(delta)
        k = np.clip((alpha - self.ag[0]) / (self.ag[1] - self.ag[0]), 0, len(self.ag) - 1.001)
        k0 = k.astype(int); wk = k - k0
        J = np.broadcast_to(np.arange(NEL), alpha.shape)
        M = np.broadcast_to(m0[:, None], alpha.shape); Wd = w[:, None]
        res = []
        for T in (self.cl_d, self.cd_d):
            def lin(mm):
                return T[mm, J, k0] * (1 - wk) + T[mm, J, k0 + 1] * wk
            res.append(lin(M) * (1 - Wd) + lin(M + 1) * Wd)
        return res

    def simulate_flap(self, delta_fn, nrev, frame="fixed"):
        """delta_fn(t, psi (B,)) -> flap angle per blade (deg). Uniform axial wind V. frame: 'fixed' (multiblade
        filter) or 'blade' (per-blade filter, as bem_unsteady.py)."""
        V0, R, Om = self.V, self.R, self.Om
        dt = DPSI / Om; n = int(round(nrev * 2 * np.pi / DPSI))
        rr = self.r[None, :]
        ut = np.zeros((B, NEL)); u = V0 * np.ones((B, NEL))
        st = None
        T_, M_, D_, P_ = [], [], [], []
        for it in range(n):
            t = it * dt; psi = Om * t + np.arange(B) * 2 * np.pi / B
            delta = delta_fn(t, psi)
            a, ap = self.qs_flap(u, ut, delta)
            wqs = a * u
            if frame == "fixed":
                c, s_ = np.cos(psi)[:, None], np.sin(psi)[:, None]
                x = np.stack([wqs.mean(0), (2 / B) * (wqs * c).sum(0), (2 / B) * (wqs * s_).sum(0)])  # (3, NEL)
                am = np.minimum(a.mean(0), 0.5)[None, :]
            else:
                x = wqs; am = np.minimum(a, 0.5)
            if st is None:
                st = dict(prev=x.copy(), int=x.copy(), qs_prev=x.copy())
            tau1 = 1.1 / (1 - 1.3 * am) * R / V0
            tau2 = (0.39 - 0.26 * (rr / R) ** 2) * tau1
            H = x + 0.6 * tau1 * (x - st["qs_prev"]) / dt
            st["int"] = H + (st["int"] - H) * np.exp(-dt / tau1)
            w = st["int"] + (st["prev"] - st["int"]) * np.exp(-dt / tau2)
            st["prev"], st["qs_prev"] = w, x
            if frame == "fixed":
                w = w[0][None, :] + w[1][None, :] * np.cos(psi)[:, None] + w[2][None, :] * np.sin(psi)[:, None]
            vax = u - w; vt = Om * rr * (1 + ap) + ut
            phi = np.arctan2(vax, vt); W2 = vax ** 2 + vt ** 2
            cl, cd = self.polar_flap(phi - self.th[None, :], delta)
            q = 0.5 * bu.RHO * W2 * self.c[None, :] * self.dr[None, :]
            Fn = q * (cl * np.cos(phi) + cd * np.sin(phi))
            T_.append(t); M_.append((Fn * rr).sum(1)); D_.append(delta.copy()); P_.append(psi.copy())
        return np.array(T_), np.array(M_), np.array(D_), np.array(P_)


def fopdt(t, u_fun, K, tau, td):
    """y' = (K u(t - td) - y)/tau (same as scripts\\case2_post.py)."""
    tt = np.arange(t[0], t[-1] + 1e-12, (t[1] - t[0]) / 20)
    u = u_fun(tt - td); y = np.zeros_like(tt); h = tt[1] - tt[0]; a = np.exp(-h / max(tau, 1e-6))
    for i in range(1, len(tt)):
        y[i] = a * y[i - 1] + (1 - a) * K * 0.5 * (u[i] + u[i - 1])
    return np.interp(t, tt, y)


def fit_step(t, y, dfun, amp):
    """FOPDT and the fast-lag + inflow lead-lag model of case2_post.py, fitted to dM(t)."""
    final = y[-1]
    best = None
    for tau0 in (0.5e-3, 3e-3, 15e-3):
        s = least_squares(lambda p: fopdt(t, dfun, *p) - y, [final / amp, tau0, 0.5e-3],
                          bounds=([-1, 1e-5, 0], [1, 0.5, 0.05]))
        best = s if best is None or s.cost < best.cost else best
    K, tau, td = best.x
    r2 = 1 - np.sum((y - fopdt(t, dfun, K, tau, td)) ** 2) / np.sum((y - y.mean()) ** 2)

    def model2(p, tt):
        Kss, b, tauf, taui = p
        uf = fopdt(tt, dfun, 1.0, tauf, 0.0)
        ufun = lambda x: np.interp(x, tt, uf, left=0.0)  # noqa: E731
        return Kss * (uf + b * (uf - fopdt(tt, ufun, 1.0, taui, 0.0)))
    best2 = None
    for ti0 in (0.03, 0.1, 0.3):
        s2 = least_squares(lambda p: model2(p, t) - y, [final / amp, 0.25, 3e-3, ti0],
                           bounds=([-1, -0.9, 1e-5, 2e-3], [1, 5, 0.05, 2.0]))
        best2 = s2 if best2 is None or s2.cost < best2.cost else best2
    Kss, b, tauf, taui = best2.x
    yfit2 = model2(best2.x, t)
    r2b = 1 - np.sum((y - yfit2) ** 2) / np.sum((y - y.mean()) ** 2)
    w = 2 * np.pi * 8.842
    G = Kss * (1 + 1j * (1 + b) * taui * w) / ((1 + 1j * taui * w) * (1 + 1j * tauf * w))
    return dict(fopdt_K=K, fopdt_tau_ms=1e3 * tau, fopdt_R2=r2, K_ss=Kss, b=b, initial_gain=Kss * (1 + b),
                tau_f_ms=1e3 * tauf, tau_i_ms=1e3 * taui, model2_R2=r2b, G_8p84Hz=abs(G)), yfit2


def one_p(t, y, x, Om, nrev):
    """Complex 1P amplitudes of y and x over the last nrev revolutions (least squares on mean + cos + sin)."""
    m = t >= t[-1] - nrev * 2 * np.pi / Om
    A = np.column_stack([np.ones(m.sum()), np.cos(Om * t[m]), np.sin(Om * t[m])])
    cy = np.linalg.lstsq(A, y[m], rcond=None)[0]; cx = np.linalg.lstsq(A, x[m], rcond=None)[0]
    return (cy[1] - 1j * cy[2]), (cx[1] - 1j * cx[2]), cy[0]


def main():
    os.makedirs(os.path.join(RES, "timeseries"), exist_ok=True)
    step_rows, g_rows, plots = [], [], {}
    pp = pd.read_csv(os.path.join(ROOT, r"results\review\R4_plant\data\R4_model_summary.csv"))
    pp_d7 = pp.iloc[0]; pp_rig = pp.iloc[3]
    for opn, op in OPS.items():
        rot = FlapRotor(op)
        Om = rot.Om; Trev = 2 * np.pi / Om
        # ---- R4.7: collective step 0 -> +10 deg; ramp lasts the same fraction of a revolution as C2-1 (3.14 ms at D7)
        t_ramp = 5 * 6.2832e-4 * 530.5 / op["rpm"]; t0 = 1.0 * Trev
        dstep = lambda tt, t0=t0, tr=t_ramp: 10.0 * np.clip((np.asarray(tt) - t0) / tr, 0, 1)  # noqa: E731
        t, M, D, P = rot.simulate_flap(lambda tt, psi: dstep(tt) * np.ones(B), 17.0, "fixed")
        y = M[:, 0] - M[t < t0, 0][-1]
        # true steady gain: constant flap from the start (no dynamics), +10 vs 0
        m_s = [rot.simulate_flap(lambda tt, psi, d=d: d * np.ones(B), 3.0, "fixed")[1][-1, 0] for d in (0.0, 10.0)]
        K_true = (m_s[1] - m_s[0]) / 10
        nrev1 = int(Trev / (t[1] - t[0]))
        for win, nrev in (("4 rev after the step (as CFD C2-1 long)", 4), ("16 rev after the step", 16)):
            k = (t >= t0 - 0.002) & (t <= t0 + nrev * Trev)
            fit, yfit = fit_step(t[k], y[k], dstep, 10.0)
            step_rows.append(dict(op=opn, V=op["V"], rpm=op["rpm"], mode="collective", window=win, ramp_ms=1e3 * t_ramp,
                                  flap_span_eff_m=rot.flap_span_eff, steady_gain_true=K_true,
                                  dM_last_rev_Nm=float(y[k][-nrev1:].mean()), **fit,
                                  source="BEM (unsteady, Oye dynamic inflow, multiblade filter)"))
            if nrev == 4:
                plots[opn] = (t - t0, y, np.where(k, np.interp(t, t[k], yfit), np.nan), fit)
        pd.DataFrame(dict(t_s=t, delta_deg=D[:, 0], M_oop_b1_Nm=M[:, 0], dM_Nm=y)).to_csv(
            os.path.join(RES, "timeseries", "bem_flapstep_%s.csv" % opn), index=False)
        # cyclic step (IPC plant in the Coleman frame): delta_b = 10 deg * ramp * cos psi_b, output the tilt moment
        # M_tilt = (2/B) sum_b dM_b cos psi_b, per degree of cyclic amplitude
        t, M, D, P = rot.simulate_flap(lambda tt, psi: dstep(tt) * np.cos(psi), 17.0, "fixed")
        M0 = M[t < t0][-nrev1:].mean(0)
        yc = (2 / B) * ((M - M0) * np.cos(P)).sum(1)
        for win, nrev in (("4 rev after the step", 4), ("16 rev after the step", 16)):
            k = (t >= t0 - 0.002) & (t <= t0 + nrev * Trev)
            fit, _ = fit_step(t[k], yc[k], dstep, 10.0)
            step_rows.append(dict(op=opn, V=op["V"], rpm=op["rpm"], mode="cyclic (Coleman tilt)", window=win,
                                  ramp_ms=1e3 * t_ramp, flap_span_eff_m=rot.flap_span_eff,
                                  dM_last_rev_Nm=float(yc[k][-nrev1:].mean()), **fit,
                                  source="BEM (unsteady, Oye dynamic inflow, multiblade filter)"))
        pd.DataFrame(dict(t_s=t, delta_amp_deg=dstep(t), M_tilt_Nm=yc)).to_csv(
            os.path.join(RES, "timeseries", "bem_cyclicstep_%s.csv" % opn), index=False)
        # ---- R4.3: 1P collective vs cyclic, amplitudes 10 and 2.5 deg; fixed-frame and per-blade inflow filters
        for amp in (10.0, 2.5):
            for mode in ("collective", "cyclic"):
                for frame in ("fixed", "blade"):
                    if mode == "collective":
                        dfn = lambda tt, psi, A=amp: A * np.sin(Om * tt) * np.ones(B)  # noqa: E731
                    else:
                        dfn = lambda tt, psi, A=amp: A * np.cos(psi)  # noqa: E731,E501  fixed in space (IPC)
                    t, M, D, P = rot.simulate_flap(dfn, 10.0, frame)
                    gains = []
                    for b_ in range(B):
                        cy, cx, m0 = one_p(t, M[:, b_], D[:, b_], Om, 3)
                        gains.append(cy / cx)
                    G = np.mean(gains)
                    g_rows.append(dict(op=opn, V=op["V"], rpm=op["rpm"], f1P_Hz=op["rpm"] / 60, mode=mode, amp_deg=amp,
                                       inflow_filter=frame, G1P_Nm_per_deg=abs(G), phase_deg=np.degrees(np.angle(G)),
                                       blade_spread_pct=100 * (max(abs(g) for g in gains) / min(abs(g) for g in gains) - 1),
                                       source="BEM (unsteady)"))
        print(opn, "done")
    S = pd.DataFrame(step_rows); S.to_csv(os.path.join(RES, "bem_flap_step_fits.csv"), index=False)
    G = pd.DataFrame(g_rows)
    # reference rows
    ref = [dict(op="D7", mode="collective", G1P_Nm_per_deg=CFD["G1P_C22"], phase_deg=CFD["phase_C22"], amp_deg=10,
                inflow_filter="", source="CFD C2-2 (sector, collective)"),
           dict(op="D7", mode="collective", G1P_Nm_per_deg=pp_d7.col_1P_Nm_deg, phase_deg=pp_d7.col_1P_phase_deg,
                inflow_filter="", source="model (Pitt-Peters strip, 8 Dec review)"),
           dict(op="D7", mode="cyclic", G1P_Nm_per_deg=pp_d7.cyc_1P_Nm_deg, phase_deg=pp_d7.cyc_1P_phase_deg,
                inflow_filter="", source="model (Pitt-Peters strip, 8 Dec review)"),
           dict(op="RIG350", mode="collective", G1P_Nm_per_deg=pp_rig.col_1P_Nm_deg, phase_deg=pp_rig.col_1P_phase_deg,
                inflow_filter="", source="model (Pitt-Peters strip, 8 Dec review; 352 rpm)"),
           dict(op="RIG350", mode="cyclic", G1P_Nm_per_deg=pp_rig.cyc_1P_Nm_deg, phase_deg=pp_rig.cyc_1P_phase_deg,
                inflow_filter="", source="model (Pitt-Peters strip, 8 Dec review; 352 rpm)")]
    G = pd.concat([G, pd.DataFrame(ref)], ignore_index=True)
    G.to_csv(os.path.join(RES, "bem_flap_1P_gains.csv"), index=False)
    pd.set_option("display.width", 250)
    print(S.drop(columns=["source"]).round(4).to_string())
    print(G.drop(columns=["source"]).round(4).to_string())

    # figures
    fig, ax = plt.subplots(1, 3, figsize=hs.fs(15, 4.4))
    for a_, (opn, (tt, y, yf, fit)) in zip(ax, plots.items()):
        a_.plot(1e3 * tt, y, color="#0072B2", lw=1.2, label="BEM ΔM (blade 1)")
        a_.plot(1e3 * tt, yf, "--", color="#D55E00", lw=1,
                label="fit: K_ss %.4f N·m/deg, b %.2f, τᵢ %.0f ms" % (fit["K_ss"], fit["b"], fit["tau_i_ms"]))
        if opn == "D7":
            ts = os.path.join(ROOT, r"results\course\Case2_moving_flap\data\C2_timeseries_C2-1-long.csv")
            if os.path.exists(ts):
                c = pd.read_csv(ts); hold = c[c.delta_deg == 0].M_oop_Nm.iloc[-5:].mean()
                tc = c.t_s - c.t_s[c.delta_deg > 0].iloc[0] + 6.2832e-4
                a_.plot(1e3 * tc, c.M_oop_Nm - hold, color="0.5", lw=0.8, label="CFD C2-1 long (per blade)")
        a_.set_xlim(-20, 1e3 * 4.2 * 60 / OPS[opn]["rpm"]); a_.set_xlabel("time from flap ramp start, ms"); a_.grid(alpha=0.3)
        a_.set_title("%s: collective flap step 0 → +10°" % opn); a_.legend(fontsize="small")
    ax[0].set_ylabel("Δ root out-of-plane moment, N·m")
    fig.text(0.01, 0.01, "BEM: Øye dynamic inflow (multiblade filter), XFOIL flapped polars on r 0.46–0.57 m, no shed-wake lag. "
             "CFD: Case 2 C2-1 long (coarse mesh, Student licence).", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(RES, "figures", "bem_flap_step.png"), dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=hs.fs(8.5, 7.5))
    sel = G[(G.amp_deg == 10) | (G.source != "BEM (unsteady)")]
    labels, vals, cols = [], [], []
    for _, r in sel.iterrows():
        lab = "%s %s\n%s" % (r.op, r["mode"], ("BEM, %s-frame inflow" % r.inflow_filter) if r.source == "BEM (unsteady)"
                             else r.source.split(" (")[0])
        labels.append(lab); vals.append(r.G1P_Nm_per_deg)
        cols.append({"CFD": "0.4", "model": "#CC79A7"}.get(r.source.split(" ")[0], "#0072B2" if r["mode"] == "collective" else "#E69F00"))
    ax.barh(range(len(vals)), vals, color=cols)
    ax.set_yticks(range(len(vals))); ax.set_yticklabels(labels, fontsize="x-small"); ax.invert_yaxis()
    ax.set_xlabel("1P flap gain, N·m per deg (root out-of-plane, per blade)"); ax.grid(alpha=0.3, axis="x")
    ax.set_title("1P flap gain: collective vs cyclic (±10°)")
    fig.text(0.01, 0.01, "Blue/orange: BEM (unsteady). Purple: Pitt–Peters strip model (8 Dec review). Grey: CFD C2-2.",
             fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(RES, "figures", "bem_flap_1P.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
