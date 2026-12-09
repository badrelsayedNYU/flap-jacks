r"""Review R4.1 (7 Dec 2026 brief): cross-check the controls lead's Dec 7 package (Python only; his MEX / Simulink are not run).

Inputs (read-only): incoming\controls_20261207\Flap_Jacks_Controls_CFD_530rpm\results\CFD_validation.json,
  results\C2_1_step_replay.csv (his replay on the CFD time grid), results\SIL_comparison.csv;
  results\course\Case2_flap_TF\C2_timeseries_C2-1.csv (our original export).
(a) 1P values at 8.842 Hz from his JSON parameters (also done from the brief's A8 in review_R4_plant_sets.py).
(b) Replay of the C2-1 ramp through each of his three plants with the sampled CFD flap angle:
    - "ZOH 1 ms": flap angle held (previous value) on a 1 ms grid, plant discretized by ZOH at 1 ms, output read back at
      the CFD sample times (previous value) - our reading of his stated 1 ms ZOH;
    - "continuous": linear-interpolated input, scipy lsim at a 0.01 ms grid.
    R^2 = 1 - SS_res / SS_tot of the CFD delta (his `CFD_delta_Nm` column, checked against our export) over steps >= 20,
    as in his verify_cfd_replays.m (his replay is a continuous first-order-hold replay, not the 1 ms ZOH).
(c) C2-2 refit windows: in review_R7_divergence.py (refit_sensitivity_C2-2.csv); the brief's 'ending at 460' and
    'discard first revolution' windows are added here.
(d)-(f) conventions, 0.0115 origin, 11.85 scaling: printed and written to R4_controls_check.csv.
Output: results\review\R4_plant\data\R4_controls_check.csv, R4_replay_C2-1.csv; figure R4_replay_C2-1.png
Usage : .venv\Scripts\python.exe scripts\review_R4_controls_check.py
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import signal  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
SIM = ROOT + r"\incoming\controls_20261207\Flap_Jacks_Controls_CFD_530rpm"
OUT = ROOT + r"\results\review\R4_plant"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def tf_leadlag(K, b, tf, ti):
    return signal.TransferFunction([K * (1 + b) * ti, K], np.polymul([ti, 1], [tf, 1]))


def tf_fopdt(K, tau):
    return signal.TransferFunction([K], [tau, 1])          # delay 5.5e-8 s ignored (<< 1 ms)


def r2(y, yh):
    return 1 - np.sum((y - yh) ** 2) / np.sum((y - y.mean()) ** 2)


def main():
    V = json.load(open(SIM + r"\results\CFD_validation.json"))
    rep = pd.read_csv(SIM + r"\results\C2_1_step_replay.csv")
    ts = pd.read_csv(ROOT + r"\results\course\Case2_flap_TF\C2_timeseries_C2-1.csv")
    t = rep.time_from_ramp_ms.values / 1e3; d = rep.flap_deg.values; y = rep.CFD_delta_Nm.values
    # his CFD delta vs our export (hold moment from his JSON)
    ours = ts.M_oop_Nm.values[:len(rep)] - V["checks"]["C2_1_hold_moment_Nm"]
    rows = [dict(item="(b) his CFD_delta vs our C2-1 export minus his hold moment: max abs diff (N.m)",
                 value=float(np.max(np.abs(ours - y))), source="CFD / the controls lead")]
    F, S, O = V["requested_FOPDT"], V["step_lead_lag"], V["oneP_matched_lead_lag"]
    plants = {"FOPDT": (tf_fopdt(F["K"], F["tau"]), "FOPDT_delta_Nm", 0.903),
              "step lead-lag": (tf_leadlag(S["Kss"], S["b"], S["tf"], S["ti"]), "step_lead_lag_delta_Nm", 0.976),
              "1P-matched lead-lag": (tf_leadlag(O["Kss"], O["b"], O["tf"], O["ti"]), "oneP_match_delta_Nm", 0.807)}
    w = 2 * np.pi * 8.842
    rp = pd.DataFrame(dict(t_s=t, flap_deg=d, CFD_delta_Nm=y))
    for nm, (G, col, quoted) in plants.items():
        _, h = signal.freqresp(G, [w])
        rows.append(dict(item="(a) %s at 8.842 Hz: gain N.m/deg / phase deg" % nm,
                         value="%.5f / %+.2f" % (abs(h[0]), np.degrees(np.angle(h[0]))), source="hand calc from his JSON"))
        # ZOH 1 ms
        Gd = G.to_discrete(1e-3, method="zoh")
        tg = np.arange(t[0], t[-1] + 1e-3, 1e-3)
        ug = d[np.searchsorted(t, tg, side="right") - 1]
        _, yg = signal.dlsim(Gd, ug)
        yz = yg[:, 0][np.clip(np.searchsorted(tg, t, side="right") - 1, 0, len(tg) - 1)]
        # continuous
        tc = np.arange(t[0], t[-1], 1e-5)
        _, yc, _ = signal.lsim(G, np.interp(tc, t, d), tc - tc[0])
        yc = np.interp(t, tc, yc)
        rp[nm + " ZOH1ms"] = yz; rp[nm + " continuous"] = yc; rp[nm + " the controls lead"] = rep[col].values
        for lab, yy in (("ZOH 1 ms", yz), ("continuous", yc), ("The controls lead's own replay column", rep[col].values)):
            mk = rep.step.values >= 20   # the controls lead: steps >= 20, base = mean of steps 21-30 (verify_cfd_replays.m)
            rows.append(dict(item="(b) R2 %s, %s (steps >= 20, as the controls lead)" % (nm, lab), value=round(r2(y[mk], yy[mk]), 4),
                             source="replay vs CFD (the controls lead quotes %.3f)" % quoted))
    rp.to_csv(os.path.join(OUT, "data", "R4_replay_C2-1.csv"), index=False)
    rows += [
        dict(item="(d) input sign: + = trailing edge toward pressure side (his README; our C1_flap_sign_mapping.csv)", value="match", source="The controls lead / CFD"),
        dict(item="(d) output: one-blade M_oop, + downwind, about r = 0.060 m on the pitch axis (his load_cfd_controls.m reads C1_root_moments.csv M_oop_Nm and C2 exports)",
             value="match; rig strain-gauge radius = needed input (M at gauge radius r_g = M_oop + (0.060 - r_g) x F_flapwise)", source="The controls lead / CFD"),
        dict(item="(e) origin of 0.0115 N.m/deg", value="assumed; origin undocumented in his package (only quoted as 'former'); superseded by CFD",
             source="package search"),
        dict(item="(f) 47.1 x 0.0115 / 0.0457 (deg/(N.m))", value=round(47.1 * 0.0115 / 0.0457, 3), source="hand calc (the controls lead uses 11.85)"),
        dict(item="(f) loop gain P|G| at 1P: 47.1 x 0.0115 vs 11.85 x 0.04570", value="%.3f vs %.3f" % (47.1 * 0.0115, 11.85 * 0.04570), source="hand calc"),
    ]
    R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, "data", "R4_controls_check.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 120); print(R.to_string())

    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(1e3 * t, y, "k.", ms=3, label="CFD C2-1 (ΔM_oop)")
    for nm, c in zip(plants, ("#7f7f7f", "#1f5fa8", "#c0392b")):
        ax.plot(1e3 * t, rp[nm + " ZOH1ms"], color=c, lw=1.2, label="%s, our replay (ZOH 1 ms)" % nm)
        ax.plot(1e3 * t, rp[nm + " the controls lead"], "--", color=c, lw=0.9, label="%s, the controls lead's replay" % nm)
    ax.set_xlabel("time from ramp start, ms"); ax.set_ylabel("ΔM_oop, N·m"); ax.grid(alpha=0.3); ax.legend(fontsize=7.5, ncol=2)
    ax.set_title("R4.1b: C2-1 ramp replayed through the controls lead's three plants", fontsize=11)
    fig.text(0.99, 0.006, "CFD C2-1 (coarse mesh, Ansys Student licence); plants from the controls lead's CFD_validation.json", ha="right",
             fontsize=6.5, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "R4_replay_C2-1.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
