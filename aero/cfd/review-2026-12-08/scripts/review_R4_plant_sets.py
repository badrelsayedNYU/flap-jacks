r"""Review deliverable (7 Dec 2026 review, section 4): results\review\for_controls\ tables.

1. A8 check: reproduce the controls lead's three plants at 8.842 Hz from his README parameters (as quoted in the review, appendix A8;
   his package itself is not in the project) - FOPDT, step lead-lag and 1P-matched lead-lag. Must agree within 1 %.
2. plant_sets.csv: one row per plant and band (low / nominal / high), lead-lag form
       G(s) = K_ss (1 + (1 + b) tau_i s) / ((1 + tau_i s)(1 + tau_f s))   [N.m/deg]
   - "CFD D7 collective" = the controls lead's current 1P-matched plant (A8). Band: K_ss x 0.944 / 1.056, the Case 1 + and - side
     slopes (0.0334 / 0.0374 vs mean 0.0354, CFD).
   - model plants (review_R4_plant fits, R4_leadlag_fits.csv): nominal = model x CFD anchor (C2-2 1P gain / model
     collective 1P gain at D7 = 1.44); low = model as is (its absolute gain is 31 % below CFD); high = nominal x 1.056.
     Dynamics (b, tau_f, tau_i) are the model's, not CFD.
3. Copies: bode_collective_cyclic.csv (R4), refit_sensitivity_C2-2.csv (R7), disturbance_check.csv (R4.6 / R6).
Usage: .venv\Scripts\python.exe scripts\review_R4_plant_sets.py
"""
import os
import shutil

import numpy as np
import pandas as pd

ROOT = r"C:\FlapJacks_CFD"
REV = ROOT + r"\results\review"
OUT = REV + r"\for_controls"
F1 = 8.842


def leadlag(f, K, b, tf, ti):
    s = 2j * np.pi * f
    return K * (1 + (1 + b) * ti * s) / ((1 + ti * s) * (1 + tf * s))


def main():
    os.makedirs(OUT, exist_ok=True)
    # 1. A8 check
    s = 2j * np.pi * F1
    chk = [("FOPDT", 0.036067 * np.exp(-s * 5.522e-8) / (1 + s * 2.4797e-5), 0.03607, -0.08),
           ("step lead-lag", leadlag(F1, 0.029515, 0.378707, 0.417194e-3, 0.147353), 0.04054, 0.57),
           ("1P-matched lead-lag", leadlag(F1, 0.029515, 0.557446, 0.981553e-3, 0.147353), 0.04570, -0.64)]
    A8 = pd.DataFrame([dict(plant=n, mag_calc=abs(g), phase_calc_deg=np.degrees(np.angle(g)), mag_controls=m, phase_controls_deg=p,
                            mag_diff_pct=100 * (abs(g) / m - 1), phase_diff_deg=np.degrees(np.angle(g)) - p,
                            source="hand calc from the controls lead's README parameters (review A8)") for n, g, m, p in chk])
    A8.to_csv(os.path.join(REV, "R4_plant", "data", "R4_A8_check.csv"), index=False)
    print(A8.round(5).to_string())

    # 2. plant sets
    lo_c, hi_c = 0.0334 / 0.0354, 0.0374 / 0.0354
    F = pd.read_csv(REV + r"\R4_plant\data\R4_leadlag_fits.csv")
    anchor = 0.0457 / float(pd.read_csv(REV + r"\R4_plant\data\R4_model_summary.csv").iloc[0].col_1P_Nm_deg)
    rows = []
    def add(name, band, K, b, tf, ti, f1, src):
        g = leadlag(f1, K, b, tf, ti)
        rows.append(dict(plant=name, band=band, K_ss_Nm_deg=K, b=b, tau_f_s=tf, tau_i_s=ti, f1P_Hz=f1,
                         G1P_mag_Nm_deg=abs(g), G1P_phase_deg=np.degrees(np.angle(g)),
                         HF_gain_Nm_deg=K * (1 + b), source=src))
    for band, k in (("low", lo_c), ("nominal", 1.0), ("high", hi_c)):
        add("CFD D7 collective (The controls lead's current 1P-matched)", band, 0.029515 * k, 0.557446, 0.981553e-3, 0.147353, F1,
            "CFD (C2-1 step, 1P-matched to C2-2 by the controls lead); band from Case 1 +/- slopes (CFD)")
    MS = pd.read_csv(REV + r"\R4_plant\data\R4_model_summary.csv")
    exact = {("D7", "collective"): (MS.iloc[0].col_1P_Nm_deg, MS.iloc[0].col_1P_phase_deg),
             ("D7", "cyclic"): (MS.iloc[0].cyc_1P_Nm_deg, MS.iloc[0].cyc_1P_phase_deg),
             ("rig", "collective"): (MS.iloc[3].col_1P_Nm_deg, MS.iloc[3].col_1P_phase_deg),
             ("rig", "cyclic"): (MS.iloc[3].cyc_1P_Nm_deg, MS.iloc[3].cyc_1P_phase_deg)}
    for _, r in F.iterrows():
        mode = r["mode"]
        nm = "model %s %s" % ("D7" if r.condition == "D7" else "rig 3.32 m/s", mode)
        em, ep = exact[(r.condition, mode)]
        if mode == "cyclic":
            # The 0.1-30 Hz lead-lag fit misses the cyclic response at 1P by ~40 % (the fixed-frame inflow sees omega - Omega,
            # which is ~0 at 1P), so give a gain + fast lag matched to the exact model at 1P instead (no slow pole).
            tf = np.tan(np.radians(-ep)) / (2 * np.pi * r.f1P_Hz)
            K0 = em * abs(1 + 2j * np.pi * r.f1P_Hz * tf)
            for band, k in (("low", 1.0), ("nominal", anchor), ("high", anchor * hi_c)):
                add(nm + " (1P-matched gain + fast lag; valid near 1P only)", band, K0 * k, 0.0, tf, np.nan, r.f1P_Hz,
                    "model 1P value (review R4) %s" % ("as is" if band == "low" else "x CFD anchor %.3f" % anchor
                                                       + ("" if band == "nominal" else " x 1.056")))
                rows[-1]["G1P_mag_Nm_deg"] = abs(K0 * k / (1 + 2j * np.pi * r.f1P_Hz * tf))
                rows[-1]["G1P_phase_deg"] = -np.degrees(np.arctan(2 * np.pi * r.f1P_Hz * tf))
                rows[-1].update(model_exact_G1P_mag_Nm_deg=em * k, model_exact_G1P_phase_deg=ep, leadlag_fit_rms_err=np.nan)
            continue
        for band, k in (("low", 1.0), ("nominal", anchor), ("high", anchor * hi_c)):
            add(nm, band, r.K_ss * k, r.b, r.tau_f_s, r.tau_i_s, r.f1P_Hz,
                "model (Pitt-Peters + Theodorsen strip, review R4) %s" % ("as is" if band == "low" else "x CFD anchor %.3f" % anchor
                                                                         + ("" if band == "nominal" else " x 1.056")))
            pass
            rows[-1].update(model_exact_G1P_mag_Nm_deg=em * k, model_exact_G1P_phase_deg=ep, leadlag_fit_rms_err=r.rms_rel_err)
    P = pd.DataFrame(rows); P.to_csv(os.path.join(OUT, "plant_sets.csv"), index=False)
    pd.set_option("display.width", 250); print(P.drop(columns=["source"]).round(5).to_string())

    # 3. copies
    shutil.copy(REV + r"\R4_plant\data\bode_collective_cyclic.csv", os.path.join(OUT, "bode_collective_cyclic.csv"))
    shutil.copy(REV + r"\R7_C2-2_divergence\data\R7_contamination_check.csv", os.path.join(OUT, "refit_sensitivity_C2-2.csv"))
    shutil.copy(REV + r"\R6_rig\data\R4_disturbance_check.csv", os.path.join(OUT, "disturbance_check.csv"))
    print("anchor", anchor)


if __name__ == "__main__":
    main()
