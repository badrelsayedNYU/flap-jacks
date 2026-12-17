r"""Course-track packaging (docs\RESULTS_DELIVERY.md sections 4-6): Critical_results_table.csv/.png, CFD_Summary.md and
Presentation_figures\ under results\course\, from the per-case outputs. Run after case1_deliverables.py, case2_post.py,
report_case2.py. Usage: python scripts\make_course_summary.py
"""
import json
import os
import re
import shutil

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
import pandas as pd  # noqa: E402

R = r"C:\FlapJacks_CFD\results\course"


def five_lines(report):
    t = open(report, encoding="utf-8").read()
    m = re.search(r"## 1\. Five-line summary\n(.*?)\n## 2\.", t, re.S)
    return m.group(1).strip() if m else "(see report)"


def main():
    c5 = pd.read_csv(os.path.join(R, r"Case5_fan_wall\data\C5_summary.csv"))
    c5 = c5[c5.plane_m == 1.5].set_index("run")
    I = pd.read_csv(os.path.join(R, r"Case1_steady_rotor\data\C1_integrated.csv")).set_index("run")
    S1 = json.load(open(os.path.join(R, r"Case1_steady_rotor\data\C1_summary.json")))
    S2 = json.load(open(os.path.join(R, r"Case2_moving_flap\data\C2_summary.json")))
    m, h = S2["metrics"], S2["hinge"]
    rows = []
    add = lambda *r: rows.append(dict(zip(["Case", "Quantity", "Value", "Unit", "Source", "Target / reference", "Pass/fail"], r)))  # noqa: E731
    for run, lab in (("C5-a-lo", "a (standard, low)"), ("C5-a-hi", "a (standard, high)"), ("C5-b-lo", "b (high-velocity, low)"), ("C5-b-hi", "b (high-velocity, high)")):
        add(5, "Mean speed at the rotor, 1.5 m, option %s" % lab, "%.2f" % c5.loc[run, "U_mean_m_s"], "m/s", "CFD", "5.0 (design) / 5.66 (rated)", "FAIL")
    add(5, "Usable core diameter (±10 %) at 1.5 m / 2.0 m (C5-a-hi)", "0.45 / 0.46", "m", "CFD", "rotor 1.26 m", "FAIL")
    add(5, "Flow per fan needed for 5.0 / 5.66 m/s", "%.0f / %.0f" % (c5.loc["C5-c-5p00", "flow_per_fan_CFM"], c5.loc["C5-c-5p66", "flow_per_fan_CFM"]),
        "CFM", "CFD", "box-fan free-air rating 2,000 / 2,390", "exceeds")
    add(5, "Turbulence intensity at the rotor plane (fan exit 10 % / 20 %)", "10.4 / 11.9", "%", "CFD (indicative)", "measure on the rig", "—")
    for run, lab, ref in (("C1-1", "D7", "BEM 0.390 / 0.826; Cp ≥ 0.30; Ct 0.692–0.846"), ("C1-4", "pitch +1.5°", "BEM 0.411 / 0.777")):
        add(1, "Cp / Ct at %s" % lab, "%.3f / %.3f" % (I.loc[run, "Cp"], I.loc[run, "Ct"]), "—", "CFD", ref, "FAIL (Cp −36 %, Ct above band)" if run == "C1-1" else "ΔCt matches BEM within 2.4 pts; ΔCp sign differs")
    TC = pd.read_csv(os.path.join(R, r"Case1_steady_rotor\data\C1_tsr_curve.csv")).set_index("run")
    add(1, "Cp at TSR 5 / 7 / 9 (C1-7 / C1-1 / C1-8)", "%.3f / %.3f / %.3f" % tuple(TC.loc[k, "Cp_CFD"] for k in ("C1-7", "C1-1", "C1-8")), "—", "CFD",
        "BEM %.3f / %.3f / %.3f" % tuple(TC.loc[k, "Cp_BEM"] for k in ("C1-7", "C1-1", "C1-8")), "FAIL (< 0.30 at all three)")
    add(1, "Ct at TSR 5 / 7 / 9 (C1-7 / C1-1 / C1-8)", "%.3f / %.3f / %.3f" % tuple(TC.loc[k, "Ct_CFD"] for k in ("C1-7", "C1-1", "C1-8")), "—", "CFD",
        "BEM %.3f / %.3f / %.3f" % tuple(TC.loc[k, "Ct_BEM"] for k in ("C1-7", "C1-1", "C1-8")), "—")
    TV = pd.read_csv(os.path.join(R, r"Case1_steady_rotor\data\C1_transition_vs_sst.csv")).set_index("quantity")
    add(1, "Fully turbulent SST vs Transition SST at D7 (C1-6 vs C1-1): ΔCp / ΔCt / ΔM_oop",
        "%+.1f / %+.1f / %+.1f" % (TV.loc["Cp", "diff_pct"], TV.loc["Ct", "diff_pct"], TV.loc["M_oop_Nm (root, 1 blade)", "diff_pct"]), "%", "CFD",
        "C1-1 torque band 4.8 %", "insensitive")
    add(1, "Steady flap gain ΔM_root,oop/Δδ (+10 / −10 / mean)", "%.4f / %.4f / %.4f" % (S1["flap_gain_pos"], S1["flap_gain_neg"], S1["flap_gain_mean"]),
        "N·m/deg", "CFD", "SIL 0.0115 (assumed); expected 0.01–0.025", "FLAG (3.1× SIL)")
    add(1, "Up/down flap asymmetry (− minus + side, over the mean; − side steeper)",
        "%.0f" % (100 * (S1["flap_gain_neg"] - S1["flap_gain_pos"]) / S1["flap_gain_mean"]), "%", "CFD", "—", "—")
    sp = {r["run"]: r for r in S1["specs"]}
    add(1, "Power change with flap +10° / −10°", "%+.1f / %+.1f" % (sp["C1-2"]["d_power_pct"], sp["C1-3"]["d_power_pct"]), "%", "CFD", "≤ 5 %", "FAIL")
    add(1, "Peak torsion change with flap +10° / −10° (aero only)", "%+.0f / %+.0f" % (sp["C1-2"]["d_peak_torsion_pct"], sp["C1-3"]["d_peak_torsion_pct"]), "%", "CFD", "≤ 10 %", "FAIL")
    HT = pd.read_csv(os.path.join(R, r"Case1_steady_rotor\data\C1_hinge_torsion.csv")).set_index("run")  # 7 Dec review, R5
    add(1, "Root torsion change with flap +10° / −10°, absolute (aero only; added 7 Dec review)", "%+.1f / %+.1f" % tuple(
        1e3 * (HT.loc[k, "torsion_root_Nm"] - HT.loc["C1-1", "torsion_root_Nm"]) for k in ("C1-2", "C1-3")), "mN·m", "CFD",
        "proposed |ΔT| ≤ 6 mN·m or twist ≤ 0.25° (CFD basis, 8 Dec); old 10 %% = %.2f mN·m" % (100 * abs(HT.loc["C1-1", "torsion_root_Nm"])),
        "AT LIMIT (twist needs the structures lead's GJ)")
    add(2, "Step response K, τ, τd (first-order + delay form)", "%.4f, %.2f, %.2f" % (m["K_Nm_per_deg"], m["tau_ms"], m["tau_d_ms"]), "N·m/deg, ms, ms", "CFD",
        "τ, τd below dt (0.63 ms)", "—")
    add(2, "Lead-lag model: K_ss / gain at 1P / τ_f / τᵢ", "%.4f / %.4f / %.1f / %.0f" % (m["model2_Kss_Nm_per_deg"], m["model2_initial_gain_Nm_per_deg"],
        m["model2_tau_fast_ms"], m["model2_tau_inflow_ms"]), "N·m/deg, N·m/deg, ms, ms", "CFD", "SIL 0.0115 N·m/deg", "FLAG")
    add(2, "Time to 63 % / 90 % (from ramp start)", "%.1f / %.1f" % (m["t63_ms"], m["t90_ms"]), "ms", "CFD", "1P period 113 ms", "—")
    add(2, "Hinge moment peak / RMS (aero only)", "%.2f / %.2f" % (1e3 * h["peak_Nm"], 1e3 * h["rms_Nm"]), "N·mm", "CFD", "D131MW, arm ≥ 8.97 mm", "—")
    SF = pd.read_csv(os.path.join(R, r"Case2_moving_flap\data\C2_sine_fit_C2-2.csv")).set_index("quantity")
    fs = SF.loc["M_oop_Nm"]
    add(2, "1P sinusoid ±10° (C2-2): M_oop gain / phase / amplitude ratio vs steady", "%.4f / %+.1f / %.2f" % (fs.gain_1P_per_deg, fs.phase_deg, fs.amplitude_ratio),
        "N·m/deg, deg, —", "CFD (steps 172–531; diverged at 532; collective flap)", "Theodorsen %.2f / %+.1f° (hand calc, k = 0.035)" % (fs.theodorsen_amplitude_ratio, fs.theodorsen_phase_deg),
        "FLAG (4.0× SIL)")
    add(2, "C2-2 second harmonic: M_oop / thrust / torque", "%.1f / %.1f / %.0f" % (SF.loc["M_oop_Nm", "second_harmonic_pct"], SF.loc["thrust_N", "second_harmonic_pct"],
        SF.loc["torque_Nm", "second_harmonic_pct"]), "%", "CFD", "—", "—")
    T = pd.DataFrame(rows); T.to_csv(os.path.join(R, "Critical_results_table.csv"), index=False, encoding="utf-8")
    import textwrap
    cw = [0.04, 0.27, 0.14, 0.1, 0.08, 0.2, 0.17]; chars = [4, 44, 22, 15, 12, 32, 27]
    txt = [[textwrap.fill(str(v), chars[j]) for j, v in enumerate(r)] for r in T.values]
    nl = [max(c.count("\n") + 1 for c in r) for r in txt]
    H = 0.30 * (sum(nl) + 1) + 1.2
    fig, ax = plt.subplots(figsize=(17, H)); ax.axis("off")
    tb = ax.table(cellText=txt, colLabels=T.columns, loc="upper center", cellLoc="left", colLoc="left", colWidths=cw)
    tb.auto_set_font_size(False); tb.set_fontsize(10)
    unit = 0.98 / (1.3 + sum(n + 0.3 for n in nl))
    for (i, j), cell in tb.get_celld().items():
        cell.set_height(unit * (1.3 if i == 0 else nl[i - 1] + 0.3))
        if i == 0:
            cell.set_facecolor("#0072B2"); cell.set_text_props(color="w", weight="bold")
        elif j == 6 and ("FAIL" in str(T.iloc[i - 1, 6]) or "FLAG" in str(T.iloc[i - 1, 6])):
            cell.set_facecolor("#f6d5d1")
    ax.set_title("FlapJacks CFD — critical results (course track)", weight="bold")
    ax.text(1.0, -0.01, "CFD: ANSYS Fluent, coarse mesh, Ansys Student licence · uniform axial inflow, no tilt or shear · sealed flap gaps (course track)",
            transform=ax.transAxes, ha="right", va="top", fontsize="small", style="italic")
    fig.savefig(os.path.join(R, "Critical_results_table.png"), dpi=300, bbox_inches="tight"); plt.close(fig)

    # presentation figures
    P = os.path.join(R, "Presentation_figures"); os.makedirs(P, exist_ok=True)
    sel = [("01_why_C1_flap_gain.png", r"Case1_steady_rotor\figures\C1_flap_gain.png"),
           ("02_C5_model_BC.png", r"Case5_fan_wall\screenshots\C5_model_BC.png"),
           ("03_C1_model_BC.png", r"Case1_steady_rotor\screenshots\C1_model_BC.png"),
           ("04_C2_model_BC.png", r"Case2_moving_flap\screenshots\C2_model_BC.png"),
           ("05_C1_mesh_section_r516.png", r"Case1_steady_rotor\screenshots\C1_mesh_section_r516.png"),
           ("06_critical_results_table.png", r"Critical_results_table.png"),
           ("07_C5_U_rotorplane_C5-b-hi_1p5m.png", r"Case5_fan_wall\screenshots\C5_U_rotorplane_C5-b-hi_1p5m.png"),
           ("08_C1_spanwise_vs_BEM.png", r"Case1_steady_rotor\figures\C1_spanwise_vs_BEM.png"),
           ("09_C1_wallshear_C1-1_suction.png", r"Case1_steady_rotor\screenshots\C1_wallshear_C1-1_suction.png"),
           ("10_C2_step_fit.png", r"Case2_moving_flap\figures\C2_step_fit.png"),
           ("11_C1_cp_ct_vs_tsr.png", r"Case1_steady_rotor\figures\C1_cp_ct_vs_tsr.png"),
           ("12_C2_theodorsen_C2-2.png", r"Case2_moving_flap\figures\C2_theodorsen_C2-2.png")]
    for dst, src in sel:
        shutil.copy(os.path.join(R, src), os.path.join(P, dst))

    # overall summary
    big = []
    for root, _, files in os.walk(r"C:\FlapJacks_CFD\data"):
        for f in files:
            if f.endswith((".cas.h5", ".dat.h5", ".msh.h5")):
                big.append(os.path.join(root, f))
    md = f"""# FlapJacks CFD summary (course track)

**What was run:**
- ANSYS Fluent 2026 R1 under the **Ansys Student licence** (cell cap 1,048,576, 4 cores).
- Coarse meshes, 159k–587k cells.
- Three cases:
  - **Case 5**, the fan-wall test rig (steady RANS, k-ω SST);
  - **Case 1**, the steady rotor (120° sector, rotating frame, Transition SST);
  - **Case 2**, the transient moving flap (dynamic mesh, the same sector).

All inflow is uniform and axial. The course-track blade has its hinge cove and flap-end gaps sealed. Every number below is labelled CFD, BEM, XFOIL, hand calc or assumed. Commands, checks and deviations are in `C:\\FlapJacks_CFD\\RUN_LOG.md`.

**Overall conclusions:**
- **Rotor targets at TSR 7 (CFD).** Cp 0.249 is short of ≥ 0.30, and Ct 0.901 is just above the NREL band (0.692–0.846). BEM (0.390 / 0.826) meets both. The CFD Cp shortfall comes from outboard pressure drag on this coarse mesh: the CFD absolute power is the weak number, and the differences between runs are the useful ones. A fully turbulent model (C1-6) changes Cp by only +3 %, and the CFD/BEM Cp ratio falls with TSR (0.73 / 0.64 / 0.44 at TSR 5 / 7 / 9), as excess profile drag would cause. *Revised (7 Dec review):* Transition SST predicts a laminar separation bubble that C1-6 does not have, but since the integrated loads barely change, the bubble is not the cause of the drag gap; the chordwise mesh (35–55 suction-side cells against Ansys's 100–150) is the leading candidate. *Revised (8 Dec):* XFOIL 6.99 gives section Cd 0.029–0.044 at Ncrit 9 at the CFD section α (r 0.35–0.60 m) against the CFD back-out's 0.062–0.076, and the CFD suction side does not recover pressure at the trailing edge (Cp −0.07 at x/c 0.95 vs +0.07 panel / XFOIL), in C1-1 and C1-6 alike: about half the CFD section drag is numerical. The CFD inflow is a quiet-tunnel case (Tu ≈ 0.07 % of W); the rig's 1.8–2.0 % makes a bubble unlikely there.
- **Flap gain (CFD).** 0.035 N·m/deg steady (Case 1), and {m['model2_Kss_Nm_per_deg']:.3f} steady to {m['model2_initial_gain_Nm_per_deg']:.3f} N·m/deg at 1P (Case 2 step model); the direct 1P sinusoid (C2-2) gives {fs.gain_1P_per_deg:.4f} N·m/deg at {fs.phase_deg:+.1f}° — **{m['model2_Kss_Nm_per_deg'] / 0.0115:.1f}–{fs.gain_1P_per_deg / 0.0115:.1f}× the SIL model's 0.0115 (assumed)**. Dynamic inflow lifts the 1P gain 29 % above the steady slope and cancels most of the 2D Theodorsen lag (−5°). The root moment responds within ≈ {m['t90_ms']:.0f} ms (t90); the rotor induction then relaxes it over about one revolution. *Added (7 Dec review, R4):* all Case 2 numbers are for **collective** flap motion (every blade together). For cyclic IPC a Pitt–Peters dynamic-inflow model (model, not CFD) puts the 1P gain at ≈ 0.64× the collective value (≈ 0.029 N·m/deg at D7 when anchored to C2-2); the model's absolute collective gain is 31 % below CFD, so this is an estimate, not a recommendation. At the rig speed (3.32 m/s) the 1P gains scale to ≈ 0.019 (collective) and ≈ 0.012 (cyclic) N·m/deg.
- **Fan wall (CFD).** No 3 × 3 box-fan wall reaches 5 m/s: the best option gives 3.3 m/s. About 2,600 CFM per fan would be needed (CFD with assumed fan curves).

## Case 5 — fan wall (`Case5_fan_wall\\Case5_report.md`)
{five_lines(os.path.join(R, r'Case5_fan_wall\\Case5_report.md'))}

## Case 1 — steady rotor (`Case1_steady_rotor\\Case1_report.md`)
{five_lines(os.path.join(R, r'Case1_steady_rotor\\Case1_report.md'))}

## Case 2 — moving flap (`Case2_moving_flap\\Case2_report.md`)
{five_lines(os.path.join(R, r'Case2_moving_flap\\Case2_report.md'))}

## Checks (pass/fail with numbers in each report, section 7)
| Case | Passed | Failed / flagged |
|---|---|---|
| 5 | Mesh, mass balance, calibration run (see report) | Target speed not reached with any fan option (rig limit, not a CFD failure) |
| 1 | Torque positive; y+ mean ≈ 2; Ct within 25 % (+9 %) of BEM; the structures lead's export integrates to 0.00 % | Cp −36 % vs BEM (waived, checkpoint 4); torque band 1.8–4.8 % (not flat to 0.5 %); flap gain FLAG; power/torsion spec FAIL |
| 2 | Smoke test (δ within 0.01°, axis within 0.01°); δ0 hold within {max(abs(c['diff_pct']) for c in S2['consistency']):.1f} % of C1-1; 1st vs 2nd-order time within 2 % (except τᵢ) | Residual drop per step < 2 orders; inflow tail not settled after 1.5 rev; C2-2 diverged (k) at step 532 of 540, fitted on the 2 clean cycles before it |

## Deviations (details in RUN_LOG and each report, section 8)
- Sealed hinge cove and flap-end gaps (course track).
- The CFD blade uses the turbine-correct twist (R3's twist is mirrored; option A).
- Spinner/tail-cone hub.
- Non-conformal periodic interface.
- Poor-mesh numerics on.
- Case 2 uses a dynamic-mesh UDF morph, not overset.
- Case 5 uses assumed fan curves, room and straightener losses.
- Optional runs (checkpoint 0 "unless time is left") C1-6/7/8 and C2-2 were run on 6–7 Dec. C2-2 diverged at step 532 of 540, so its fit uses 2 cycles instead of 3 after a 2-rev discard.

## Hand-offs
- **Structures (Case 3 FEM):** `Case1_pressure_for_Case3\\` — blade surface pressure and shear for C1-1, C1-2 and C1-5, plus a README (frame, units, integration check).
- **Controls:** `Case2_flap_TF\\` — the transfer function (requested form and recommended lead-lag), the time series and a README, plus the C2-2 1P sinusoid fit (`C2_sine_fit_C2-2.csv`, `C2_timeseries_C2-2.csv`). Also the Case 1 steady gain flag.
- **CAD and electronics (servo, hinge):** hinge moment peak {1e3 * h['peak_Nm']:.2f} N·mm and RMS {1e3 * h['rms_Nm']:.2f} N·mm (CFD, aerodynamic only), in `Case2_moving_flap\\data\\C2_hinge_summary.csv`; Case 1 hinge moments in `Case1_steady_rotor\\data\\C1_hinge_torsion.csv`.
- **Rig team:** `Case5_inflow\\` and the Case 5 fan-sizing numbers.

## Critical results
`Critical_results_table.csv` / `.png`. Slide figures are in `Presentation_figures\\`, numbered in slide order. The workload slide is still to be written.

## Large files kept locally (not uploaded)
""" + "\n".join("- `%s` (%.0f MB)" % (b, os.path.getsize(b) / 1e6) for b in sorted(big)) + """

## Revisions (7 Dec review)
Original CFD numbers are unchanged; details in `results\\review\\REVIEW_RESPONSE.md`.
- Overall conclusions, rotor targets: the laminar bubble is no longer given as the cause of the Cp shortfall (review R1 verdict (a)); mesh resolution named as the leading candidate (R2.3); CFD-vs-rig inflow turbulence added (R3).
- Overall conclusions, flap gain: the collective-vs-cyclic caveat and the rig-speed gains added (R4, model anchored to CFD).
- Case 1 item 2 follows the revised Case 1 report.
- Critical results table: absolute root-torsion row added (R5); the C2-2 row is marked as collective flap.

## Revisions (8 Dec review follow-up)
- Rotor targets: XFOIL 6.99 drag and the panel-app Cp check added (R2.1-R2.2); the CFD drag excess is called mostly numerical.
- Critical results table: the absolute torsion row now uses the CFD basis chosen on 8 Dec (proposed |ΔT| ≤ 6 mN·m or twist ≤ 0.25°); status AT LIMIT, twist needs the structures lead's GJ.
"""
    open(os.path.join(R, "CFD_Summary.md"), "w", encoding="utf-8").write(md)
    print("wrote Critical_results_table.csv/.png, CFD_Summary.md, Presentation_figures (%d)" % len(sel))


if __name__ == "__main__":
    main()
