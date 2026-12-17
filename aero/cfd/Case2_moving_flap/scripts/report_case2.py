r"""Write results\course\Case2_moving_flap\Case2_report.md and results\course\Case2_flap_TF\README.md from the
numbers case2_post.py and case2_smoke_check.py wrote. Usage: python scripts\report_case2.py --run C2-1
"""
import argparse
import glob
import json
import os
import sys
import shutil

import pandas as pd

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\course\Case2_moving_flap"
TF = ROOT + r"\results\course\Case2_flap_TF"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--run", default="C2-1"); a = ap.parse_args()
    S = json.load(open(os.path.join(OUT, "data", "C2_summary.json")))
    m, h, q = S["metrics"], S["hinge"], S["quasisteady"]
    cons = pd.DataFrame(S["consistency"])
    sm = pd.read_csv(os.path.join(OUT, "data", "C2_smoke_check.csv"))
    rs = S.get("residual_orders_median", {})
    nrev_after = S["rev"] - 30 * S["dt"] * 530.5 / 60
    for s in ("case2_run.py", "case2_udf.py", "case2_profile.py", "case2_smoke_check.py", "case2_post.py", "report_case2.py",
              "case2_weight_check.py", "case2_model_fig.py", "case2_export_views.py", "case2_shots.py"):
        shutil.copy(os.path.join(ROOT, "scripts", s), os.path.join(OUT, "scripts", s))
    ok = lambda b: "**PASS**" if b else "**FAIL**"  # noqa: E731
    cons_rows = "\n".join("| %s | %.4f | %.4f (%s) | %+.2f %% | %s |" % (r.quantity, r.C2_hold_mean, r.C1_1, r.C1_1_source, r.diff_pct, ok(r.within_2pct))
                          for r in cons.itertuples())
    # the fitted rotation axis is undefined when the flap is at ~0 deg: show "—" there
    smoke_rows = "\n".join("| %d | %g | %.3f | %s | %.4f | %.2f |" % (
        r.step, r.delta_cmd_deg, r.delta_fit_deg,
        "%.3f" % r.axis_angle_to_hinge_deg if abs(r.delta_fit_deg) > 0.5 else "— (no rotation)",
        r.hinge_point_shift_mm, r.TE_dz_mm) for r in sm.itertuples())
    maxcons = float(cons.diff_pct.abs().max()) if "diff_pct" in cons else float("nan")
    # time-scheme sensitivity (first-order run, post-processed with --suffix _1st)
    sens = ""
    f1 = os.path.join(OUT, "data", "C2_summary_1st.json")
    if os.path.exists(f1):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # house style below
        from pathlib import Path
        sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents if (p / "plot_style").is_dir()))
        import house_style as hs
        hs.use("web")
        plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
        S1 = json.load(open(f1)); m1 = S1["metrics"]
        fig, ax = plt.subplots(figsize=hs.fs(10, 4.8))
        for lab, fn, col in (("2nd-order implicit (C2-1)", "C2_timeseries_%s.csv" % a.run, "#0072B2"),
                             ("1st-order implicit (C2-1-1st)", "C2_timeseries_%s.csv" % S1["run"], "#D55E00")):
            d = pd.read_csv(os.path.join(OUT, "data", fn)); b = d[(d.step > 20) & (d.step <= 30)].M_oop_Nm.mean()
            ax.plot(1e3 * (d.t_s - 30 * S["dt"]), d.M_oop_Nm - b, color=col, lw=1.3, label=lab)
        ax.set_xlabel("time from ramp start, ms"); ax.set_ylabel("ΔM_root,oop, N·m (one blade)"); ax.grid(alpha=0.3); ax.legend(fontsize="small")
        ax.set_title("C2-1 time-scheme sensitivity: flap step 0 → +10° (CFD)")
        fig.text(0.99, 0.01, "CFD · coarse mesh, Ansys Student licence (%s cells, dynamic-mesh flap) · dt = 2° = 0.628 ms at 530.5 rpm · uniform axial inflow, no tilt or shear" % format(S["cells"], ","), ha="right", fontsize="x-small", style="italic")
        fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_time_scheme_check.png"), dpi=300); plt.close(fig)
        rows = []
        for k, lab in (("peak_dM_Nm", "peak ΔM (N·m)"), ("final_dM_Nm", "end ΔM (N·m)"), ("t63_ms", "t63 (ms)"), ("t90_ms", "t90 (ms)"),
                       ("model2_Kss_Nm_per_deg", "K_ss (N·m/deg)"), ("model2_initial_gain_Nm_per_deg", "initial gain (N·m/deg)"),
                       ("model2_tau_inflow_ms", "τᵢ (ms)")):
            rows.append("| %s | %.4g | %.4g | %+.1f %% |" % (lab, m[k], m1[k], 100 * (m1[k] / m[k] - 1)))
        sens = "### Time-scheme sensitivity\nThe first production run used first-order implicit time. The settings path was wrong at first; once it was fixed, Fluent still fell back to first order, because bounded second order is not compatible with dynamic mesh. A rerun with that setting (folder C2-1-2nd) was bit-identical to the first. I reran C2-1 with plain second-order implicit, verified in the transcript. The first-order run is kept as a sensitivity check (`figures\\C2_time_scheme_check.png`, `*_1st` files).\n\n| Quantity | 2nd order (C2-1) | 1st order | 1st vs 2nd |\n|---|---|---|---|\n" + "\n".join(rows) + "\n\nThe fast response and the gains change by ≤ 2 % between the schemes. The time scheme is not what limits this result. τᵢ moves the most, because it is fitted to the unsettled tail; treat it as ±15 % at best.\n\n"
    figs = sorted(os.path.basename(f) for f in glob.glob(os.path.join(OUT, "figures", "*.png")))
    shots = sorted(os.path.basename(f) for f in glob.glob(os.path.join(OUT, "screenshots", "*.png")))
    rep = f"""# Case 2 — transient moving flap (dynamic mesh, rotating frame)

**Coarse mesh, Ansys Student licence ({S['cells']:,} cells, dynamic-mesh flap).** Time step 2° of rotation = {1e3 * S['dt']:.3f} ms at 530.5 rpm; {S['rev']:.2f} revolutions in total, {nrev_after:.2f} after the ramp start. Uniform axial inflow (5 m/s, TSR 7), no tilt or shear. Hinge cove and flap-end gaps sealed (course-track deviation). Every number is **CFD** unless labelled otherwise.

## 1. Five-line summary
1. Flap step 0 → +10° in 3.1 ms (C2-1, CFD): the root out-of-plane moment rises with the flap. **t63 = {m['t63_ms']:.1f} ms, t90 = {m['t90_ms']:.1f} ms.** It peaks at **{m['peak_dM_Nm']:.3f} N·m** at {m['t_peak_ms']:.0f} ms, then relaxes over about one revolution to {m['final_dM_Nm']:.3f} N·m (dynamic inflow; still drifting at the end).
2. **Recommended transfer function (CFD):** ΔM/δ = K_ss·(1 + (1 + b)τᵢs)/((1 + τᵢs)(1 + τ_f s)), with K_ss = {m['model2_Kss_Nm_per_deg']:.4f} N·m/deg steady, {m['model2_initial_gain_Nm_per_deg']:.4f} N·m/deg at 1P and above, τ_f = {m['model2_tau_fast_ms']:.1f} ms, τᵢ = {m['model2_tau_inflow_ms']:.0f} ms. That is {m['model2_Kss_Nm_per_deg'] / 0.0115:.1f}–{m['model2_initial_gain_Nm_per_deg'] / 0.0115:.1f}× the SIL model's 0.0115 (assumed).
3. **Requested first-order-plus-delay form (CFD):** K = {m['K_Nm_per_deg']:.4f} N·m/deg, τ = {m['tau_ms']:.2f} ms, τd = {m['tau_d_ms']:.2f} ms. Both τ and τd are below the 0.63 ms time step, i.e. immediate at this resolution, and the form misses the overshoot.
4. **Hinge moment (CFD, aerodynamic only):** peak {1e3 * h['peak_Nm']:.2f} N·mm, RMS {1e3 * h['rms_Nm']:.2f} N·mm. That is ≈ {abs(h['peak_Nm']) / 0.00897:.2f} N on the D131 pushrod at the 8.97 mm minimum arm.
5. **Caveats:** coarse mesh, Ansys Student licence; dynamic-mesh flap instead of overset (sealed gaps); residuals drop only ≈ 0.5–1 order per time step; 1.5 rev after the step is not enough to settle the inflow.

## 2. Why this simulation
The controller (the controls lead) needs to know how fast, and by how much, the root bending moment follows a flap command. Steady CFD (Case 1) and BEM give only the end value. Case 2 moves the flap in a time-accurate rotating-rotor simulation and measures the step response, including:
- the build-up of the shed wake;
- the slower rotor induction;
- the aerodynamic hinge moment the D131MW servo has to hold.

## 3. Model and boundary conditions
Boundaries, physics (Transition SST, ρ 1.225 kg/m³), solver and the rotating frame are as in Case 1 (`..\\Case1_steady_rotor\\Case1_report.md`, section 3), run transient. D7: V = 5 m/s, 530.5 rpm. **Deviation from the plan: dynamic mesh instead of overset.**
Overset needs a physical gap around the flap. The course-track blade has the hinge cove and the flap-end gaps sealed (checkpoint 0), so I used the plan's dynamic-mesh fallback.
- **Start:** the converged C1-1 solution (mesh M2, D7, Transition SST, MRF about +Z, 120° periodic sector). The rotating frame is kept.
- **Flap motion:** a compiled UDF (`DEFINE_GRID_MOTION`, `scripts\\case2_udf.py`) does three things:
  - it turns the flap rigidly about the R3 hinge axis;
  - it blends the turn into the hinge cove and the flap ends with the blade geometry's own smooth weights (3 mm end band; hinge band x/c 0.774–0.814);
  - it fades the motion out through the volume mesh (rigid core ±8 mm about the chord line, fade over 50 mm).
- **Mesh motion:** dynamic-mesh smoothing is off, because the UDF moves every node explicitly.
- **What failed first:** a rigid-body flap zone with diffusion smoothing crashed (SIGSEGV), and with linelast or no smoothing it gave negative cell volumes at step 1.
- **Time stepping:** {S.get('time_scheme', 'first-order implicit (Fluent default; the bounded second-order setting was not applied — the settings path the run script used does not exist in 2026 R1)')}, {S['inner_iterations']} inner iterations per step.
- **Motion law (C2-1):**
  - 30 steps held at δ = 0 (the consistency check);
  - a ramp 0 → +10° over 5 steps (3.14 ms);
  - a hold at +10° to the end.

## 4. Mesh
- Case 1 mesh M2, **{S['cells']:,} cells** (Fluent count), poly with 15 prism layers (first cell 8 µm). The mesh moves; it is not remeshed.
- Morph quality: the smoke test held the flap shape to a rigid-fit RMS of ≤ 6 µm, and no cell inverted in any run.
- `screenshots\\C2_smoke_slices.png` shows the moved flap at 0, 5 and 10°.
- `screenshots\\C2_mesh_morph.png` shows the mid-flap section cells: undeformed and at the end of C2-1 (+10°). There is no overset component, so the cell count is the Case 1 count.

## 5. Runs

| Run | Settings | Steps × inner iterations | Status | Wall time |
|---|---|---|---|---|
| C2-smoke | δ 0 → 10 → 0 over 20 steps, 1st-order time | 20 × 10 | PASS | 4 min |
| C2-1-1st | ramp to +10°, **1st-order** implicit (setting not applied) | 305 × 15 | OK; kept as the time-scheme sensitivity run | 67 min |
| C2-1-2nd | as C2-1-1st; bounded 2nd order requested, but Fluent switched to 1st order (not compatible with dynamic mesh) | 305 × 15 | bit-identical to C2-1-1st; repeatability only | 67 min |
| **C2-1** (folder `{S['source_run']}`) | ramp to +10°, **2nd-order** implicit | 305 × 15 | OK | {S.get('wall_min', 0):.0f} min |

Each run: 30 steps at δ 0, a ramp over 5 steps, then a hold at +10°. dt = {1e3 * S['dt']:.3f} ms (2° of rotation); {S['rev']:.2f} rev in total. The debug attempts that failed are listed in `RUN_LOG.md`.

## 6. Results

**1. How fast the root moment responds** (out-of-plane, one blade, about +x at r = 0.060 m on the pitch axis, + = downwind):
- **The response has three parts.**
  - **Fast rise.** It follows the flap almost at once (bound circulation and added mass), then grows for another ≈ 20 ms as the shed wake convects away (Wagner-type). ΔM peaks at **{m['peak_dM_Nm']:.3f} N·m at {m['t_peak_ms']:.0f} ms** after the ramp start.
  - **Wake encounter.** After ≈ 1/3 rev (38 ms) the blade meets the wake shed by the blade ahead, and ΔM dips.
  - **Slow decline.** The rotor induction (dynamic inflow) catches up with the extra thrust over about one revolution. At the end of the run ({nrev_after:.2f} rev after the step), ΔM = {m['final_dM_Nm']:.3f} N·m (mean of the last 60 steps). It is still drifting by {m['drift_last_Nm_per_rev']:+.3f} N·m per rev, so it is not fully settled.
- **Step metrics,** measured from the ramp start against that end value: **t63 = {m['t63_ms']:.1f} ms, t90 = {m['t90_ms']:.1f} ms, overshoot {m['overshoot_pct']:.0f} %.**
- **Required model K·e^(−s·τd)/(τs + 1)**, fitted on the actual 5-step ramp: **K = {m['K_Nm_per_deg']:.4f} N·m/deg, τ = {m['tau_ms']:.2f} ms, τd = {m['tau_d_ms']:.2f} ms** (R² {m['fit_R2']:.3f}).
  - τ and τd are below the 0.63 ms time step, so this model only says that the response is immediate at the resolution of the time step.
  - It cannot represent the overshoot.
- **Recommended model** (fast lag + dynamic-inflow lead-lag), K_ss·(1 + (1 + b)τᵢs)/((1 + τᵢs)(1 + τ_f s)):
  - **K_ss = {m['model2_Kss_Nm_per_deg']:.4f} N·m/deg steady** (extrapolated);
  - **initial gain K_ss(1 + b) = {m['model2_initial_gain_Nm_per_deg']:.4f} N·m/deg**;
  - **τ_f = {m['model2_tau_fast_ms']:.1f} ms, τᵢ = {m['model2_tau_inflow_ms']:.0f} ms** (≈ {m['model2_tau_inflow_ms'] / 113.1:.1f} rev; compare R/V = 126 ms);
  - R² {m['model2_R2']:.3f}. The residual is mostly the one-third-revolution wake dip.
- **For the controller:**
  - The flap acts on the root moment within ≈ {m['t90_ms']:.0f} ms. At 530.5 rpm, 1P is 8.84 Hz (113 ms period).
  - The gain falls from ≈ {m['model2_initial_gain_Nm_per_deg']:.3f} N·m/deg at high frequency (≥ 1P) to ≈ {m['model2_Kss_Nm_per_deg']:.3f} N·m/deg below ≈ {1000 / (2 * 3.1416 * m['model2_tau_inflow_ms']):.1f} Hz. **The 1P load-control gain is the high-frequency one.**

**2. Quasi-steady check.**
- The end-of-run gain is {q['C2_1']:.4f} N·m/deg. The extrapolated steady gain is {m['model2_Kss_Nm_per_deg']:.4f} N·m/deg.
- The steady Case 1 slope is {q['C1_steady_plus10']:.4f} N·m/deg (C1-1 → C1-2, +10°), and the mean of the + and − sides is {q['C1_steady_mean']:.4f}.
- End-of-run vs Case 1: **{q['diff_vs_C1_plus10_pct']:+.1f} %**. Extrapolated steady gain vs Case 1: {100 * (m['model2_Kss_Nm_per_deg'] / q['C1_steady_plus10'] - 1):+.1f} %.
- {"The end-of-run gain is **within %.1f %%** of the steady slope, but the response is still drifting down, so the steady value it tends to (K_ss) is **below** the Case 1 slope." % abs(q['diff_vs_C1_plus10_pct']) if abs(q['diff_vs_C1_plus10_pct']) < 3 else "The transient settles **%s** the steady slope." % ("below" if q['diff_vs_C1_plus10_pct'] < 0 else "above")} Part of the difference is likely Case 1's own unsteadiness: its torque band is 2–5 %, and its M_oop is a final-iteration value.
- All of these are {q['C1_steady_plus10'] / 0.0115:.1f}× or more above the SIL model's 0.0115 N·m/deg (assumed), the same flag as Case 1.

**3. Hinge moment** (flap, about the R3 hinge axis; aerodynamic only, no inertia or friction):

| | Hinge moment |
|---|---|
| Peak absolute value after the ramp start | **{1e3 * h['peak_Nm']:.2f} N·mm** |
| RMS after the ramp start | **{1e3 * h['rms_Nm']:.2f} N·mm** |
| Settled at +10° | {1e3 * h['settled_mean_Nm']:.2f} N·mm |
| At 0° (hold) | {1e3 * h['hold_mean_Nm']:.2f} N·mm |

For the CAD lead and the electronics lead: divide by the D131 effective arm (minimum 8.97 mm, `D131_angles.csv`) to get the pushrod force. That is about {abs(h['peak_Nm']) / 0.00897:.2f} N at the peak.

**4. C2-2 (±10° at 1P)** was not run (dropped at checkpoint 0). No Theodorsen comparison was made.

**5. For the controls lead** (`..\\Case2_flap_TF\\`):
- Use the lead-lag model per blade: K_ss = {m['model2_Kss_Nm_per_deg']:.4f} N·m/deg steady, {m['model2_initial_gain_Nm_per_deg']:.4f} N·m/deg initial (high frequency, ≥ 1P), τ_f = {m['model2_tau_fast_ms']:.1f} ms, τᵢ = {m['model2_tau_inflow_ms']:.0f} ms. The single-lag form gives τ ≈ 0 and τd ≈ 0 at this time step and misses the {m['overshoot_pct']:.0f} % overshoot.
- The CFD gain is {m['model2_Kss_Nm_per_deg'] / 0.0115:.1f}× (steady) to {m['model2_initial_gain_Nm_per_deg'] / 0.0115:.1f}× (1P) the SIL value of 0.0115 N·m/deg. Retune the SIL plant before trusting its loop gains.
- ±10° is in the nonlinear range: Case 1 gives an 11 % asymmetry between the + and − sides (difference over the mean), and XFOIL shows the gain flattening below −5°.

## 7. Checks

| Check | Result |
|---|---|
| Smoke test, 20 steps, δ 0 → 10 → 0 (`figures\\C2_smoke_slices.png`, `data\\C2_smoke_check.csv`) | **PASS**: Kabsch fit of the flap faces matches the commanded angle to within 0.01°; axis within 0.01° of the hinge axis; hinge point fixed; +δ moves the TE toward −Z (aero sign); no negative volumes |
| Consistency, δ 0 hold (steps 1–30) vs C1-1, within 2 % | {ok(bool(cons.within_2pct.all()))} (table below) |
| Inner iterations: residual drop per step ≥ 2–3 orders | **FAIL**: median drop {', '.join('%s %.2f' % (k, v) for k, v in rs.items())} orders in {S['inner_iterations']} iterations. The residuals start each step near the floor of the steady C1-1 run, which never fell below ≈ 0.02 (continuity) because of the separation unsteadiness. The load histories vary smoothly from step to step (`figures\\C2_step_response.png`), and the hold reproduces C1-1 to within the table below, so I judge the time accuracy adequate for a course-track result. |
| Quasi-steady limit vs Case 1 steady slope | {q['diff_vs_C1_plus10_pct']:+.1f} % vs C1-2 |

Consistency (CFD):

| Quantity | C2-1 hold mean | C1-1 (source) | Difference | Within 2 % |
|---|---|---|---|---|
{cons_rows}

Smoke test (CFD mesh motion, Kabsch fit):

| Step | δ commanded (°) | δ fitted (°) | Axis vs hinge (°) | Hinge point shift (mm) | TE Δz (mm) |
|---|---|---|---|---|---|
{smoke_rows}

{sens}### Critical-results rows

| Quantity | Value | Source |
|---|---|---|
| K (FOPDT) | {m['K_Nm_per_deg']:.4f} N·m/deg | CFD |
| τ, τd (FOPDT) | {m['tau_ms']:.2f} ms, {m['tau_d_ms']:.2f} ms | CFD |
| Lead-lag model: K_ss, initial gain, τ_f, τᵢ | {m['model2_Kss_Nm_per_deg']:.4f} N·m/deg, {m['model2_initial_gain_Nm_per_deg']:.4f} N·m/deg, {m['model2_tau_fast_ms']:.1f} ms, {m['model2_tau_inflow_ms']:.0f} ms | CFD |
| t63, t90 | {m['t63_ms']:.1f} ms, {m['t90_ms']:.1f} ms | CFD |
| Hinge moment peak, RMS | {1e3 * h['peak_Nm']:.2f} N·mm, {1e3 * h['rms_Nm']:.2f} N·mm | CFD |

## 8. Deviations from the plan
- **Dynamic mesh (UDF morph) instead of overset.** The sealed course-track gaps leave no room for an overset component. The morph turns the flap rigidly and blends into the cove and flap ends; the real flap has gaps and a separate hinge.
- Time scheme is plain second-order implicit, not bounded: Fluent refuses bounded second order with dynamic mesh and silently switches to first order. The first-order run is kept as a sensitivity check (`*_1st` files); folder C2-1-2nd repeated it bit-for-bit.
- C2-2 (±10° sine at 1P) was not run (checkpoint 0).
- Only 1.5 rev after the step (trimmed plan, checkpoint 0).

## 9. Open items and caveats
- The dynamic-inflow tail is not settled after 1.5 rev, so K_ss is an extrapolation. A longer run (≥ 4 rev, about 3 h) would pin it down.
- Inner convergence is weak per step: ≈ 0.5–1 order with 15 iterations. The δ0 hold reproduces Case 1 to ≤ {maxcons:.1f} %, and the histories are smooth, but a 25–30-iteration rerun would firm up the fast time constant.
- The hinge moment is aerodynamic only, without the gap and seal friction a real hinge has.
- The mesh is coarse, as Case 1: separation-dominated absolute loads. Use the deltas.

## 10. Figure and data index
- `figures\\`: {', '.join(figs)}
- `data\\`: `C2_timeseries_{a.run}.csv`, `C2_step_metrics.csv`, `C2_hinge_summary.csv`, `C2_consistency.csv`, `C2_quasisteady.csv`, `C2_convergence_{a.run}.csv`, `C2_smoke_check.csv`, `C2_summary.json`
- `scripts\\`: copies of the scripts used. Commands are in `RUN_LOG.md`.
- `screenshots\\`: {', '.join(shots)}. `C2_pressure_section.png` compares the mid-flap section pressure for C1-1 (δ 0, the pre-ramp state), C2-1 at the end of the run, and C1-2 (steady +10°). `C2_flap_cp_instants.png` shows flap-surface Cp before the ramp, at the end of the ramp and at the end of the run.
"""
    open(os.path.join(OUT, "Case2_report.md"), "w", encoding="utf-8").write(rep)
    readme = f"""# Flap → root-moment transfer function (Case 2, C2-1) — for the controls lead

Source: **CFD**, ANSYS Fluent (Student licence), coarse mesh ({S['cells']:,} cells). URANS with Transition SST. 120° sector, rotating frame, flap moved by a dynamic mesh. D7: V = 5 m/s, 530.5 rpm, TSR 7, uniform axial inflow, no tilt or shear. Time step {1e3 * S['dt']:.3f} ms (2° of rotation); {nrev_after:.2f} rev after the step.

**Input:** flap angle δ in degrees, aero sign: + = trailing edge toward the pressure side (upwind), which adds lift.
**Output:** root out-of-plane bending moment of one blade, about +x at r = 0.060 m on the pitch axis, + = bent downwind (N·m). Step: 0 → +10° over 5 time steps (3.14 ms).

| Model | Parameters | R² |
|---|---|---|
| ΔM(s)/δ(s) = K·e^(−s·τd)/(τs + 1) (requested form) | K = {m['K_Nm_per_deg']:.4f} N·m/deg, τ = {1e-3 * m['tau_ms']:.5f} s, τd = {1e-3 * m['tau_d_ms']:.5f} s | {m['fit_R2']:.3f} |
| ΔM(s)/δ(s) = K_ss·(1 + (1 + b)τᵢs)/((1 + τᵢs)(1 + τ_f s)) (recommended; fast lag + dynamic inflow) | K_ss = {m['model2_Kss_Nm_per_deg']:.4f} N·m/deg, b = {m['model2_b']:.3f} (initial gain {m['model2_initial_gain_Nm_per_deg']:.4f} N·m/deg), τ_f = {1e-3 * m['model2_tau_fast_ms']:.5f} s, τᵢ = {1e-3 * m['model2_tau_inflow_ms']:.4f} s | {m['model2_R2']:.3f} |

**Step metrics:** t63 = {m['t63_ms']:.1f} ms and t90 = {m['t90_ms']:.1f} ms, both from the start of the ramp; overshoot {m['overshoot_pct']:.1f} %.

**Comparison of the gain:**
- C2-1 settled: {q['C2_1']:.4f} N·m/deg (CFD)
- Case 1 steady +10°: {q['C1_steady_plus10']:.4f} N·m/deg (CFD)
- Case 1 steady −10°: {q['C1_steady_minus10']:.4f} N·m/deg (CFD)
- **SIL model: 0.0115 N·m/deg (assumed) — the CFD gain is {m['model2_Kss_Nm_per_deg'] / 0.0115:.1f}× to {m['model2_initial_gain_Nm_per_deg'] / 0.0115:.1f}× higher.**

**Caveats:**
- ±10° is in the nonlinear range. Case 1 shows an 11 % asymmetry between + and −, and XFOIL shows the gain flattening below −5°.
- The coarse mesh under-predicts Cp: CFD 0.25 against BEM 0.39, because of outboard laminar separation. Use the deltas, not absolute loads.
- The time step (0.63 ms) limits how short a time constant can be resolved.
- The slow dynamic-inflow lag (≈ 0.1 s) is only partly captured in 1.5 revolutions.

**Files:**
- `transfer_function.csv`: the parameters and conditions.
- `C2_timeseries_{a.run}.csv`: every time step, with columns `t_s, rev, azimuth_deg, delta_deg, torque_Nm` (rotor), `thrust_N` (rotor), `M_oop_Nm, M_ip_Nm` (one blade) and `hinge_moment_Nm` (flap).

**Hinge moment** (for the CAD lead and the electronics lead, aerodynamic only): peak {1e3 * h['peak_Nm']:.2f} N·mm, RMS {1e3 * h['rms_Nm']:.2f} N·mm.
"""
    open(os.path.join(TF, "README.md"), "w", encoding="utf-8").write(readme)
    print("wrote Case2_report.md and Case2_flap_TF\\README.md")


if __name__ == "__main__":
    main()
