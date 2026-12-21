# Case 2: transient moving flap (dynamic mesh, rotating frame)

**Coarse mesh, Ansys Student licence (278,044 cells, dynamic-mesh flap).** Time step 2° of rotation = 0.628 ms at 530.5 rpm; C2-1: 1.69 revolutions in total, 1.53 after the ramp start; C2-2: 2.95 revolutions (steps 0–531). Uniform axial inflow (5 m/s, TSR 7), no tilt or shear. Hinge cove and flap-end gaps sealed (course-track deviation). Every number is **CFD** unless labelled otherwise.

## 1. Five-line summary
> *Superseded:* the 4-revolution C2-1-long refit (8 Dec review, [`review-2026-12-08/REVIEW_RESPONSE.md`](../review-2026-12-08/REVIEW_RESPONSE.md)) gives K_ss = 0.0325 N·m/deg, 0.041 N·m/deg at 1P, τ_f = 0.5 ms, τᵢ = 78 ms (R² 0.973). Use those values; the 1.5-revolution fit in item 2, §6 and §7 is kept as the original record (the 1P gain differs by only 1 %).

1. Flap step 0 → +10° in 3.1 ms (C2-1, CFD): the root out-of-plane moment rises with the flap. **t63 = 1.9 ms, t90 = 2.8 ms.** It peaks at **0.419 N·m** at 34 ms, then relaxes over about one revolution to 0.337 N·m (dynamic inflow; still drifting at the end).
2. **Recommended transfer function (CFD):** ΔM/δ = K_ss·(1 + (1 + b)τᵢs)/((1 + τᵢs)(1 + τ_f s)), with K_ss = 0.0295 N·m/deg steady, 0.0407 N·m/deg at 1P and above, τ_f = 0.4 ms, τᵢ = 147 ms. That is 2.6–3.5× the SIL model's 0.0115 (assumed). **The direct 1P sinusoid (C2-2, ±10° at 8.84 Hz) gives 0.0457 N·m/deg at −0.6° phase: amplitude ratio 1.29 vs the steady slope, against Theodorsen's 0.94 / −5.1° (2D, k = 0.035). The rotor's dynamic inflow lifts the gain and cancels the 2D lag.** C2-2 diverged at step 532 of 540; the fit uses the last two clean cycles.
3. **Requested first-order-plus-delay form (CFD):** K = 0.0361 N·m/deg, τ = 0.02 ms, τd = 0.00 ms. Both τ and τd are below the 0.63 ms time step, i.e. immediate at this resolution, and the form misses the overshoot.
4. **Hinge moment (CFD, aerodynamic only):** peak 0.96 N·mm, RMS 0.85 N·mm. That is ≈ 0.11 N on the D131 pushrod at the 8.97 mm minimum arm.
5. **Caveats:** coarse mesh, Ansys Student licence; dynamic-mesh flap instead of overset (sealed gaps); residuals drop only ≈ 0.5–1 order per time step; 1.5 rev after the step is not enough to settle the inflow.

## 2. Why this simulation
The controller (the controls lead) needs to know how fast, and by how much, the root bending moment follows a flap command. Steady CFD (Case 1) and BEM give only the end value. Case 2 moves the flap in a time-accurate rotating-rotor simulation and measures the step response, including:
- the build-up of the shed wake;
- the slower rotor induction;
- the aerodynamic hinge moment the D131MW servo has to hold.

## 3. Model and boundary conditions
Boundaries, physics (Transition SST, ρ 1.225 kg/m³), solver and the rotating frame are as in Case 1 (`..\Case1_steady_rotor\Case1_report.md`, section 3), run transient. D7: V = 5 m/s, 530.5 rpm. **Deviation from the plan: dynamic mesh instead of overset.**
Overset needs a physical gap around the flap. The course-track blade has the hinge cove and the flap-end gaps sealed (checkpoint 0), so I used the plan's dynamic-mesh fallback.
- **Start:** the converged C1-1 solution (mesh M2, D7, Transition SST, MRF about +Z, 120° periodic sector). The rotating frame is kept.
- **Flap motion:** a compiled UDF (`DEFINE_GRID_MOTION`, `scripts\case2_udf.py`) does three things:
  - it turns the flap rigidly about the R3 hinge axis;
  - it blends the turn into the hinge cove and the flap ends with the blade geometry's own smooth weights (3 mm end band; hinge band x/c 0.774–0.814);
  - it fades the motion out through the volume mesh (rigid core ±8 mm about the chord line, fade over 50 mm).
- **Mesh motion:** dynamic-mesh smoothing is off, because the UDF moves every node explicitly.
- **What failed first:** a rigid-body flap zone with diffusion smoothing crashed (SIGSEGV), and with linelast or no smoothing it gave negative cell volumes at step 1.
- **Time stepping:** second-order implicit, 15 inner iterations per step.
- **Motion law (C2-1):**
  - 30 steps held at δ = 0 (the consistency check);
  - a ramp 0 → +10° over 5 steps (3.14 ms);
  - a hold at +10° to the end.

## 4. Mesh
- Case 1 mesh M2, **278,044 cells** (Fluent count), poly with 15 prism layers (first cell 8 µm). The mesh moves; it is not remeshed.
- Morph quality: the smoke test held the flap shape to a rigid-fit RMS of ≤ 6 µm, and no cell inverted in any run.
- `screenshots\C2_smoke_slices.png` shows the moved flap at 0, 5 and 10°.
- `screenshots\C2_mesh_morph.png` shows the mid-flap section cells: undeformed and at the end of C2-1 (+10°). There is no overset component, so the cell count is the Case 1 count.

## 5. Runs

| Run | Settings | Steps × inner iterations | Status | Wall time |
|---|---|---|---|---|
| C2-smoke | δ 0 → 10 → 0 over 20 steps, 1st-order time | 20 × 10 | PASS | 4 min |
| C2-1-1st | ramp to +10°, **1st-order** implicit (setting not applied) | 305 × 15 | OK; kept as the time-scheme sensitivity run | 67 min |
| C2-1-2nd | as C2-1-1st; bounded 2nd order requested, but Fluent switched to 1st order (not compatible with dynamic mesh) | 305 × 15 | bit-identical to C2-1-1st; repeatability only | 67 min |
| **C2-1** (folder `C2-1-2o`) | ramp to +10°, **2nd-order** implicit | 305 × 15 | OK | 68 min |

Each run: 30 steps at δ 0, a ramp over 5 steps, then a hold at +10°. dt = 0.628 ms (2° of rotation); 1.69 rev in total. The debug attempts that failed are listed in `RUN_LOG.md`.

## 6. Results

**1. How fast the root moment responds** (out-of-plane, one blade, about +x at r = 0.060 m on the pitch axis, + = downwind):
- **The response has three parts.**
  - **Fast rise.** It follows the flap almost at once (bound circulation and added mass), then grows for another ≈ 20 ms as the shed wake convects away (Wagner-type). ΔM peaks at **0.419 N·m at 34 ms** after the ramp start.
  - **Wake encounter.** After ≈ 1/3 rev (38 ms) the blade meets the wake shed by the blade ahead, and ΔM dips.
  - **Slow decline.** The rotor induction (dynamic inflow) catches up with the extra thrust over about one revolution. At the end of the run (1.53 rev after the step), ΔM = 0.337 N·m (mean of the last 60 steps). It is still drifting by -0.022 N·m per rev, so it is not fully settled.
- **Step metrics,** measured from the ramp start against that end value: **t63 = 1.9 ms, t90 = 2.8 ms, overshoot 24 %.**
- **Required model K·e^(−s·τd)/(τs + 1)**, fitted on the actual 5-step ramp: **K = 0.0361 N·m/deg, τ = 0.02 ms, τd = 0.00 ms** (R² 0.903).
  - τ and τd are below the 0.63 ms time step, so this model only says that the response is immediate at the resolution of the time step.
  - It cannot represent the overshoot.
- **Recommended model** (fast lag + dynamic-inflow lead-lag), K_ss·(1 + (1 + b)τᵢs)/((1 + τᵢs)(1 + τ_f s)):
  - **K_ss = 0.0295 N·m/deg steady** (extrapolated);
  - **initial gain K_ss(1 + b) = 0.0407 N·m/deg**;
  - **τ_f = 0.4 ms, τᵢ = 147 ms** (≈ 1.3 rev; compare R/V = 126 ms); *superseded by the C2-1-long refit, τᵢ = 78 ms, K_ss = 0.0325 N·m/deg (see the note at the top)*;
  - R² 0.976. The residual is mostly the one-third-revolution wake dip.
- **For the controller:**
  - The flap acts on the root moment within ≈ 3 ms. At 530.5 rpm, 1P is 8.84 Hz (113 ms period).
  - The gain falls from ≈ 0.041 N·m/deg at high frequency (≥ 1P) to ≈ 0.030 N·m/deg below ≈ 1.1 Hz. **The 1P load-control gain is the high-frequency one.**

**2. Quasi-steady check.**
- The end-of-run gain is 0.0337 N·m/deg. The extrapolated steady gain is 0.0295 N·m/deg.
- The steady Case 1 slope is 0.0334 N·m/deg (C1-1 → C1-2, +10°), and the mean of the + and − sides is 0.0354.
- End-of-run vs Case 1: **+1.0 %**. Extrapolated steady gain vs Case 1: -11.5 %.
- The end-of-run gain is **within 1.0 %** of the steady slope, but the response is still drifting down, so the steady value it tends to (K_ss) is **below** the Case 1 slope. Part of the difference is likely Case 1's own unsteadiness: its torque band is 2–5 %, and its M_oop is a final-iteration value.
- All of these are 2.9× or more above the SIL model's 0.0115 N·m/deg (assumed), the same flag as Case 1.

**3. Hinge moment** (flap, about the R3 hinge axis; aerodynamic only, no inertia or friction):

| | Hinge moment |
|---|---|
| Peak absolute value after the ramp start | **0.96 N·mm** |
| RMS after the ramp start | **0.85 N·mm** |
| Settled at +10° | -0.85 N·mm |
| At 0° (hold) | -0.44 N·mm |

For the CAD lead and the electronics lead: divide by the D131 effective arm (minimum 8.97 mm, `D131_angles.csv`) to get the pushrod force. That is about 0.11 N at the peak.

**4. C2-2: ±10° sinusoid at 1P (8.84 Hz), δ = 10° sin(ωt), same model as C2-1, 2nd-order implicit, 15 inner iterations.**
- **The run diverged at step 532 of 540.** The k equation blew up (AMG divergence; reversed flow over the whole pressure outlet; floating-point exception at step 535). Steps 0–531 (2.95 rev) are clean: the loads are smooth and periodic right up to step 531, then jump by 10⁶ at step 532. The flap was at δ ≈ −3° and rising (−2.8° at step 532), so this is not a mesh-motion extreme; it started in the far-field wake.
- **Fit window: steps 172–531, the last two whole cycles before the divergence (rev 0.96–2.95).** The plan asks to discard 2 rev and fit 3 cycles, which needs 5 rev. Fitting each of the two cycles on its own gives the same 1P amplitude to 0.2 % (M_oop) and 0.2 % (thrust), and the same phase to 0.1°, so the response is periodic from the first revolution on (`C2_sine_cycles_C2-2.csv`).
- Fit: mean + linear drift + 1P, 2P and 3P sine/cosine, least squares. Amplitude ratio = 1P gain / quasi-steady gain, where the quasi-steady gain is the Case 1 steady slope (C1-2 − C1-3)/20°.

| Quantity | 1P gain (CFD) | Quasi-steady (C1 steady CFD) | Amplitude ratio | Phase vs δ | 2nd harmonic | Fit R² |
|---|---|---|---|---|---|---|
| M_oop root, 1 blade | 0.0457 N·m/deg | 0.0354 N·m/deg | **1.29** | **−0.6°** | 2.9 % | 1.000 |
| Rotor thrust | 0.308 N/deg | 0.241 N/deg | **1.28** | **−2.0°** | 2.9 % | 1.000 |
| Rotor torque | 0.0098 N·m/deg | 0.0030 N·m/deg | (3.3; not meaningful) | −5.5° | **25 %** | 0.995 |
| Hinge moment (aero) | 0.042 N·mm/deg | −0.052 N·mm/deg | 0.81 | +2.7° (vs −δ) | 0.8 % | 1.000 |
| **Theodorsen** (2D, hinge x/c 0.794, r = 0.516 m, k = ωb/W = 0.035) | | | **0.94** | **−5.1°** | — | — |

- **Phase:** the root moment follows the flap with almost no lag (−0.6°, i.e. 0.2 ms). Theodorsen predicts −5.1° for the 2D section at k = 0.035. The rotor's dynamic inflow adds phase lead at 1P (the induction lags the load, so the load runs ahead of the quasi-steady value), and that cancels most of the 2D shed-wake lag.
- **Amplitude:** the 1P gain is 29 % above the steady Case 1 slope, where 2D Theodorsen predicts 6 % below. Again, this is the dynamic inflow: at 1P (period 113 ms, below the fitted τᵢ = 147 ms) the induced velocity cannot follow the flap, so the load swing is not cut back the way it is in the steady runs. The loops (`C2_hysteresis_C2-2.png`) are steeper than the line through the steady C1-3/C1-1/C1-2 points and nearly closed (thin loops = small phase).
- **Cross-check with C2-1:** the lead-lag model fitted to the C2-1 step, evaluated at 8.84 Hz, gives 0.0405 N·m/deg and +0.6°. C2-2 measures 0.0457 N·m/deg and −0.6°. The step model under-predicts the 1P gain by 11 % but gets the phase within 1.2°. **For the controller at 1P, use 0.046 N·m/deg with negligible phase (CFD, C2-2).** That is 4.0× the SIL model's 0.0115 N·m/deg (assumed).
- **Nonlinearity:** the thrust and M_oop second harmonic is 2.9 %, so they are close to linear over ±10°. Torque is strongly nonlinear (25 % second harmonic): it rises with +δ in the unsteady run but falls at the steady +10° point (C1-2), so a linear gain for torque is not meaningful.
- **Hysteresis is for the integrated loads only.** The strip Cl–δ loop asked for in the deliverables could not be made: the flap-surface snapshots were written only every 45 steps (and the planned step-540 snapshot was lost with the divergence), which is too coarse for a loop.
- Figures: `C2_sine_full_C2-2.png` (whole history), `C2_sine_response_C2-2.png` (fit window with the fit), `C2_hysteresis_C2-2.png`, `C2_theodorsen_C2-2.png`. Data: `C2_sine_fit_C2-2.csv`, `C2_sine_cycles_C2-2.csv`, `C2_theodorsen_C2-2.csv`, `C2_timeseries_C2-2.csv`, `C2_summary_C2-2.json`. Script: `scripts\case2_sine.py`.

**5. For the controls lead** (`..\Case2_flap_TF\`):
- *(Superseded: use the C2-1-long values in the note at the top.)* Use the lead-lag model per blade: K_ss = 0.0295 N·m/deg steady, 0.0407 N·m/deg initial (high frequency, ≥ 1P), τ_f = 0.4 ms, τᵢ = 147 ms. The single-lag form gives τ ≈ 0 and τd ≈ 0 at this time step and misses the 24 % overshoot.
- At 1P specifically, the direct sinusoid run (C2-2) gives **0.0457 N·m/deg with −0.6° phase**; use that number for 1P load control. The step model gives 0.0405 N·m/deg at 1P (11 % low).
- The CFD gain is 2.6× (steady) to 4.0× (1P, C2-2) the SIL value of 0.0115 N·m/deg. Retune the SIL plant before trusting its loop gains.
- ±10° is in the nonlinear range: Case 1 gives an 11 % asymmetry between the + and − sides (difference over the mean), and XFOIL shows the gain flattening below −5°.

## 7. Checks

| Check | Result |
|---|---|
| Smoke test, 20 steps, δ 0 → 10 → 0 (`figures\C2_smoke_slices.png`, `data\C2_smoke_check.csv`) | **PASS**: Kabsch fit of the flap faces matches the commanded angle to within 0.01°; axis within 0.01° of the hinge axis; hinge point fixed; +δ moves the TE toward −Z (aero sign); no negative volumes |
| Consistency, δ 0 hold (steps 1–30) vs C1-1, within 2 % | **PASS** (table below) |
| Inner iterations: residual drop per step ≥ 2–3 orders | **FAIL**: median drop continuity 0.60, x-velocity 0.88, k 0.55, omega 1.00 orders in 15 iterations. The residuals start each step near the floor of the steady C1-1 run, which never fell below ≈ 0.02 (continuity) because of the separation unsteadiness. The load histories vary smoothly from step to step (`figures\C2_step_response.png`), and the hold reproduces C1-1 to within the table below, so I judge the time accuracy adequate for a course-track result. |
| Quasi-steady limit vs Case 1 steady slope | +1.0 % vs C1-2 |

Consistency (CFD):

| Quantity | C2-1 hold mean | C1-1 (source) | Difference | Within 2 % |
|---|---|---|---|---|
| torque_Nm | 0.4271 | 0.4275 (C1-1 mean of last 500 it) | -0.09 % | **PASS** |
| thrust_N | 17.4329 | 17.1954 (C1-1 mean of last 500 it) | +1.38 % | **PASS** |
| M_oop_Nm | 2.1496 | 2.1284 (C1-1 final iteration (surface export)) | +1.00 % | **PASS** |

Smoke test (CFD mesh motion, Kabsch fit):

| Step | δ commanded (°) | δ fitted (°) | Axis vs hinge (°) | Hinge point shift (mm) | TE Δz (mm) |
|---|---|---|---|---|---|
| 0 | 0 | 0.000 | — (no rotation) | 0.0000 | 0.00 |
| 5 | 5 | 5.000 | 0.001 | 0.0000 | -0.57 |
| 10 | 10 | 10.006 | 0.007 | 0.0010 | -1.10 |
| 20 | 0 | -0.003 | — (no rotation) | 0.0006 | 0.00 |

### Time-scheme sensitivity
The first production run used first-order implicit time. The settings path was wrong at first; once it was fixed, Fluent still fell back to first order, because bounded second order is not compatible with dynamic mesh. A rerun with that setting (folder C2-1-2nd) was bit-identical to the first. I reran C2-1 with plain second-order implicit, verified in the transcript. The first-order run is kept as a sensitivity check (`figures\C2_time_scheme_check.png`, `*_1st` files).

| Quantity | 2nd order (C2-1) | 1st order | 1st vs 2nd |
|---|---|---|---|
| peak ΔM (N·m) | 0.4189 | 0.4148 | -1.0 % |
| end ΔM (N·m) | 0.337 | 0.3387 | +0.5 % |
| t63 (ms) | 1.928 | 1.918 | -0.5 % |
| t90 (ms) | 2.809 | 2.775 | -1.2 % |
| K_ss (N·m/deg) | 0.02952 | 0.02902 | -1.7 % |
| initial gain (N·m/deg) | 0.04069 | 0.0404 | -0.7 % |
| τᵢ (ms) | 147.4 | 169 | +14.7 % |

The fast response and the gains change by ≤ 2 % between the schemes. The time scheme is not what limits this result. τᵢ moves the most, because it is fitted to the unsettled tail; treat it as ±15 % at best.

### Critical-results rows

| Quantity | Value | Source |
|---|---|---|
| K (FOPDT) | 0.0361 N·m/deg | CFD |
| τ, τd (FOPDT) | 0.02 ms, 0.00 ms | CFD |
| Lead-lag model: K_ss, initial gain, τ_f, τᵢ | 0.0295 N·m/deg, 0.0407 N·m/deg, 0.4 ms, 147 ms | CFD |
| t63, t90 | 1.9 ms, 2.8 ms | CFD |
| Hinge moment peak, RMS | 0.96 N·mm, 0.85 N·mm | CFD |
| C2-2 1P gain, phase (M_oop) | 0.0457 N·m/deg, −0.6° (amplitude ratio 1.29 vs steady) | CFD |
| Theodorsen at k = 0.035 | amplitude ratio 0.94, phase −5.1° | hand calc (Theodorsen 1935) |
| C2-2 2nd harmonic (M_oop, thrust) | 2.9 %, 2.9 % | CFD |

## 8. Deviations from the plan
- **Dynamic mesh (UDF morph) instead of overset.** The sealed course-track gaps leave no room for an overset component. The morph turns the flap rigidly and blends into the cove and flap ends; the real flap has gaps and a separate hinge.
- Time scheme is plain second-order implicit, not bounded: Fluent refuses bounded second order with dynamic mesh and silently switches to first order. The first-order run is kept as a sensitivity check (`*_1st` files); folder C2-1-2nd repeated it bit-for-bit.
- C2-2 (±10° sine at 1P, optional at checkpoint 0) was run on 6–7 Dec once the dynamic mesh was in place. It diverged at step 532 of 540 (k equation), so the fit uses the last two clean cycles (rev 0.96–2.95) instead of "discard 2 rev, fit 3 cycles". Wall time 117 min.
- Only 1.5 rev after the step (trimmed plan, checkpoint 0).

## 9. Open items and caveats
- The dynamic-inflow tail is not settled after 1.5 rev, so K_ss is an extrapolation. A longer run (≥ 4 rev, about 3 h) would pin it down.
- Inner convergence is weak per step: ≈ 0.5–1 order with 15 iterations. The δ0 hold reproduces Case 1 to ≤ 1.4 %, and the histories are smooth, but a 25–30-iteration rerun would firm up the fast time constant.
- C2-2's k divergence at step 532 is not explained. It began in the far-field wake (100 % backflow on the pressure outlet), with the flap near δ 0. A rerun with 25–30 inner iterations or a longer outlet would be the first things to try if more cycles are needed.
- The hinge moment is aerodynamic only, without the gap and seal friction a real hinge has.
- The mesh is coarse, as Case 1: separation-dominated absolute loads. Use the deltas.

## 10. Figure and data index
- `figures\`: C2_convergence.png, C2_convergence_1st.png, C2_hinge_moment_C2-1-1st.png, C2_hinge_moment_C2-1.png, C2_quasisteady_check.png, C2_quasisteady_check_1st.png, C2_smoke_slices.png, C2_step_fit.png, C2_step_fit_1st.png, C2_step_response.png, C2_step_response_1st.png, C2_thrust_torque_C2-1-1st.png, C2_thrust_torque_C2-1.png, C2_time_scheme_check.png, C2_sine_full_C2-2.png, C2_sine_response_C2-2.png, C2_hysteresis_C2-2.png, C2_theodorsen_C2-2.png
- `data\`: `C2_timeseries_C2-1.csv`, `C2_step_metrics.csv`, `C2_hinge_summary.csv`, `C2_consistency.csv`, `C2_quasisteady.csv`, `C2_convergence_C2-1.csv`, `C2_smoke_check.csv`, `C2_summary.json`; C2-2: `C2_timeseries_C2-2.csv`, `C2_sine_fit_C2-2.csv`, `C2_sine_cycles_C2-2.csv`, `C2_theodorsen_C2-2.csv`, `C2_summary_C2-2.json`
- `scripts\`: copies of the scripts used. Commands are in `RUN_LOG.md`.
- `screenshots\`: C2_flap_cp_instants.png, C2_mesh_morph.png, C2_model_BC.png, C2_pressure_section.png, C2_smoke_slices.png. `C2_pressure_section.png` compares the mid-flap section pressure for C1-1 (δ 0, the pre-ramp state), C2-1 at the end of the run, and C1-2 (steady +10°). `C2_flap_cp_instants.png` shows flap-surface Cp before the ramp, at the end of the ramp and at the end of the run.
