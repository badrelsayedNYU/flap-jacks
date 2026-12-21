# Review response: course-track CFD (review rev 2, 7 Dec 2026), answered 8 Dec 2026 (updated 8 Dec evening)

Labels: **CFD** (Fluent 2026 R1, coarse mesh, Ansys Student licence), **BEM**, **XFOIL** (XFOIL 6.99 from the MIT page, installed in `C:\XFOIL\` on 8 Dec), **panel** (the vortex-panel app), **hand calc**, **model** (Pitt–Peters + Theodorsen strip model), **controls SIL** (his Dec 7 package, `incoming\controls_20261207\`), **assumed**.
- Fluent: read-only exports from saved case and data files, plus the two runs added on 8 Dec (C5-d and C2-1 long; see the runs table at the end).
- Scripts: `scripts\review_R*.py`. Log: `RUN_LOG.md`, under "Review 2026-12-07".

## Five-line summary
1. **Bubble (C1):** Transition SST does predict a laminar separation bubble that fully turbulent SST doesn't (reversed suction area 35 % vs 16 %, CFD). But the integrated loads differ by only ~3 %, so the bubble is **not** the cause of the Cp shortfall. Verdict (a). Reports corrected.
2. **Drag (C2):** XFOIL at the CFD section α gives Cd 0.029–0.044 (Ncrit 9) against the CFD's 0.062–0.076, so **about half the CFD section drag is numerical**. *(Withdrawn 10 Dec: the 2-D section CFD gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, so the chordwise mesh is an unlikely cause; see [`section2d/SECTION_2D_report.md`](../../../section2d/SECTION_2D_report.md).)* The CFD doesn't recover pressure at the trailing edge (Cp −0.07 vs +0.07 in panel and XFOIL), with or without the transition model. The suction side has 33–56 chordwise cells against Ansys's 100–150; fixing that needs ≈ 3× the Student cap (hand calc).
3. **Inflow (C3):** the CFD inflow is a quiet tunnel (Tu ≈ 0.07 % of W, Ncrit ≈ 9). The rig is 1.8–2.0 % of W (Ncrit ≈ 1), so no laminar bubble is expected on the rig. XFOIL at the rig Re agrees: attached with transition at x/c 0.37 at Ncrit 1.2, while quiet inflow (Ncrit 9) would separate without reattaching.
4. **Plant (C4, C7, C8):**
   - Your 1P-matched plant (0.0457 N·m/deg, −0.6°) is **collective**.
   - A dynamic-inflow model puts the cyclic 1P gain at ≈ 0.64× collective (≈ 0.029 N·m/deg, model anchored to CFD). The model's absolute gain is 31 % low, so this is an estimate, not a recommendation.
   - At the rig speed the gains drop to 0.019 (collective) and 0.012 (cyclic) N·m/deg.
   - The C2-2 divergence did not contaminate the 1P fit.
   - The controls lead's Dec 7 package checks out: his three 1P values and his replay R² (0.903 / 0.976 / 0.807) reproduce exactly. His unscaled low-speed runs overstate flap authority ≈ 2.7×; the q-scaled ones match my rig model.
5. **Specs and rig (C5, C6):**
   - In absolute terms, the flap's torsion change is ±6 mN·m (CFD). BEM with XFOIL 6.99 flapped polars still can't reproduce the −23 % power loss at −10° (BEM −1.1 %). You chose CFD as the spec basis (8 Dec); the proposed limit is |ΔT| ≤ 6 mN·m or twist ≤ 0.25°, and the CFD sits at it.
   - On the rig, the fan-pattern 4P load (0.07 N·m) dominates the 1P (0.02 N·m), and 5 m/s needs ≈ 2,600 CFM per fan. A 4×4 wall of the same fans (C5-d, CFD) gives 3.08 m/s and no wider core.

---

## C1: Is the Cp shortfall caused by a laminar separation bubble?
**Question.** The report blamed a mid-chord bubble, but C1-6 (no transition model) gives nearly the same loads.

**Method (R1):**
- Section Cp and chordwise Cf at five radii for C1-1, C1-6, C1-2, C1-3, C1-7, C1-8, M1 and M3, from `blade_faces.csv`.
- Bubble metrics: separation and reattachment from the sign change in chordwise wall shear; plateau = ≥ 3 bins with |dCp/d(x/c)| < 0.6.
- Reversed-area fraction, and a C1-6 wall-shear map.
- Read-only Fluent export of γ, Tu, k, ω and μt/μ on planes at y = 0.35, 0.516 and 0.60 m.

**Numbers (all CFD):**

| | C1-1 (Transition SST) | C1-6 (k-ω SST) |
|---|---|---|
| r 0.516: reversed region, x/c | 0.364–0.739 | 0.354–0.573 |
| r 0.516: Cp plateau | x/c 0.54–0.64 at Cp −0.72; jump +0.48 to reattachment | none |
| r 0.25–0.45: reversed region, x/c | from ≈ 0.26–0.32 to 0.62–0.68 | attached to ≈ 0.54–0.70 |
| r 0.60: separation x/c | ≈ 0.44 | ≈ 0.44 |
| Suction-side reversed area, area-weighted (face count) | 34.8 % (24.0 %) | 15.6 % (10.9 %) |
| Integrated Cp / Ct / M_oop vs C1-1 | — | +3.3 % / −0.1 % / −0.4 % |

- Reversed area in the other runs: C1-2 34.7 %, C1-3 34.4 %, C1-7 53.8 %, C1-8 25.9 %, M1 28.4 %, M3 38.0 %.
- The review's reading of `C1_surface_cp_C1-1_r516.csv` checks out: plateau at x/c ≈ 0.54–0.64, recovery ahead of the hinge.
- γ and μt/μ in C1-1: near-wall γ ≈ 0.01–0.2 and μt/μ ≈ 0 up to x/c 0.46 (r 0.35) and 0.56 (r 0.516), then μt/μ rises to 2–8 in the shear layer. That is laminar separation, then transition, then reattachment.
- At r 0.60, μt/μ stays below 0.01 to the trailing edge.

**Verdict: (a).**
- Transition SST predicts a laminar bubble that the fully turbulent model doesn't.
- The integrated loads differ by ~3 %, so the bubble is not what causes the Cp shortfall.
- Not case (c): γ is not ≈ 1 from the leading edge.

**Files:**
- `R1_bubble\`.
- Reports changed: `Case1_report.md` (§1 item 2, §6.2, §9, Revisions) and `CFD_Summary.md` through `make_course_summary.py` (Revisions).
- Evidence pack: `for_paper\`.

## C2: Where does the extra drag come from (section Cd ≈ 0.06 vs 0.023)?
**Method:**
- R2.1: XFOIL 6.99, SD7062, at r = 0.35 / 0.516 / 0.60 m. Re (66.7k / 69.9k / 57.0k) and α (3.91 / 4.09 / 4.27°) are the CFD section values with the BEM inflow (`C1_section_backout_C1-1-M2.csv`). Cases: Ncrit 9, Ncrit 1.2, forced transition at x/c 0.05.
- R2.2: the vortex-panel app (https://vortex-panel-solver.streamlit.app, 160 panels, M 0) at α 4.09°, overlaid with XFOIL and CFD C1-1 / C1-6 Cp at r = 0.516 m. The app has no Cp export, so I digitised its plot; it matches XFOIL inviscid within a mean 0.01.
- R2.3: suction-side chordwise cells on M1–M3 at three radii, and the prism settings, against Ansys Fluent Theory Guide §4.7.3 "Mesh Requirements" (Transition SST).

**Numbers:**

| r, m | XFOIL Ncrit 9 | XFOIL Ncrit 1.2 | XFOIL forced 0.05 | BEM polar (XFOIL Ncrit 5) | CFD back-out |
|---|---|---|---|---|---|
| 0.35 | 0.032 | 0.021 | 0.028 | 0.022 | 0.062 |
| 0.516 | 0.029 | 0.021 | 0.027 | 0.021 | 0.063 |
| 0.60 | 0.044 ¹ | 0.024 | 0.030 | 0.025 | 0.076 |

¹ The point at α 4.27° didn't converge; interpolated from a 0.25° sweep.
- XFOIL Ncrit 9 also has a laminar bubble at r = 0.516 (x/c 0.29–0.64, transition 0.57); CFD C1-1 has it at 0.36–0.74.
- Cp at r = 0.516 (`R2_cp_departure.csv`): suction peak −1.61 panel, −1.64 XFOIL inviscid, −1.40 XFOIL Ncrit 9, −1.38 / −1.40 CFD C1-1 / C1-6. **Suction-side Cp at x/c 0.95: +0.07 panel, +0.08 XFOIL Ncrit 9, +0.05 forced, −0.07 in both CFD runs.** The CFD loses trailing-edge pressure recovery, which is a pressure-drag excess.
- Mesh (R2.3): M1 33–36, M2 43–45, M3 53–56 suction-side chordwise cells, against 100–150 per side. First cell 8 µm, growth 1.2 (guidance < 1.1), mean y+ 1.1–3. Meeting the guidance needs ≈ 2.8 M cells, 2.7× the cap (hand calc).
- **Side finding:** the panel app returned non-physical Cp (|Cp| to 27, α_L0 −15°) with `inputs\sd7062.dat` as is, because its last point is x = 1.00001 next to x = 1.0. With that point set to 1.0 the app gives α_L0 −4.03°, cl_α 0.122 /deg, Cl 0.99 at 4.09°. Worth a fix in the app.
- **Side finding:** `inputs\flap_results.csv` is Ncrit 5, not 9 (XFOIL 6.99 reproduces it within 0.007 in Cl and 0.0002 in Cd at Ncrit 5), even though `inputs\run70k.log` prints Ncrit 9. Labels corrected in `review_R4_plant.py` and `review_R5_specs.py`; the numbers don't change.

**Verdict (R2.4):** XFOIL Cd at Ncrit 9 is 0.029–0.032 inboard of the tip, in the review's 0.02–0.03 band. **The CFD's ~0.06 is mostly numerical** *(Withdrawn 10 Dec: the 2-D section CFD gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, so the chordwise mesh is an unlikely cause; see [`section2d/SECTION_2D_report.md`](../../../section2d/SECTION_2D_report.md).)*, most likely the under-resolved chordwise mesh, which both turbulence models share; the trailing-edge recovery deficit is where it shows. BEM's 0.021–0.023 is low for quiet inflow (Ncrit 9 gives 0.029), but right for rig-like turbulence (Ncrit 1.2: 0.021). No BEM rerun is needed for the rig. Use CFD deltas, not absolute CFD power.

**Files:** `R2_drag\` (`R2_xfoil_points.csv`, `R2_xfoil_cp_r516.csv`, `R2_panel_app_cp_r516.csv`, `R2_cp_departure.csv`, figures `R2_xfoil_cd.png`, `R2_cp_overlay_r516.png`); `Case1_report.md` §1 and §9.

## C3: Does the CFD inflow represent the rig?
**Method (R3):**
- SST freestream decay of k and ω over the 2.52 m inlet run (β 0.0828, β* 0.09).
- Tu relative to W at three radii, and Mack's Ncrit = −8.43 − 2.4 ln(Tu), valid for ≈ 0.07–3 %.
- Read-only Fluent export of Tu upstream of the leading edge in C1-1.
- Rig values from the Case 5 TI at 1.5 m.

**Numbers:**

| | Tu, % of V | Tu, % of W (r 0.516) | Ncrit |
|---|---|---|---|
| CFD inflow, hand calc | 0.398 | 0.068 | ≈ 9.1 |
| CFD inflow, Fluent at z = −0.2 m | 0.41–0.44 | 0.072 | ≈ 8.9 |
| Rig, Case 5 TI 10.4 % / 11.9 % (CFD + hand calc) | — | 1.79 / 2.04 | 1.23 / 0.91 |

- The CFD hand calc and Fluent agree within 5–9 %. The CFD case sits at the lower edge of Mack's validity range.
- Rig Re at r 0.516: 46.6k.
- Length scales: rig integral scale 0.027 m against the 36 mm chord; the CFD inlet scale is 0.0045 m.

**R3.3 (XFOIL, r 0.516 m, rig Re 46.6k, α 4.09°):**
- Ncrit 1.2 (rig): Cl 0.75, Cd 0.026, transition at x/c 0.37, no bubble.
- Ncrit 9 (quiet): Cl 0.55, Cd 0.058; laminar separation at x/c 0.26 with no reattachment.
- At 70k the two Ncrit values give Cl 0.80 / 0.84 and Cd 0.021 / 0.029.

**Verdict.** The CFD represents a quiet tunnel, not the rig. A laminar bubble is not expected on the rig, and XFOIL agrees. If the rig inflow were quiet, the outboard sections would separate at the rig Re.

**Files:** `R3_inflow_turbulence\` (incl. `R3_rig_polars.csv`, `R3_rig_ncrit.png`), `R1_bubble\figures\R1_upstream_Tu.png`.

## C4: Collective vs cyclic
**Method (R4.2–R4.4):**
- Strip model on the BEM span (D7, TSR 7), with XFOIL flapped ΔCl over the flap span (r 0.460–0.572 m) and Theodorsen per element.
- Pitt–Peters dynamic inflow in axial flow, with the 0th harmonic for collective and the 1st for cyclic.
- Validated on collective against C2-2, then run cyclic and at the rig speed.

**Numbers (model unless labelled):**
- Collective 1P gain: 0.0317 N·m/deg at +0.95°, against **CFD 0.0457 at −0.6° (−31 %, outside ±15 %, reported not tuned)**.
- 1P/steady ratio: 1.35 against CFD 1.29 (+4 %).
- Thrust ratio: 1.61 against 1.28 (+26 %).
- Inflow time constant: 0.082 s open loop, 0.047 s closed loop, against CFD τᵢ 0.147 s.
- Cyclic 1P: 0.0204 N·m/deg at −2.5°, **0.64× collective**. Hub tilt/yaw: 0.034 N·m/deg.
- Anchored to CFD (×1.44): cyclic D7 ≈ 0.029; rig collective ≈ 0.019 (A4 gives 0.020); rig cyclic ≈ 0.012 N·m/deg.
- Steady-gain bounds: the strip model gives 0.0262 / 0.0209 N·m/deg at ±10° (XFOIL ΔCl). The thin-airfoil bound over the real flap span is 0.058 N·m/deg (hand calc). The A3 value of 0.082 used 0.70–0.95 R.
- **R4.2 with XFOIL 6.99 (8 Dec), flapped SD7062 at α 4°, quasi-steady strip gain with BEM induction (`R4_strip_gain_xfoil699.csv`):**
  - Re 70k: Ncrit 9 0.0301 (±5°) / 0.0255 (±10°); Ncrit 5 0.0273 / 0.0240 N·m/deg. CFD 0.0354: the strip model is 15–32 % low, like the dynamic model.
  - Rig (3.32 m/s, Re 46.6k): Ncrit 1.2 0.0097 / 0.0098; Ncrit 9 0.0101 / 0.0061 N·m/deg (quiet inflow separates on the − side).
  - dCl/dδ changes by 4–10 % between Ncrit values while attached. That is the Tu part of the controls lead's gain band.
- XFOIL's + side is the stronger one (+14 to +47 % at Re 70k), the opposite of CFD (− side 11 % steeper). XFOIL does not reproduce the CFD asymmetry.

**Verdict:**
- The C2-2 1.29× amplitude ratio is a collective-inflow effect. For cyclic IPC, the controls lead's nominal plant is an upper bound at 1P (≈ 1.55× the model cyclic estimate), and its K_ss and τᵢ don't apply.
- The model fails the ±15 % check on absolute collective gain, so the cyclic numbers are **estimates, not recommendations**, until a full-rotor cyclic run (C2-3).

**Files:**
- `R4_plant\`.
- `for_controls\`: `plant_sets.csv`, `bode_collective_cyclic.csv`, README.
- Case 2 report §6.5, `Case2_flap_TF\README.md`, and the `CFD_Summary.md` / critical table rows (Revisions sections added).

## C5: Torsion and power specs in absolute terms
**Method (R5):**
- CFD root torsion from `C1_hinge_torsion.csv`.
- Strip-theory check with XFOIL ΔCm and ΔCl (α 4°, Re 70k, `inputs\flap_results.csv` = Ncrit 5).
- Elastic twist with an **assumed** GJ (carbon tube only, OD 6 / ID 4 mm, G 4.5–15 GPa). The structures lead's section properties are not in the project.
- **Assumed** centrifugal (propeller) moment.
- BEM with XFOIL 6.99 flapped polars on the flap span (Ncrit 5, α-dependent ΔCl and ΔCd, Re 50k / 70k). This replaces the constant α-4° increments of the first pass.

**Numbers:**

| | +10° | −10° |
|---|---|---|
| ΔT, CFD | −6.0 mN·m | +5.8 mN·m |
| ΔT, strip theory | −3.0 mN·m | +2.3 mN·m |
| ΔCp, CFD | −9.1 % | −22.9 % |
| ΔCp, BEM + XFOIL flapped polars | −6.5 % | −1.1 % |
| (first pass, constant increments) | (−6.9 %) | (−1.5 %) |

- The current "10 %" torsion limit is 1.56 mN·m in absolute terms.
- Elastic twist: 0.08–0.43° (assumed GJ, upper bound).
- Propeller moment: 2–5 mN·m (assumed).
- CFD span split at −10°: −10.8 % of torque on the flap span and −8.5 % inboard. A strip BEM can't produce the inboard part by construction. With full flapped polars the BEM flap-span loss at −10° is still only −1.1 %.
- XFOIL doesn't show the CFD up/down asymmetry.
- Pitch servo torque: the electronics lead's BOM is not in the project. Needed.

**Decision (8 Dec): spec basis = CFD, with BEM as a lower bound.**
- Proposed torsion spec: |ΔT| ≤ 6 mN·m at ±10°, or elastic twist ≤ 0.25° (confirm with the structures lead's GJ). The CFD values (−6.0 / +5.8 mN·m) sit at that limit.
- The −10° power loss stays a CFD-only result. The BEM can't confirm it, and CFD absolute drag is high (C2), so the −22.9 % is an upper bound.

**Files:** `R5_specs\`; the absolute torsion row in `Critical_results_table` (status AT LIMIT); `Case1_report.md` §9.

## C6: What can the rig measure?
**Method (R6):**
- Rig table at TSR 7 for 2.33–5.0 m/s.
- Quasi-steady azimuth-resolved BEM in the CFD Case 5 rotor-plane flow (read-only export of C5-a-hi and C5-b-hi at 1.5 m and 2.0 m).
- 4×4 continuity hand calc, and CFD C5-d (4×4, 1730 CFM per fan, solved 8 Dec).

**Numbers at 3.32 m/s:**
- 352 rpm, 1P 5.87 Hz, Re 45k / 47k / 38k (hand calc).
- BEM power 10.3 W of 27.9 W available. The 50k polar is clamped below Re 50k, which is flagged.
- Flap ±10° swing: 0.19 N·m collective, 0.12 N·m cyclic (model, anchored).
- Per-blade root moment (C5-b-hi, 1.5 m; BEM in CFD inflow): mean 0.853, 1P 0.020, 2P 0.021, 3P 0.006, **4P 0.072 N·m**.
- 4×4 wall (CFD C5-d, 824,500 cells, 300 it, 18 min): disc mean 3.08 m/s at 1.5 m vs 3.32 for the 3×3 at the same flow per fan (hand calc said ≈ 3.3, 7 % high). Uniformity std 10.4 % vs 9.8 %; ±10 % core 0.09 m vs 0.45 m, because the even grid puts a fan gap on the hub. **The 4×4 does not widen the core** for this rotor; my hand-calc expectation was wrong on that point.
- 5 m/s needs ≈ 2,610 CFM per fan.

**Verdict:**
- The rig can show flap authority: the ±10° cyclic swing is ≈ 6× the rig's own 1P content.
- The dominant periodic load is the 4P fan pattern.
- Sensors can't be checked without the BOM.

**Files:** `R6_rig\`, `for_rig_team\README.md`.

## C7: Plant-fit fidelity
**Method:**
- R4.1a: reproduced the controls lead's three 1P values by hand.
- R7: parsed the C2-2 transcript, classified events, and refit 1P over five windows.

**Numbers:**
- A8: FOPDT 0.03607 ∠ −0.08°, step lead-lag 0.04054 ∠ +0.57°, 1P-matched 0.04570 ∠ −0.64°. All three are reproduced within 0.01 % (hand calc).
- R7 (CFD):
  - There is no precursor in steps 1–531.
  - At inner iteration 7 of step 532, ω grows first, then k (to 1.18e4), and the μt limiter hits 1e5.
  - Outlet backflow, AMG divergence and the floating-point error all come in step 533, after continuity reaches ≈ 1e12. They are consequences, not the cause.
  - δ was −2.79° at 533 °/s.
  - The C2-1 transcript shows the same warnings but no limiter events.
  - Refit spread: gain 0.04570–0.04577, phase −0.58° to −0.66°. The steps 500–531 tail (rms 1.52e-3) sits within the fit noise (1.68e-3 N·m).
- All of FOPDT τ and τ_d, and the step lead-lag τ_f (0.42 ms), are below the CFD time step (0.628 ms) and not resolved. τ_f(1P) = 0.98 ms ≈ 1.6 Δt.

**R4.1 (The controls lead's Dec 7 package, `incoming\controls_20261207\`, Python only; `review_R4_controls_check.py`):**
- (b) His `CFD_delta_Nm` equals our C2-1 export minus his hold moment (2.15227 N·m) exactly. With his window (steps ≥ 20) and a continuous replay I reproduce **R² 0.903 / 0.976 / 0.807** (FOPDT / step lead-lag / 1P-matched). With a strict 1 ms ZOH on input and output they drop to 0.788 / 0.870 / 0.692, so his replay is continuous, not the 1 ms ZOH his README states. This doesn't affect his SIL.
- (d) Sign and moment reference match: + = TE toward the pressure side; one-blade M_oop, + downwind, about r = 0.060 m. The rig gauge radius is a needed input.
- (e) 0.0115 N·m/deg: assumed; origin undocumented in his package; superseded by CFD.
- (f) 47.1 × 0.0115 / 0.0457 = 11.852 (P·|G| at 1P 0.542). Confirmed.
- His low-speed package (318 / 320 rpm) keeps the D7 gain in its 'nominal' runs. At fixed TSR the gain scales with V², so those overstate authority ≈ 2.7×. His q-scaled runs (×0.364) agree with my rig model (×0.41 at 352 rpm).

**Not done:**
- R4.7 (OpenFAST check): OpenFAST is not available.

**Verdict:**
- The 1P gain and phase are not contaminated by the divergence.
- K_ss and τᵢ remain unsettled (C2-1 tail), so they should not be quoted as CFD results.
- The fix for a C2-2 rerun is 25 inner iterations or a halved time step.

**Files:** `R7_C2-2_divergence\`, `for_controls\refit_sensitivity_C2-2.csv`, `R4_plant\data\R4_A8_check.csv`.

## C8: SIL conditions vs the rig
**Numbers:**
- The controls lead's disturbance is 0.12 N·m 1P and 0.0865 N·m RMS (controls SIL). That is 5.6 % / 4.1 % of the CFD mean M_oop at D7 (2.13 N·m), and 5.9× the rig's own 1P amplitude (0.020 N·m, BEM in CFD inflow).
- Loop gain P·|G| at 1P (hand calc): rig collective 0.22 at P 11.85 and 0.57 at P 30, against D7 0.54 / 1.37. That is 41 % of the D7 value, close to A9's 44 %.
- Plant bands for robustness runs are in `for_controls\plant_sets.csv`:
  - CFD plant: ±5.6 % from the Case 1 + and − slopes.
  - Model plants: from as-is (−31 %) to anchored +5.6 %.
- Tu effect on the flap gain: 4–10 % between Ncrit values while attached (XFOIL 6.99, R4.2). The mesh effect can't be bounded: flap runs exist on M2 only.

**Verdict.**
- The controls lead needs the rig plant sets (provided) and a rig disturbance level: ≈ 0.02 N·m at 1P from the fan wall, or keep 0.12 N·m as a stress case.
- To keep the D7 loop gain on the rig, P has to rise by ≈ 2.4×.

**Files:** `for_controls\README.md`, `for_controls\disturbance_check.csv`, `R6_rig\data\R6_rig_table.csv`.

---

## Report files changed (R8)
- `results\course\Case1_steady_rotor\Case1_report.md`: hand-written, edited directly.
- `scripts\make_course_summary.py`: edited and rerun. This regenerated `CFD_Summary.md`, `Critical_results_table.csv` / `.png` and `Presentation_figures\06_critical_results_table.png`.
- `results\course\Case2_moving_flap\Case2_report.md` §6.5 and `results\course\Case2_flap_TF\README.md`: edited directly. Both were hand-extended on 7 Dec, so rerunning `report_case2.py` would drop the C2-2 sections.

Each changed report has a `## Revisions (7 Dec review)` section. No original CFD number was changed.

8 Dec follow-up: `Case1_report.md` (§1 item 2 drag verdict, §9 torsion spec basis) and `make_course_summary.py` (rotor-targets text, torsion row) edited again, each with a `## Revisions (8 Dec review follow-up)` section; `CFD_Summary.md` and the critical table regenerated. `incoming\controls_20261207\` holds the controls lead's package, read-only.

## Open items and needed inputs
| Item | Needs |
|---|---|
| R5.1 elastic twist, actuator margin, propeller moment | The structures lead's section properties (GJ), the electronics lead's BOM (pitch servo torque), blade inertia (Mass_properties_by_component.csv) |
| Rig root-moment conversion | Strain-gauge radius on the rig |
| R4.3 cyclic plant beyond the model | C2-3 (full rotor, cyclic flap): not run |
| R4.7 | OpenFAST (not available) |
| R6.3 sensors | The electronics lead's BOM |
| Panel app | Fix for Selig files whose last x is slightly above 1.0; a Cp export would help |

## Runs added on 8 Dec
| Run | Status | Result |
|---|---|---|
| C5-d (4×4, 1730 CFM per fan) | **done**, 15:13–15:31, 300 it, monitor converged | disc mean 3.08 m/s at 1.5 m; core 0.09 m (C6) |
| C2-1 long (755 steps, 4.0 rev after the step) | **done**, 15:33–18:21 local, 13.4 s/step | settled ΔM 0.330 N·m (C2-1: 0.337); drift 0.004 N·m/rev. Lead-lag refit: K_ss 0.0325 N·m/deg (C2-1: 0.0295, +10 %), τᵢ 78 ms (C2-1: 147 ms, −47 %), b 0.27 (0.38), initial gain 0.0414 (0.0407), R² 0.973. τᵢ was not identifiable from 1 rev of record; the long run fixes it. Gain at 1P changes +1 % (0.0410 vs 0.0406 N·m/deg), so the controls lead's 1P plants stand. Files: `Case2_moving_flap\data\*_long*`, `figures\*_long.png` (`case2_post.py --run C2-1-long --suffix _long`). |

The "+ one higher-CFM option" for the 4×4 was not run (one Fluent session at a time; it adds nothing to the core finding).

## Proposed new runs (not yet run)
Order of value for the controls lead: C2-3, then the C2-2 rerun.

| Run | Purpose | Cells | Wall time (estimate) |
|---|---|---|---|
| C2-2 rerun | 5 rev clean (discard 2, fit 3), with 25 inner iterations | 278,044 | ≈ 5.5 h (900 steps × 25 inner × 0.88 s); ≈ 3.3 h with 15 inner, which risks the same divergence |
| C2-3 | Full 360° rotor, cyclic flap (true IPC) | ≈ 834,132 | ≈ 6 h per 3 rev at 15 inner (3× C2-2 cost per step), plus mesh assembly and per-blade phase in `case2_udf.py` (≈ half a day of setup) |

