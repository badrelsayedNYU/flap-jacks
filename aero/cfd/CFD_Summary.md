# FlapJacks CFD summary (course track)

**What was run:**
- ANSYS Fluent 2026 R1 under the **Ansys Student licence** (cell cap 1,048,576, 4 cores).
- Coarse meshes, 159k–587k cells.
- Three cases:
  - **Case 5**, the fan-wall test rig (steady RANS, k-ω SST);
  - **Case 1**, the steady rotor (120° sector, rotating frame, Transition SST);
  - **Case 2**, the transient moving flap (dynamic mesh, the same sector).

All inflow is uniform and axial. The course-track blade has its hinge cove and flap-end gaps sealed. Every number below is labelled CFD, BEM, XFOIL, hand calc or assumed. Commands, checks and deviations are in `C:\FlapJacks_CFD\RUN_LOG.md`.

**Overall conclusions:**
- **Rotor targets at TSR 7 (CFD).** Cp 0.249 is short of ≥ 0.30, and Ct 0.901 is just above the NREL band (0.692–0.846). BEM (0.390 / 0.826) meets both. The CFD Cp shortfall comes from outboard pressure drag on this coarse mesh: the CFD absolute power is the weak number, and the differences between runs are the useful ones. A fully turbulent model (C1-6) changes Cp by only +3 %, and the CFD/BEM Cp ratio falls with TSR (0.73 / 0.64 / 0.44 at TSR 5 / 7 / 9), as excess profile drag would cause. *Revised (7 Dec review):* Transition SST predicts a laminar separation bubble that C1-6 does not have, but since the integrated loads barely change, the bubble is not the cause of the drag gap; the chordwise mesh (35–55 suction-side cells against Ansys's 100–150) is the leading candidate. *Revised (8 Dec):* XFOIL 6.99 gives section Cd 0.029–0.044 at Ncrit 9 at the CFD section α (r 0.35–0.60 m) against the CFD back-out's 0.062–0.076, and the CFD suction side does not recover pressure at the trailing edge (Cp −0.07 at x/c 0.95 vs +0.07 panel / XFOIL), in C1-1 and C1-6 alike: about half the CFD section drag is numerical *(Withdrawn 10 Dec: the 2-D section CFD gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, so the chordwise mesh is an unlikely cause; see [`section2d/SECTION_2D_report.md`](../section2d/SECTION_2D_report.md).)* The CFD inflow is a quiet-tunnel case (Tu ≈ 0.07 % of W); the rig's 1.8–2.0 % makes a bubble unlikely there. *Revised (10 Dec, 2-D section CFD):* the chordwise mesh is not the cause after all. A 2-D section check at r = 0.516 m gives drag 1.1–1.2× XFOIL from 45 to 400 cells per side, against 2.2× backed out of the 3-D run, so the power gap is likely 3-D flow on the blade (flap ends, tip and root) or a bias in the section back-out, pending a 3-D mesh-sensitivity check, which the Student cell cap doesn't allow.
- **Flap gain (CFD).** 0.035 N·m/deg steady (Case 1), and 0.0325 steady to 0.041 N·m/deg at 1P (Case 2 step model, 4-revolution refit); the direct 1P sinusoid (C2-2) gives 0.0457 N·m/deg at -0.6°, **2.8–4.0× the SIL model's 0.0115 (assumed)**. Dynamic inflow lifts the 1P gain 29 % above the steady slope and cancels most of the 2D Theodorsen lag (−5°). The root moment responds within ≈ 3 ms (t90); the rotor induction then relaxes it over about one revolution. *Added (7 Dec review, R4):* all Case 2 numbers are for **collective** flap motion (every blade together). For cyclic IPC a Pitt–Peters dynamic-inflow model (model, not CFD) puts the 1P gain at ≈ 0.64× the collective value (≈ 0.029 N·m/deg at D7 when anchored to C2-2); the model's absolute collective gain is 31 % below CFD, so this is an estimate, not a recommendation. At the rig speed (3.32 m/s) the 1P gains scale to ≈ 0.019 (collective) and ≈ 0.012 (cyclic) N·m/deg.
- **Flap gain at the rig (CFD, added 11 Dec, `Case1_rig/Case1_rig_report.md`).** Case 1 re-run at 3.32 m/s with the rig's inlet turbulence (9.4–9.5 % at the rotor): steady gain **0.0151 N·m/deg at 352.3 rpm** and **0.0126 at 320 rpm** (BEM 0.0082 / 0.0070 about the same point, r = 0.060 m; 0.0092 / 0.0079 about the rotor axis; hand calc 0.0156). The gain scales with dynamic pressure (0.43× D7 against 0.44), and CFD/BEM is 1.8–1.9× on the common point. +10° flap costs 3.4 % of power at 320 rpm and 9.6 % at 352 rpm. CFD Ct is 17 % above BEM, and about r = 0.060 m the BEM root moment is 13.5 % below the CFD *(corrected 25 Dec: "within 0.4 %" and "≈ 1.6×" compared the CFD moment about r = 0.060 m with the BEM moment about the rotor axis)*; Cp (0.20) does not match. Rig turbulence costs 14 % of Cp but ≈ 1 % of thrust and root moment. *Revised (10 Dec, 2-D section CFD):* the chordwise mesh is an unlikely cause of the drag gap (2-D drag 1.1–1.2× XFOIL from 45 to 400 cells per side, against 2.2× in 3-D); 3-D flow at the blade or the section back-out is the likely contributor until a 3-D mesh-sensitivity check confirms it.
- **Fan wall (CFD).** No 3 × 3 box-fan wall reaches 5 m/s: the best option gives 3.3 m/s. About 2,600 CFM per fan would be needed (CFD with assumed fan curves).

## Case 5: fan wall (`Case5_fan_wall\Case5_report.md`)
1. **No 3 × 3 box-fan wall reaches the design speed.** At their CFD operating points the best option (C5-b-hi) gives a disc-mean of **3.32 m/s** at 1.5 m (CFD; target 5.0 m/s design, 5.66 m/s rated).
2. With the assumed fan curves, the standard fans deliver 1218–1448 CFM each against the straightener + screen, and the high-velocity fans 1456–1730 CFM. Their rated free-air flows are 2,000 and 2,390 CFM.
3. **To reach 5.0 m/s you need about 2609 CFM per fan at about 36 Pa of fan static pressure. For 5.66 m/s you need about 2954 CFM at about 46 Pa (CFD).** That is above the free-air rating of any 20-inch box fan.
4. The usable core (±10 % of the disc mean) is only **0.45 m at 1.5 m and 0.46 m at 2.0 m** (C5-a-hi; rotor 1.26 m). The nine individual fan jets have not yet merged. Disc TI is 10.4 % at 1.5 m with 10 % at the fan exit, and 11.9 % with 20 %.
5. Main caveat: the fan curves (shut-off pressure) and straightener/screen losses are assumed. Measure one fan's flow against a known resistance, or find a published fan curve, before buying.

## Case 1: steady rotor (`Case1_steady_rotor\Case1_report.md`)
1. At D7 (5 m/s, 530.5 rpm, TSR 7) the CFD rotor gives **Cp 0.249 and Ct 0.901 (CFD)**, against BEM 0.390 / 0.826. Ct is +9 %; Cp is −36 %, so it fails Cp ≥ 0.30. Ct is 6.5 % above the NREL band (0.692–0.846).
2. The Cp shortfall is outboard pressure drag. Transition SST (C1-1) predicts a laminar separation bubble that the fully turbulent run (C1-6) does not have (reversed suction-side shear on 35 % vs 16 % of the area, CFD; review R1). The integrated Cp still differs by only +3 %, so the bubble is **not** what causes the shortfall; its source is open (the suction side has 35–55 chordwise cells against Ansys's 100–150, review R2.3; the XFOIL and panel checks are pending). Mesh refinement (M3) does not close it. The CFD/BEM Cp ratio falls with TSR (0.73 / 0.64 / 0.44 at TSR 5 / 7 / 9, C1-7 / C1-1 / C1-8), as excess drag would cause. **Use CFD for differences between runs, with BEM alongside.**
3. **Steady flap gain 0.0354 N·m/deg (CFD), 3.1× the SIL model's 0.0115 (assumed). FLAG for the controls lead.** The − side is steeper; the two sides differ by 11 % of the mean.
4. With the flap at ±10°, power changes by −9 % / −23 % (limit ≤ 5 %) and peak aerodynamic torsion by ±38 % (limit ≤ 10 %) (CFD). Both fail; the power loss is likely overstated by the separation.
5. Pitch +1.5°: ΔCt −11.0 % (CFD) against −8.6 % (BEM); ΔCp −4.3 % (CFD) against +1.6 % (BEM). The structures lead's surface export integrates back to within 0.00 %.

## Case 2: moving flap (`Case2_moving_flap\Case2_report.md`)
1. Flap step 0 → +10° in 3.1 ms (C2-1, CFD): the root out-of-plane moment rises with the flap. **t63 = 1.9 ms, t90 = 2.8 ms.** It peaks at **0.419 N·m** at 34 ms, then relaxes over about one revolution to 0.337 N·m (dynamic inflow; still drifting at the end).
2. **Recommended transfer function (CFD):** ΔM/δ = K_ss·(1 + (1 + b)τᵢs)/((1 + τᵢs)(1 + τ_f s)), with K_ss = 0.0325 N·m/deg steady, 0.041 N·m/deg at 1P and above, τ_f = 0.5 ms, τᵢ = 78 ms (R² 0.973, 4-revolution C2-1-long refit; the original 1.5-revolution C2-1 fit gave 0.0295 N·m/deg and 147 ms, see [`review-2026-12-08/REVIEW_RESPONSE.md`](review-2026-12-08/REVIEW_RESPONSE.md)). That is 2.8–3.6× the SIL model's 0.0115 (assumed). **The direct 1P sinusoid (C2-2, ±10° at 8.84 Hz) gives 0.0457 N·m/deg at −0.6° phase: amplitude ratio 1.29 vs the steady slope, against Theodorsen's 0.94 / −5.1° (2D, k = 0.035). The rotor's dynamic inflow lifts the gain and cancels the 2D lag.** C2-2 diverged at step 532 of 540; the fit uses the last two clean cycles.
3. **Requested first-order-plus-delay form (CFD):** K = 0.0361 N·m/deg, τ = 0.02 ms, τd = 0.00 ms. Both τ and τd are below the 0.63 ms time step, i.e. immediate at this resolution, and the form misses the overshoot.
4. **Hinge moment (CFD, aerodynamic only):** peak 0.96 N·mm, RMS 0.85 N·mm. That is ≈ 0.11 N on the D131 pushrod at the 8.97 mm minimum arm.
5. **Caveats:** coarse mesh, Ansys Student licence; dynamic-mesh flap instead of overset (sealed gaps); residuals drop only ≈ 0.5–1 order per time step; 1.5 rev after the step is not enough to settle the inflow.

## Checks (pass/fail with numbers in each report, section 7)
| Case | Passed | Failed / flagged |
|---|---|---|
| 5 | Mesh, mass balance, calibration run (see report) | Target speed not reached with any fan option (rig limit, not a CFD failure) |
| 1 | Torque positive; y+ mean ≈ 2; Ct within 25 % (+9 %) of BEM; the structures lead's export integrates to 0.00 % | Cp −36 % vs BEM (waived, checkpoint 4); torque band 1.8–4.8 % (not flat to 0.5 %); flap gain FLAG; power/torsion spec FAIL |
| 2 | Smoke test (δ within 0.01°, axis within 0.01°); δ0 hold within 1.4 % of C1-1; 1st vs 2nd-order time within 2 % (except τᵢ) | Residual drop per step < 2 orders; inflow tail not settled after 1.5 rev; C2-2 diverged (k) at step 532 of 540, fitted on the 2 clean cycles before it |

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
- **Structures (Case 3 FEM):** `Case1_pressure_for_Case3\` — blade surface pressure and shear for C1-1, C1-2 and C1-5, plus a README (frame, units, integration check).
- **Controls:** `Case2_flap_TF\` — the transfer function (requested form and recommended lead-lag), the time series and a README, plus the C2-2 1P sinusoid fit (`C2_sine_fit_C2-2.csv`, `C2_timeseries_C2-2.csv`). Also the Case 1 steady gain flag.
- **CAD and electronics (servo, hinge):** hinge moment peak 0.96 N·mm and RMS 0.85 N·mm (CFD, aerodynamic only), in `Case2_moving_flap\data\C2_hinge_summary.csv`; Case 1 hinge moments in `Case1_steady_rotor\data\C1_hinge_torsion.csv`.
- **Rig team:** `Case5_inflow\` and the Case 5 fan-sizing numbers.

## Critical results
`Critical_results_table.csv` / `.png`. Slide figures are in `Presentation_figures\`, numbered in slide order. The workload slide is still to be written.

## Large files kept locally (not uploaded)
- `C:\FlapJacks_CFD\data\case1\mesh\M1_d0.msh.h5` (19 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\M2_d0.msh.h5` (34 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\M2_dm10.msh.h5` (34 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\M2_dp10.msh.h5` (34 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\M2_p1p5.msh.h5` (34 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\M3_d0.msh.h5` (53 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\old_cylhub\M1_d0.msh.h5` (18 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\old_cylhub\M2_d0.msh.h5` (32 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\old_cylhub\M2_d0a.msh.h5` (32 MB)
- `C:\FlapJacks_CFD\data\case1\mesh\old_cylhub\M2_d0r.msh.h5` (32 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1-2200it\C1-1-M1.cas.h5` (19 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1-2200it\C1-1-M1.dat.h5` (29 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1-diverged\C1-1-M1.cas.h5` (19 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1-diverged\C1-1-M1.dat.h5` (29 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1-sst\C1-1-M1-sst.cas.h5` (19 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1-sst\C1-1-M1-sst.dat.h5` (26 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1\C1-1-M1.cas.h5` (20 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M1\C1-1-M1.dat.h5` (29 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M2\C1-1-M2.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M2\C1-1-M2.dat.h5` (50 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M3\C1-1-M3.cas.h5` (54 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-1-M3\C1-1-M3.dat.h5` (81 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-2\C1-2.cas.h5` (34 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-2\C1-2.dat.h5` (48 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-3\C1-3.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-3\C1-3.dat.h5` (49 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-4\C1-4.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-4\C1-4.dat.h5` (49 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-5\C1-5.cas.h5` (34 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-5\C1-5.dat.h5` (48 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-6\C1-6.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-6\C1-6.dat.h5` (45 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-7\C1-7.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-7\C1-7.dat.h5` (50 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-8\C1-8.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case1\runs\C1-8\C1-8.dat.h5` (50 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-1-2nd\C2-1-2nd.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-1-2nd\C2-1-2nd.dat.h5` (79 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-1-2o\C2-1-2o.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-1-2o\C2-1-2o.dat.h5` (108 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-1\C2-1.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-1\C2-1.dat.h5` (79 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-smoke\C2-smoke.cas.h5` (35 MB)
- `C:\FlapJacks_CFD\data\case2\runs\C2-smoke\C2-smoke.dat.h5` (80 MB)

## Revisions (7 Dec review)
Original CFD numbers are unchanged; details in `results\review\REVIEW_RESPONSE.md`.
- Overall conclusions, rotor targets: the laminar bubble is no longer given as the cause of the Cp shortfall (review R1 verdict (a)); mesh resolution named as the leading candidate (R2.3); CFD-vs-rig inflow turbulence added (R3).
- Overall conclusions, flap gain: the collective-vs-cyclic caveat and the rig-speed gains added (R4, model anchored to CFD).
- Case 1 item 2 follows the revised Case 1 report.
- Critical results table: absolute root-torsion row added (R5); the C2-2 row is marked as collective flap.

## Revisions (8 Dec review follow-up)
- Rotor targets: XFOIL 6.99 drag and the panel-app Cp check added (R2.1-R2.2); the CFD drag excess is called mostly numerical *(Withdrawn 10 Dec: the 2-D section CFD gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, so the chordwise mesh is an unlikely cause; see [`section2d/SECTION_2D_report.md`](../section2d/SECTION_2D_report.md).)*
- Critical results table: the absolute torsion row now uses the CFD basis chosen on 8 Dec (proposed |ΔT| ≤ 6 mN·m or twist ≤ 0.25°); status AT LIMIT, twist needs the structures lead's GJ.
