# Case 1: steady rotor (120° sector, rotating frame, Transition SST)

**Coarse mesh, Ansys Student licence.** Uniform axial inflow, no tilt or shear (the 1P load amplitude comes from OpenFAST, project plan §5.3). Hinge cove and flap-end gaps sealed (course-track deviation, checkpoint 0). Every number is labelled **CFD**, **BEM**, **XFOIL**, **hand calc** or **assumed**.

## 1. Five-line summary
1. At D7 (5 m/s, 530.5 rpm, TSR 7) the CFD rotor gives **Cp 0.249 and Ct 0.901 (CFD)**, against BEM 0.390 / 0.826. Ct is +9 %; Cp is −36 %, so it fails Cp ≥ 0.30. Ct is 6.5 % above the NREL band (0.692–0.846).
2. The Cp shortfall is outboard pressure drag. Transition SST (C1-1) predicts a laminar separation bubble that the fully turbulent run (C1-6) does not have (reversed suction-side shear on 35 % vs 16 % of the area, CFD; review R1). The integrated Cp still differs by only +3 %, so the bubble is **not** what causes the shortfall; its source is mostly numerical (the suction side has 35–55 chordwise cells against Ansys's 100–150, review R2.3). *8 Dec:* XFOIL 6.99 at the CFD section α gives Cd 0.029–0.044 (Ncrit 9) against the CFD back-out's 0.062–0.076 (r 0.35–0.60 m), and the CFD suction side does not recover pressure at the trailing edge (Cp −0.07 at x/c 0.95 vs +0.07 in Badr's panel app and XFOIL), in C1-1 and C1-6 alike (review R2.1–2.2). Mesh refinement (M3) does not close it. The CFD/BEM Cp ratio falls with TSR (0.73 / 0.64 / 0.44 at TSR 5 / 7 / 9, C1-7 / C1-1 / C1-8), as excess drag would cause. **Use CFD for differences between runs, with BEM alongside.**
3. **Steady flap gain 0.0354 N·m/deg (CFD), 3.1× the SIL model's 0.0115 (assumed). FLAG for the controls lead.** The − side is steeper; the two sides differ by 11 % of the mean.
4. With the flap at ±10°, power changes by −9 % / −23 % (limit ≤ 5 %) and peak aerodynamic torsion by ±38 % (limit ≤ 10 %) (CFD). Both fail; the power loss is likely overstated by the separation.
5. Pitch +1.5°: ΔCt −11.0 % (CFD) against −8.6 % (BEM); ΔCp −4.3 % (CFD) against +1.6 % (BEM). The structures lead's surface export integrates back to within 0.00 %.

## 2. Why this simulation
BEM and XFOIL give the design loads but cannot capture the flap's three-dimensional effects (flap ends, hinge cove), the low-Reynolds laminar separation, or the spanwise load shape near the flap. Case 1 gives the steady blade loads the team needs from a 3-D Navier–Stokes model:
- the root out-of-plane bending moment and its gain per degree of flap (for the controller, the controls lead);
- the surface pressures (for the FEM, the structures lead, Case 3);
- the power and torsion penalties of the flap (for the spec check);
- a check of the BEM Cp/Ct that sized the rotor.

## 3. Model and boundary conditions
ANSYS Fluent 2026 R1 (Student licence), pressure-based steady RANS, **Transition SST (γ–Reθ)**, air ρ = 1.225 kg/m³, μ = 1.8375e-5 Pa·s. One blade in a 120° periodic sector, steady **MRF** about +Z at the run's rpm. Coupled pressure–velocity, pseudo-transient, double precision, second-order upwind, poor-mesh numerics on (cell-quality based, threshold 0.05). Start-up: 300 first-order iterations, then second order. Reference area πR² = 1.2469 m² (R = 0.63 m). Domain and boundaries: `screenshots\C1_model_BC.png`.

| Boundary | Type | Value |
|---|---|---|
| inlet (z = −2.52 m, 2D upstream) | velocity inlet | V = 5.0 m/s axial (5.655 m/s for C1-5), Tu 0.5 %, viscosity ratio 5 (assumed, low-turbulence tunnel) |
| outlet (z = +6.30 m, 5D downstream) | pressure outlet | 0 Pa gauge, same backflow turbulence |
| outer (r = 2.52 m = 2D) | symmetry | — |
| periodic sides (±60°) | rotational periodic, non-conformal interface | 120° about +Z |
| blade (blade_main, blade_te, cove, flap, flap_ends, root, tip) | no-slip wall, rotating with the frame | smooth |
| spinner/tail cone hub (r 0.25 m, z −0.25 to +0.30 m) | wall, rotating with the frame | no-slip over the R3 hub length, slip (zero shear) elsewhere |
| rotating frame | MRF | 530.5 rpm (600 rpm for C1-5), CCW seen from +Z (LE leads) |

Assumed: inflow turbulence (Tu 0.5 %, ratio 5); a smooth blade; sealed hinge and flap-end gaps; a 0.3 mm blunt TE (R3 is sharp).

## 4. Mesh
Fluent Meshing, scripted (`scripts\case1_volume_mesh.py`): poly fill, **15 prism layers, first cell 8 µm, growth 1.2**, surface mesh from `scripts\case1_surface_mesh.py`.

| Mesh | Cells | y+ mean / max |
|---|---|---|
| M1 | 158,469 | 2.4 / 68 (CFD) |
| **M2 (all runs)** | **278,044** (variants 264,147–270,795) | **1.9 / 71** (CFD) |
| M3 | 453,646 | 1.4 / 60 (CFD) |

Max y+ is on the 0.3 mm blunt trailing-edge strip. Figures: `screenshots\C1_mesh_overview.png`, `C1_mesh_blade.png`, `C1_mesh_section_r516.png`, `C1_yplus_C1-1.png`; mesh trend `figures\C1_mesh_trend.png` ("sensitivity trend, not a converged GCI").

## 5. Runs
| Run | Condition | Cells | Torque (N·m) | Thrust (N) | Cp | Ct | Source |
|---|---|---|---|---|---|---|---|
| C1-1 (= M2) | D7: 5 m/s, 530.5 rpm, TSR 7, δ 0, pitch 0 | 278,044 | 0.427 | 17.20 | 0.249 | 0.901 | CFD |
| C1-2 | D7, flap +10° | 264,147 | 0.389 | 19.51 | 0.226 | 1.022 | CFD |
| C1-3 | D7, flap −10° | 270,795 | 0.329 | 14.69 | 0.192 | 0.770 | CFD |
| C1-4 | D7, pitch +1.5° (= twist retune) | 270,564 | 0.409 | 15.30 | 0.238 | 0.801 | CFD |
| C1-5 | R7: 5.655 m/s, 600 rpm, flap +10° | 264,147 | 0.505 | 24.99 | 0.230 | 1.023 | CFD |
| M1 / M3 | D7 mesh trend | 158,469 / 453,646 | 0.431 / 0.322 | 18.44 / 17.10 | 0.251 / 0.188 | 0.966 / 0.895 | CFD |
| C1-6 | D7, **fully turbulent k-ω SST** (same M2 mesh as C1-1) | 278,044 | 0.442 | 17.18 | 0.257 | 0.900 | CFD |
| C1-7 | D5: 5 m/s, 378.9 rpm, TSR 5, Transition SST | 278,044 | 0.628 | 12.47 | 0.261 | 0.653 | CFD |
| C1-8 | D9: 5 m/s, 682.1 rpm, TSR 9, Transition SST | 278,044 | 0.169 | 21.56 | 0.127 | 1.129 | CFD |

Values are means over the last 500 iterations. C1-6, C1-7 and C1-8 are the optional runs (checkpoint 0 "unless time is left"), run 6 Dec after Case 2.

Wall times on the desktop (4 cores), 4000 iterations each, about 1 h 45 min: C1-1/M2 06:41–08:30 (5 Dec), C1-2 02:34–04:22, C1-3 04:24–06:07, C1-4 06:08–07:24 (stopped at 2900 iterations by the 0.3 % band), C1-5 07:25–09:13 (6 Dec), C1-6 17:09–18:37, C1-7 18:38–20:26, C1-8 20:27–22:17 (6 Dec). M1 and M3 times are in `RUN_LOG.md`. Convergence status: see section 7 (torque band 1.8–4.8 %, oscillating).

## 6. Results
**6.1 Targets at TSR 7.** Ct 0.901 (CFD) is **above** the NREL band 0.692–0.846, by 6.5% over its top. Cp 0.249 (CFD) is **below** the 0.30 target. Both **fail** on this coarse mesh. BEM gives Cp 0.390 and Ct 0.826 (hub 0.130 m), which pass.

**6.2 CFD vs BEM.**
- Ct: CFD is +9.0% over BEM (0.901 vs 0.826, BEM). This is within the plan's 10–15%.
- Cp: CFD is −36% under BEM (0.249 vs 0.390, BEM). This is outside the 10–15% target and the 25% stop line. The stop line was set aside (checkpoint 4, option 1).
- Spanwise (C1-1, `C1_spanwise_loads_C1-1.png`, 25 stations), integrated CFD/BEM ratios:

  | Region | Normal force, CFD/BEM | Torque contribution, CFD/BEM |
  |---|---|---|
  | r < 0.35 m | 1.11 | 0.93 |
  | 0.35–0.50 m | 1.13 | 0.74 |
  | r > 0.50 m (flap and tip) | 1.05 | 0.24 |

- Diagnosis: the torque shortfall is outboard. It is **pressure drag**, i.e. separation; the pressure/viscous split is in `C1_ft_split_*.csv`. The equivalent section Cd is ≈ 0.06 (CFD back-out) against 0.023 assumed in BEM (`C1_section_backout_*.csv`).
- The suction-side wall shear (`screenshots\C1_wallshear_C1-1_suction.png`) shows reversed chordwise shear on 24% of the suction-side faces (CFD). It sits in a band from x/c ≈ 0.3 to 0.8 along most of the span and reattaches ahead of the trailing edge. This is a laminar separation bubble, as Transition SST predicts at this Reynolds number, and it is stronger outboard and around the flap ends.
- *Revised (7 Dec review, R1–R3):* the bubble is real in the model but is **not** the cause of the drag gap. C1-6 (fully turbulent) has no Cp plateau at r = 0.516 m and only 16 % reversed area (35 % for C1-1, area-weighted, CFD), yet its Cp is only 3 % higher. Intermittency stays ≈ 0.01–0.2 and μt/μ ≈ 0 up to separation in C1-1, then rises in the shear layer (transition in the bubble). The ≈ 0.06 section Cd therefore comes from something both models share: the coarse chordwise mesh (35–55 suction-side cells vs Ansys's 100–150 for separation-induced transition; prism growth 1.2 vs < 1.1) is the leading candidate, and the XFOIL / panel comparison (review R2.1–2.2) is still to come. The CFD inflow Tu is ≈ 0.07 % of W (Ncrit ≈ 9); the rig's 1.8–2.0 % (Ncrit ≈ 1) makes a bubble unlikely on the rig (review R3).
- The outer-blade geometry matches the station table: chord exact, twist within +0.35–0.65°, t/c 14.2–14.5% (`C1_geom_check_outer.csv`). So the gap is the coarse-mesh, low-Re separation, not a geometry error.
- M3 (454k cells) moves Cp further from BEM (0.188), so the offset is not mesh-converged. **Treat absolute CFD Cp as a limitation. Use CFD for deltas between runs, with BEM alongside.**

**6.3 Pitch +1.5° (C1-4).**

| | ΔCp | ΔCt |
|---|---|---|
| CFD | −4.3% | −11.0% |
| BEM (0.404/0.851 → 0.411/0.777) | +1.6% | −8.6% |

The thrust drop agrees within 2.4 points. The power trend has the opposite sign in CFD (outboard separation, as above). See `C1_pitch_effect.png`.

**6.4 Steady flap gain (root out-of-plane moment, one blade, about +x at r = 0.060 m; + = downwind; CFD).**
- M_oop = 1.755 / 2.128 / 2.462 N·m at δ −10 / 0 / +10°.
- Slope: +0.0334 N·m/deg on the + side and +0.0374 N·m/deg on the − side; mean **0.0354 N·m/deg**. The asymmetry is 11% (the − side is steeper).
- **⚠ FLAG FOR CTRL: the CFD gain is 3.1× the SIL model's 0.0115 N·m/deg (+207%, well over the 30% flag) and above the expected range 0.01–0.025 N·m/deg.**
- CFD thrust response is well resolved (±2.3–2.5 N for ±10°). The coarse-mesh Cp offset is a torque issue more than a thrust issue, so the M_oop gain is the more reliable of the two.

**6.5 Specs with the flap (CFD).**

| Flap | Power change | Limit | Peak aero torsion change (pitch axis, root) | Limit |
|---|---|---|---|---|
| +10° | −9.1% | ≤ 5%: **FAIL** | +38% | ≤ 10%: **FAIL** |
| −10° | −22.9% | ≤ 5%: **FAIL** | −37% | ≤ 10%: **FAIL** |

Torsion is aerodynamic only (no inertia) and small in absolute terms: −0.016 N·m at δ 0. The power losses come with the outboard separation, so they are likely overstated on this mesh. See `C1_specs.png`.

**6.6 Transition model (C1-6 vs C1-1, same M2 mesh, D7; CFD; `C1_transition_vs_sst.png`, `C1_transition_vs_sst.csv`).**

| | Transition SST (C1-1) | Fully turbulent SST (C1-6) | Difference |
|---|---|---|---|
| Torque, N·m | 0.4275 | 0.4417 | +3.3 % |
| Thrust, N | 17.195 | 17.175 | −0.1 % |
| Cp / Ct | 0.249 / 0.901 | 0.257 / 0.900 | +3.3 % / −0.1 % |
| M_oop root, 1 blade, N·m | 2.128 | 2.120 | −0.4 % |
| Hinge moment, N·m | −0.00051 | −0.00052 | +2.7 % |

- The turbulence model barely matters at this mesh. The spanwise loads and the section pressures at r = 0.35 and 0.516 m overlay almost exactly. The torque difference (+3.3 %) is smaller than C1-1's own last-500-iteration torque band (4.8 %).
- **So the Cp shortfall against BEM (−36 %) is not a transition-model artefact.** A fully turbulent boundary layer recovers only 0.008 of the 0.14 gap. The separated, drag-heavy outboard flow appears with both models. This points to the mesh resolution (and the Student cell limit) more than to the laminar-bubble modelling.
- Thrust and M_oop are insensitive (< 0.5 %), so the flap gain and the structures lead's loads do not depend on the transition choice.

**6.6a Cp and Ct vs TSR (C1-7, C1-1, C1-8; CFD vs BEM rerun 5 m/s, 1.225 kg/m³, hub 0.130 m; `C1_cp_ct_vs_tsr.png`, `C1_tsr_curve.csv`).**

| TSR | Run | Cp CFD | Cp BEM | CFD/BEM | Ct CFD | Ct BEM | CFD/BEM |
|---|---|---|---|---|---|---|---|
| 5 | C1-7 | 0.261 | 0.356 | 0.73 | 0.653 | 0.601 | 1.09 |
| 7 | C1-1 | 0.249 | 0.390 | 0.64 | 0.901 | 0.826 | 1.09 |
| 9 | C1-8 | 0.127 | 0.291 | 0.44 | 1.129 | 0.951 | 1.19 |

- The CFD Cp curve is flat between TSR 5 and 7 and drops steeply by TSR 9. Its peak is at or below TSR 5–6, lower than BEM's (TSR 6). None of the three points reaches Cp 0.30.
- The CFD/BEM Cp ratio falls as TSR rises (0.73 → 0.64 → 0.44). That is what excess profile drag does: the drag penalty on Cp grows roughly with TSR × Cd/Cl. It agrees with the outboard pressure-drag diagnosis in 6.2 (equivalent Cd ≈ 0.06 against 0.023 in BEM).
- Ct tracks BEM to +9 % at TSR 5 and 7 and is +19 % at TSR 9.
- Torque stays positive at all three points. C1-8 has the noisiest monitor (torque band 14 % of a small mean, 0.17 N·m), so its Cp is the least certain (±0.01).
- Spanwise loads at the three TSRs: `C1_spanwise_tsr.png`. BEM spanwise data are stored for TSR 7 only.

**6.7 Flap sign mapping (confirmed by CFD).** CAD +δ = aero +δ: the trailing edge moves toward the pressure side (−Z, upwind), which adds lift. CFD shows thrust +2.31 N and M_oop +0.334 N·m at +10°, and thrust −2.50 N and M_oop −0.374 N·m at −10°. See `C1_flap_sign_mapping.csv`. Hinge moment (flap, about the R3 hinge axis, CFD): −0.0005 N·m at 0°, −0.0011 N·m at +10°, −0.0014 N·m at R7 +10°.

## 7. Checks
| Check | Result |
|---|---|
| Torque positive at D7 | **PASS**: +0.427 N·m (CFD) |
| Torque flat to 0.5% over the last 500 iterations | **FAIL**: the band is 1.8–4.8% (a steady oscillation, likely separation unsteadiness in a steady solver). Means over 500 iterations are used. Residual histories are in `C1_convergence_<run>.png`. |
| y+ ≈ 1 | **PASS (mean)**: mean 1.8–2.0; max 60–75 at the LE and TE (CFD) |
| Cp/Ct within 25% of BEM | Ct **PASS** (+9%); Cp **FAIL** (−36%; waived, checkpoint 4 option 1) |
| Cp/Ct within the plan's 10–15% | Ct **PASS**; Cp **FAIL** |
| The structures lead's export integrates to within 1% | **PASS**: 0.00% vs the Fluent thrust monitor at the same iteration (C1-1, C1-2, C1-5) |
| Flap gain vs 0.0115 (30% flag) | **FLAG**: 0.0354 N·m/deg, +207% |
| Mesh trend (M1–M3) | Thrust −6.7% then −0.6% (converging). Torque −0.8% then −25% (not converging). Labelled "sensitivity trend, not a converged GCI" (`C1_mesh_trend.png`). |

## 8. Deviations from the plan
- **Sealed hinge cove and flap-end gaps** (course track, checkpoint 0). The spring track keeps the gaps.
- **Blade = station table + SD7062 with the turbine-correct twist** on R3's planform (option A, checkpoint 1). R3 as built has its twist mirrored.
- **Spinner/tail cone hub** (r 0.25 m) instead of a 0.06 m slip cylinder over the whole domain, which had made M2 unsolvable.
- **Non-conformal periodic interface** instead of a conformal one, because the poly fill does not match the two sides.
- **Poor-mesh numerics on.** Without them Transition SST diverged.
- **The Cp > 25 % from BEM stop was waived** (checkpoint 4, option 1). All variants ran on M2 and are reported as differences.
- C1-6, C1-7 and C1-8 (optional at checkpoint 0) were run on 6 Dec, after Case 2, on the same M2 mesh as C1-1.

## 9. Open items and caveats
- Absolute Cp is mesh- and separation-limited: M3 is further from BEM than M2. The fully turbulent run (C1-6) moves Cp by only +3 %, so the transition model is not the cause. Settling it needs a finer mesh beyond the Student limit (*revised, 7 Dec review R2.3:* meeting the Ansys Transition SST guidance of 100–150 chordwise cells per side would need roughly 3× the 1,048,576-cell cap, hand calc).
- *Added (7 Dec review, R3):* the CFD inflow is a quiet-tunnel case (Tu ≈ 0.07 % of W, Ncrit ≈ 9). The rig has 1.8–2.0 % of W (Ncrit ≈ 1) and an integral length scale close to the chord, so the C1-1 bubble is not expected on the rig.
- The steady runs oscillate (torque band 1.8–4.8 %). Means over 500 iterations are used, and the root moments are final-iteration values.
- Uniform inflow only. The 1P load amplitude must come from OpenFAST.
- Torsion is aerodynamic only. The inertial and centrifugal parts are not included. *Added (7 Dec review, R5):* in absolute terms the flap changes root torsion by −6.0 / +5.8 mN·m at +10 / −10° (CFD); an assumed centrifugal (propeller) moment is 2–5 mN·m, the same order. *8 Dec:* Badr set the spec basis to CFD, with BEM as a lower bound. Proposed spec: |ΔT| ≤ 6 mN·m at ±10° or elastic twist ≤ 0.25°; the CFD values sit at that limit, and the twist (0.08–0.43°, assumed GJ) needs the structures lead's section properties.
- The flap gain is 3× the SIL model's. The controls lead should retune before trusting the loop gains (see also Case 2).

## 10. Figure and data index
- `figures\`: mesh trend, convergence per run, Cp/Ct vs BEM, spanwise loads per run and flap overlay, section Cp at 5 radii, flap gain, pitch effect, specs.
- `data\`: `C1_integrated.csv`, `C1_root_moments.csv`, `C1_hinge_torsion.csv`, `C1_spanwise_<run>.csv`, `C1_surface_cp_<run>_r<mm>.csv`, `C1_mesh_trend.csv`, `C1_bem_reference.csv`, `C1_specs.csv`, `C1_flap_sign_mapping.csv`, plus the diagnosis files.
- `screenshots\`: these are drawn in matplotlib from Fluent cell-centre exports, as for Case 5. There are no rendered Fluent pictures because batch image export is not used. The views exported from Fluent are made by `scripts\case1_fluent_export_views.py` and drawn by `scripts\case1_shots_views.py`; the blade surface views by `scripts\case1_shots_mpl.py`.
  - `C1_model_BC.png`: domain and boundaries, to scale.
  - `C1_mesh_overview.png`: meridional plane, cell size.
  - `C1_mesh_blade.png`: blade surface mesh.
  - `C1_mesh_section_r516.png`: mid-flap section with prism layers.
  - `C1_yplus_C1-1.png`
  - `C1_cp_surface_<run>.png`
  - `C1_wallshear_<run>_suction.png`: separation map.
  - `C1_flap_compare.png`: mid-flap section Cp at 0 and ±10°.
  - `C1_tipvortex_C1-1.png`: the wake plane. The coarse far field does not resolve a distinct tip vortex.
- For the structures lead: `..\Case1_pressure_for_Case3\`.
- Scripts: `C:\FlapJacks_CFD\scripts\case1_*.py`, `post_case1.py`. Commands are in `RUN_LOG.md`.
- `figures\` index:
  - `C1_mesh_trend.png`: torque, thrust and M_oop vs cells (M1–M3).
  - `C1_mesh_study.png`: the checkpoint 4 mesh study.
  - `C1_convergence_<run>.png`: residuals and the torque monitor.
  - `C1_cp_ct_vs_bem.png`: CFD vs BEM vs the NREL band and the Cp target.
  - `C1_cp_ct_vs_tsr.png`: Cp and Ct vs TSR (C1-7, C1-1, C1-8, and C1-6) against the BEM curves.
  - `C1_transition_vs_sst.png`: C1-1 vs C1-6, spanwise loads and section Cp.
  - `C1_spanwise_tsr.png`: spanwise loads at TSR 5 / 7 / 9.
  - `C1_convergence_C1-6|7|8.png`: torque and thrust monitors of the optional runs.
- Optional-run data: `C1_tsr_curve.csv`, `C1_transition_vs_sst.csv`, `C1_spanwise_C1-6|7|8.csv`; rows C1-6/7/8 in `C1_integrated.csv`, `C1_root_moments.csv`, `C1_hinge_torsion.csv` (script `scripts\case1_optional_post.py`).
  - `C1_spanwise_loads_<run>.png`: Fn and Ft vs r, CFD vs BEM.
  - `C1_spanwise_loads_flap.png`: the flap's spanwise effect.
  - `C1_spanwise_vs_BEM.png`: mesh study, spanwise.
  - `C1_surface_cp_<run>.png`: section Cp at 5 radii.
  - `C1_flap_gain.png`: M_oop vs δ against the SIL slope.
  - `C1_pitch_effect.png`: C1-1 vs C1-4 with BEM.
  - `C1_specs.png`: power and torsion changes against the limits.

## Revisions (7 Dec review)
Original CFD numbers are unchanged. Text edits only, from the review follow-up (`docs\REVIEW_BRIEF_20261207.md`, results in `results\review\`):
- §1 item 2: the laminar bubble is no longer given as the cause of the Cp shortfall. R1 verdict (a): Transition SST predicts a bubble that the fully turbulent C1-6 lacks, but the integrated loads differ by only ~3 %. Mesh resolution added as the leading candidate (R2.3); XFOIL / panel checks pending (R2.1–2.2).
- §6.2: revised diagnosis bullet added after the original (kept) wall-shear bullet, with the R1 reversed-area fractions, the γ / μt evidence and the R3 inflow comparison.
- §9: mesh-guidance hand calc (R2.3), the CFD-vs-rig inflow note (R3) and the absolute torsion numbers (R5) added.

## Revisions (8 Dec review follow-up)
- §1 item 2: XFOIL 6.99 drag and the panel-app / XFOIL / CFD Cp overlay added (R2.1–2.2); the drag excess is called mostly numerical *(Withdrawn 10 Dec: the 2-D section CFD gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, so the chordwise mesh is an unlikely cause; see [`section2d/SECTION_2D_report.md`](../../section2d/SECTION_2D_report.md).)*
- §9: the torsion spec basis is CFD (8 Dec) and the proposed absolute limit is stated.
