# Aerodynamics: CFD, XFOIL and BEM of the flapped rotor

ANSYS Fluent CFD, XFOIL and blade-element momentum (BEM) analysis of a 1:100-scale model of the NREL 5-MW offshore reference rotor fitted with active trailing-edge flaps (ATEFs). The goal is to measure how much blade-root bending moment a small flap can control, and how fast, so the flap controller can be designed around real numbers instead of an assumed plant.

**Owner: Badr Elsayed**, aerodynamics lead of the [Flap Jacks project](../README.md). Everything in this section is my own work.<br>
*ANSYS Fluent 2026 R1 (scripted with PyFluent) · XFOIL 6.99 · Python / NumPy / Matplotlib.*

> **Status (11 Dec 2026):** fall results complete, including the CFD re-run at the rig operating point (3.32 m/s, 320 and 352 rpm, rig turbulence). **Next:** a 1P flap sine at rig speed, and the spring rig test.

<img src="figures/showcase/blade_surface_pressure.png" alt="Pressure coefficient on both sides of the blade and at four radii" width="100%"><br>
<sub>Surface pressure on the blade from the 3-D rotor CFD (Case 1, 5 m/s, 530.5 rpm, flap 0°).</sub>

## What was simulated

| Case | Question | Model |
|---|---|---|
| **Case 1, steady rotor** | Does the rotor meet its Cp and Ct targets, and how much root moment does a flap angle buy? | 120° periodic sector with one blade, rotating frame (MRF), Transition SST, 5 m/s at 530.5 rpm (TSR 7) |
| **Case 2, moving flap** | How fast does the root moment respond when the flap moves, and what transfer function should the controller use? | Transient, dynamic-mesh flap (0→10° step in 3.1 ms, and a ±10° sinusoid at the 1P frequency) |
| **Case 5, fan-wall rig** | Can a 3 × 3 wall of box fans produce the test wind speed? | Steady RANS, k-ω SST, assumed fan curves and straightener losses |
| **XFOIL flap authority** | How much lift does the SD7062 airfoil gain per degree of flap at the model's Reynolds numbers? | XFOIL viscous and inviscid polars, Re 50k and 70k |
| **XFOIL study** | What are the SD7062's polars at the rotor's Reynolds numbers and at rig turbulence? Is there a laminar bubble? What hinge moment does the flap see, and does XFOIL match wind-tunnel data? | XFOIL 6.99, Re 20k–85k, Ncrit 1 and 5, 88 flapped polars; UIUC wind-tunnel SD7062 data |
| **BEM** | What are Cp, Ct, the pitch response and the flap gain at the design and rig operating points, and which 1P/2P loads must the flap controller reject? | Steady BEM on the XFOIL polars; unsteady, azimuth-stepped BEM with Øye dynamic inflow; validated on the NREL 5-MW rotor |
| **Case 1 at rig speed** | What flap gain and power cost does the fan-wall rig actually give? | Case 1 setup at 3.32 m/s: 352.3 rpm (TSR 7) and 320 rpm (TSR 6.36), flap 0/±10°, inlet turbulence matched to the fan wall (9.4–9.5 % at the rotor) |
| **2-D section CFD** | Is the 3-D CFD's extra section drag, flap gain and hinge moment the airfoil, or the chordwise mesh? | SD7062 at r 0.516 m, flap 0/±10°, Re 70k and 47k; URANS Transition SST on C-grids with 45, 260 and 400 cells per side; XFOIL at the same points |
| **Three-way comparison** | Where do CFD, BEM and XFOIL agree, where do they not, and why? | Ratios of every shared quantity, and a section-level check against the wind tunnel |

All CFD runs used the Ansys Student licence: coarse meshes of 159k–587k cells, under the 1,048,576-cell cap.

## Results

Every number below is taken from the reports in this folder and labelled with its source.

**Rotor performance (Case 1).** At TSR 7 the CFD gives Cp 0.249 and Ct 0.901, against BEM's 0.390 and 0.826. The Cp shortfall is outboard pressure drag. A fully turbulent run changes Cp by only +3 %, so the laminar separation bubble that Transition SST predicts is not the cause. In the 8 Dec review, XFOIL gave section drag of Cd 0.029–0.044 at the CFD section angles, against the CFD's 0.062–0.076. The 8 Dec review first blamed the coarse chordwise mesh (33–56 cells on the suction side), but the 10 Dec 2-D section check makes that unlikely: in 2-D the same airfoil gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, against 2.2× backed out of the 3-D run. So 3-D flow over the blade (flap ends, tip and root) is the likely contributor, along with the section back-out; a 3-D mesh-sensitivity check, which the Student cell cap doesn't allow, would confirm it. The CFD is used for differences between runs, with BEM alongside for absolute performance.

**Flap authority at rig speed (Case 1 rig, 10–11 Dec).** The fan wall gives 3.32 m/s, not 5 m/s, so Case 1 was re-run at the rig operating point with the rig's inlet turbulence:
- **Flap gain: 0.0151 N·m/deg at 352.3 rpm and 0.0126 N·m/deg at 320 rpm (CFD).** BEM gives 0.0082 and 0.0070 about the same point, r = 0.060 m (0.0092 and 0.0079 about the rotor axis), and a hand calc (design-point gain × dynamic-pressure ratio) gives 0.0156.
- The gain scales with dynamic pressure: 0.43× the design-point value against a (3.32/5)² ratio of 0.44, and 0.83× from 352 to 320 rpm against (320/352.3)² = 0.83. So the lower Reynolds number and the rig turbulence barely change the flap's authority per unit dynamic pressure.
- CFD/BEM is 1.8 to 1.9× on that common point, against 1.9× at the design point; the 2-D section CFD points to 3-D effects at the flap for that excess.
- **Power cost:** at 320 rpm, +10° flap costs 3.4 % of power, inside the 5 % limit; −10° costs 17 %. At 352 rpm the costs are 9.6 % and 21.7 %.
- **Rotor loads at 352 rpm:** root moment 0.923 N·m per blade about r = 0.060 m; BEM gives 0.799 N·m about the same point, 13.5 % lower (0.927 N·m is the BEM moment about the rotor axis); Ct 0.888, 17 % above BEM's 0.762; Cp 0.20 against BEM's 0.36, the same power gap as at the design point. The rig turbulence costs 14 % of Cp but only 1 % of thrust and root moment.
- **For controls:** both rig gains sit below the 0.020–0.046 N·m/deg range the controller was checked over, and the 320 rpm SIL used the BEM gain (0.0079). A SIL re-run with 0.0126 is the next controls step ([Controls](../controls/)).
- Report: [`cfd/Case1_rig/Case1_rig_report.md`](cfd/Case1_rig/Case1_rig_report.md).

**Flap authority at the design point (Cases 1 and 2, 530.5 rpm).** The steady flap gain is 0.0354 N·m/deg (Case 1, CFD), 3.1× the 0.0115 N·m/deg that the original control model assumed. A 0→10° flap step moves the root moment with t63 = 1.9 ms and t90 = 2.8 ms. It peaks at 0.419 N·m at 34 ms, then relaxes over about one revolution as the rotor's induced inflow catches up. The fitted transfer function, refit over the 4-revolution C2-1-long record, has K_ss = 0.0325 N·m/deg steady and 0.041 N·m/deg at 1P and above, with τ_f = 0.5 ms and τᵢ = 78 ms (R² 0.973). The first 1.5 revolutions alone give τᵢ = 147 ms because the slow inflow relaxation is not yet complete; the 1P gain changes by only 1 % between the two windows. A direct 1P sinusoid (±10° at 8.84 Hz) gives 0.0457 N·m/deg at −0.6° phase. That is an amplitude ratio of 1.29 over the steady slope, against Theodorsen's 2D prediction of 0.94 at −5.1°: the rotor's dynamic inflow raises the gain and cancels the 2D lag.

**Airfoil flap authority (XFOIL).** On the SD7062 at α = 4°, the viscous lift slope with flap angle is 0.040 per degree at Re 50k and 0.042 at Re 70k. The inviscid value is 0.065, so viscous effects leave about 64 % of the inviscid authority.

**Section data against the wind tunnel (XFOIL, 9 Dec).**
- At Re 100k, XFOIL matches the UIUC wind-tunnel SD7062 lift: ΔCl within ±0.06.
- At Re 60k it does not. At 4° the tunnel section reaches only Cl 0.53 with Cd 0.058; XFOIL gives Cl 0.76–0.81 and Cd 0.024–0.036.
- The rotor sections run at Re 35k–71k, so this is the largest uncertainty in the whole study.
- At TSR 7, BEM gives Cp 0.151 with the tunnel polars and 0.391 with the XFOIL polars. The CFD's 0.249 lies between the two.

**Three-way comparison (9 Dec, design point; the rig-speed runs above show the same pattern).**
- **Thrust agrees, power does not.** CFD/BEM Ct is 1.10–1.12 at TSR 5–7; CFD/BEM Cp is 0.41–0.77.
- **Why:** at the flap mid-span section, the CFD has XFOIL's lift (Cl 0.888 against 0.835) but wind-tunnel-level drag (Cd 0.063, against 0.029 from XFOIL and 0.058 from the tunnel at Re 60k). That puts its Cp between the two BEM curves.
- **The flap is consistently stronger in CFD:**
  - root-moment gain 1.9× BEM about r = 0.060 m (1.69× with the BEM moment about the rotor axis); the section load on the flap span itself responds 1.60× more strongly; BEM cannot model the load that spills past the flap ends;
  - hinge moment 2.6–2.7× XFOIL.
- Write-up: [`comparison/AERO_COMPARISON.md`](comparison/AERO_COMPARISON.md).

**2-D section CFD (10 Dec).** The same section in 2-D, from the 3-D mesh's chordwise resolution (45 cells per side) to 400:
- Section drag Cd 0.031 converged (0.035 at 45 per side), 1.1× XFOIL against 2.2× in 3-D.
- Flap gain ΔCl/δ 0.033 per degree, 0.85× XFOIL; hinge moment 1.2–1.3× XFOIL on every mesh.
- So the 3-D gaps are most likely 3-D effects (flap-end spill, rotation, the 3-D mesh at the flap ends) or the section back-out, rather than the airfoil or the chordwise mesh; a 3-D mesh-sensitivity check is still open. At the rig's Re 47k with inlet turbulence, the 2-D CFD matches XFOIL at Ncrit 1.2.
- Write-up: [`section2d/SECTION_2D_report.md`](section2d/SECTION_2D_report.md).

**Unsteady loads for the controller (BEM, 9 Dec).** Root-moment disturbance per blade:
- **Fan-wall rig at 320 rpm:** 1P 0.015, 2P 0.018 and 4P 0.059 N·m. The 3 × 3 fan pattern is what drives 4P.
- **10 % turbulence:** adds about 0.02–0.03 N·m at 1P and 2P.
- **The control model's assumed 0.12 N·m 1P:** matches an outdoor 0.2 shear exponent (0.119 N·m), which the rig cannot produce.
- **BEM flap gain:** 0.021 N·m/deg at the design point and 0.008–0.009 at rig speed.
- **Flap step (unsteady BEM):** the instant jump matches the CFD (0.0411 against 0.0414 N·m/deg); the inflow then relaxes with τᵢ 149 ms (Øye) against the CFD's 78 ms.
- **Collective vs cyclic flap:** the blades couple through the wake. At 1P the cyclic gain is 0.55–0.69× the collective one, so a plant built by superposing one-blade responses is 1.6–1.8× too high for cyclic control.

**BEM solver check.** On the NREL 5-MW reference rotor, with NREL's own blade and airfoil tables, the in-house BEM gives Cp max 0.493 at TSR 7.75. The published value is 0.482 at TSR 7.55, so BEM is 2.3 % high. The model-scale gaps above therefore come from the section data and the CFD mesh, not from the solver.

**Test rig (Case 5).** No 3 × 3 box-fan wall reaches the 5.0 m/s design speed. The best option gives a disc-mean speed of 3.32 m/s at 1.5 m. Reaching 5.0 m/s would need about 2,609 CFM per fan at about 36 Pa, which is above the free-air rating of any 20-inch box fan (CFD with assumed fan curves).

## Figures

<img src="figures/showcase/flap_authority_and_step.png" alt="Flap authority and flap step response" width="100%"><br>
<sub>a) Change in root moment with flap angle: CFD (about r = 0.060 m), BEM (about the rotor axis) and the gain first assumed. b) Response to a 0→10° flap step. Both at 5 m/s, 530.5 rpm.</sub>

<img src="figures/showcase/fan_wall_wind_speed.png" alt="Wind speed behind the fan wall, from the side and at the rotor plane" width="100%"><br>
<sub>Case 5, best 3 × 3 option: axial wind speed from the side and at the rotor plane, 1.5 m from the flow straightener. White: rotor positions. Dotted: wall outline. Dashed: the core within ±10 % of the mean. The nine fan jets have not yet merged.</sub>

<table>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/09_C1_wallshear_C1-1_suction.png" alt="Suction-side wall shear on the CFD blade"><br><sub>Case 1: wall-shear direction on the suction side. Orange marks reversed flow, 24 % of the suction-side faces.</sub></td>
<td width="50%" valign="top"><img src="figures/flow-separation/6_separation_model_vs_full_scale.png" alt="Flow separation at model and full scale"><br><sub>SD7062 at α = 4° from the <a href="https://github.com/badrelsayedNYU/vortex-panel-solver">panel solver</a>: the flow separates at model scale (a) and stays attached at full scale (b). Layer thickness is drawn 2×; the hatched wake is a sketch.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/03_C1_model_BC.png" alt="Case 1 model"><br><sub>Case 1 domain: 120° periodic sector, rotating frame, velocity inlet 2D upstream and pressure outlet 5D downstream.</sub></td>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/08_C1_spanwise_vs_BEM.png" alt="Spanwise loads, CFD vs BEM"><br><sub>Case 1 spanwise loads, CFD vs BEM.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/11_C1_cp_ct_vs_tsr.png" alt="Cp and Ct vs TSR"><br><sub>Cp and Ct against tip-speed ratio. The CFD/BEM Cp ratio falls from 0.73 to 0.44 between TSR 5 and 9, as excess profile drag would cause. The BEM here is the 5 m/s rerun used in the Case 1 report; the comparison figure at the bottom of this table uses BEM case E, which gives 0.77 to 0.41.</sub></td>
<td width="50%" valign="top"><img src="cfd/review-2026-12-08/C2-1-long/figures/C2_step_fit_long.png" alt="Flap step response"><br><sub>Case 2: root-moment response to a 0→10° flap step over 4 revolutions, with the two transfer-function fits. The lead-lag fit gives 0.0325 N·m/deg steady and τᵢ = 78 ms.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/12_C2_theodorsen_C2-2.png" alt="1P sinusoid vs Theodorsen"><br><sub>Case 2: 1P flap sinusoid compared with Theodorsen's 2D theory.</sub></td>
<td width="50%" valign="top"><img src="xfoil/flap-authority/flap_authority.png" alt="XFOIL flap authority"><br><sub>XFOIL: SD7062 lift vs flap angle, viscous (Re 50k, 70k) and inviscid.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/02_C5_model_BC.png" alt="Case 5 fan wall model"><br><sub>Case 5 domain: the 3 × 3 fan wall from the side and from the front.</sub></td>
<td width="50%" valign="top"><img src="cfd/review-2026-12-08/R2_drag/figures/R2_cp_overlay_r516.png" alt="Cp overlay CFD vs XFOIL vs panel"><br><sub>8 Dec review: section Cp at r = 516 mm from the CFD, XFOIL and a panel method. The CFD does not recover pressure at the trailing edge.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="xfoil/results/figures/validation_uiuc.png" alt="XFOIL vs UIUC wind tunnel"><br><sub>XFOIL against the UIUC wind-tunnel SD7062 data at Re 60k and 100k.</sub></td>
<td width="50%" valign="top"><img src="bem/results/figures/bem_uiuc_sensitivity.png" alt="BEM with XFOIL vs UIUC polars"><br><sub>BEM Cp and Ct with XFOIL polars and with wind-tunnel polars. CFD Case 1 Cp lies between them at TSR 5 and 7 and below both at TSR 9; CFD Ct is above both.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="bem/results/figures/bem_unsteady_azimuth.png" alt="Unsteady BEM root moment vs azimuth"><br><sub>Unsteady BEM: root moment against azimuth for shear, yaw and the fan-wall inflow.</sub></td>
<td width="50%" valign="top"><img src="bem/results/figures/bem_nrel5mw_validation.png" alt="NREL 5-MW validation"><br><sub>BEM solver check on the NREL 5-MW rotor against the published peak Cp.</sub></td>
</tr>
<tr>
<td colspan="2" valign="top"><img src="section2d/results/figures/sec2d_cp.png" alt="2-D section CFD Cp"><br><sub>SD7062 at r 0.516 m, flap 0 and ±10°: 2-D CFD, XFOIL and the 3-D CFD section. The 3-D CFD carries more load over the aft 40 %.</sub></td>
</tr>
<tr>
<td colspan="2" valign="top"><img src="comparison/results/figures/aero_comparison.png" alt="CFD vs BEM vs XFOIL"><br><sub>Left: CFD against BEM and XFOIL for every shared quantity. Right: the SD7062 section near 4° from the CFD, XFOIL and the wind tunnel.</sub></td>
</tr>
</table>

## Folder layout

| Path | Contents |
|---|---|
| [`cfd/CFD_Summary.md`](cfd/CFD_Summary.md) | Start here: conclusions for every case, checks, deviations from plan |
| [`cfd/Critical_results_table.csv`](cfd/Critical_results_table.csv) | The key numbers in one table (also as `.png`) |
| [`cfd/Case1_steady_rotor/`](cfd/Case1_steady_rotor/) | Case 1 report, data, figures and Fluent screenshots |
| [`cfd/Case2_moving_flap/`](cfd/Case2_moving_flap/), [`cfd/Case2_flap_TF/`](cfd/Case2_flap_TF/) | Case 2 report, data, figures and scripts; the fitted flap transfer function and time series |
| [`cfd/Case5_fan_wall/`](cfd/Case5_fan_wall/), [`cfd/Case5_inflow/`](cfd/Case5_inflow/) | Case 5 report, data, figures and scripts; the inflow profile at the rotor plane |
| [`cfd/Case1_rig/`](cfd/Case1_rig/) | Case 1 at rig speed (10–11 Dec): report, gain table, run data, section Cp and figures; BEM line-up in [`bem/results/bem_rig_lineup.csv`](bem/results/bem_rig_lineup.csv) |
| [`cfd/Stage1_geometry/`](cfd/Stage1_geometry/) | Blade geometry checks before meshing: R3 CAD sections and twist against the design table |
| [`cfd/review-2026-12-08/`](cfd/review-2026-12-08/) | Follow-up review (`REVIEW_RESPONSE.md`): laminar bubble (R1), drag vs XFOIL and mesh resolution (R2), inflow turbulence (R3), collective vs cyclic flap plant (R4), specs (R5), rig (R6), C2-2 divergence (R7), longer C2-1 run |
| [`cfd/scripts/`](cfd/scripts/) | PyFluent scripts for meshing, solving and post-processing, plus figure scripts |
| [`cfd/Presentation_figures/`](cfd/Presentation_figures/) | Summary figures |
| [`figures/`](figures/) | Showcase figures for the front page, and the SD7062 and flow-separation figures |
| [`xfoil/`](xfoil/) | SD7062 inputs, XFOIL polars, BEM code and results, run logs, and the flap authority script |
| [`xfoil/flap-authority/`](xfoil/flap-authority/) | Flap authority report (PDF), results CSV and figures |
| [`bem/`](bem/) | Rotor performance report (PDF) and Cp/Ct sweeps (30 Nov) |
| [`xfoil/XFOIL_report.md`](xfoil/XFOIL_report.md), [`xfoil/scripts/`](xfoil/scripts/), [`xfoil/results/`](xfoil/results/) | XFOIL study (9 Dec): polar sets, rig polars and bubble check, flapped polars, hinge moment, wind-tunnel validation |
| [`bem/BEM_report.md`](bem/BEM_report.md), [`bem/scripts/`](bem/scripts/), [`bem/results/`](bem/results/) | BEM study (9 Dec): operating points, pitch, flap gain, unsteady loads and load time series, flap step and collective vs cyclic flap, wind-tunnel sensitivity, NREL 5-MW check |
| [`section2d/`](section2d/) | 2-D section CFD (10 Dec): report, mesh and run scripts, XFOIL at the same points, Cp/Cf data and figures |
| [`comparison/`](comparison/) | CFD vs BEM vs XFOIL comparison, and the comparison figure above |

## Running the scripts

- **BEM:** run from [`xfoil/1 - Inputs and code/`](xfoil/1%20-%20Inputs%20and%20code/) (needs NumPy, plus Matplotlib for the plot):
  - `python flapjacks_bem.py --blade FlapJacks_blade_stations_from_qpr.csv --polar "../2 - XFOIL polars/sd7062_re70k.pol"` reproduces [`bem/bem_70k_sweep.csv`](bem/bem_70k_sweep.csv) exactly (TSR 7: Cp 0.41478, Ct 0.85953). Add `--polar "../2 - XFOIL polars/sd7062_re50k.pol"` before the 70k polar to reproduce [`bem/bem_sweep.csv`](bem/bem_sweep.csv).
  - The script defaults to the 30 Nov setup, 5.7 m/s. Add `--V 5` for the 5 m/s design point: with a single-Re polar, Cp and Ct are unchanged and only rpm, power and thrust scale.
  - Outputs go to `bem_sweep.csv`, `bem_span_TSR7.csv` and `bem_cp_ct.png` in the current folder (`--out` sets the prefix).
  - The design-point BEM values used against CFD (Cp 0.390, Ct 0.826) come from [`bem/scripts/bem_steps_1to3.py`](bem/scripts/bem_steps_1to3.py), which uses the local project paths below.
- **XFOIL flap authority:** `python flap_authority_xfoil.py --xfoil path/to/xfoil.exe --airfoil sd7062.dat --re 50000 70000`. It writes `flap_results.csv` and the figures, and needs XFOIL 6.99 and NumPy.
- **XFOIL and BEM studies (9 Dec):**
  - The scripts in `xfoil/scripts/`, `bem/scripts/` and `comparison/scripts/` were run from a local project folder (`C:\FlapJacks_CFD`, with XFOIL at `C:\XFOIL\xfoil.exe`) and use its paths.
  - The third-party reference data is not redistributed here:
    - UIUC SD7062: https://m-selig.ae.illinois.edu/pd/pub/lsat/vol3/
    - NREL 5-MW tables: OpenFAST r-test repository, `glue-codes/openfast/5MW_Baseline`
- **CFD:** the scripts in `cfd/scripts/` and each case's `scripts/` drive ANSYS Fluent 2026 R1 through PyFluent (`ansys-fluent-core`). They expect the Fluent case files and a local project folder, and those are not included here: the solver files are too large. The post-processing scripts work from the exported CSVs, which are included.

## Limitations

These are course-track results on coarse meshes under the Student licence. The flap hinge cove and the flap-end gaps are sealed. Inflow is uniform and axial, with no shear, tilt or yaw. The flap moves by dynamic-mesh morphing, not an overset mesh. Each report lists its own checks and deviations, and absolute CFD power should be read alongside BEM.

- **Section data:** the low-Reynolds section data is the largest uncertainty. BEM on wind-tunnel and on XFOIL polars brackets the design-point Cp between 0.15 and 0.39.
- **Unsteady BEM:** the shear exponent and turbulence length scales are assumed.
