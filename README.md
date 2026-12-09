# Smart Rotor Aerodynamics: CFD of a Flapped 1:100 Wind Turbine Rotor

ANSYS Fluent CFD, XFOIL and blade-element momentum (BEM) analysis of a 1:100-scale model of the NREL 5-MW offshore reference rotor fitted with active trailing-edge flaps (ATEFs). The goal is to measure how much blade-root bending moment a small flap can control, and how fast, so the flap controller can be designed around real numbers instead of an assumed plant.

*Badr Elsayed. ANSYS Fluent 2026 R1 (scripted with PyFluent) · XFOIL 6.99 · Python / NumPy / Matplotlib.*

This is my part of **Flap Jacks**, a five-person NYU Tandon senior design team (mentor Prof. Iskender Sahin). I was the aerodynamics lead, and this repo contains my aerodynamic analysis. Team: Badr Elsayed (aerodynamics), Simon Song (controls), Carl Lin (structures), Zezhong An (CAD and fabrication), Tyler Morris (electronics and budget).

![Suction-side wall shear on the CFD blade](cfd/Presentation_figures/09_C1_wallshear_C1-1_suction.png)

## What was simulated

| Case | Question | Model |
|---|---|---|
| **Case 1, steady rotor** | Does the rotor meet its Cp and Ct targets, and how much root moment does a flap angle buy? | 120° periodic sector with one blade, rotating frame (MRF), Transition SST, 5 m/s at 530.5 rpm (TSR 7) |
| **Case 2, moving flap** | How fast does the root moment respond when the flap moves, and what transfer function should the controller use? | Transient, dynamic-mesh flap (0→10° step in 3.1 ms, and a ±10° sinusoid at the 1P frequency) |
| **Case 5, fan-wall rig** | Can a 3 × 3 wall of box fans produce the test wind speed? | Steady RANS, k-ω SST, assumed fan curves and straightener losses |
| **XFOIL flap authority** | How much lift does the SD7062 airfoil gain per degree of flap at the model's Reynolds numbers? | XFOIL viscous and inviscid polars, Re 50k and 70k |
| **BEM** | What do Cp and Ct look like across tip-speed ratio, as a baseline for the CFD? | Steady BEM on the XFOIL polars |

All CFD runs used the Ansys Student licence: coarse meshes of 159k–587k cells, under the 1,048,576-cell cap.

## Results

Every number below is taken from the reports in this repo and labelled with its source.

**Rotor performance (Case 1).** At TSR 7 the CFD gives Cp 0.249 and Ct 0.901, against BEM's 0.390 and 0.826. The Cp shortfall is outboard pressure drag. A fully turbulent run changes Cp by only +3 %, so the laminar separation bubble that Transition SST predicts is not the cause. In the 8 Dec review, XFOIL gave section drag of Cd 0.029–0.044 at the CFD section angles, against the CFD's 0.062–0.076, so about half of the CFD section drag is numerical. The suction side has 33–56 chordwise cells, against the 100–150 that Ansys recommends, and fixing that would need about 3× the Student cell cap. The CFD is therefore used for differences between runs, with BEM alongside for absolute performance.

**Flap authority (Cases 1 and 2).** The steady flap gain is 0.0354 N·m/deg (Case 1, CFD), 3.1× the 0.0115 N·m/deg that the original control model assumed. A 0→10° flap step moves the root moment with t63 = 1.9 ms and t90 = 2.8 ms. It peaks at 0.419 N·m at 34 ms, then relaxes over about one revolution as the rotor's induced inflow catches up. The fitted transfer function has K_ss = 0.0295 N·m/deg steady and 0.0407 N·m/deg at 1P and above, with τ_f = 0.4 ms and τᵢ = 147 ms. A direct 1P sinusoid (±10° at 8.84 Hz) gives 0.0457 N·m/deg at −0.6° phase. That is an amplitude ratio of 1.29 over the steady slope, against Theodorsen's 2D prediction of 0.94 at −5.1°: the rotor's dynamic inflow raises the gain and cancels the 2D lag.

**Airfoil flap authority (XFOIL).** On the SD7062 at α = 4°, the viscous lift slope with flap angle is 0.040 per degree at Re 50k and 0.042 at Re 70k. The inviscid value is 0.065, so viscous effects leave about 64 % of the inviscid authority.

**Test rig (Case 5).** No 3 × 3 box-fan wall reaches the 5.0 m/s design speed. The best option gives a disc-mean speed of 3.32 m/s at 1.5 m. Reaching 5.0 m/s would need about 2,609 CFM per fan at about 36 Pa, which is above the free-air rating of any 20-inch box fan (CFD with assumed fan curves).

## Figures

<table>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/03_C1_model_BC.png" alt="Case 1 model"><br><sub>Case 1 domain: 120° periodic sector, rotating frame, velocity inlet 2D upstream and pressure outlet 5D downstream.</sub></td>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/08_C1_spanwise_vs_BEM.png" alt="Spanwise loads, CFD vs BEM"><br><sub>Case 1 spanwise loads, CFD vs BEM.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/11_C1_cp_ct_vs_tsr.png" alt="Cp and Ct vs TSR"><br><sub>Cp and Ct against tip-speed ratio. The CFD/BEM Cp ratio falls from 0.73 to 0.44 between TSR 5 and 9, as excess profile drag would cause.</sub></td>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/10_C2_step_fit.png" alt="Flap step response"><br><sub>Case 2: root-moment response to a 0→10° flap step, with the two transfer-function fits.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/12_C2_theodorsen_C2-2.png" alt="1P sinusoid vs Theodorsen"><br><sub>Case 2: 1P flap sinusoid compared with Theodorsen's 2D theory.</sub></td>
<td width="50%" valign="top"><img src="xfoil/flap-authority/flap_authority.png" alt="XFOIL flap authority"><br><sub>XFOIL: SD7062 lift vs flap angle, viscous (Re 50k, 70k) and inviscid.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="cfd/Presentation_figures/07_C5_U_rotorplane_C5-b-hi_1p5m.png" alt="Fan wall velocity at the rotor plane"><br><sub>Case 5: axial velocity at the rotor plane, 1.5 m from the flow straightener. The nine fan jets have not yet merged.</sub></td>
<td width="50%" valign="top"><img src="cfd/review-2026-12-08/R2_drag/figures/R2_cp_overlay_r516.png" alt="Cp overlay CFD vs XFOIL vs panel"><br><sub>8 Dec review: section Cp at r = 516 mm from the CFD, XFOIL and a panel method. The CFD does not recover pressure at the trailing edge.</sub></td>
</tr>
</table>

## Repository layout

| Path | Contents |
|---|---|
| [`cfd/CFD_Summary.md`](cfd/CFD_Summary.md) | Start here: conclusions for every case, checks, deviations from plan |
| [`cfd/Critical_results_table.csv`](cfd/Critical_results_table.csv) | The key numbers in one table (also as `.png`) |
| [`cfd/Case1_steady_rotor/`](cfd/Case1_steady_rotor/) | Case 1 report, data, figures and Fluent screenshots |
| [`cfd/Case2_moving_flap/`](cfd/Case2_moving_flap/), [`cfd/Case2_flap_TF/`](cfd/Case2_flap_TF/) | Case 2 report, data, figures and scripts; the fitted flap transfer function and time series |
| [`cfd/Case5_fan_wall/`](cfd/Case5_fan_wall/), [`cfd/Case5_inflow/`](cfd/Case5_inflow/) | Case 5 report, data, figures and scripts; the inflow profile at the rotor plane |
| [`cfd/Stage1_geometry/`](cfd/Stage1_geometry/) | Blade geometry checks before meshing: R3 CAD sections and twist against the design table |
| [`cfd/review-2026-12-08/`](cfd/review-2026-12-08/) | Follow-up review (`REVIEW_RESPONSE.md`): laminar bubble (R1), drag vs XFOIL and mesh resolution (R2), inflow turbulence (R3), collective vs cyclic flap plant (R4), specs (R5), rig (R6), C2-2 divergence (R7), longer C2-1 run |
| [`cfd/scripts/`](cfd/scripts/) | PyFluent scripts for meshing, solving and post-processing, plus figure scripts |
| [`cfd/Presentation_figures/`](cfd/Presentation_figures/) | Summary figures |
| [`xfoil/`](xfoil/) | SD7062 inputs, XFOIL polars, BEM code and results, run logs, and the flap authority script |
| [`xfoil/flap-authority/`](xfoil/flap-authority/) | Flap authority report (PDF), results CSV and figures |
| [`bem/`](bem/) | Rotor performance report (PDF) and Cp/Ct sweeps |

## Running the scripts

- **BEM:** `python flapjacks_bem.py --blade FlapJacks_blade_stations_from_qpr.csv --polar sd7062_re70k.pol`, run inside [`xfoil/1 - Inputs and code/`](xfoil/1%20-%20Inputs%20and%20code/), with the polars from `xfoil/2 - XFOIL polars/`. It needs NumPy, plus Matplotlib for plots.
- **XFOIL flap authority:** `python flap_authority_xfoil.py --xfoil path/to/xfoil.exe --airfoil sd7062.dat --re 50000 70000`. It writes `flap_results.csv` and the figures, and needs XFOIL 6.99 and NumPy.
- **CFD:** the scripts in `cfd/scripts/` and each case's `scripts/` drive ANSYS Fluent 2026 R1 through PyFluent (`ansys-fluent-core`). They expect the Fluent case files and a local project folder, and those are not included here: the solver files are too large. The post-processing scripts work from the exported CSVs, which are included.

## Limitations

These are course-track results on coarse meshes under the Student licence. The flap hinge cove and the flap-end gaps are sealed. Inflow is uniform and axial, with no shear, tilt or yaw. The flap moves by dynamic-mesh morphing, not an overset mesh. Each report lists its own checks and deviations, and absolute CFD power should be read alongside BEM.
