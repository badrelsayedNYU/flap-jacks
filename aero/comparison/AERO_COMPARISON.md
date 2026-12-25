# FlapJacks aero comparison: CFD against BEM and XFOIL

**What was compared:**
- Each quantity that both the CFD and a lower-order model predict at D7 (5 m/s, 530.5 rpm, TSR 7):
  - **CFD:** Case 1, steady rotor, Transition SST, coarse mesh, Ansys Student licence.
  - **BEM:** the in-house steady BEM, ρ 1.225, CFD blade, XFOIL polar set (`bem\BEM_report.md`).
  - **XFOIL:** 6.99, SD7062 section (`xfoil\XFOIL_report.md`).
  - **UIUC:** wind-tunnel data for the SD7062 (UIUC Low-Speed Airfoil Tests Vol. 3, Selig et al. 1996), as an outside check on all three.
- No solver was run for this comparison. `comparison\scripts\aero_comparison.py` reads the existing result files and writes:
  - `comparison\results\aero_comparison.csv`
  - `section_r516.csv`
  - `figures\aero_comparison.png`

Every number is labelled CFD, BEM, XFOIL, UIUC (wind tunnel), hand calc or assumed. The pass mark is ±15 %, as in the study plans. Nothing was tuned to close a gap.

**Overall conclusions:**
- **Thrust agrees and power does not.**
  - Ct (CFD/BEM): 1.12 at TSR 5 and 1.10 at TSR 7, within ±15 %; 1.20 at TSR 9.
  - Cp (CFD/BEM): 0.77, 0.64 and 0.41 at TSR 5, 7 and 9.
  - Thrust follows section lift, and power follows lift and drag together, so this points at drag.
- **At the section the CFD looks like XFOIL in lift and like the wind tunnel in drag.** At r 0.516 m and α 4.1° (Re 70k):
  - Lift: CFD Cl 0.888 against XFOIL 0.835 (1.06×).
  - Drag: CFD Cd 0.063, which is 2.2× XFOIL's 0.029 and close to the UIUC tunnel's 0.058 at Re 60k.
  - But the tunnel section at 60k also loses lift (Cl 0.53). The CFD keeps attached-flow lift and carries tunnel-level drag.
  - That combination explains why the CFD Cp (0.249) lies between BEM on XFOIL polars (0.391) and BEM on UIUC polars (0.151).
  - The 8 Dec drag review (`results\review\R2_drag`) found that about half of the CFD section drag is numerical: no trailing-edge pressure recovery on the coarse chordwise mesh *(Withdrawn 10 Dec: the 2-D section CFD gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, so the chordwise mesh is an unlikely cause; see [`section2d/SECTION_2D_report.md`](../section2d/SECTION_2D_report.md).)* So the CFD Cp is not a third independent estimate; it is a low-drag-accuracy one.
- **Power is therefore uncertain by more than 2×:** Cp 0.15–0.39 (BEM bounds) at D7. Only a rig measurement, or a better-resolved CFD mesh, will narrow it.
- **Pitch response:** at +1.5° the CFD's ΔCt is 1.20× BEM's (−11.0 % against −9.2 %).
- **The flap is stronger in CFD than in either lower-order model, and by consistent amounts.**
  - Root-moment gain (CFD/BEM): 1.92 overall about r = 0.060 m (1.69 with the BEM moment about the rotor axis, as in the table below), and 1.60 in section load on the flap span itself; the remaining 23 % of the CFD gain comes from outside the flap span.
  - Hinge moment (CFD / XFOIL hand calc): 2.71 at δ 0 and 2.61 at δ +10°. The section Cp ratio over the flap is the same, 2.6.
  - All of these say the CFD puts more load on the aft chord, and more change in load per degree of flap, than XFOIL's 2D viscous solution does.

## 1. Method
- **Matching the quantities.**
  - All rows are at D7, flap hinge x/c 0.794, flap over r 0.46–0.57 m (73–91 % R), ρ 1.225.
  - CFD values come straight from the Case 1 data files:
    - `C1_integrated.csv`: Cp, Ct, and the pitch case C1-4 against C1-1;
    - `C1_root_moments.csv`: the flap gain, (C1-2 − C1-3)/20°;
    - `C1_hinge_torsion.csv`: hinge moments;
    - the spanwise loads and the section back-out (`results\review\R2_drag\data\R2_xfoil_points.csv`).
  - BEM and XFOIL values come from the files named in `aero_comparison.csv`.
- **Ratios are CFD / model.** A ratio above 1 means the CFD gives the larger value.
- **Section comparison.**
  - Station r 0.516 m, the flap mid-span. BEM puts α at 4.1° and Re at 70k there.
  - XFOIL was run at the CFD's α with Ncrit 9 (quiet inflow, as in the CFD), Ncrit 1.2 (rig turbulence), tripped at x/c 0.05, and the BEM set (Ncrit 5).
  - UIUC values are the tunnel points at α 3.9° for Re 60k and 99k, the nearest to the section.

## 2. Validation of the comparison inputs
| Input | Check | Result |
|---|---|---|
| CFD Case 1 | Surface-export integration against the solver forces (Case 1 report) | Within 0.00 % |
| CFD Case 1 | Mesh study M1 / M2 / M3 | Ct 0.966 / 0.901 / 0.895 (M2 to M3 within 1 %). **Cp not mesh-converged: 0.251 / 0.249 / 0.188** (Case 1 report) |
| BEM | Reproduces the 30 Nov numbers | Pass (`bem\BEM_report.md` §2) |
| XFOIL | Against UIUC wind-tunnel data | Pass at Re 100k; **fail at Re 60k** (`xfoil\XFOIL_report.md` §2) |
| Comparison script | Values against the numbers quoted in the three reports | All match to the quoted digits |

The CFD's M3 mesh gives a lower Cp than M2. The Case 1 report already records that refinement did not close the gap. That is why the CFD Cp is treated here as the least certain CFD number.

## 3. Results
CFD / lower-order model at D7 (`aero_comparison.csv`):

| Quantity | CFD | Model | Model value | CFD / model | ±15 % |
|---|---|---|---|---|---|
| Cp, TSR 5 | 0.261 | BEM, XFOIL polars | 0.340 | 0.77 | Fail |
| Cp, TSR 7 | 0.249 | BEM, XFOIL polars | 0.391 | 0.64 | Fail |
| Cp, TSR 9 | 0.127 | BEM, XFOIL polars | 0.310 | 0.41 | Fail |
| Cp, TSR 7 | 0.249 | BEM, UIUC polars | 0.151 | 1.64 | Fail |
| Ct, TSR 5 | 0.653 | BEM, XFOIL polars | 0.583 | 1.12 | Pass |
| Ct, TSR 7 | 0.901 | BEM, XFOIL polars | 0.816 | 1.10 | Pass |
| Ct, TSR 9 | 1.129 | BEM, XFOIL polars | 0.943 | 1.20 | Fail |
| Ct, TSR 7 | 0.901 | BEM, UIUC polars | 0.640 | 1.41 | Fail |
| ΔCt at +1.5° pitch, % | −11.0 | BEM, XFOIL polars | −9.2 | 1.20 | Fail |
| Flap root-moment gain, N·m/deg | 0.0354 | BEM, XFOIL flapped polars | 0.0209 about the rotor axis (0.0185 about r = 0.060 m, as the CFD) | 1.69 (1.92 about r = 0.060 m) | Fail |
| On-flap dFn/dδ, N/m/deg (mean) | 0.597 | BEM, XFOIL flapped polars | 0.373 | 1.60 | Fail |
| Hinge moment, δ 0, N·mm | 0.476 | XFOIL Ch with BEM W (hand calc) | 0.175 | 2.71 | Fail |
| Hinge moment, δ +10°, N·mm | 1.099 | XFOIL Ch with BEM W (hand calc) | 0.422 | 2.61 | Fail |
| Section Cl, r 0.516 m, α 4.1° | 0.888 | XFOIL Ncrit 9 | 0.835 | 1.06 | Pass |
| Section Cd, r 0.516 m, α 4.1° | 0.063 | XFOIL Ncrit 9 | 0.029 | 2.18 | Fail |

Section near α 4° (`section_r516.csv`):

| Source | Re | Cl | Cd |
|---|---|---|---|
| CFD C1-1 back-out | 70k | 0.888 | 0.063 |
| XFOIL, Ncrit 9 | 70k | 0.835 | 0.029 |
| XFOIL, Ncrit 1.2 (rig turbulence) | 70k | 0.797 | 0.021 |
| XFOIL, tripped at x/c 0.05 | 70k | 0.753 | 0.027 |
| XFOIL, BEM set (Ncrit 5) | 70k | 0.842 | 0.021 |
| UIUC wind tunnel, α 3.9° | 60k | 0.528 | 0.058 |
| UIUC wind tunnel, α 3.9° | 99k | 0.848 | 0.024 |

**Reading the tables:**
- **Rotor power.** At 99k, the tunnel, XFOIL and the BEM input agree (Cl 0.84–0.85, Cd 0.021–0.029). At 60k the tunnel section is in a different flow state.
  - The rotor sits between: Re 35k–71k at D7.
  - The CFD, with quiet inflow, gives the attached-flow lift and tunnel-like drag. Half of that drag is numerical (R2) *(Withdrawn 10 Dec: the 2-D section CFD gives 1.1–1.2× XFOIL drag from 45 to 400 cells per side, so the chordwise mesh is an unlikely cause; see [`section2d/SECTION_2D_report.md`](../section2d/SECTION_2D_report.md).)*
  - So the three Cp values bracket the answer but do not settle it.
- **Rotor thrust.** Lift is predicted consistently by the CFD, XFOIL and the BEM input (within 6 %), so Ct agrees within 10–12 % at TSR 5–7. The TSR 9 gap (1.20) grows with the CFD drag excess, as the Case 1 report found.
- **Flap.** The CFD/BEM gain ratio (1.92 about r = 0.060 m; 1.69 as tabulated) breaks into two parts:
  - the on-flap section response, 1.60, which the XFOIL hinge-moment comparison independently puts at 2.6× in aft loading;
  - the spill outside the flap span, which BEM cannot model.
  - Neither part is a BEM bug.
- **2-D section CFD (10 Dec, `section2d/SECTION_2D_report.md`):** the same section, run in 2-D on meshes from 45 cells per side (as in 3-D) to 400. On the 2-D section, none of the three gaps comes from the airfoil physics or from chordwise mesh resolution.
  - Drag: 2-D CFD Cd 0.031 converged (0.035 at 45 per side), 1.1–1.2× XFOIL, against 2.2× in 3-D.
  - Flap gain: 2-D CFD ΔCl/δ 0.033 per degree, 0.85× XFOIL, against 1.6× in 3-D.
  - Hinge moment: 1.2–1.3× XFOIL on every 2-D mesh, against 2.6–2.7× in 3-D.
  - The 3-D Cp carries much more load over the aft 40 % than either 2-D code, so the gaps are 3-D: flap-end spill, rotation in the sector, the 3-D mesh at the flap ends, and (for drag) the section back-out, where a 1° error in the inflow angle moves Cd by ≈ 0.015.

Figure: `comparison\results\figures\aero_comparison.png`:
- (a) the ratio of each quantity, against the ±15 % band;
- (b) the section points.

## 4. Which number to use (by consumer)
| Consumer | Quantity | Use | Range to carry |
|---|---|---|---|
| Controls lead | Flap gain at D7 | CFD 0.035 N·m/deg steady (0.041–0.046 at 1P, CFD Case 2) | BEM as the lower bound: 0.0185 about r = 0.060 m, as the CFD (0.021 about the rotor axis) |
| Controls lead | Flap gain at RIG | BEM 0.009 (350 rpm), 0.008 (320 rpm), steady, about the rotor axis (0.008 and 0.007 about r = 0.060 m) | CFD scaled to rig speed: 0.019 collective, 0.012 cyclic at 1P (CFD Summary, model-scaled) |
| Controls lead | 1P/2P disturbance on the rig | BEM unsteady: fan wall 1P 0.015–0.019, 2P 0.018–0.024, 4P 0.06–0.075 N·m | Turbulence adds about 0.02–0.03 N·m at 1P and 2P (assumed length scale) |
| CAD and electronics leads | Hinge moment for servo sizing | CFD Case 2 peak 0.96 N·mm (aerodynamic only) | XFOIL hand calc 0.42 N·mm at +10° as the lower bound. Size on the CFD value plus margin |
| Structures lead | Root moment, mean | CFD 2.13 N·m at D7, about r = 0.060 m on the pitch axis. BEM is 1.94 N·m about the same point, 9 % lower (2.25 N·m about the rotor axis) | Unsteady swing from BEM: up to 1.76 N·m peak-to-peak (D7, turbulence) |
| Rig and project | Power, Cp at D7 | No single value. BEM range 0.15–0.39; CFD 0.25 (coarse mesh) | Decided by the rig test |

## 5. Checks
| Check | Result |
|---|---|
| Ct agreement, TSR 5–7 (±15 %) | Pass (1.10–1.12) |
| Ct agreement, TSR 9 | Fail (1.20). Grows with the CFD drag excess |
| Cp agreement (±15 %) | **Fail** at all TSR. CFD lies between the BEM bounds; explained in §3. Not tuned |
| Section lift (±15 %) | Pass (1.06) |
| Section drag (±15 %) | **Fail** (2.18). The 2-D section CFD gives 1.1×, so the excess is 3-D or in the back-out, not the airfoil |
| Flap gain and hinge moment (±15 %) | **Fail** (1.6–2.7). The 2-D section CFD gives 0.85× and 1.2–1.3×, so the excess is 3-D; §3. Not tuned |
| Any result contradicting a report number by more than 20 % unexplained | None. Every ratio in §3 matches the value in its source report |

## 6. Limitations
- One operating point (D7) for most rows. Only Cp and Ct have TSR 5 and 9.
- CFD is on a coarse mesh under the Ansys Student licence. Cp is not mesh-converged, and the chordwise resolution over the flap is the weakest part of the mesh.
- The CFD inflow is quiet (Tu ≈ 0.07 %). The rig's 1.8–2 % turbulence is likely to favour attached flow (XFOIL Ncrit 1.2).
- The UIUC data is at Re 60k and 99k only, from one as-built model, in a quiet tunnel.
- The CFD flap has sealed gaps, and XFOIL models none. Neither matches a real hinge gap.
- All rows are steady, except where the CFD Case 2 values are quoted.

## 7. Next
- **To narrow Cp:**
  - a rig measurement of power at RIG, with and without a trip strip at x/c 0.05;
  - the 2-D section CFD (10 Dec) makes chordwise resolution an unlikely cause; a finer 3-D mesh at the flap ends would be next, but it doesn't fit the Student licence's 1M cells.
- **To settle the flap gain:** the rig's flap-step test. The CFD predicts that the root moment rises within 3 ms and relaxes over about one revolution (Case 2).
- **BEM solver check:** the BEM solver reproduces the NREL 5-MW reference Cp max within 2.3 % (`bem\BEM_report.md` §2). So the gaps in this comparison come from section data and mesh, not from the BEM code.

## Update, 11 Dec: rig speed (Case 1 rig)

Case 1 was re-run at the fan-wall speed, 3.32 m/s, with the rig's inlet turbulence ([`../cfd/Case1_rig/Case1_rig_report.md`](../cfd/Case1_rig/Case1_rig_report.md); BEM line-up in [`../bem/results/bem_rig_lineup.csv`](../bem/results/bem_rig_lineup.csv)).

| 352.3 rpm (TSR 7), flap 0 unless stated | CFD rig | BEM rig (Ncrit 1) |
|---|---|---|
| Cp / Ct | 0.201 / 0.888 | 0.364 / 0.762 |
| Root out-of-plane moment per blade, about r = 0.060 m | 0.924 N·m | 0.799 N·m (0.927 about the rotor axis) |
| Flap gain, mean, about r = 0.060 m | 0.0151 N·m/deg | 0.0082 N·m/deg (0.0092 about the rotor axis) |
| Flap gain at 320 rpm (TSR 6.36), about r = 0.060 m | 0.0126 N·m/deg | 0.0070 N·m/deg (0.0079 about the rotor axis) |

The pattern is the same as at the design point: BEM is low on thrust and root moment by a similar amount (14 % here, 9 to 10 % at the design point), power does not agree, and the flap is 1.8 to 1.9× stronger in CFD than in BEM.

*Corrected 25 Dec:* earlier versions of this page said the mean root moment agreed within 6 % at the design point and showed 0.924 against 0.927 N·m at rig speed. Those compared the CFD moment about r = 0.060 m with the BEM moment about the rotor axis. The BEM values here are moved to r = 0.060 m (moment about the axis − 0.060 m × thrust per blade). The flap gains move the same way (× 0.884, from the thrust change in `../bem/results/bem_flap_sweep.csv`), so the CFD/BEM gain ratio is 1.8 to 1.9×, not 1.6 to 1.7×. `results/aero_comparison.csv` and the comparison figure still hold the 1.69 ratio.

