# Flap Jacks: a smart rotor for offshore wind turbines

A 1:100 model of the NREL 5-MW offshore reference rotor with **individual pitch control** and an **active trailing-edge flap** on each blade. The goal is to show, in simulation and then on a test rig, that a small flap near the blade tip can cut the once-per-revolution (1P) bending load at the blade root.

NYU Tandon senior design project, 2026–2027, by a team of five (mentor Prof. Iskender Sahin). Fall 2026 covered simulation and design; Spring 2027 covers fabrication and rig testing. This repository is the project's public home: each section below holds its owner's newest work, and anything not final is marked **in progress**.

<img src="project/renders/R9_rotor.png" alt="R9 rotor with spinner and blade covers" width="70%"><br>
<sub>The R9 rotor (20 Dec 2026), CAD and render by Zezhong "John" An: 1.26 m diameter, SD7062 blades, pitch and flap servos at each blade root under a three-piece spinner. R9 is the newest design and is still in review; the results and reports in this repository are for the earlier R3 design.</sub>

## Gallery

**The rotor** · CAD and renders by Zezhong "John" An ([more](cad/))

<table>
<tr>
<td width="50%" valign="top"><img src="project/renders/R9_blade_root.png" alt="R9 blade root with the spinner removed"><br><sub>R9 blade root with the spinner off: the pitch servo and its linkage, and the flap servo in line with the blade.</sub></td>
<td width="50%" valign="top"><img src="cad/figures/R9_flap_drive_couplings.png" alt="R9 flap drive couplings"><br><sub>R9 flap drive: two flexible couplings and a bearing block lead the shaft to the flap (green).</sub></td>
</tr>
<tr>
<td colspan="2" valign="top"><img src="cad/figures/R9_flap_drive_covers_removed.png" alt="R9 blade with the flap drive covers lifted off"><br><sub>R9 blade with the covers lifted off the flap drive. R9 is in review.</sub></td>
</tr>
</table>

**Aerodynamics** · CFD by Badr Elsayed ([more](aero/))

<img src="aero/figures/showcase/blade_surface_pressure.png" alt="Pressure coefficient on both sides of the blade and at four radii" width="100%"><br>
<sub>Surface pressure on the blade from the 3-D rotor CFD at the design point (5 m/s, 530.5 rpm, flap at 0°). The outlined patch near the tip is the flap.</sub>

<img src="aero/figures/showcase/flap_authority_and_step.png" alt="Flap authority and flap step response" width="100%"><br>
<sub>What the flap does at the design point. a) Its steady effect on the blade-root moment, 3× the gain first assumed. b) How fast the moment responds when the flap moves. Gains at the slower test rig are lower (see <a href="#results-so-far">Results</a>).</sub>

<img src="aero/figures/showcase/fan_wall_wind_speed.png" alt="Wind speed behind the fan wall, from the side and at the rotor plane" width="100%"><br>
<sub>Test rig CFD: a 3 × 3 box-fan wall, assumed fan curves. a) Side view, with two possible rotor positions as white lines. b) The rotor plane 1.5 m from the flow straightener, with the rotor as the white circle. The mean over the rotor is 3.3 m/s.</sub>

**Controls and structures** · controller and modal analysis by Simon Song ([more](controls/)), stress analysis by Carl Lin ([more](structures/))

<table>
<tr>
<td width="50%" valign="top"><img src="controls/sil/root_moment_on_off.png" alt="Root moment with the flap controller off and on"><br><sub>Flap controller off and on in simulation at 320 rpm, with a synthetic load. The 25.5 % cut uses the CFD flap model with its gain scaled to rig speed; with the lower BEM gains the cut is smaller.</sub></td>
<td width="50%" valign="top"><img src="controls/case4-modal/Case4_Campbell_test_band_318-371rpm.png" alt="Campbell diagram"><br><sub>Campbell diagram: the rotor's natural frequencies against speed, used to pick a safe test speed.</sub></td>
</tr>
<tr>
<td colspan="2" valign="top"><img src="structures/figures/root_hardware_vm_720rpm.png" alt="Von Mises stress in the root hardware"><br><sub>Von Mises stress (MPa) in the root hardware at 720 rpm, each part on its own scale. In progress: the carrier bracket peak is not mesh-converged yet.</sub></td>
</tr>
</table>

## Team and sections

Each team member's work has its own section, credited at the top of that section.

| Section | Owner | What's in it | Status |
|---|---|---|---|
| [Aerodynamics](aero/) | **Badr Elsayed** | CFD (steady rotor, moving flap, fan-wall rig), XFOIL, BEM, 2-D section CFD, CFD vs BEM vs XFOIL | Fall results complete; rig-speed CFD update in progress |
| [Structures](structures/) | **Carl Lin** | Case 3 static strength at 720 rpm and fatigue screen | In progress (FoS 2 sign-off open) |
| [Controls](controls/) | **Simon Song** | Flap controller, software-in-the-loop (SIL) results, gain robustness, Case 4 modal and Campbell check | SIL complete for the flap loop; pitch control not started |
| [CAD and mechanical design](cad/) | **Zezhong "John" An** | Rotor CAD revisions, mechanism figures, R3 mass and linkage review | R3 complete; next revision in progress |
| [Integration, electronics and BOM](integration/) | **Tyler Morris** | Electronics architecture, servo sizing, bill of materials and budget | BOM in progress, under team review |

Project-wide material:

| Section | What's in it |
|---|---|
| [Project overview](project/) | Problem, requirements and key parameters, system concept, sub-assemblies, spring plan |
| [Product concept](project/PRODUCT_CONCEPT.md) | The full Senior Design I product concept: alternatives, analysis, sub-assemblies, cost and weight |
| [Bill of materials](integration/bom/) | Costed BOM, FJ-0000 Rev A ($1,423.20 parts, $1,488.20 with shipping and reserve), **in progress** |
| [Reports and papers](reports/) | Fall 2026 term reports (PDF): the Senior Design I interim design report and the FEM course's CFD and finite-element analysis report. Also the accepted ASME OMAE 2027 abstract |

The Fall 2026 [interim design report](reports/FlapJacks_Interim_Design_Report_2026-12-13.pdf) and [CFD and finite-element analysis report](reports/FlapJacks_FEM_Final_Report_2026-12-15.pdf) are in [reports/](reports/), with the [accepted ASME OMAE 2027 abstract](reports/OMAE2027-207553_Accepted_Abstract.pdf) on low-Reynolds-number flow separation (full paper not yet peer reviewed or published).

Analysis and CAD requests to the team's tool hubs (SolidWorks, ANSYS, MATLAB) run through GitHub issues and pull requests here; see [HUBS.md](HUBS.md).

## Results so far

- **The flap has authority, but less at the rig.** At the 5 m/s design point it moves the root moment by 0.035 N·m per degree of flap (steady CFD), 3× what the original control model assumed, and 0.046 N·m/deg at the 1P frequency. At the rig's 3.32 m/s the CFD gain is 0.0151 N·m/deg at 352 rpm and 0.0126 at 320 rpm, scaling with dynamic pressure, and +10° flap costs only 3.4 % of power at 320 rpm ([Aerodynamics](aero/)). Both rig gains sit below the range the controller was checked over, so a controls re-run at the rig gain is next.
- **It is fast.** The root moment reaches 90 % of a flap step in 2.8 ms, against a 113 ms rotor revolution ([Aerodynamics](aero/)).
- **The controller cuts the 1P load in simulation.** On the CFD plant at 320 rpm, the 1P root moment drops 29–55 % depending on gain and plant model; with the lower BEM gains for the rig it drops 7–22 % ([Controls](controls/)). These are 1P cuts for one blade with the flap only; the fan wall also carries a 4P load about four times its 1P load, so the total RMS falls only a few percent, and the 10 % target is not yet shown at rig speed.
- **The test rig sets the test speed.** The best 3 × 3 box-fan wall gives 3.3 m/s at the rotor instead of the 5 m/s design speed ([Aerodynamics](aero/)), and the Campbell check keeps the rig at 318–320 rpm, where 2P sits 10 % from the first flapwise mode ([Controls](controls/)).
- **The structure is close but not signed off.** At 720 rpm the spar peaks at 79 MPa and the root carrier at 59 MPa; flap control lowers the shell strength needed for fatigue from 76 to 61 MPa ([Structures](structures/)).
- **The concept fits the $1,500 budget.** At current vendor prices the BOM (FJ-0000 Rev A) is $1,423.20 in parts; with $25 shipping and a $40 reserve the plan is $1,488.20, $11.80 under the cap. The full build is estimated at 4.58 kg, and the R3 rotor weighs 1.23 kg in CAD ([BOM](integration/bom/), [CAD](cad/)).
- **Known limit:** absolute CFD power is about a third below BEM. A 2-D section check makes the chordwise airfoil mesh an unlikely cause; 3-D flow at the blade is the likely contributor until a 3-D mesh-sensitivity check confirms it. CFD is used for differences between runs, with BEM alongside for absolute performance.

## Spring 2027 plan

1. Order and bench-test the first flap and pitch servos, then the remaining parts.
2. Build one smart blade, then the full rotor, hub electronics and slip ring.
3. Measure the real flap gain with a flap-step test on the rig at 320 rpm.
4. Run the flap controller on the rig and compare the 1P root-moment cut with simulation.

## Tools

ANSYS Fluent and Mechanical 2026 R1 (Student), PyFluent, XFOIL 6.99, Python (NumPy, Matplotlib), MATLAB/Simulink R2025b, C++, SolidWorks, Teensy 4.1.
