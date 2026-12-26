# Flap Jacks: a smart rotor for offshore wind turbines

A 1:100 model of the NREL 5-MW offshore reference rotor with **individual pitch control** and an **active trailing-edge flap** on each blade. The goal is to show, in simulation and then on a test rig, that a small flap near the blade tip can cut the once-per-revolution (1P) bending load at the blade root.

NYU Tandon senior design project, 2026–2027, by a team of five (mentor Prof. Iskender Sahin). Fall 2026 covered simulation and design; Spring 2027 covers fabrication and rig testing. This repository is the project's public home: each section below holds its owner's newest work, and anything not final is marked **in progress**.

<img src="project/renders/R9_rotor.png" alt="R9 rotor with spinner and blade covers" width="70%"><br>
<sub>The R9 rotor (20 Dec 2026), CAD and render by Zezhong "John" An: 1.26 m diameter, SD7062 blades, pitch and flap servos at each blade root under a three-piece spinner. R9 is the newest design and is still in review; the results and reports in this repository are for the earlier R3 design.</sub>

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
