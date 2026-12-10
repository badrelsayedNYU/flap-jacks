# Flap Jacks: a smart rotor for offshore wind turbines

A 1:100 model of the NREL 5-MW offshore reference rotor with **individual pitch control** and an **active trailing-edge flap** on each blade. The goal is to show, in simulation and then on a test rig, that a small flap near the blade tip can cut the once-per-revolution (1P) bending load at the blade root.

NYU Tandon senior design project, 2026–2027, team of five (mentor Prof. Iskender Sahin). Fall 2026 covered simulation and design; Spring 2027 covers fabrication and rig testing. All course deliverables are collected here as they are finished.

<img src="design/renders/R3_rotor_isometric.png" alt="R3 rotor, isometric view" width="70%"><br>
<sub>The R3 rotor design, rendered from the team's CAD: 1.26 m diameter, SD7062 blades, pitch and flap servos at each blade root.</sub>

## Results so far

- **The flap has the authority the controller needs.** It moves the root moment by 0.035 N·m per degree of flap (steady CFD), 3× what the original control model assumed, and 0.046 N·m/deg at the 1P frequency.
- **It is fast.** The root moment reaches 90 % of a flap step in 2.8 ms, against a 113 ms rotor revolution.
- **The test rig sets the test speed.** The best 3 × 3 box-fan wall gives 3.3 m/s at the rotor instead of the 5 m/s design speed, so rig tests run at 318–371 rpm.
- **The structure is close but not signed off.** At 720 rpm the spar peaks at 79 MPa and the root carrier at 59 MPa; flap control lowers the shell strength needed for fatigue from 76 to 61 MPa.
- **The concept fits the $1,500 budget.** The costed BOM totals $1,497.51, and the R3 rotor weighs 1.23 kg.
- **Known limit:** on the Student-licence mesh, absolute CFD power is about a third low, so CFD is used for differences between runs, with BEM alongside for absolute performance.

## Sections

| Section | Contents | Status |
|---|---|---|
| [`aero/`](aero/) | CFD (steady rotor, moving flap, fan-wall rig), XFOIL, BEM, 2-D section CFD, three-way comparison | Fall results complete |
| [`design/`](design/) | System concept, key parameters, sub-assemblies, CAD renders; full [product concept](design/PRODUCT_CONCEPT.md) | Concept complete (R3) |
| [`design/cad/`](design/cad/) | CAD revisions, mechanism figures, R3 mass and linkage review | R3 complete |
| [`design/bom/`](design/bom/) | Costed bill of materials, budget and mass | Concept BOM complete |
| [`controls/`](controls/) | Flap controller and software-in-the-loop results | Plant data in; controller to be added |
| [`structures/`](structures/) | Case 3 static strength at 720 rpm and fatigue screen | Preliminary; FoS 2 sign-off open |
| [`deliverables/`](deliverables/) | Reports and presentations for each course milestone | Filling in |

## Team

| Role | Area |
|---|---|
| Badr Elsayed | Aerodynamics (CFD, XFOIL, BEM) and this repository |
| Controls lead | Flap and pitch control, SIL |
| Structures lead | Static, fatigue and modal FEM |
| CAD and fabrication lead | Rotor CAD, R3 design |
| Electronics and budget lead | Electronics, BOM, procurement |

## Spring 2027 plan

1. Order and bench-test the first flap and pitch servos, then the remaining parts.
2. Build one smart blade, then the full rotor, hub electronics and slip ring.
3. Measure the real flap gain with a flap-step test on the rig at 320 rpm.
4. Run the flap controller on the rig and compare the 1P root-moment cut with simulation.

## Tools

ANSYS Fluent and Mechanical 2026 R1 (Student), PyFluent, XFOIL 6.99, Python (NumPy, Matplotlib), MATLAB/Simulink, Teensy 4.1.
