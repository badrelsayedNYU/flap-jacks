# Reports and papers

## Term reports

*Whole-team reports for the Fall 2026 term. Each report credits every member's sections inside it; the discipline work behind them is in [Aerodynamics](../aero/) (Badr Elsayed), [Structures](../structures/) (Carl Lin), [Controls](../controls/) (Simon Song), [CAD](../cad/) (Zezhong "John" An) and [Integration, electronics and BOM](../integration/) (Tyler Morris).*

| Report | Course | Submitted | Authors | Pages |
|---|---|---|---|---|
| [Interim Design Report](FlapJacks_Interim_Design_Report_2026-12-13.pdf) | ME-UY 4103 Senior Design I, Section A (Prof. Haverkamp), Team A03; mentor Prof. Iskender Sahin | Dec 13, 2026 | Badr Elsayed, Tyler Morris, Simon Song, Carl Lin, Zezhong (John) An | 12 |
| [CFD and Finite-Element Analysis, Final Project Report](FlapJacks_FEM_Final_Report_2026-12-15.pdf) | ME-UY 4214 Finite Element Design, Modeling and Analysis (Prof. Dzung Dinh Luong), Group 7 | Dec 15, 2026 | Badr Elsayed, Tyler Morris, Simon Song, Carl Lin, Zezhong (John) An | 18 |

## Conference papers

| Paper | Venue | Status | Authors | Pages |
|---|---|---|---|---|
| [Laminar Flow Separation on a 1:100 Smart-Rotor Model of the NREL 5-MW Offshore Wind Turbine: Low-Reynolds-Number Effects and Their Absence at Full Scale](OMAE2027-207553_Accepted_Abstract.pdf) (abstract) | ASME OMAE 2027, The Hague, paper no. OMAE2027-207553 | Abstract accepted Nov 26, 2026. The full paper has not yet been peer reviewed or published. | Badr Elsayed-Gowayed, Nicholas DiZinno, Iskender Sahin (New York University) | 1 |

## Interim Design Report (Senior Design I)

The design case for the smart rotor: problem and prior art, requirements, functional diagram, morphological chart and concept screening, the selected root-driven flap plus individual-pitch concept, sizing, a costed bill of materials ($1,488.20 plan against the $1,500 limit) and the Spring 2027 test plan and milestones.

Key points:
- One root-driven flap per blade (pushrod and bellcrank) beat in-blade micro-servos, a morphing edge and a cable drive in the screening matrix, because the outboard blade is only 4.8–6.2 mm thick.
- The 1.4× chord and the SD7062 airfoil were chosen to limit low-Reynolds-number flap losses; the flap keeps 64 % of its inviscid authority.
- In a single-blade, flap-only software-in-the-loop simulation at the 320 rpm rig speed, the 1P root moment drops 15.6 %, but the fan wall's 4P load keeps the total RMS cut to a few percent, so the 10 % target is still open.

## CFD and Finite-Element Analysis (FEM course project)

Five linked ANSYS cases on the R3 rotor: steady rotor CFD (Case 1), moving-flap transient CFD (Case 2), static strength and fatigue at a 720 rpm overspeed (Case 3), prestressed modal analysis and Campbell diagram (Case 4), and fan-wall rig CFD (Case 5), each checked against a numbered requirement.

Key points:
- The flap moves the root moment by 0.035 N·m/deg steady and 0.0457 N·m/deg at 1P, and the load follows a flap step within 2.8 ms (CFD).
- At 720 rpm the spar peaks at 79.3 MPa and the bearing carrier at 59.2 MPa (FEM); the carrier peak is not yet mesh-converged, so static strength is not signed off.
- The first flapwise mode is 15.7 Hz at 600 rpm, below the 30 Hz target, and the fan wall reaches only 3.32 m/s, so rig tests run at 318–371 rpm, preferably near 320 rpm.
- CFD power is 36 % below BEM; a 2-D section check rules out the airfoil mesh, so CFD is used for differences between runs.

The native ANSYS files for all five cases were submitted with the report and are not in this repository; the scripts and case reports behind the numbers are in [aero/cfd](../aero/cfd/), [structures](../structures/) and [controls](../controls/).

## Notes on these copies

- Both term reports are the submitted versions. Team members' email addresses were removed from the title blocks.
- In the interim report, the text of Appendix F (the accepted conference abstract, now listed under [Conference papers](#conference-papers)) and one phrase in the Appendix G AI-use log were removed. Nothing else was changed.
- Both reports disclose their use of an AI assistant, as the courses require.
