# Structures: static strength and fatigue (Case 3)

**Owner: Carl Lin**, structures lead. All analysis in this section is his.<br>
*ANSYS Mechanical APDL 2026 R1 (Student).*

> **Status (11 Dec 2026): in progress.** Preliminary results; the factor-of-safety-2 sign-off is still open (see [Status](#status)). The rotor modal and Campbell check (Case 4) is by Simon Song and lives in [Controls](../controls/case4-modal/).

Case 3 checks whether the R3 blade module carries the worst-case loads with a factor of safety of 2, and screens the printed shell for fatigue at 10⁶ cycles. The full three-page handoff report is in [`Case3_R3_structural_report.pdf`](Case3_R3_structural_report.pdf).

## Load case

- **Rotation:** 720 rpm, 120 % of the 600 rpm rated speed and margin above the 660 rpm overspeed trip. Centrifugal load scales with rpm², so 720 rpm gives 1.44× the 600 rpm load.
- **Aerodynamics:** rated point (600 rpm, TSR 7, 5.655 m/s) with a +10° flap over r 459–573 mm, from XFOIL polars and a 120-strip blade-element calculation: 7.33 N thrust and 3.22 N·m bending per blade.
- **Gravity:** twelve rotor orientations at 30° (5° shaft tilt), because gravity loads the blade differently as it turns.
- **Mass:** 357.4 g per blade module from the R3 CAD.

## Results

**Blade (nonlinear three-blade beam model, CAD-derived BEAM188 sections)**

| Quantity | 12 mm mesh | 6 mm mesh |
|---|---:|---:|
| Largest tip displacement | 11.11 mm | 10.54 mm |
| Spar tension, r 129.5 mm | 79.61 MPa | 79.33 MPa |
| Shell tension, flap region | 10.38 MPa | 10.84 MPa |

A factor of safety of 2 needs longitudinal allowables of 158.7 MPa in tension and 108.8 MPa in compression at these points. Flap torsion at ±10° adds about 0.10° of tip twist, under the 0.25° limit.

![Spar and shell stress along the blade](figures/spar_shell_stress_along_blade.png)
<sub>Spar and shell longitudinal stress along the blade at 720 rpm. Dashed lines mark the shell seams at r 300 and 450 mm.</sub>

**Root hardware (solid model, 69,586 quadratic tetrahedra)**

| Component | Peak von Mises | Yield needed for FoS 2 |
|---|---:|---:|
| Steel pitch shaft | 18.94 MPa | 37.89 MPa |
| 6061 aluminum carrier bracket | 59.20 MPa | 118.40 MPa |
| Aluminum root adapter | 5.16 MPa | 10.32 MPa |

![Root hardware von Mises stress](figures/root_hardware_vm_720rpm.png)
<sub>Von Mises stress (MPa) in the root hardware at 720 rpm. Each part uses its own scale.</sub>

The carrier peak rose 26 % on the last mesh refinement (42.5 → 47.0 → 59.2 MPa), so it is not converged yet. The section mean is stable at 3.9 MPa.

**Fatigue screen (530 rpm, printed shell at r 467.7 mm)**

| Flap control | Mean stress | Alternating stress | UTS needed (Goodman, FoS 2, 10⁶ cycles) |
|---|---:|---:|---:|
| Off | 7.66 MPa | 6.08 MPa | 76.1 MPa |
| Fixed proportional gain | 7.66 MPa | 5.05 MPa | 65.8 MPa |
| Retuned gain | 7.66 MPa | 4.55 MPa | 60.8 MPa |

The screen assumes fatigue strength at 10⁶ cycles of 0.20 × UTS for the printed polymer. Flap control lowers the strength the shell needs by about a fifth.

## Status

- The factor of safety of 2 for the assembly is still open. It needs a converged carrier peak, print-direction coupon tests, pin grade and bonded-joint data.
- Next: re-run with the CFD +10° flap pressure map (Case 1) in place of the blade-element loads.
- Material properties are assumed until coupons are tested: printed shell E 2.53 GPa, carbon spar 25 GPa, aluminum 69 GPa, steel 200 GPa.

## What the aero work hands to structures

- Spanwise blade loads at the design point (CFD Case 1 and BEM): [`../aero/cfd/`](../aero/cfd/) and [`../aero/bem/`](../aero/bem/).
- Flap hinge moment: under 1 N·mm peak in CFD Case 2, about 0.11 N on the flap pushrod.
- Flap-induced torsion: about ±6 mN·m at the root at ±10° flap.
