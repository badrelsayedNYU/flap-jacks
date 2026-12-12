# Product concept

*Senior Design I product concept, 11 Dec 2026. The costed BOM is in [`integration/bom/`](../integration/bom/) and the CAD in [`cad/`](../cad/).*

Our product concept is a 1:100-scale, three-blade model of the NREL 5-MW offshore rotor in which every blade has its own pitch servo (individual pitch control, IPC) and one active trailing-edge flap (ATEF), closed around blade-root strain and rotor azimuth by a Teensy controller. The rotor is 1.26 m in diameter, weighs 1.234 kg in CAD, and the full build is planned at $1,488.20 against the $1,500 budget (FJ-0000 Rev A, 11 Dec).

## Problem and goal

A 126 m offshore rotor sweeps from 27 m to 153 m above the sea, so wind shear, gusts and yaw error load and unload each blade once per turn. That once-per-revolution (1P) bending fatigues the blade root and drives blade mass. Collective pitch moves all blades together, so it cannot cancel a load that differs from blade to blade.

Our design question: can individual pitch plus a trailing-edge flap cut the swing in blade-root bending by at least 10% while losing no more than 5% of mean power? The six target specifications are:

| Specification | Target |
|---|---|
| Cut in fluctuating flapwise root-moment RMS | ≥ 10% (goal 25–30%) |
| Mean power lost with control on | ≤ 5% |
| Thrust coefficient Ct vs NREL 5-MW at TSR 7 | within ±10%, with Cp ≥ 0.30 |
| Rise in peak blade torsion | ≤ 10% |
| Control loop rate | ≥ 200 Hz |
| Total budget, testing included | ≤ $1,500 |

The actuators must also track flap ±5° and pitch ±2° once per turn (10 Hz at 600 rpm), with blade-angle sensing to ±0.2°.

## Concept overview

Three identical pitch-and-flap blade modules sit at 120° around a 120 mm hub. A hub servo and short link turn each whole blade ±7° for IPC. A second servo on a root bracket drives the flap ±10° through a long pushrod and bellcrank; the bracket turns with the blade, so pitch never moves the flap. Root strain gauges and an azimuth encoder feed a Teensy 4.1, which sends six independent servo commands.

| Function | How the concept solves it | Key numbers |
|---|---|---|
| Capture wind energy | SD7062 blades, 16 stations, chord 15–64 mm (1.4× scaled to raise Re), twist 13.3° → 0° | R = 0.63 m, TSR 7, Re ≈ 70,000 at 75% span |
| Change local lift fast (ATEF) | One flap per blade, 73–91 % span, aft 20% chord, driven by a Hitec D131MW at the root via pushrod and bellcrank | ±10° travel, 404.9 mm pushrod, ≥ 8.97 mm effective arm |
| Pitch each blade (IPC) | Hitec D145SW servo per blade, link to a pitch horn on a steel pitch shaft in two 6900 bearings | ±7° travel, 19.1 mm arm |
| Sense root load | Strain-gauge bridge on each blade root, read by an ADS1256 24-bit ADC | 3 channels, ≥ 1 kHz each |
| Sense azimuth and blade angles | AS5600 magnetic angle sensors (6 blade angles + 1 rotor azimuth) through a TCA9548A I²C mux | 12-bit, target ±0.2° after calibration |
| Control | Teensy 4.1 on a removable hub tray; P → PID → MPC progression; Pico 2 as stationary logger | ≥ 200 Hz loop (SIL runs 5 ms) |
| Pass power and signals to the hub | Qualified slip ring; 24 V bus regulated on the hub by two 10 A UBECs feeding separate servo banks | rated for 600 rpm, 660 rpm trip |
| Convert and absorb power | Generator on the main shaft with a controlled load and brake resistor | slow to < 60 rpm in 5 s |
| Stop safely | Independent hardware e-stop and interlock; reset does not restart motion | separate from controller |
| Support and test | Tower and base (hub height 0.90 m), fan-wall inflow and spin rig | test band 318–371 rpm |

The aerodynamic design point is 5 m/s at TSR 7 (530.5 rpm), and the rated speed is 600 rpm. Spring testing starts at about 320 rpm, inside the 318–371 rpm band checked on the Case 4 Campbell diagram ([Controls](../controls/)); the rig stays at 318–320 rpm.

## Alternatives considered

We generated two to four options per subfunction and picked the one that met the 10 Hz tracking and $1,500 limits with the fewest parts. Two choices stay open until spring bench tests.

| Subfunction | Chosen | Alternatives considered | Why chosen | Status |
|---|---|---|---|---|
| Flap layout | 1 flap per blade, 73–91 % span | 2 segments per blade; continuous flexible flap | Gives 1P authority with one drive, sensor and linkage per blade: 3 flap actuators instead of 6 | Chosen |
| Flap actuator | Root servo + pushrod | Servo inside the blade; cable drive | The outboard blade is about 6 mm thick, too thin for a micro servo | Chosen |
| Pitch drive | Hobby servo per blade | BLDC + gearbox + encoder; stepper; mini pneumatic/hydraulic rotary | Closed loop and gearing in one light, cheap part; no external driver or encoder | Chosen |
| Root load sensing | Root strain gauges | Inline load cell; piezo load washer; fibre-optic (FBG) | Measures the bending we control directly, adds little mass, calibrates with known loads | Open |
| Hub signals and power | Slip ring | Hub MCU + wireless link; inductive power + optical link; onboard battery | Lowest latency for power and signals | Open |
| Drivetrain and generator | Generator + controlled load (direct drive preferred) | Gearbox + high-speed generator; PMG + active load bank; magnetic gear | Direct drive avoids gearbox losses that blur Cp | Chosen |
| Test inflow | Fan wall + spin rig | Wind tunnel | No wind tunnel is available to the team | Chosen |

Root load sensing and hub signals are marked open because their choice depends on measured signal-to-noise at 1:100 scale and on slip-ring noise at speed.

## Engineering analysis

Modelling this semester supports the concept on aerodynamics, control, structure and kinematics; every result below is a model result still to be confirmed by spring tests.

| Area | Method | Result | Against target |
|---|---|---|---|
| Rotor performance | XFOIL polars + BEM, 16 stations | Cp = 0.391, Ct = 0.816 at TSR 7 | Cp ≥ 0.30 and Ct within ±10 % met in BEM |
| Low-Re penalty | XFOIL viscous, Ncrit 5 | Laminar separation bubble, transition near 53% chord; 1.4× chord lifts Re 50k → 70k and L/D at α = 4° from 29 to 39 | Wider chord adopted |
| Flap authority | XFOIL, flap ±5° at α = 4° | ΔCl ≈ 0.042 per degree, 64% of inviscid; ±5° gives about ±0.21 | Gains sized on the viscous value |
| Flap authority at the rig | ANSYS Fluent steady CFD at 3.32 m/s, rig turbulence (11 Dec) | 0.0151 N·m/deg at 352 rpm, 0.0126 at 320 rpm (BEM 0.0092 / 0.0079); +10° flap costs 3.4 % of power at 320 rpm | Below the 0.020–0.046 range the controller was checked over; SIL re-run at the rig gain next |
| Flap dynamics | ANSYS Fluent moving-flap CFD, 0 → 10° step | Root moment t90 = 2.8 ms, peak 0.419 N·m | Far faster than the 10 Hz (100 ms) load cycle |
| Load reduction | Simulink software-in-the-loop, root-moment feedback to flap | 16.1% cut in root-moment RMS (viscous XFOIL plant); 25.5% at 320 rpm with the CFD flap model | ≥ 10% met in simulation |
| Blade-root strength | ANSYS static, 720 rpm (120 % of rated speed) | Centrifugal only: M3 class 8.8 pin 183 MPa, FoS 3.5 on yield. With gravity and +10° flap loads: spar 79 MPa, Al carrier 59.2 MPa (not yet mesh-converged) | FoS 2 for the assembly still open; see [`../structures/`](../structures/) |
| Rotor dynamics | Campbell diagram (Case 4) | Clear test band at 318–371 rpm | Sets spring test speed |
| Flap linkage | R3 CAD kinematics, 401 poses | Linkage closes from −20° to +20°; minimum arm 8.97 mm; 0.55 mm minimum flap clearance | ±10° operating range inside travel |

The CFD was run on a coarse mesh under the Ansys Student licence, and the steady-rotor CFD gives a lower Cp (0.249) than BEM. A 2-D section check makes the chordwise airfoil mesh an unlikely cause, and 3-D flow at the blade is the likely contributor until a 3-D mesh-sensitivity check confirms it; either way, rotor power will be measured rather than assumed.

## Sub-assemblies and main components

The prototype FJ-0000 breaks into five sub-assemblies; the smart blade module FJ-1100 is built three times. Test resources (fan wall, spin rig, SIL computer) sit in a separate tree, FJ-6000/7000, outside the prototype and its budget.

| Part no. | Sub-assembly | Main components | Qty per rotor |
|---|---|---|---|
| FJ-1000 | Rotor and hub electronics | Hub plates and standoffs (FJ-1200), slip ring (FJ-2600), Teensy controller and firmware (FJ-4100), strain ADC (FJ-4200), hub wiring (FJ-4600), removable MCU/ADC tray (FJ-1400) | 1 |
| FJ-1100 | Smart blade module | Printed SD7062 shell (FJ-1110) with CF spar pieces, flap (FJ-1120), flap servo D131MW (FJ-1140), pushrod (FJ-1150), pitch servo D145SW (FJ-1160), pitch bearings 6900 (FJ-1170, 2 per blade), pitch shaft and root insert (FJ-1172), root strain-gauge kit (FJ-1180), blade-angle encoder (FJ-1181) | 3 |
| FJ-2000 | Drivetrain and nacelle | Main shaft (FJ-2100), main bearing package (FJ-2200), generator (FJ-2300) and controlled load (FJ-2310), coupling (FJ-2400), rotor encoder and zero sensor (FJ-2500/2510), nacelle frame and tray (FJ-2700/2710) | 1 |
| FJ-3000 | Support frame | Tower Ø40 × 845 mm (FJ-3100), base 300 × 260 × 5 mm (FJ-3200), mounting hardware, rotor guard (FJ-3400) | 1 |
| FJ-4000 | Stationary measurement | Electronics enclosure (FJ-4500), anemometer/wind vane (FJ-4700), generator voltage and current channels (FJ-4710/4720) | 1 |
| FJ-5000 | Power and emergency stop | Hardware e-stop and interlock (FJ-4400), 24 V bench supply (FJ-5100, borrowed), regulation (FJ-5200), power cable and fuses (FJ-5300) | 1 |

The full line-item BOM, with every FJ part number mapped to its cost line, is in [`integration/bom/`](../integration/bom/).

## Bill of materials, cost and weight

**Update, 11 Dec (FJ-0000 Rev A):** at current vendor prices the parts come to $1,423.20; with $25 shipping and a $40 reserve the plan is **$1,488.20, $11.80 under the $1,500 budget**. The full build is estimated at 4,583 g. The changes since Draft 2 are listed in [`integration/bom/`](../integration/bom/). The margin depends on NYU tax-exempt purchasing.

Draft 2 (30 Nov), as submitted in the product concept: $1,497.51, $2.49 under budget; the modelled rotor weighs 1.234 kg. At 9% sales tax the total would rise by about $127.

| Cost category (Draft 2) | Cost ($) |
|---|---|
| Six servos (3 D131MW flap, 3 D145SW pitch) | 497.94 |
| Rotor mechanics, blades and material | 258.20 |
| Main shaft, nacelle and tower | 85.00 |
| Controls, sensing, power, generator and e-stop | 571.37 |
| Shipping ($25) and rework contingency ($60) | 85.00 |
| **Total** | **1,497.51** |

| Mass item (R3 CAD) | Mass (g) |
|---|---|
| Blade module with pitch and flap servos, each | 357.4 |
| Three blade modules | 1,072.2 |
| Shared hub | 161.9 |
| **Rotor total** | **1,234.1** |

Aluminum and steel parts make up about two-thirds of the rotor mass; one printed blade (shell, flap and spar) is about 77 g. The rotor figure excludes the main shaft, slip ring, wiring, hub electronics, nacelle, drivetrain and tower, which will be weighed as built.

### Line-item BOM

See [`integration/bom/README.md`](../integration/bom/README.md) for all 35 lines.

Draft 2 (Nov 30) cut $358.34 from Draft 1 (Nov 10) by assuming tax-exempt purchasing, using the horns that ship with the servos, switching to DU-BRO ball joints and generic sensor boards, and borrowing the department 24 V supply. The slip ring and e-stop stayed at full value: cheaper rings fail the 660 rpm trip speed, and the stop is a safety item.

## Open items and spring plan

In spring we build and bench-test one blade module before buying parts for the other two, then run the four-case comparison on the full rotor.

Open items to close before the bulk order:

- Confirm NYU tax-exempt purchasing and the borrowed 24 V supply; both are needed to stay under $1,500.
- Confirm the exact D145SW spline variant (retail 23T/6 mm vs industrial Micro25T/5 mm) and that the supplied horns fit.
- Quote the slip ring, generator, load/brake and e-stop, which are allowances today.
- Bench-test AS5600 accuracy against the ±0.2° target and the ADS1256 at 3 channels × 1 kHz.

Spring sequence:

- Order one D131MW and one D145SW sample; build and bench-test one blade module (independent pitch and flap motion, loaded tracking at 10 Hz, sensor calibration).
- Build modules 2 and 3; balance, clearance, wiring and stopping checks on the rotor.
- Map the fan-wall inflow; staged spin-rig runs inside the 318–371 rpm band.
- Run Cases A–D (baseline, ATEF only, IPC only, IPC + ATEF), at least three runs each, and report root-moment RMS reduction and mean power change against the targets.
