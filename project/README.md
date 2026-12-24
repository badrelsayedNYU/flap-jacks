# Project overview

*Whole-team material. Each discipline's own work is in its section: [Aerodynamics](../aero/) (Badr Elsayed), [Structures](../structures/) (Carl Lin), [Controls](../controls/) (Simon Song), [CAD](../cad/) (Zezhong "John" An), [Integration, electronics and BOM](../integration/) (Tyler Morris).*

A 1:100 model of the NREL 5-MW offshore reference rotor that combines **individual pitch control (IPC)** with one **active trailing-edge flap (ATEF)** per blade, built to show that a small flap can cut the once-per-revolution (1P) blade-root bending load.

<table>
<tr>
<td width="50%" valign="top"><img src="renders/R9_rotor.png" alt="R9 rotor with spinner and blade covers"><br><sub>R9 rotor (20 Dec 2026) with its spinner and blade covers on. CAD and render by Zezhong "John" An. R9 is the newest design, still in review; the results below are for the earlier R3 design.</sub></td>
<td width="50%" valign="top"><img src="renders/R9_blade_root.png" alt="R9 blade root with the spinner removed"><br><sub>One R9 blade root with the spinner removed: the pitch servo and its linkage, and the flap servo in line with the blade.</sub></td>
</tr>
</table>

## Requirements

The design question: can individual pitch plus a trailing-edge flap cut the swing in blade-root bending by at least 10 % while losing no more than 5 % of mean power?

| Specification | Target |
|---|---|
| Cut in fluctuating flapwise root-moment RMS | ≥ 10 % (goal 25–30 %) |
| Mean power lost with control on | ≤ 5 % |
| Thrust coefficient Ct vs NREL 5-MW at TSR 7 | within ±10 %, with Cp ≥ 0.30 |
| Rise in peak blade torsion | ≤ 10 % |
| Control loop rate | ≥ 200 Hz |
| Total budget, testing included | ≤ $1,500 |

The actuators must also track flap ±5° and pitch ±2° once per turn (10 Hz at 600 rpm), with blade-angle sensing to ±0.2°.

## Key parameters

| Parameter | Value |
|---|---|
| Reference turbine | NREL 5-MW offshore baseline, 1:100 scale |
| Rotor radius | 0.63 m (1.26 m diameter), 3 blades |
| Airfoil | SD7062 (low-Reynolds, Re ≈ 35k–71k on the blade) |
| Design point | 5 m/s, TSR 7, 530.5 rpm |
| Rated / overspeed trip | 600 rpm / 660 rpm (110 %); structure checked at 720 rpm |
| Flap | 73–91 % span, 20 % chord, hinge at x/c 0.794, ±10° |
| Flap drive | Hitec D131MW servo per blade, root pushrod and bellcrank |
| Pitch drive | Hitec D145SW servo per blade, ±7° |
| Control | Teensy 4.1 in the hub, ADS1256 ADC on root strain bridges, AS5600 angle sensors, slip ring to the ground station |
| Budget | $1,500 cap; BOM $1,488.20 incl. shipping and reserve (Rev A, in progress) |
| Test rig | 3 × 3 box-fan wall, 3.3 m/s at the rotor, so tests run at about 320 rpm |

## Sub-assemblies (FJ-0000 structure)

| Part no. | Sub-assembly | Make / buy |
|---|---|---|
| FJ-1000 | Rotor and hub (3 smart blade modules, hub plate, root carriers, electronics tray) | Make: printed shells and flaps, carbon spar tubes, machined 6061 hub; buy: servos, bearings, linkages |
| FJ-2000 | Drivetrain and nacelle (main shaft, bearings, generator, slip ring, azimuth sensor) | Buy, with machined adapters |
| FJ-3000 | Support frame (tower and base) | Make |
| FJ-4000 | Stationary measurement and control (logger, power monitors, e-stop interlock) | Buy boards, make harness |
| FJ-5000 | Power and e-stop (24 V supply, UBECs, protection) | Buy; supply borrowed |

## Documents

- [Product concept](PRODUCT_CONCEPT.md): problem, alternatives, analysis, sub-assemblies, cost and weight, spring plan (Senior Design I, Dec 2026).
- [Bill of materials](../integration/bom/): **in progress, under team review**.
- Interim design report: to be added when final.
