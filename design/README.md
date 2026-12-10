# System design

A 1:100 model of the NREL 5-MW offshore reference rotor that combines **individual pitch control (IPC)** with one **active trailing-edge flap (ATEF)** per blade, built to show that a small flap can cut the once-per-revolution (1P) blade-root bending load.

<table>
<tr>
<td width="50%" valign="top"><img src="renders/R3_rotor_isometric.png" alt="R3 rotor isometric"><br><sub>R3 rotor, isometric view, rendered from the team's R3 CAD (CAD by the team's CAD lead).</sub></td>
<td width="50%" valign="top"><img src="renders/R3_hub_isometric_closeup.png" alt="R3 hub close-up"><br><sub>Hub close-up: pitch servos, flap servos and pushrods at the blade roots.</sub></td>
</tr>
</table>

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
| Budget | $1,500 cap; concept BOM $1,497.51 |
| Test rig | 3 × 3 box-fan wall, 3.3 m/s at the rotor, so tests run at 318–371 rpm |

## Sub-assemblies (FJ-0000 structure)

| Part no. | Sub-assembly | Make / buy |
|---|---|---|
| FJ-1000 | Rotor and hub (3 smart blade modules, hub plate, root carriers, electronics tray) | Make: printed shells and flaps, carbon spar tubes, machined 6061 hub; buy: servos, bearings, linkages |
| FJ-2000 | Drivetrain and nacelle (main shaft, bearings, generator, slip ring, azimuth sensor) | Buy, with machined adapters |
| FJ-3000 | Support frame (tower and base) | Make |
| FJ-4000 | Stationary measurement and control (logger, power monitors, e-stop interlock) | Buy boards, make harness |
| FJ-5000 | Power and e-stop (24 V supply, UBECs, protection) | Buy; supply borrowed |

- Full product concept write-up (problem, alternatives, analysis, sub-assemblies, spring plan): [`PRODUCT_CONCEPT.md`](PRODUCT_CONCEPT.md)
- Costed bill of materials, budget and mass: [`bom/`](bom/)
- CAD revisions, figures and the R3 mechanical review: [`cad/`](cad/)
