# Case 5 – Fan-wall test rig (fan-sizing study), course track

*CFD, k-ω SST RANS, 586,656 hex cells, coarse mesh, Ansys Student licence. Room, fan curve, straightener and screen are assumed defaults (table in section 3). RANS turbulence intensity is indicative until the anemometer survey.*

## 1. Five-line summary
1. **No 3 × 3 box-fan wall reaches the design speed.** At their CFD operating points the best option (C5-b-hi) gives a disc-mean of **3.32 m/s** at 1.5 m (CFD; target 5.0 m/s design, 5.66 m/s rated).
2. With the assumed fan curves, the standard fans deliver 1218–1448 CFM each against the straightener + screen, and the high-velocity fans 1456–1730 CFM. Their rated free-air flows are 2,000 and 2,390 CFM.
3. **To reach 5.0 m/s you need about 2609 CFM per fan at about 36 Pa of fan static pressure. For 5.66 m/s you need about 2954 CFM at about 46 Pa (CFD).** That is above the free-air rating of any 20-inch box fan.
4. The usable core (±10 % of the disc mean) is only **0.45 m at 1.5 m and 0.46 m at 2.0 m** (C5-a-hi; rotor 1.26 m). The nine individual fan jets have not yet merged. Disc TI is 10.4 % at 1.5 m with 10 % at the fan exit, and 11.9 % with 20 %.
5. Main caveat: the fan curves (shut-off pressure) and straightener/screen losses are assumed. Measure one fan's flow against a known resistance, or find a published fan curve, before buying.

## 2. Why this simulation
The test rig has no fans in the $1,500 budget. Before buying fans, the team needs to know: whether a box-fan wall can produce the 5.0 m/s design wind at the rotor at all; how big the uniform core is compared with the 1.26 m rotor; and how much turbulence and swirl reach the rotor. Those numbers decide the rig layout and whether testing must drop to 3.0–3.5 m/s. At those speeds TSR 7 means 318–371 rpm and Re ≈ 42–49k at 75 % span (hand calc, project plan §0.4), back in the low-Re range the 1.4× chord was meant to avoid.

## 3. Model and boundary conditions
| Boundary / zone | Type | Value |
|---|---|---|
| Fan outlets (9 annuli, r 0.06–0.254 m) | velocity inlet, one zone per fan | axial u = Q / A_zone (staircased annulus area 0.1881 m², exact 0.1914 m²); optional swirl v_θ = 0.4 u; TI 10 % (bracket 20 %), length scale 0.05 m |
| Motor hubs (r < 0.06 m) and housing frame | wall (no-slip) | – |
| Straightener + screen (0.10 m deep, over the 1.562 × 1.657 m wall) | porous cell zone | streamwise K = 0.5 + 1.0 → C2 = 15 1/m; transverse ×1000 + viscous 1e6 1/m² (removes swirl) |
| Behind-wall plane outside the wall | pressure inlet | p0 = 0 Pa gauge, TI 1 % |
| Sides, top (≥ 1.5 m from the jet), outlet (6.5 m) | pressure outlet (opening) | p = 0 Pa gauge, total-pressure backflow, TI 1 % |
| Floor | wall (no-slip) | – |

Physics: steady incompressible RANS, k-ω SST, pressure-based coupled solver, second order, ρ = 1.225 kg/m³, μ = 1.8375×10⁻⁵ Pa·s.
**Fan operating point:** a calibration run at 2,000 CFM gives the system curve p_s,exit = 23.63·Q² Pa (Q in m³/s, CFD). It is intersected with an assumed linear fan curve p_s = p_so(1 − Q/Q_free), with p_so bracketed (assumed values in the table below). The flow field scales linearly with Q (u_disc/Q = 4.060 (m/s)/(m³/s) at 1.5 m, CFD).

Assumed inputs (all flagged):

| item | value | source |
|---|---|---|
| fan model | velocity inlet on each fan annulus (r 0.06-0.254 m); operating point = CFD system curve x linear fan curve | assumed (no fan curve available) |
| standard fan rated free-air flow | 2000 CFM | project plan §0.4 (rating, 20-in box fan) |
| high-velocity fan rated free-air flow | 2390 CFM | project plan §0.4 (Lasko 20-in Wind Tunnel) |
| shut-off static pressure, standard fan | 20 Pa / 40 Pa bracket | assumed |
| shut-off static pressure, high-velocity fan | 28.6 Pa / 57.1 Pa (fan law x (2390/2000)^2) | assumed |
| motor-hub blockage radius | 0.06 m | assumed |
| straightener | egg-crate, 0.10 m deep, K = 0.5, transverse resistance x1000 (removes swirl) | assumed, literature range 0.2-0.5 |
| screen | one screen, K = 1.0, lumped into the straightener zone | assumed |
| room | floor (no-slip wall) + open sides/top (pressure openings) >= 1.5 m from the jet edge; behind-wall open | project plan §10.1 default |
| fan-exit turbulence | TI 10 % (bracket 20 %), length scale 0.05 m | project plan §10.2 |
| swirl when on | constant tangential velocity = 0.4 x axial (about 22 deg), all fans same sense (+x right-hand) | assumed |
| wall position | 3 x 3, 1.562 x 1.657 m, centred on hub height 0.90 m; rotor planes 1.5 and 2.0 m from straightener exit | project plan §0.4 / 5.6 |

## 4. Mesh
Structured hex mesh written by `scripts\case5_make_mesh.py`: **586,656 cells** (straightener 10,560). Core spacing 35 mm (about 14 cells across each 0.508 m fan), 20 mm through the straightener, stretched (ratio 1.15–1.18) toward the far boundaries. Domain: x 0–6.5 m, y ±2.53 m, z 0–3.33 m. Coarse mesh, Ansys Student licence; no mesh-independence study (course track).

## 5. Runs
| run | flow_per_fan_CFM | swirl_setting | fanexit_TI_pct | iterations | monitor_converged | wall_time_min |
|---|---|---|---|---|---|---|
| C5-a-hi | 1448.1 | 0.0 | 10.0 | 300 | True | 11.9 |
| C5-a-hi-TI20 | 1448.1 | 0.0 | 20.0 | 300 | True | 13.0 |
| C5-a-hi-swirl | 1448.1 | 0.4 | 10.0 | 300 | True | 12.5 |
| C5-a-lo | 1218.5 | 0.0 | 10.0 | 300 | True | 12.0 |
| C5-b-hi | 1730.4 | 0.0 | 10.0 | 300 | True | 12.2 |
| C5-b-lo | 1456.1 | 0.0 | 10.0 | 300 | True | 12.3 |
| C5-c-5p00 | 2609.5 | 0.0 | 10.0 | 300 | True | 12.2 |
| C5-c-5p66 | 2953.9 | 0.0 | 10.0 | 300 | True | 12.5 |
| C5-cal | 2000.0 | 0.0 | 10.0 | 300 | True | 12.6 |

Runs were chained in one Fluent session, each initialised from the previous solution. A run stops once the disc-mean u at 1.5 m changes by less than 0.2 % over 200 iterations (minimum 300). Command: `.venv\Scripts\python.exe scripts\case5_run.py --plan 3x3`.

## 6. Results
| Option | Flow per fan, CFM (CFD op. point) | Fan static rise, Pa | Disc-mean u, m/s (1.5 / 2.0 m) | Core diameter, m (1.5 / 2.0 m) | Max deviation from mean in disc, % (1.5 / 2.0 m) | TI at 1.5 m, % | Mean swirl at 1.5 m, deg |
|---|---|---|---|---|---|---|---|
| 9 standard (2000 CFM), shut-off 20 Pa | 1218 | 7.8 | 2.33 / 2.34 | 0.45 / 0.46 | 22 / 16 | 10.4 | 0.3 |
| 9 standard (2000 CFM), shut-off 40 Pa | 1448 | 11.0 | 2.77 / 2.78 | 0.45 / 0.46 | 22 / 16 | 10.4 | 0.3 |
| 9 high-velocity (2390 CFM), shut-off 28.6 Pa | 1456 | 11.2 | 2.79 / 2.80 | 0.45 / 0.46 | 22 / 16 | 10.4 | 0.3 |
| 9 high-velocity (2390 CFM), shut-off 57.1 Pa | 1730 | 15.8 | 3.32 / 3.32 | 0.45 / 0.46 | 22 / 16 | 10.4 | 0.3 |
| as C5-a-hi, fan-exit TI 20 % | 1448 | 11.3 | 2.74 / 2.75 | 0.46 / 0.50 | 19 / 14 | 11.9 | 0.3 |
| as C5-a-hi, swirl 0.4 (~22 deg) | 1448 | 11.1 | 2.77 / 2.78 | 0.45 / 0.46 | 21 / 16 | 10.5 | 0.3 |
| required: 5.0 m/s at 1.5 m | 2609 | 35.8 | 5.00 / 5.01 | 0.45 / 0.46 | 22 / 16 | 10.4 | 0.3 |
| required: 5.66 m/s at 1.5 m | 2954 | 45.9 | 5.66 / 5.67 | 0.45 / 0.46 | 22 / 16 | 10.4 | 0.3 |
| calibration: 2000 CFM delivered per fan | 2000 | 21.1 | 3.83 / 3.84 | 0.45 / 0.46 | 22 / 16 | 10.4 | 0.3 |

All values are CFD except where labelled otherwise. Hand-calc continuity at free-air ratings gives 3.3 m/s (2,000 CFM) and 3.9 m/s (2,390 CFM) over the wall area. CFD for C5-cal (2,000 CFM delivered) gives 3.83 m/s over the disc: the disc sits inside the jet, so its mean is a little above the wall-area average.

**Rotor distance.** Between 1.5 m and 2.0 m the jets keep merging and the deviation from the disc mean changes from 22 % to 16 % (C5-a-hi). The disc-mean speed hardly changes (2.77 to 2.78 m/s), while the edge shear layer grows; 2.0 m gives the more uniform core.

## 7. Checks
| Check | Result |
|---|---|
| Mesh under the Student cap | Pass: 586,656 < 1,048,576 |
| Convergence (disc-velocity monitor flat to 0.2 %; residuals in C5_convergence.png) | see Runs table (monitor_converged) |
| Continuity: fan-face mean u × A vs set Q | Pass by construction (velocity inlet; exported fan-face u matches Q/A) |
| Uniformity target ±10 % over the disc | **Fail** for every option: max deviation 22 % at 1.5 m (C5-a-hi) |
| TI target ≤ 10 % at the rotor | 10.4 % (10 % fan exit), 11.9 % (20 % fan exit), indicative |
| Each default input listed and flagged | Pass (section 3, C5_assumptions.csv) |

## 8. Deviations from the plan
- Fans are modelled as velocity inlets, and the operating point comes from the CFD system curve crossed with an assumed linear fan curve, rather than from a Fluent fan (pressure-jump) boundary. This lets the fan-exit TI and swirl be imposed directly (project plan §10.2 lists them as inputs).
- About 0.59M cells (course track). Full domain on every run; no mirror plane, so swirl and no-swirl runs share one mesh.
- Swirl and TI brackets run on one fan option only (C5-a, 40 Pa); the shear (graded-screen) case was not run.
- Straightener and screen are lumped into one porous zone.

## 9. Open items and caveats
- Real fan data: measure one fan's flow against a known resistance (for example a box with a calibrated orifice), or find the fan curve. The shut-off pressure brackets drive the operating points.
- Room geometry: walls or ceiling near the rig would change the entrainment.
- The 4 × 4 wall (C5-d) and the shear case: not run.
- TI from RANS is indicative only.

## 10. Figure and data index
Figures (`figures\`): C5_TI_brackets.png, C5_convergence.png, C5_core_diameter.png, C5_core_velocity_C5-a-hi-TI20_1p5m.png, C5_core_velocity_C5-a-hi-TI20_2p0m.png, C5_core_velocity_C5-a-hi-swirl_1p5m.png, C5_core_velocity_C5-a-hi-swirl_2p0m.png, C5_core_velocity_C5-a-hi_1p5m.png, C5_core_velocity_C5-a-hi_2p0m.png, C5_core_velocity_C5-a-lo_1p5m.png, C5_core_velocity_C5-a-lo_2p0m.png, C5_core_velocity_C5-b-hi_1p5m.png, C5_core_velocity_C5-b-hi_2p0m.png, C5_core_velocity_C5-b-lo_1p5m.png, C5_core_velocity_C5-b-lo_2p0m.png, C5_core_velocity_C5-c-5p00_1p5m.png, C5_core_velocity_C5-c-5p00_2p0m.png, C5_core_velocity_C5-c-5p66_1p5m.png, C5_core_velocity_C5-c-5p66_2p0m.png, C5_core_velocity_C5-cal_1p5m.png, C5_core_velocity_C5-cal_2p0m.png, C5_flow_required.png, C5_profile_vertical_C5-a-hi-TI20.png, C5_profile_vertical_C5-a-hi-swirl.png, C5_profile_vertical_C5-a-hi.png, C5_profile_vertical_C5-a-lo.png, C5_profile_vertical_C5-b-hi.png, C5_profile_vertical_C5-b-lo.png, C5_profile_vertical_C5-c-5p00.png, C5_profile_vertical_C5-c-5p66.png, C5_profile_vertical_C5-cal.png, C5_speed_vs_option.png

Screenshots (`screenshots\`, drawn in matplotlib from exported Fluent field data, because batch image export is not used): C5_TI_rotorplane_C5-a-hi-TI20_1p5m.png, C5_TI_rotorplane_C5-a-hi-swirl_1p5m.png, C5_TI_rotorplane_C5-a-hi_1p5m.png, C5_TI_rotorplane_C5-a-lo_1p5m.png, C5_TI_rotorplane_C5-b-hi_1p5m.png, C5_TI_rotorplane_C5-b-lo_1p5m.png, C5_TI_rotorplane_C5-c-5p00_1p5m.png, C5_TI_rotorplane_C5-c-5p66_1p5m.png, C5_TI_rotorplane_C5-cal_1p5m.png, C5_U_midplane_C5-a-hi-TI20.png, C5_U_midplane_C5-a-hi-swirl.png, C5_U_midplane_C5-a-hi.png, C5_U_midplane_C5-a-lo.png, C5_U_midplane_C5-b-hi.png, C5_U_midplane_C5-b-lo.png, C5_U_midplane_C5-c-5p00.png, C5_U_midplane_C5-c-5p66.png, C5_U_midplane_C5-cal.png, C5_U_rotorplane_C5-a-hi-TI20_1p5m.png, C5_U_rotorplane_C5-a-hi-TI20_2p0m.png, C5_U_rotorplane_C5-a-hi-swirl_1p5m.png, C5_U_rotorplane_C5-a-hi-swirl_2p0m.png, C5_U_rotorplane_C5-a-hi_1p5m.png, C5_U_rotorplane_C5-a-hi_2p0m.png, C5_U_rotorplane_C5-a-lo_1p5m.png, C5_U_rotorplane_C5-a-lo_2p0m.png, C5_U_rotorplane_C5-b-hi_1p5m.png, C5_U_rotorplane_C5-b-hi_2p0m.png, C5_U_rotorplane_C5-b-lo_1p5m.png, C5_U_rotorplane_C5-b-lo_2p0m.png, C5_U_rotorplane_C5-c-5p00_1p5m.png, C5_U_rotorplane_C5-c-5p00_2p0m.png, C5_U_rotorplane_C5-c-5p66_1p5m.png, C5_U_rotorplane_C5-c-5p66_2p0m.png, C5_U_rotorplane_C5-cal_1p5m.png, C5_U_rotorplane_C5-cal_2p0m.png, C5_mesh.png, C5_model_BC.png, C5_swirl_C5-a-hi-swirl_1p5m.png

Data (`data\`): C5_summary.csv, C5_grid_<run>_<plane>.csv (5 × 5 grid), C5_profiles_<run>_<plane>.csv, C5_assumptions.csv, C5_residuals_all_runs.csv. Inflow for Case 1 run 9: `..\Case5_inflow\`.
