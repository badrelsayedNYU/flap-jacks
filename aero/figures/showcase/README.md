# Showcase figures

Badr Elsayed's aero results redrawn for the project's front page. No new data: every value comes from the runs already in this section.

| File | Shows | Source |
|---|---|---|
| `blade_surface_pressure.png` | Pressure coefficient on both sides of the tapered blade, and Cp against x/c at four radii (Case 1, run C1-1: 5 m/s, 530.5 rpm, flap 0°) | Fluent wall-face pressures drawn on the CFD blade shape rebuilt with [`blade_geometry.py`](../../cfd/scripts/blade_geometry.py). The wall-face file isn't in this repo; the section curves are in [`Case1_steady_rotor/data/`](../../cfd/Case1_steady_rotor/data/) |
| `flap_authority_and_step.png` | a) Change in root moment with flap angle, CFD, BEM and the first assumed gain; b) response to a 0 to 10° flap step (5 m/s, 530.5 rpm) | [`flap_authority_and_step.py`](flap_authority_and_step.py), from the CSVs in this repo. The CFD moment is about r = 0.060 m and the BEM moment about the rotor axis; about r = 0.060 m the BEM gain is 0.0185 N·m/deg |
| `fan_wall_wind_speed.png` | Axial wind speed behind the 3 × 3 fan wall, from the side and at the rotor plane 1.5 m from the flow straightener (Case 5, run C5-b-hi) | [`fan_wall_wind_speed.py`](fan_wall_wind_speed.py), which puts new axes on the fields of the two published figures in [`Case5_fan_wall/screenshots/`](../../cfd/Case5_fan_wall/screenshots/) |
