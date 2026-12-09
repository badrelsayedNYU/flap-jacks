# Case 5 inflow for Case 1 run 9

- `inflow_profile.csv`: z_m (height above the floor), u_m_s (axial), k_m2_s2, omega_1_s on the vertical line through the disc centre at the 1.5 m rotor plane (y = 0). Units SI. Source: CFD, Case 5, run C5-c-5p00 (flow per fan set so the disc mean is 5.0 m/s at 1.5 m).
- `TI_at_rotor_plane.txt`: the single TI value for Case 1 run 9.

Frame: x along the jet from the fan exit; z up from the floor; the rotor hub is at z = 0.90 m.

Defaults used (all assumed, see `..\Case5_fan_wall\data\C5_assumptions.csv`): room (floor + open sides/top), fan curve (linear, shut-off bracket), straightener K 0.5 and screen K 1.0 as one porous zone, fan-exit TI 10 %, length scale 0.05 m.

**Match the TI at the rotor plane, not at the Case 1 inlet** (it decays between the inlet and the rotor). RANS turbulence intensity is indicative until the anemometer survey. Coarse mesh, Ansys Student licence.

TI file content: TI at the rotor plane (1.5 m), disc mean: 10.40 % (CFD k-omega SST, run C5-c-5p00: 9 fans at the flow per fan that gives a 5.0 m/s disc mean, fan-exit TI 10 %, no swirl). Bracket with fan-exit TI 20 %: see C5_summary.csv (run C5-a-hi-TI20). Indicative only until the anemometer survey.
