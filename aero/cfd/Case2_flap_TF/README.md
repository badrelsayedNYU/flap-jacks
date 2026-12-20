# Flap → root-moment transfer function (Case 2, C2-1) — for the controls lead

Source: **CFD**, ANSYS Fluent (Student licence), coarse mesh (278,044 cells). URANS with Transition SST. 120° sector, rotating frame, flap moved by a dynamic mesh. D7: V = 5 m/s, 530.5 rpm, TSR 7, uniform axial inflow, no tilt or shear. Time step 0.628 ms (2° of rotation); 1.53 rev after the step.

**Input:** flap angle δ in degrees, aero sign: + = trailing edge toward the pressure side (upwind), which adds lift.
**Output:** root out-of-plane bending moment of one blade, about +x at r = 0.060 m on the pitch axis, + = bent downwind (N·m). Step: 0 → +10° over 5 time steps (3.14 ms).

| Model | Parameters | R² |
|---|---|---|
| ΔM(s)/δ(s) = K·e^(−s·τd)/(τs + 1) (requested form) | K = 0.0361 N·m/deg, τ = 0.00002 s, τd = 0.00000 s | 0.903 |
| ΔM(s)/δ(s) = K_ss·(1 + (1 + b)τᵢs)/((1 + τᵢs)(1 + τ_f s)) (recommended; fast lag + dynamic inflow) | K_ss = 0.0295 N·m/deg, b = 0.379 (initial gain 0.0407 N·m/deg), τ_f = 0.00042 s, τᵢ = 0.1474 s | 0.976 |

> *Superseded:* the 4-revolution C2-1-long refit (8 Dec review, [`review-2026-12-08/REVIEW_RESPONSE.md`](../review-2026-12-08/REVIEW_RESPONSE.md)) gives K_ss = 0.0325 N·m/deg, 0.041 N·m/deg at 1P, τ_f = 0.5 ms, τᵢ = 78 ms (R² 0.973). Use those values; the 1.5-revolution fit below is kept as the original record (the 1P gain differs by only 1 %).

**Step metrics:** t63 = 1.9 ms and t90 = 2.8 ms, both from the start of the ramp; overshoot 24.3 %.

**Comparison of the gain:**
- C2-1 settled: 0.0337 N·m/deg (CFD)
- Case 1 steady +10°: 0.0334 N·m/deg (CFD)
- Case 1 steady −10°: 0.0374 N·m/deg (CFD)
- **SIL model: 0.0115 N·m/deg (assumed); the CFD gain is 2.6× to 3.5× higher.**

**Caveats:**
- ±10° is in the nonlinear range. Case 1 shows an 11 % asymmetry between + and −, and XFOIL shows the gain flattening below −5°.
- The coarse mesh under-predicts Cp: CFD 0.25 against BEM 0.39, because of outboard laminar separation. Use the deltas, not absolute loads.
- The time step (0.63 ms) limits how short a time constant can be resolved.
- The slow dynamic-inflow lag (≈ 0.1 s) is only partly captured in 1.5 revolutions.

**Files:**
- `transfer_function.csv`: the parameters and conditions.
- `C2_timeseries_C2-1.csv`: every time step, with columns `t_s, rev, azimuth_deg, delta_deg, torque_Nm` (rotor), `thrust_N` (rotor), `M_oop_Nm, M_ip_Nm` (one blade) and `hinge_moment_Nm` (flap).

**Hinge moment** (for the CAD lead and the electronics lead, aerodynamic only): peak 0.96 N·mm, RMS 0.85 N·mm.

## 1P sinusoid check (C2-2, CFD)
δ = 10° sin(2π·8.84 Hz·t), same model and time step. The run diverged at step 532 of 540 (k equation), so the fit uses the last two clean cycles, steps 172–531 (rev 0.96–2.95); the two cycles agree to 0.2 % in amplitude and 0.1° in phase.

| Output | 1P gain | Phase vs δ | Amplitude ratio vs Case 1 steady slope | 2nd harmonic |
|---|---|---|---|---|
| M_oop root, 1 blade | **0.0457 N·m/deg** | **−0.6°** | 1.29 | 2.9 % |
| Rotor thrust | 0.308 N/deg | −2.0° | 1.28 | 2.9 % |
| Theodorsen, 2D, k = 0.035 (hand calc) | — | −5.1° | 0.94 | — |

- **At 1P use 0.046 N·m/deg with negligible phase.** That is 4.0× the SIL value. The lead-lag model above gives 0.0405 N·m/deg and +0.6° at 8.84 Hz: 11 % low in gain, phase within 1.2°.
- Files: `C2_sine_fit_C2-2.csv` (fit), `C2_timeseries_C2-2.csv` (same columns as C2-1, steps 0–531). Details: `..\Case2_moving_flap\Case2_report.md`, section 6.4.
