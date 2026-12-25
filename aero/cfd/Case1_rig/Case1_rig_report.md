# Case 1 at rig speed: flap authority and rotor loads at 3.32 m/s

**Runs (10–11 Dec 2026).** Case 1 steady rotor, repeated at the wind speed the fan wall delivers. The setup is the same as Case 1:
- 120° periodic sector, rotating frame, Transition SST;
- M2 mesh and its flap variants (no remeshing);
- 4000 iterations, with the first 300 at first order.

| Run | Condition | Mesh |
|---|---|---|
| C1R-1 | 3.32 m/s, 352.3 rpm (TSR 7.00), flap 0, rig turbulence | M2_d0 |
| C1R-2 | as C1R-1, flap +10° | M2_dp10 |
| C1R-3 | as C1R-1, flap −10° | M2_dm10 |
| C1R-0 | as C1R-1, but the Case 1 quiet inflow (TI 0.5 %, viscosity ratio 5) | M2_d0 |
| C1R-4/5/6 | flap 0 / +10 / −10° at 320 rpm (TSR 6.36), rig turbulence | M2_d0 / dp10 / dm10 |

**Inflow turbulence.**
- The plan's starting value (inlet TI 20 %, viscosity ratio 1000) gave 13.6 % at z −0.3 m in a 300-iteration check. That is 3.2 points above the 10.4 % target from Case 5.
- An inlet TI of 14 % gave 10.1 % in a 600-iteration check and 9.4–9.5 % in the full runs, inside ±2 points of the target.
- `case1_run.py` now takes `--tvr-inlet` and measures the free-stream TI on planes at z −2.4, −1.5, −0.6 and −0.3 m (`tu_by_z` in each run.json).

Every number is labelled CFD, BEM or hand calc.

## 1. Results

**Flap 0, 352.3 rpm unless stated:**

| | CFD rig, rig turbulence (C1R-1) | CFD rig, quiet inflow (C1R-0) | BEM rig (Ncrit 1, 3.32 m/s) | CFD D7 (C1-1) |
|---|---|---|---|---|
| Cp | 0.201 | 0.234 | 0.364 | 0.250 |
| Ct | 0.888 | 0.897 | 0.762 | 0.903 |
| Root out-of-plane moment per blade, about r = 0.060 m | 0.924 N·m | 0.932 N·m | 0.799 N·m (0.927 about the rotor axis) | 2.128 N·m |

**Flap authority, 352.3 rpm, rig turbulence:**

| | CFD rig | BEM rig (Ncrit 1) | CFD D7 | Hand calc (D7 × dynamic-pressure ratio) |
|---|---|---|---|---|
| Gain, + side (N·m/deg) | 0.0144 | 0.0083 | 0.0334 | |
| Gain, − side (N·m/deg) | 0.0158 | 0.0102 | 0.0374 | |
| **Gain, mean (N·m/deg)** | **0.0151** | 0.0092 | 0.0354 | 0.0156 |
| BEM gain moved to r = 0.060 m, as the CFD (N·m/deg) | | 0.0082 | | |
| Power change at +10° | −9.6 % | −7.1 % | −10.8 % | |
| Power change at −10° | −21.7 % | −5.8 % | −22.8 % | |

*Note on power changes:* this table (and `data/C1R_gain_table.csv`) takes power from the final-iteration surface export of each run. The Case 1 report and `Critical_results_table.csv` use the mean of the last 500 iterations, which gives −9.1 % / −22.9 % for D7 at +10° / −10°; quote those for D7. The two differ because the D7 baseline torque still oscillates over a 4.8 % band in its last 500 iterations (`C1_integrated.csv`), so the rig-table power changes carry about ±2 points from the snapshot.
| Hinge moment at +10° (aerodynamic) | −0.48 N·mm | | −1.10 N·mm | |

**Flap authority, 320 rpm (TSR 6.36, controls test point), rig turbulence:**

| | CFD rig (C1R-4/5/6) | BEM rig (Ncrit 1) |
|---|---|---|
| Cp / Ct, flap 0 | 0.230 / 0.817 | 0.362 / 0.696 |
| Root out-of-plane moment, flap 0, about r = 0.060 m | 0.843 N·m | 0.727 N·m (0.845 about the rotor axis) |
| Gain, + side (N·m/deg) | 0.0122 | 0.0073 |
| Gain, − side (N·m/deg) | 0.0130 | 0.0086 |
| **Gain, mean (N·m/deg)** | **0.0126** | 0.0079 |
| BEM gain moved to r = 0.060 m, as the CFD (N·m/deg) | | 0.0070 |
| Power change at +10° | −3.4 % | −3.7 % |
| Power change at −10° | −17.2 % | −6.2 % |
| Hinge moment at +10° (aerodynamic) | −0.41 N·mm | |

Data: [`data/C1R_runs.csv`](data/C1R_runs.csv), [`C1R_gain_table.csv`](data/C1R_gain_table.csv), `C1R_surface_cp_<run>_r516.csv`. Figures: [`figures/C1R_cp_r516.png`](figures/C1R_cp_r516.png), [`C1R_spanwise_cn.png`](figures/C1R_spanwise_cn.png). BEM line-up: [`bem/results/bem_rig_lineup.csv`](../../bem/results/bem_rig_lineup.csv).

## 2. What it says

- **The CFD flap gain at the rig is 0.0151 N·m/deg.** That is 0.43× the D7 value, almost exactly the dynamic-pressure ratio (3.32/5)² = 0.44.
  - The lower Re and the rig turbulence barely change the flap's authority per unit dynamic pressure.
  - About the same point, r = 0.060 m, the CFD/BEM ratio is 1.85× at 352 rpm and 1.80× at 320 rpm, against 1.92× at D7. The 2-D section CFD ([`section2d/SECTION_2D_report.md`](../../section2d/SECTION_2D_report.md)) puts that excess in 3-D effects at the flap, not in the airfoil.
- **BEM is low on thrust and root moment by about the same amount.** CFD Ct is 17 % above BEM (check: 25 %), so BEM is 14 % below the CFD. About the same point, r = 0.060 m, the BEM root moment is 13.5 % below the CFD at 352 rpm and 13.7 % below at 320 rpm.
  - *Corrected 25 Dec:* this line used to say the root moment was within 0.4 % of BEM. That compared the CFD moment about r = 0.060 m on the pitch axis with the BEM moment about the rotor axis. The BEM values above are moved to r = 0.060 m (moment about the axis − 0.060 m × thrust per blade). The BEM flap gains in the tables and in `data/C1R_gain_table.csv` are about the rotor axis; the added table rows move them to r = 0.060 m (× 0.884, from the thrust change in `bem_flap_sweep.csv`), which changes the CFD/BEM gain ratio from 1.6× to 1.8–1.9×.
- **Power does not agree with BEM** (Cp 0.20 against 0.36), the same pattern as at D7.
- **Reynolds number vs turbulence (C1-1 → C1R-0 → C1R-1):**
  - Going from Re 70k to 46k in quiet inflow costs 6 % of Cp and 1 % of Ct.
  - Adding the rig turbulence costs another 14 % of Cp, but only 1 % of Ct and of root moment.
- **Section Cp at r 0.516 m (flap 0):**
  - With quiet inflow, the rig section keeps the D7 laminar bubble: a pressure plateau ending in a sharp recovery at x/c ≈ 0.66.
  - With the rig turbulence the plateau is gone and the recovery is gradual. So the turbulence trips the boundary layer earlier. That removes the bubble but adds turbulent skin friction, and in this CFD the net effect is more drag.
  - XFOIL predicts the opposite sign at Ncrit 1 (lower drag), so rig power is the least transferable result.
  - At ±10° flap the rig and D7 curves nearly overlay.
- **320 rpm (TSR 6.36):** Cp rises to 0.230 from 0.202 at TSR 7, and the root moment drops 9 %. The flap gain falls to 0.0126 N·m/deg, 0.83× the 352 rpm value, as the tip-region dynamic pressure falls with (320/352.3)² = 0.83. The +10° flap costs only 3.4 % of power here, inside the 5 % limit; −10° still costs 17 %.
- **For controls (Simon Song):** use 0.0126 N·m/deg at 320 rpm and 0.0151 at 352 rpm (CFD), with BEM (0.0079 and 0.0092 about the rotor axis; 0.0070 and 0.0082 about r = 0.060 m) as the lower bounds. The SIL run at 320 rpm used 0.0079, so the CFD plant gain is 1.6× that value.

## 3. Checks

| Check | Result |
|---|---|
| Torque positive | Pass, all runs |
| Torque band over the last 500 iterations | 1.8–6.6 % (D7: 1.8–4.8 %). C1R-1 is the noisiest at 6.6 % |
| y+ mean | 1.31–1.43 (target 1–2) |
| Turbulence at z −0.3 m vs 10.4 % target | 9.4–9.5 %, pass (±2 points) |
| Ct vs BEM (±25 %) | 1.17×, pass |
| Flap sign | +10° adds thrust (+0.97 N) and root moment (+0.144 N·m), as at D7 |
| Gain vs the plan's sanity bracket (BEM 0.009 to hand calc 0.0156) | 0.0151, inside |
| Turbulence at z −0.3 m, 320 rpm runs | 9.35–9.41 %, pass |

## 4. Limitations
- Same coarse M2 mesh as Case 1 (Ansys Student licence). The section drag and therefore Cp carry the same mesh and 3-D uncertainty as at D7.
- Uniform axial inflow with homogeneous decaying turbulence. The real fan wall has a non-uniform 3 × 3 pattern (Case 5), and that pattern is not modelled here.
- The steady RANS turbulence only changes the transition model's inputs. It gives no unsteady gust loading.
- The 1P flap sine at rig speed (Optional C) is not run yet.

Scripts: `scripts/case1_run.py` (`--tvr-inlet`, Tu probe), `scripts/chain_case1_rig.ps1`, `scripts/case1_rig_post.py`, [`bem/scripts/bem_rig_lineup.py`](../../bem/scripts/bem_rig_lineup.py). Logs: `case1/logs/case1_run.log`, `chain_rig_stdout.txt`, `chain_rig_pause.log`.
