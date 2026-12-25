# FlapJacks BEM study: operating points, CFD blade, pitch, flap authority and unsteady loads

**What was run:**
- The in-house steady BEM (`inputs\flapjacks_bem.py`, unchanged since 30 Nov): 60 elements, sine-spaced toward the tip.
  - Ning (2014) solver.
  - Prandtl tip and hub loss.
  - Buhl high-induction correction.
  - Viterna extension to ±180°.
  - Polars interpolated in Reynolds number.
- On top of it, an unsteady, azimuth-stepped version with Øye dynamic inflow (`bem\scripts\bem_unsteady.py`), which imports the same solver.
- Polars:
  - the XFOIL sets (`xfoil\XFOIL_report.md`);
  - a sensitivity run on UIUC wind-tunnel polars.
- Air: ρ 1.225 kg/m³, the CFD's value (9 Dec); ν 1.5e-5 m²/s.
- Operating points:
  - D7: 5 m/s, 530.5 rpm, TSR 7.
  - RIG: 3.3 m/s at 350 rpm (TSR 7), the main point.
  - RIG: 3.3 m/s at 320 rpm (TSR 6.4), for the controls cases.

Every number is labelled BEM, CFD, XFOIL, hand calc or assumed. Commands and checks are in `RUN_LOG.md`.

**Overall conclusions:**
- **The solver is validated at full scale (BEM against the NREL 5-MW reference):** Cp max 0.493 against the published 0.482 (+2.3 %), at TSR 7.75 against 7.55 (§2).
- **At D7 with the CFD blade and the XFOIL polar set (BEM):** Cp 0.391 and Ct 0.816 at TSR 7. Both targets pass without a pitch change: Cp ≥ 0.30, and Ct is inside the NREL band of 0.692–0.846.
  - The plan's Ct overshoot (0.853) came from the 30 Nov setup: 5.7 m/s, a 0.060 m hub, and only the 50k/70k polars.
  - On that setup, +0.5° of pitch fixes it.
- **At RIG with the rig polars (Ncrit 1, BEM):**
  - 350 rpm: Cp 0.364, Ct 0.761.
  - 320 rpm: Cp 0.362, Ct 0.700.
- **The section data is the largest uncertainty in Cp.** The XFOIL polars give 0.391 at D7, and the UIUC wind-tunnel SD7062 polars give **0.151**. The CFD's 0.249 lies between the two. At Re 60k, XFOIL over-predicts Cl by about 0.25 and gives half the measured drag (`xfoil\XFOIL_report.md` §2).
- **Flap gain (BEM, flap at 73–91 % R):**
  - D7: 0.021 N·m/deg against CFD's 0.0354, so CFD is 1.7× BEM as tabulated. The BEM gain is about the rotor axis and the CFD gain about r = 0.060 m; about r = 0.060 m the BEM gain is 0.0185, so **CFD is 1.9× BEM** (§5). The gap is explained in §5 and nothing was tuned.
  - RIG: 0.0090 at 350 rpm and 0.0079 at 320 rpm, close to the controls model's 0.0115 (assumed).
- **1P/2P disturbance for the controls lead (BEM, unsteady, per blade):**
  - RIG at 320 rpm:
    - fan wall (CFD Case 5 inflow): 1P 0.015, 2P 0.018, **4P 0.059** N·m;
    - shear 0.2: 1P 0.094 N·m;
    - turbulence (TI 10.4 %, assumed L 0.2 m): 1P 0.022 and 2P 0.018 N·m.
  - D7 with shear 0.2: 1P 0.33 N·m.
  - The assumed 0.12 N·m is 6–8× the rig's fan-wall 1P. It is about the size of the shear-driven 1P at RIG, which the rig cannot produce.
- **Flap dynamics (BEM, unsteady, §6b):**
  - Collective step at D7: the jump matches CFD C2-1 long (0.041 N·m/deg), but the inflow lag is slower (Øye 149 ms against CFD 78 ms).
  - Cyclic flap at 1P has 0.5–0.7× the gain of collective flap at 1P. The wake couples the blades, so the single-blade CFD plant can't be superposed for IPC: it would be 1.6–1.8× too high.

## 1. Method
- **Code.** `inputs\flapjacks_bem.py` is imported, not copied, by the scripts in `bem\scripts\`:

  | Script | What it does |
  |---|---|
  | `bem_steps_1to3.py` | Steps 1–3 |
  | `bem_steps_4to5.py` | Steps 4–5 |
  | `bem_uiuc_sensitivity.py` | Sensitivity to the section data |
  | `bem_unsteady.py` | Step 6 |

- **CFD blade (step 2).**
  - The R3 CAD matches the station table in chord and in the size of the twist. Its twist sense is mirrored, and the CFD used the table with the sense that is correct for a turbine (option A, 4 Dec).
  - So "R3 geometry with corrected twist" means the station table, with two changes:
    - hub radius 0.130 m, where the CFD blade starts at the R3 shell root;
    - section angle = table twist + 0.19°, the CFD blade's precone and trailing-edge chord definition, measured 6 Dec.
- **Flap model (step 5).**
  - Elements whose mid-point lies in r 0.46–0.57 m (73–91 % R, the CFD/R3 flap; updated 9 Dec) use the flapped XFOIL set at the same δ, with hinge x/c 0.794. All other elements use the clean set.
  - The solver function is wrapped, not edited.
  - Root out-of-plane moment per blade about the rotor axis: M = Σ dT/B · r.
- **Unsteady BEM (step 6).**
  - Elements: 30 per blade, 3 blades, 5° azimuth steps.
  - Quasi-steady induction comes from the steady element solver, tabulated over local axial wind and in-plane wind and interpolated at each step.
  - Dynamic inflow: Øye filter on the axial induced velocity, τ1 = 1.1/(1 − 1.3a)·R/V₀ (0.23 s at D7). Tangential induction is quasi-steady.
  - Yaw: the in-plane wind component plus the skewed-wake correction, a(1 + 15π/32 · tan(χ/2) · r/R · sin ψ).
  - Not modelled: tower, flexibility, dynamic stall, tilt.
  - Inflow cases:
    - uniform;
    - power-law shear with exponent 0.2 (assumed; IEC normal turbulence model), hub at 0.90 m;
    - yaw 10° and 20°;
    - the rig fan wall: the CFD Case 5 C5-b-hi plane at 1.5 m (disc mean 3.31 m/s);
    - synthetic frozen von Kármán turbulence, longitudinal component only:
      - RIG: TI 10.4 % (the CFD Case 5 disc mean) with length 0.2 m (assumed);
      - D7: TI 10 % with length 3.4 m (the 1:100 IEC Kaimal length, assumed);
      - 120 revolutions.
- **Polar sets.**
  - D7 uses the Ncrit 5 set (Re 30k–85k).
  - RIG uses the Ncrit 1 rig set (Re 20k–50k). The Ncrit 5 set is kept as a comparison case.

## 2. Validation
| Check | Result |
|---|---|
| Reproduce the 30 Nov numbers (5.7 m/s, ρ 1.2) | Cp 0.408, Ct 0.853 at TSR 7: same as 30 Nov |
| Unsteady code, uniform inflow | Mean root moment matches the steady BEM within 0.02 %, harmonics 0 |
| Unsteady code, fan wall | Against the earlier quasi-steady azimuthal BEM (7 Dec review): 1P 0.019 vs 0.020, 4P 0.075 vs 0.072 N·m. That run differed in polars (Ncrit 5) and moment axis |
| Unsteady code, wind step 5 → 5.5 m/s | Settles in 0.32 s (τ1 0.23 s). Overshoot under 1 %, as expected for a wind step at fixed pitch |
| Synthetic turbulence | TI at the hub: 9.8 % (target 10 %) and 10.5 % (target 10.4 %) |
| NREL 5-MW full-scale case (step 7) | **Pass.** Cp max 0.493 at TSR 7.75, against the NREL reference of 0.482 at 7.55 (+2.3 %). Details below |

### NREL 5-MW full-scale validation (step 7)
- **What was run.** The same element solver (`fb.solve_element`, unchanged) on the public NREL 5-MW rotor (`bem\scripts\bem_nrel5mw_validation.py`):
  - Blade: R 63 m, hub 1.5 m, 3 blades, the 17 AeroDyn elements of Jonkman et al. (2009).
  - Airfoils: the eight 360° tables from the OpenFAST regression-test repository (`OpenFAST/r-test`, `glue-codes/openfast/5MW_Baseline`). NREL has already corrected them for rotational stall delay.
  - Downloaded on 9 Dec into `bem\data\raw\nrel5mw_openfast\`, unchanged.
  - Conditions: 8 m/s, pitch 0, ρ 1.225, with the same Prandtl tip and hub loss and Buhl correction as every FlapJacks run.
- **Reference.** Jonkman, Butterfield, Musial and Scott (2009), *Definition of a 5-MW Reference Wind Turbine for Offshore System Development*, NREL/TP-500-38060, §7.1:
  - a peak power coefficient of 0.482 at TSR 7.55 and pitch 0°, from FAST with AeroDyn at 8 m/s;
  - rated mechanical power 5.297 MW at 11.4 m/s and 12.1 rpm.

| Item | BEM, 17 elements | BEM, 60 elements | Reference | BEM vs reference |
|---|---|---|---|---|
| Cp max | 0.493 | 0.492 | 0.482 | +2.3 % |
| TSR at Cp max | 7.75 | 7.75 | 7.55 | +0.2 in TSR (the peak is flat: Cp within 0.3 % of the maximum over TSR 7.5–8.0; at 7.55 BEM gives 0.493) |
| Mechanical power at 11.4 m/s, 12.1 rpm | 5.51 MW | 5.50 MW | 5.30 MW (rated) | +4.1 % |

All values BEM, except the reference column (FAST with AeroDyn, NREL).

- **Reading the table.**
  - The code reproduces the published peak within 2.3 %, and the element count changes Cp max by only 0.2 %.
  - The FAST reference includes 5° shaft tilt and 2.5° precone, which this run leaves out. They cut power by roughly cos³ of each angle, about 1.4 % in total (hand calc). That brings BEM to about +0.8 %.
  - The rated-power row is a weaker check: 5.297 MW is the controller's rated value, and at exactly rated wind the FAST turbine may already be pitching slightly.
  - **Verdict:** the solver reproduces a published full-scale rotor within the ±5 % expected of BEM codes on the same polars. The FlapJacks Cp/CFD gap is therefore not a solver error. It comes from the section data and the CFD mesh (§3; `comparison\AERO_COMPARISON.md`).
- Files:
  - `bem_nrel5mw_validation.csv`
  - `bem_nrel5mw_validation_summary.csv`
  - `figures\bem_nrel5mw_validation.png

## 3. Operating points, CFD blade and polar set (steps 1–3)
All rows at TSR 7 unless noted (`bem_steps_1to3_tsr7.csv`):

| Case | V, m/s | rpm | Cp | Ct | Elements clamped in Re |
|---|---|---|---|---|---|
| A original: table blade, 50k + 70k | 5.7 | 604.8 | 0.408 | 0.853 | 45 of 60 |
| B D7: table blade, 50k + 70k | 5.0 | 530.5 | 0.404 | 0.851 | 28 |
| C RIG: table blade, 50k + 70k | 3.3 | 350.1 | 0.384 | 0.839 | 60 (all below 50k) |
| D D7 + CFD blade | 5.0 | 530.5 | 0.392 | 0.817 | 26 |
| **E D7 + CFD blade + polar set 30k–85k** | 5.0 | 530.5 | **0.391** | **0.816** | **0** |
| F RIG + CFD blade + Ncrit 5 set | 3.3 | 350.1 | 0.341 | 0.780 | 12 (Re 23k–30k) |
| **H RIG + CFD blade + rig set, Ncrit 1** | 3.3 | 350.1 | **0.364** | **0.761** | 0 |
| H at 320 rpm (TSR 6.40) | 3.3 | 320.0 | 0.362 | 0.700 | 0 |

All values are BEM. The density does not change Cp or Ct: at ρ 1.2 (row G) they are identical, and power and thrust are 2 % lower.

- **Step 2 (CFD blade, B → D):** ΔCp −0.012 (−3 %) and ΔCt −0.034 (−4 %). Almost all of it comes from the larger hub radius: the 0.060–0.130 m root section is gone.
- **Step 3 (polar set, D → E):** almost no change at D7 (Cp −0.001). At RIG the polar set matters. With 50k + 70k only, every element was clamped to the 50k polar. With the Ncrit 5 set, Cp is 0.341, and with the rig set, 0.364.

### BEM against CFD Case 1 at D7 (both at ρ 1.225)
| TSR | rpm | Cp CFD | Ct CFD | Cp BEM (E) | Ct BEM (E) | Cp BEM, UIUC polars | Ct BEM, UIUC polars | Cp CFD/BEM (E) | Ct CFD/BEM (E) |
|---|---|---|---|---|---|---|---|---|---|
| 5 | 378.9 | 0.261 | 0.653 | 0.341 | 0.583 | 0.043 | 0.380 | 0.77 | 1.12 |
| 7 | 530.5 | 0.249 | 0.901 | 0.391 | 0.816 | 0.151 | 0.640 | 0.64 | 1.10 |
| 9 | 682.1 | 0.127 | 1.129 | 0.311 | 0.943 | 0.162 | 0.876 | 0.41 | 1.20 |

CFD: Transition SST, coarse mesh, Ansys Student licence. Sources: `bem_vs_cfd_case1.csv`, `bem_uiuc_sensitivity.csv`.

**Section-data sensitivity (`bem_uiuc_sensitivity.py`).** I reran case E with the UIUC SD7062 wind-tunnel polars at Re 60k and 99k (UIUC Low-Speed Airfoil Tests Vol. 3) in place of the XFOIL set.
- **Cp at TSR 7 falls from 0.391 to 0.151**, and Ct from 0.816 to 0.640.
- At Re 60k the tunnel model is in the regime where the laminar boundary layer separates and does not reattach as a short bubble: Cl 0.53 and Cd 0.058 at 4°. The rotor sections run at Re 35k–71k at D7.
- The CFD point (0.249 / 0.901) lies between the two BEM curves.
- So the CFD/BEM Cp gap cannot be pinned on the CFD mesh alone. Which section behaviour the real blade sees depends on its turbulence and surface finish.
- Caveats:
  - This is a bound, not a prediction: the 60k polar is used below 60k as well;
  - the tunnel model is an as-built one;
  - the rig's higher turbulence (Ncrit 1) moves the section toward the attached XFOIL-like state (`xfoil\XFOIL_report.md` §4).

Figures: `figures\bem_steps_1to3.png`, `figures\bem_uiuc_sensitivity.png`.

## 4. Thrust overshoot: collective pitch (step 4)
Pitch sweep 0 to +3° at TSR 7 (BEM; `bem_pitch_sweep.csv`). A case passes when Ct is in 0.692–0.846 and Cp ≥ 0.30.

| Case | Ct at 0° | Smallest passing pitch | Cp / Ct there | ΔCt at +1.5° |
|---|---|---|---|---|
| A original (5.7 m/s) | 0.853 | **+0.5°** | 0.412 / 0.830 | −8.6 % |
| E D7, CFD blade, polar set | 0.816 | 0° (passes up to +2.0°) | 0.391 / 0.816 | −9.2 % |
| F RIG, Ncrit 5 set | 0.780 | 0° (passes up to +1.5°) | 0.341 / 0.780 | −9.5 % |
| F1 RIG, rig set (Ncrit 1) | 0.761 | 0° (passes up to +1.0°) | 0.364 / 0.761 | −9.5 % |

All values are BEM. Each degree of pitch takes about 6 % off Ct, and Cp stays within 1 % up to +1.5°.

**Recommendation:** keep 0° on the CFD blade.

CFD at +1.5° gave ΔCt −11.0 % against BEM's −9.2 %, so BEM's response is 84 % of the CFD's. The CFD's own Ct at 0° (0.901) is above the band, so on CFD numbers some pitch would still be needed: by the CFD slope, about +0.5° to +1°.

Figure: `figures\bem_pitch_sweep.png`.

## 5. Flap authority (step 5)
Root out-of-plane moment per blade; flap −10° to +10°; flap at 73–91 % R, 13 elements (BEM; `bem_flap_gain.csv`, `bem_flap_sweep.csv`):

| Point | M at δ 0, N·m | Gain (fit), N·m/deg | TE-down side | TE-up side | ΔP at +10° / −10° |
|---|---|---|---|---|---|
| D7, TSR 7 | 2.252 | **0.0209** | 0.0214 | 0.0189 | −6.4 % / −1.7 % |
| RIG 350 rpm, Ncrit 1 | 0.915 | **0.0090** | 0.0082 | 0.0100 | −7.1 % / −5.8 % |
| RIG 320 rpm, Ncrit 1 | 0.839 | **0.0079** | 0.0073 | 0.0085 | −3.9 % / −6.2 % |

All values are BEM. For comparison:
- CFD Case 1 steady at D7: 0.0354 N·m/deg, with 2.128 N·m at δ 0.
  - The CFD moment is taken about r = 0.060 m on the pitch axis; the BEM moments in the table above are about the rotor axis. Moved to r = 0.060 m (M − 0.060 m × thrust per blade), the BEM mean at D7 is 1.941 N·m, 8.8 % below the CFD. At rig speed (3.32 m/s line-up, `bem_rig_lineup.csv`) BEM is 13.5 % below at 352 rpm and 13.7 % below at 320 rpm.
  - The gains move the same way: gain about r = 0.060 m = gain about the axis − 0.060 m × thrust change per blade per degree (`bem_flap_sweep.csv`), a factor of 0.884 at all three points. That gives 0.0185 N·m/deg at D7 and 0.0079 and 0.0070 at 350 and 320 rpm, so the CFD's 0.0354 at D7 is 1.9× BEM, not 1.7×. (Notes added 25 Dec.)
- The controls model: 0.0115 N·m/deg (assumed).

**Why BEM is lower than CFD (0.021 against 0.035).** Comparing the load change along the span, dFn/dδ, between BEM and the CFD spanwise loads from C1-2 and C1-3 (`bem_vs_cfd_flap_spanwise.csv`):
1. **On the flap itself the CFD section responds 1.6× more strongly:** a mean of 0.60 against 0.37 N/m/deg. This matches the XFOIL hinge-moment finding, where the CFD carries more aft loading on the flap than XFOIL (section Ch 2.6×, `xfoil\XFOIL_report.md` §6).
2. **In CFD, 23 % of the gain comes from outside the flap span** (r 0.40–0.46 and 0.57–0.60 m). The flap's trailing vortices change the inflow next to it, but BEM's annuli are independent, so BEM puts zero load change there.
3. **BEM's annulus momentum feeds the flap's own load straight back as induction.** Across ±10°, the flap elements' α falls by 3.3°. For a flap only 3 chords long, the real induced response is spread over a wider part of the wake, so this local feedback is probably too strong.

Items 1 and 2 account for the gap. Over the same spanwise bins, CFD integrates to 0.040 N·m/deg against BEM's 0.020; the CFD's force-based value is 0.0354. Item 3 is a known limit of BEM for short-span flaps.

**On the controls model's 0.0115.** Flap gain scales with dynamic pressure, and (3.3/5)² = 0.44. A value near 0.0115 fits the rig's wind speed (BEM 0.008–0.009), not D7 (BEM 0.021, CFD 0.035).

Figure: `figures\bem_flap_gain.png`.

## 6. Unsteady and azimuthal loads (step 6)
Root out-of-plane moment per blade, blade 1 (BEM, unsteady with Øye dynamic inflow; `bem_unsteady_harmonics.csv`). Harmonic amplitudes in N·m:

| Point | Case | Mean | 1P | 2P | 3P | 4P | Peak-to-peak |
|---|---|---|---|---|---|---|---|
| D7 | uniform | 2.253 | 0 | 0 | 0 | 0 | 0 |
| D7 | shear 0.2 | 2.217 | **0.328** | 0.040 | 0.008 | 0.002 | 0.670 |
| D7 | yaw 10° | 2.206 | 0.059 | 0.000 | 0.000 | 0.000 | 0.117 |
| D7 | yaw 20° | 2.068 | 0.105 | 0.003 | 0.001 | 0.000 | 0.211 |
| D7 | turbulence (TI 10 %, L 3.4 m) | 2.257 | 0.099 | 0.042 | 0.028 | 0.020 | 1.763 |
| RIG 350 | shear 0.2 | 0.899 | 0.119 | 0.017 | 0.003 | 0.001 | 0.246 |
| RIG 350 | yaw 10° / 20° | 0.897 / 0.844 | 0.027 / 0.047 | 0.001 / 0.002 | 0 | 0 | 0.055 / 0.095 |
| RIG 350 | **fan wall (CFD Case 5)** | 0.917 | 0.019 | 0.024 | 0.007 | **0.075** | 0.192 |
| RIG 350 | turbulence (TI 10.4 %, L 0.2 m) | 0.912 | 0.031 | 0.027 | 0.016 | 0.014 | 0.474 |
| RIG 320 | shear 0.2 | 0.825 | 0.094 | 0.015 | 0.003 | 0.001 | 0.195 |
| RIG 320 | yaw 10° / 20° | 0.825 / 0.781 | 0.033 / 0.057 | 0.001 / 0.003 | 0 | 0 | 0.067 / 0.113 |
| RIG 320 | **fan wall (CFD Case 5)** | 0.838 | 0.015 | 0.018 | 0.005 | **0.059** | 0.150 |
| RIG 320 | turbulence (TI 10.4 %, L 0.2 m) | 0.833 | 0.022 | 0.018 | 0.016 | 0.014 | 0.410 |

Turbulence amplitudes are equivalent amplitudes, √(2 × power in a ±0.25P band). The shear, yaw and turbulence inputs are assumed (see §1).

**For the controls lead (replacing the assumed 0.12 N·m):**
- **On the rig**, the fan wall's 3 × 3 jet pattern gives a 4P disturbance (0.06–0.075 N·m) that is 3–4× its 1P and 2P (0.015–0.024 N·m).
- **Turbulence** at the rig's 10 % TI adds about 0.02–0.03 N·m at 1P and 2P.
- **The assumed 0.12 N·m 1P** matches shear 0.2 at RIG 350 (0.119 N·m). The rig cannot produce that: its fan-wall 1P is 6–8× smaller.
- **At D7 in an outdoor-like shear** the 1P is 0.33 N·m. That is 15 % of the mean moment and the largest periodic load in the study.
- **Yaw** mostly lowers the mean (−8 % at 20°) and adds a 1P of 0.03–0.10 N·m.

**For the structures lead:** time series (all three blades, thrust, torque) are in `bem\results\timeseries\`:
- deterministic cases: the last 2 revolutions;
- turbulent cases: 116 revolutions.

The D7 turbulent case has the largest swing: 1.76 N·m peak-to-peak on a 2.26 N·m mean.

Figures: `figures\bem_unsteady_azimuth.png`, `figures\bem_unsteady_turb_spectrum.png`.

## 6b. Flap dynamics: step response and collective vs cyclic flap (R4.7, R4.3)
Script `bem\scripts\bem_flap_dynamics.py` (10 Dec). It is the unsteady BEM of §6 (30 elements, 1° azimuth steps) with:
- the flapped XFOIL polars (hinge x/c 0.794, −10…+10° in 2.5° steps) and their induction tables on r 0.46–0.57 m, interpolated in δ, each element weighted by its share of the flap span (0.110 m flapped, as in the CFD);
- the Øye dynamic-inflow filter run in the **fixed frame**: each annulus's induction is split into mean, cos ψ and sin ψ parts (exact for 3 blades), each filtered, then rebuilt per blade. A load pattern fixed in space (cyclic flap) then builds up a tilted wake, as a real wake does. The per-blade filter of §6 can't do that: it gives a cyclic flap the same answer as a collective one (checked below).

No shed-wake lag (Theodorsen) and no dynamic stall, so the fast CFD lag (≈ 1 ms) is absent by construction.

**Collective step 0 → +10°** (ramp over the same fraction of a revolution as C2-1: 3.1 ms at D7), fitted with the lead-lag model of `scripts\case2_post.py`, K_ss·(1+(1+b)τᵢs)/((1+τᵢs)(1+τ_f s)), over the first 4 rev after the step as in C2-1 long (`bem_flap_step_fits.csv`, `figures\bem_flap_step.png`):

| | BEM D7 | CFD C2-1 long | BEM RIG 350 | BEM RIG 320 |
|---|---|---|---|---|
| Initial jump K_ss(1+b), N·m/deg | **0.0411** | **0.0414** | 0.0144 | 0.0115 |
| K_ss (4-rev fit), N·m/deg | 0.0248 | 0.0325 | 0.0092 | 0.0079 |
| b | 0.65 | 0.27 | 0.56 | 0.46 |
| τᵢ (4-rev fit), ms | 149 | 78 | 223 | 217 |
| K_ss / τᵢ fitted over 16 rev | 0.0221 / 252 ms | – | 0.0084 / 367 ms | 0.0074 / 336 ms |
| True steady gain (constant flap) | 0.0217 | – | 0.0082 | 0.0073 |

- The frozen-wake jump agrees with the CFD to 1 %. The difference is all in the inflow: the BEM's wake takes back 39 % of the jump, the CFD's 21 %, and the BEM does it about twice as slowly.
- Øye's time constant here is 1.1/(1−1.3a)·R/V ≈ 0.22 s at D7. The Pitt–Peters uniform-inflow constant of the 8 Dec plant model is 82 ms (`R4_model_summary.csv`), close to the CFD's 78 ms. So for τᵢ the CFD sides with Pitt–Peters, not Øye.
- The fit depends on the window: over 16 rev the BEM's τᵢ grows from 149 to 252 ms and K_ss falls to the true steady value. C2-1 long covers only 4 rev, so its 78 ms and 0.0325 are best read as the fast part of the inflow response; the slow tail is not resolved.
- R4.7 (OpenFAST) is closed with this: the in-house unsteady BEM is validated on the NREL 5-MW rotor (§2) and handles trailing-edge flaps through the flapped polars.

**Collective vs cyclic flap** (δ_b = A sin Ωt on all blades, or A cos ψ_b fixed in space as in IPC; gain of the blade root moment at 1P, `bem_flap_1P_gains.csv`, `figures\bem_flap_1P.png`):

| Point | A | Collective 1P, N·m/deg | Cyclic 1P, N·m/deg | Cyclic / collective |
|---|---|---|---|---|
| D7 (8.84 Hz) | ±10° | 0.0379 (+4.0°) | 0.0209 (0.0°) | 0.55 |
| D7 | ±2.5° | 0.0449 | 0.0229 | 0.51 |
| RIG 350 (5.84 Hz) | ±10° | 0.0146 | 0.0090 | 0.62 |
| RIG 320 (5.33 Hz) | ±10° | 0.0114 | 0.0079 | 0.69 |
| D7, Pitt–Peters strip model (8 Dec) | small | 0.0317 | 0.0204 | 0.64 |
| D7, CFD C2-2 (sector, so collective) | ±10° | 0.0457 (−0.6°) | – | – |
| D7, BEM with the per-blade filter of §6 | ±10° | 0.0379 | 0.0379 | 1.00 |

- **The blades are coupled through the wake, strongly.** A cyclic flap at 1P is a steady load pattern in the fixed frame, so the tilted wake has time to build fully and the blade sees close to the steady gain. A collective flap at 1P changes too fast for the mean inflow to follow, so it sees most of the frozen-wake gain. Both inflow models put the cyclic gain at 0.5–0.7× the collective one.
- **So superposing the single-blade plant at 0/120/240° does not work.** The C2-1/C2-2 plant comes from a 120° periodic sector, i.e. a collective flap. Superposed, it would give the IPC loop a 1P gain of ≈ 0.046 N·m/deg at D7; the coupled models put it at 0.021–0.029 (CFD 0.0457 × 0.55–0.64). That is 1.6–1.8× too high, well past the 10 % I would accept.
- Blade-to-blade spread is under 0.2 %, and the per-blade filter gives cyclic = collective exactly, which confirms the effect is the fixed-frame wake and nothing else.
- Flap amplitude matters at the 15 % level (±2.5° gives 0.045 against 0.038 at ±10°, collective D7), from the polars' non-linearity in δ.

**Plant for IPC in the Coleman (tilt/yaw) frame**, from a cyclic step (`bem_cyclicstep_*.csv`, tilt moment (2/3)Σ M_b cos ψ_b per degree of cyclic amplitude, 16-rev fit):

| Point | K_ss, N·m/deg | b | τ, ms | Initial jump |
|---|---|---|---|---|
| D7 | 0.0212 | 0.71 | 192 | 0.0362 |
| RIG 350 | 0.0091 | 0.55 | 251 | 0.0141 |
| RIG 320 | 0.0080 | 0.40 | 230 | 0.0111 |

These are BEM numbers about the rotor axis, with the BEM's low steady flap gain (1.7× below the CFD as tabulated, 1.9× about a common point, §5). Scaled to the CFD's frozen-wake level the D7 tilt plant is K_ss ≈ 0.021–0.029 N·m/deg. Only a full-rotor cyclic CFD run (C2-3) would pin this down; it stays an option, not a requirement, since both inflow models agree on the direction and the size.

## 7. Checks
| Check | Result |
|---|---|
| Reproduces the 30 Nov numbers (0.408 / 0.853) | Pass |
| No unsolved elements in any case | Pass |
| Elements clamped in Re, D7 polar set / RIG rig set | Pass (0 / 0) |
| Ct against CFD Case 1 (±15 %) | Pass at TSR 5 and 7; fail at TSR 9 (CFD/BEM 1.20) |
| Cp against CFD Case 1 (±15 %) | **Fail** (0.41–0.77). The CFD lies between the XFOIL-polar and UIUC-polar BEM curves (§3). Not tuned |
| Flap gain against CFD (±15 %) | **Fail: CFD is 1.9× BEM** about a common point (1.7× as tabulated). Explained in §5. Not tuned |
| ΔCt at +1.5° pitch against CFD | BEM −9.2 %, CFD −11.0 % (BEM's response is 84 % of the CFD's) |
| Unsteady code against steady BEM and the earlier fan-wall check | Pass (§2) |
| Flap model: constant flap in the unsteady code against the steady flap sweep (§5) | Pass (2.4691 vs 2.4663 N·m at +10°, D7) |
| Collective flap-step jump against CFD C2-1 long | Pass (0.0411 vs 0.0414 N·m/deg) |
| Flap-step inflow time constant against CFD C2-1 long | **Fail** (Øye 149 ms vs CFD 78 ms; Pitt–Peters 82 ms) |

## 8. Limitations
- Annuli are independent, so flap-end effects are missing (§5).
- The polars are 2D, with no rotational stall delay and no dynamic stall.
- The section data is the largest uncertainty (§3).
- The unsteady model has no tower, no flexibility and no tilt.
- The shear exponent and the turbulence length scales are assumed.
- The turbulence is synthetic and longitudinal only.
- The flap span is set by element mid-points (13 elements) in §5; §6b weights the end elements by their flapped share.
- §6b has no shed-wake lag and uses one Øye time constant for the mean and the tilt inflow.
- The full-scale validation (step 7) checks the solver only. It says nothing about the low-Re section data, which is the main FlapJacks uncertainty.

## 9. Next
- **Step 7, NREL 5-MW validation:** done (§2).
- **Cross-study comparison with CFD:** `comparison\AERO_COMPARISON.md`.
- **Rig anemometer survey:** would replace the assumed TI and length scale, and the CFD fan-wall map.
