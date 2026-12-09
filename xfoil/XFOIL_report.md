# FlapJacks XFOIL study: SD7062 polars, flap authority and hinge moment

**What was run:**
- XFOIL 6.99 (MIT) on the SD7062 section (`inputs\sd7062.dat`), driven by keystroke scripts with graphics off.
- 6 clean polars for BEM (Re 30k–85k, Ncrit 5).
- 5 clean polars at rig conditions (Re 20k–50k, Ncrit 1).
- 88 flapped polars (flap −10° to +10° in 2.5° steps, hinge x/c 0.794).
- A laminar-bubble check and a hinge-moment comparison with CFD.
- A validation against the UIUC wind-tunnel SD7062 data.

All numbers are 2D and steady, at Mach 0, with no hinge gap and no rotation. Every number is labelled XFOIL, CFD, BEM, hand calc or assumed. Commands and checks are in `RUN_LOG.md`.

**Overall conclusions:**
- **Validation against UIUC wind-tunnel data (XFOIL vs UIUC Vol. 3).**
  - At Re 100k, XFOIL matches the measured lift: ΔCl ±0.06 before stall. It predicts 5–25 % less drag (Ncrit 9) or 15–40 % less (Ncrit 5).
  - **At Re 60k it does not match.** In the tunnel the section reaches only Cl 0.53 at 4°, with Cd 0.058. XFOIL predicts 0.76–0.81 and 0.024–0.036. That is a Cl error of +0.23 to +0.28, and XFOIL's drag is 40–63 % of the measured value.
  - The rotor sections run at Re 35k–71k, right in that range. With the tunnel polars, BEM gives Cp 0.151 at D7, against 0.391 with XFOIL (`bem\BEM_report.md` §3).
- **Polar set (XFOIL).** Re 30k–85k at Ncrit 5 reproduces the 30 Nov 50k and 70k polars exactly. Cl at 4° rises from 0.654 (30k) to 0.843 (85k), and the best L/D from 15.0 to 47.8. Below about 40k the section loses performance quickly.
- **Rig conditions (XFOIL).** At about 2 % turbulence (Ncrit 1), the SD7062 has **no laminar separation bubble** at Re 30k–50k and α 2–6°. Transition comes first, at x/c 0.29–0.45. At Ncrit 5 there is a bubble from x/c 0.24–0.39 to 0.50–0.84. At Re 50k and α 4°, Cl drops 6 % (0.749 vs 0.797) and Cd drops 9 % (0.0249 vs 0.0273).
- **Flap authority (XFOIL).** At α 4°, dCl/dδ is 0.035–0.038 per degree at Re 50k–85k (±10° fit). It is 0.025 per degree at Re 30k (Ncrit 5) and 0.022 at Re 20k (Ncrit 1). The TE-up side is weaker than the TE-down side at every Re with Ncrit 5.
- **Hinge moment.** XFOIL with BEM dynamic pressure gives 0.18 N·mm at δ 0 and 0.42 N·mm at +10° (hand calc on XFOIL). CFD gives 0.48 and 1.10 N·mm. **CFD is 2.7× XFOIL.** The same factor (2.6) appears in the section Cp at r 0.516 m, so the gap is in the predicted aft loading on the flap, not in the conversion to N·mm.

## 1. Setup
- **Airfoil:** `inputs\sd7062.dat`, repanelled with `PANE` (160 nodes).
- **Solver settings:** viscous, Mach 0, `ITER 200` for the polar sets (300 for single points).
- **Alpha sweep:** 0 → 16° and then 0 → −10°, in 0.25° steps, restarting the boundary layer (`INIT`) between the two halves. This is the same command file as the 30 Nov polars.
- **Flap:** `GDES FLAP` at x/c 0.794, mid-thickness (y/c 0.0211). This is the R3 hinge-pin position that the CFD used. Since 9 Dec the briefs also use 0.794 and a flap over 73–91 % span (r 0.46–0.57 m); before that they said 0.80 and 70–90 %. Positive δ moves the trailing edge down (pressure side) and adds lift.
- **Ncrit:**
  - 5 for the BEM set, the same as on 30 Nov.
  - 1 for the rig set. The fan wall gives about 1.8–2 % turbulence relative to the blade (CFD Case 5), and Mack's relation turns that into Ncrit 0.9–1.2.

| Script | What it does |
|---|---|
| `xfoil\scripts\xfoil_polar_set.py` | Step 1: clean polars, Re 30k–85k, Ncrit 5 |
| `xfoil\scripts\xfoil_rig_polars.py` | Step 2: rig polars at Ncrit 1, plus the bubble check |
| `xfoil\scripts\xfoil_flapped_set.py` | Step 3: flapped polars over both Re sets |
| `xfoil\scripts\xfoil_hinge_moment.py` | Step 4: hinge moment and the CFD comparison |
| `xfoil\scripts\xfoil_validation_uiuc.py` | Step 6: comparison with the UIUC wind-tunnel data |

Polars are in `xfoil\2 - XFOIL polars\` (flapped ones in `flapped\`), in XFOIL PACC format. The command file sits next to each polar.

## 2. Validation
- **Repeatability:** the 50k and 70k files from step 1 match the 30 Nov polars to 0.0 in Cl and Cd at every alpha.
- **Wind-tunnel data (step 6).**
  - Source: UIUC Low-Speed Airfoil Tests, Vol. 3 (Selig et al., 1996), model SD7062 "B", clean. I downloaded it on 9 Dec with Badr's approval into `xfoil\data\raw\uiuc_lsat_vol3\`, unchanged.
  - Lift is from the balance and drag from the wake rake (mean of four spanwise stations).
  - Nearest Reynolds numbers to the rotor: 60k and 100k.
  - XFOIL was run at the tunnel Re with Ncrit 9 (a low-turbulence tunnel) and with Ncrit 5 (the BEM set).
  - Files: `validation_uiuc.csv` and `figures\validation_uiuc.png`.

  Mean over α −3° to 8° (XFOIL against UIUC):

  | Re | Ncrit | ΔCl, mean (range) | Cd XFOIL/UIUC, mean (range) |
  |---|---|---|---|
  | 60k | 9 | +0.16 (−0.02 to +0.37) | 0.78 (0.48–1.04) |
  | 60k | 5 | +0.25 (+0.11 to +0.46) | 0.51 (0.30–0.72) |
  | 100k | 9 | +0.01 (−0.05 to +0.06) | 0.83 (0.74–0.95) |
  | 100k | 5 | −0.01 (−0.04 to +0.02) | 0.71 (0.62–0.84) |

  **Reading the table:**
  - At 100k the measured lift curve is matched, and XFOIL's drag is low by the 15–25 % typical of XFOIL at these Reynolds numbers.
  - At 60k the measured lift curve flattens above α ≈ 2° (Cl 0.46 → 0.67 over 2.4° → 8.5°) and the drag climbs from 0.03 to 0.12. That is the behaviour of a laminar separation that does not reattach as a short bubble. XFOIL keeps a short bubble and attached flow up to about 7°.
  - **For the rotor (Re 35k–71k at D7) the XFOIL polars are therefore optimistic. How optimistic depends on the blade's surface and the free-stream turbulence.** The rig's 2 % turbulence (Ncrit 1, §4) favours the attached state, and the tunnel model ran in very low turbulence.
  - The tunnel model is an as-built one. Its measured shape deviations are not modelled here.

## 3. Polar set (Ncrit 5, BEM)
| Re | converged / 105 | Cl at 4° | Cd at 4° | best L/D | Cl max |
|---|---|---|---|---|---|
| 30k | 102 | 0.654 | 0.0458 | 15.0 | 0.952 |
| 40k | 98 | 0.750 | 0.0337 | 24.8 | 1.086 |
| 50k | 100 | 0.797 | 0.0273 | 32.1 | 1.275 |
| 60k | 98 | 0.820 | 0.0237 | 37.8 | 1.343 |
| 70k | 104 | 0.833 | 0.0213 | 42.4 | 1.396 |
| 85k | 104 | 0.843 | 0.0190 | 47.8 | 1.429 |

All values are XFOIL. Beyond stall, Cl oscillates from point to point at Re ≤ 50k: XFOIL's laminar-bubble solution switches between states there. BEM does not use those points at the design condition. Figure: `xfoil\results\figures\polar_set_ncrit5.png`.

## 4. Rig conditions (Ncrit 1)
| Re | Cl at 4° | Cd at 4° | best L/D | Cl max |
|---|---|---|---|---|
| 20k | 0.584 | 0.0429 | 13.8 | 0.946 |
| 30k | 0.675 | 0.0329 | 20.9 | 0.981 |
| 40k | 0.720 | 0.0280 | 26.5 | 1.059 |
| 46k | 0.739 | 0.0260 | 29.4 | 1.105 |
| 50k | 0.749 | 0.0249 | 31.1 | 1.129 |

All values are XFOIL. The rig blade spans Re 23k–47k at 3.3 m/s and TSR 7 (BEM). That is why the set goes below the brief's 46k–50k.

**Bubble check.** The upper surface was read from the XFOIL boundary-layer dump. Separation is the first point with Cf < 0; reattachment is where Cf returns to ≥ 0. Results are in `rig_bubble_check.csv`.

| Re | α | Ncrit 1 | Ncrit 5 | Ncrit 9 |
|---|---|---|---|---|
| 30k | 2° | none (transition 0.45) | bubble 0.37–0.84 | open from 0.30 |
| 30k | 4° | none (transition 0.38) | bubble 0.30–0.76 | not converged |
| 30k | 6° | turbulent TE separation from 0.85 | bubble 0.24–0.68 | open from 0.20 |
| 50k | 2° | none (transition 0.41) | bubble 0.39–0.68 | open from 0.32 |
| 50k | 4° | none (transition 0.35) | bubble 0.34–0.59 | open from 0.26 |
| 50k | 6° | none (transition 0.29) | bubble 0.27–0.50 | open from 0.21 |

All values are XFOIL, given as x/c. The 46k rows sit between the 30k and 50k rows.

**Rig answer, in one sentence:** at the rig's turbulence (Ncrit 1), XFOIL predicts that the SD7062 boundary layer transitions at x/c 0.29–0.45, ahead of where it would separate, so there is no laminar bubble at Re 30k–50k and α 2–6°. With it, Cl is 6 % lower and Cd 9 % lower than at Ncrit 5 (Re 50k, α 4°). The rig rotor in BEM gains Cp: 0.364 against 0.341 at TSR 7 (BEM, `bem\BEM_report.md`).

Figures: `rig_polars_ncrit1.png`, `rig_bubble_check.png`.

## 5. Flap authority
Cl at α 4° against flap angle (XFOIL; `flapped_set_summary.csv`, `figures\flapped_set_alpha4.png`):

| Re | Ncrit | dCl/dδ (±10° fit) | TE-down side (0 to +10) | TE-up side (−10 to 0) |
|---|---|---|---|---|
| 30k | 5 | 0.025 | 0.032 | 0.019 |
| 50k | 5 | 0.035 | 0.040 | 0.029 |
| 70k | 5 | 0.037 | 0.041 | 0.033 |
| 85k | 5 | 0.038 | 0.041 | 0.034 |
| 30k | 1 | 0.029 | 0.032 | 0.026 |
| 50k | 1 | 0.035 | 0.034 | 0.037 |

All values are per degree. Every flapped polar converged at 90–105 of its 105 points.

With Ncrit 5, the TE-up side is weaker: a negative flap thickens the suction-side bubble. The 30 Nov `flap_results.csv` shows the same thing at 50k and 70k. With Ncrit 1 (no bubble) the two sides are nearly equal.

## 6. Hinge moment
**Method:**
- Coefficient: Ch = M′/(q c²), taken from XFOIL `FMOM` at α 4°, Re 70k, Ncrit 5. My own integration of the surface Cp over the flap agrees within 5 %.
- Dimensional moment: M = Σ Ch · ½ρW²c² · dr over the flap span. W comes from BEM at D7 (case E, ρ 1.225). This step is a hand calc.
- Sign: + pushes the trailing edge up, which is against + flap.

| δ | Ch (XFOIL) | M, N·mm, flap r 0.46–0.57 m = 73–91 % R (hand calc) | CFD Case 1 steady, N·mm |
|---|---|---|---|
| −10° | 0.0002 | 0.015 | 0.054 |
| 0° | 0.0024 | 0.18 | 0.48 |
| +10° | 0.0058 | 0.42 | 1.10 |

**Against the CFD transient:** CFD Case 2 (ramp to +10°, aerodynamic only) gives a peak of 0.96 N·mm and an RMS of 0.85 N·mm. XFOIL's +10° value is 44 % of that peak.

**Why CFD is about 2.7× higher.** At r 0.516 m (the flap's mid-span, where BEM puts α at 4.0° and Re at 70k), I compared the CFD C1-1 surface Cp with XFOIL's on the same 8 chord bins over the flap (`hinge_section_check_r516.csv`):
- Section Ch: CFD 0.0059, XFOIL 0.0023, a ratio of 2.6.
- So the 3D-to-2D conversion is not the cause. The difference is in the flap's pressure distribution.
- XFOIL's suction side recovers to Cp +0.13 at the trailing edge.
- The CFD suction side stays at −0.03.

The CFD therefore carries more load on the flap. Two causes fit, and neither is resolved here:
- the coarse CFD mesh's thicker suction-side boundary layer, the same outboard pressure-drag issue that lowers the CFD Cp;
- XFOIL's 2D boundary layer without rotation.

For sizing the servo, the CFD values are the conservative ones.

Figure: `figures\hinge_moment.png`.

## 7. Checks
| Check | Result |
|---|---|
| Step 1 reproduces the 30 Nov 50k and 70k polars | Pass (0.0 difference) |
| Every polar has ≥ 85 % of its points converged | Pass (lowest: 90/105, Re 50k, δ −7.5°, Ncrit 5) |
| FMOM against my own Cp integration | Pass (within 5 %) |
| Hinge moment, XFOIL against CFD (±15 %) | **Fail: CFD is 2.7× XFOIL.** Traced to the section Cp (§6). Not tuned. |
| Validation against UIUC wind-tunnel data (100k: ΔCl within ±0.06) | Pass at 100k. **Fail at 60k: ΔCl +0.16 to +0.25, Cd 50–80 % of measured.** Reported, not tuned (§2) |

## 8. Limitations
- 2D and steady.
- No rotation, so no stall delay or radial flow.
- No hinge gap: the flap is a smooth deflection of the contour.
- Mach 0.
- e^N transition with one Ncrit per run. The rig's turbulence-to-Ncrit mapping (Mack) is an estimate.
- Beyond stall, the low-Re results are not reliable.

## 9. Not covered here
- **Step 5 (OMAE paper runs, forced transition):** a setup checklist only, in `xfoil\next_steps\OMAE_XFOIL_CHECKLIST.md`. The paper's author runs those cases.
