# Controls: flap controller, SIL and rotor modal check

**Owner: Simon Song**, controls lead. The controller, the software-in-the-loop (SIL) results and the Case 4 modal analysis in this section are his.<br>
*MATLAB / Simulink R2025b, C++ (controller as an S-function), ANSYS Mechanical (modal).*

> **Status (11 Dec 2026): in progress.** The single-blade 1P flap controller is complete in SIL for Phase 1, including a gain-robustness sweep (10 Dec). Individual pitch control, firmware on the Teensy and hardware tests are spring work. The controller code itself will be published once it is ported to hardware.

## The controller

- A single-blade 1P flap controller written in portable C++ (`FlapController.h`) and wrapped as a Simulink S-function, so the same code runs in SIL and on the Teensy 4.1.
- Every 5 ms (200 Hz) it projects the root moment, minus a neutral moment, onto the sine and cosine of rotor azimuth, low-passes with τ = 0.35 s, rebuilds the 1P estimate and commands flap = −P × estimate, clipped to ±5°.
- The flap plant comes from the CFD (see [Aerodynamics](../aero/)): steady, step lead-lag and 1P-matched fits. The SIL actuator model (5 ms delay, 10 ms time constant, 360 °/s rate limit) is assumed until the servo is bench-tested.

## SIL at the design point (530.5 rpm)

Synthetic disturbance 0.120 N·m at 1P. Proportional gain P = 30 °/N·m unless noted ([`sil/SIL_comparison.csv`](sil/SIL_comparison.csv)).

| Plant | 1P reduction | RMS reduction |
|---|---:|---:|
| Legacy assumed gain (0.0115 N·m/deg) | 16.9 % | 16.1 % |
| Case 1 steady CFD gain | 42.1 % | 39.6 % |
| Case 2 step lead-lag | 45.3 % | 42.5 % |
| Case 2 matched at 1P | 48.4 % | 45.3 % |
| Case 2 matched at 1P, P = 47.1 (briefly hits the ±5° limit) | 61.1 % | 56.1 % |

The CFD flap gain is about 3× the value the controller was first tuned on ([`sil/Case1_steady_gain_flag.json`](sil/Case1_steady_gain_flag.json)), so the loop has more authority than first assumed.

## SIL at rig speed (318 and 320 rpm)

The fan-wall rig delivers about 3.3 m/s, so tests run at 318–320 rpm (1P = 5.30–5.33 Hz). Same synthetic 0.120 N·m 1P and 0.024 N·m 2P disturbance; control starts at 2 s; metrics over 35 revolutions ([`sil/Low_Speed_SIL_Comparison.csv`](sil/Low_Speed_SIL_Comparison.csv)).

| rpm | Plant | P (°/N·m) | 1P reduction | RMS reduction | Peak flap |
|---:|---|---:|---:|---:|---:|
| 320 | Step lead-lag | 11.85 | 28.6 % | 27.1 % | 1.28° |
| 320 | Step lead-lag | 30 | 51.5 % | 47.8 % | 3.15° |
| 320 | 1P-matched lead-lag | 11.85 | 31.2 % | 29.5 % | 1.28° |
| 320 | 1P-matched lead-lag | 30 | 54.6 % | 50.4 % | 3.13° |
| 320 | Step lead-lag, gain scaled by (rpm/530.5)² | 11.85 | 12.4 % | 11.8 % | 1.33° |
| 320 | Step lead-lag, gain scaled by (rpm/530.5)² | 30 | 26.9 % | 25.5 % | 3.25° |

318 rpm gives the same results to within 0.5 points. No run hit the ±5° command limit.

<table>
<tr>
<td width="50%" valign="top"><img src="sil/Low_Speed_SIL_Comparison.png" alt="Low-speed SIL comparison"><br><sub>1P root-moment reduction at 318 and 320 rpm for three plant models and two gains.</sub></td>
<td width="50%" valign="top"><img src="sil/root_moment_on_off.png" alt="Root moment with control on and off"><br><sub>Root moment with the flap controller off and on.</sub></td>
</tr>
</table>

## Gain robustness (10 Dec)

Because the real rig flap gain is uncertain (0.008–0.046 N·m/deg depending on the source), the controller was swept over the plausible range:

- 296 Simulink cases at 318, 320 and 352 rpm over flap gains 0.020–0.046 N·m/deg: all stable (largest closed-loop pole magnitude 0.985), none hit the angle or rate limits, and an independent C++ replay matches.
- At 320 rpm with the BEM rig gains, the 1P cut is 9.8 % (P = 11.85) and 22.0 % (P = 30) for collective flap, and 6.7 % and 15.6 % for cyclic flap.
- Under realistic rig loads (1P disturbance 0.015–0.030 N·m) the flap moves less than 1°.
- **Rig-speed CFD gain (11 Dec, [Aerodynamics](../aero/cfd/Case1_rig/Case1_rig_report.md)):** 0.0126 N·m/deg at 320 rpm and 0.0151 at 352 rpm. That is 1.6× the BEM rig gain used in the SIL above (0.0079 at 320 rpm; that BEM value is about the rotor axis, and about the CFD's reference point, r = 0.060 m, it is 0.0070, so like for like the CFD is 1.8× BEM) but below the 0.020–0.046 range swept for stability, so a SIL re-run at 0.0126 is the next step.
- **Open:** the remaining ripple at the rig is mostly 4P from the 3 × 3 fan wall, which a 1P controller does not target, so the ≥ 10 % RMS target is not yet shown at rig speed. Adding 2P/4P harmonics is a spring task.

## Case 4: rotor modes and the test-speed band

A modal analysis of the R3 rotor gives the flapwise (1F), edgewise (1E), second flapwise (2F) and torsion mode families; the Campbell diagram sets which rotor speeds are safe to test ([`case4-modal/Case4_separation_by_rpm.csv`](case4-modal/Case4_separation_by_rpm.csv)).

| rpm | 2P to 1F separation | 6P to 1E separation |
|---:|---:|---:|
| 320 | 10.2 % | 18.4 % |
| 350 | 3.9 % | 8.4 % |
| 370 | 0.3 % | 2.7 % |

2P crosses the first flapwise mode at 372–382 rpm and 6P crosses the first edgewise mode at 380–383 rpm, so the rig runs at 318–320 rpm unless the structure is cleared for higher speeds.

![Campbell diagram](case4-modal/Case4_Campbell_test_band_318-371rpm.png)
<sub>R3 Campbell diagram with the 318–371 rpm test band, the best fan-wall speed (352 rpm) and the design point (530.5 rpm).</sub>

## Next (spring 2027)

1. Port `FlapController` unchanged to the Teensy 4.1 and close the loop on the bench.
2. Re-run the SIL with the measured servo response and the flap gain from the rig flap-step test.
3. Add 2P/4P harmonic control and individual pitch control (IPC).
