# Controls

*Led by the team's controls lead. Their controller design and software-in-the-loop (SIL) results will be added here after their review.*

## What the aero work hands to controls

The flap-to-root-moment plant the controller is tuned on comes from the aerodynamics section ([`../aero/`](../aero/)):

| Flap gain (N·m/deg) | Value | Source |
|---|---|---|
| Steady, design point (TSR 7, 530.5 rpm) | 0.0354 | CFD Case 1 |
| Steady, step-response fit | 0.0295 | CFD Case 2 |
| High frequency (≥ 1P) | 0.0407 | CFD Case 2 |
| 1P sinusoid, collective | 0.0457 at −0.6° phase | CFD Case 2 |
| 1P, cyclic | ≈ 0.55–0.69 × collective | unsteady BEM, wake coupling |
| BEM steady | 0.021 (design), 0.008–0.009 (rig speed) | BEM |

Recommended plant: a lead-lag fit with K_ss 0.0295, K_hf 0.0407, τ_f 0.4 ms and τᵢ 147 ms (crossover ≈ 1.1 Hz). The root moment reaches 90 % of a flap step in 2.8 ms, against a 113 ms revolution at the design speed. Details: [`../aero/cfd/review-2026-12-08/`](../aero/cfd/review-2026-12-08/).
