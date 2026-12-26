# SD7062 and flow-separation figures

The front-page figures are in [`showcase/`](showcase/).

Figures 1 to 5 were moved from [`vortex-panel-solver`](https://github.com/badrelsayedNYU/vortex-panel-solver) (`figures/sd7062/`, `figures/flow-separation/`), where they were added on 25–30 Oct 2026.

| File | Shows |
|---|---|
| `sd7062/1_sd7062_surface_pressure.png` | Inviscid Cp on the SD7062 at α = 4° (panel method) |
| `sd7062/2_sd7062_reynolds_effect.png`, `_slide.png` | Trailing-edge separated length against Re at α = 0, 2, 4° (the `_slide` copy has larger type) |
| `sd7062/3_sd7062_flap_effect.png` | Inviscid Cp and Cl with a 20 % chord flap at 0 to ±10° |
| `flow-separation/4_reynolds_along_span.png` | Chord Re along the span, model (geometric and 1.4× chord) against NREL 5-MW full scale (last revision of the vortex-panel figure, `_v3`) |
| `flow-separation/5_separation_bubble_schematic.png` | Early schematic of the laminar separation bubble and trailing-edge separation at model Re, against full scale. Use figure 6 instead: this one puts full-scale transition in the first few percent of chord, where the panel solver gives x/c = 0.21 |
| `flow-separation/6_separation_model_vs_full_scale.png` | Separation and transition on the SD7062 at α = 4°, Re 7×10⁴ and 10⁷, computed with `vortex-panel-solver` (26 Dec 2026). Layer thickness is drawn 2×; the bubble length and the wake after separation are not computed |

**Status:** the script and input data that produced figures 1 to 5 are not in `vortex-panel-solver` or in this repo, so they cannot be regenerated from a clone yet.
