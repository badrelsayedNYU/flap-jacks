# House figure style for aero plots

Shared matplotlib style used for every aero figure in this section, and kept identical across Badr's public repos.

- **Base reference:** AIAA journal figure guidelines: lettering of at least 8 pt at the 3.25 in column width, one sans-serif font (Arial, or Liberation Sans as its metric clone), lines of at least 0.28 pt, 600 dpi for paper figures, SI units.
- **Colour:** Okabe–Ito colour-blind-safe palette for curves (blue #0072B2, vermillion #D55E00, green #009E73, purple #CC79A7, orange #E69F00, sky #56B4E9, black). Fields use perceptually uniform maps (viridis, cividis, magma; RdBu_r for signed fields). jet and rainbow maps are refused.

## Use

```python
import sys; sys.path.insert(0, r"<repo>/aero/plot_style")
import house_style as hs
hs.use("web")                      # README figures (7 in wide, 9 pt, 200 dpi)
fig, ax = plt.subplots(figsize=hs.fs(10, 6))   # keeps a legacy size, scales lettering to match
hs.save(fig, "figure.png", "web")
```

Presets: `paper` (3.25 in, 8 pt, 600 dpi, PNG + PDF, no in-figure title), `paper_double` (7 in), `web`, `slides` (16:9), `linkedin` (1080 × 1350 px) and `linkedin_sq` (1080 × 1080 px).
