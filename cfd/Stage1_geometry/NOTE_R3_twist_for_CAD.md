# Note for the CAD lead: R3 blade twist runs the wrong way relative to the airfoil

From the CFD work (Badr's aero task), 4 Dec 2026. Source: `Single_blade_D131_drive_R3.step`, sectioned every 10 mm perpendicular to the pitch axis (scripts `stage1_sc_export.py` and `stage1_measure_r3.py`).

**What matches:**
- Chord agrees with `FlapJacks_blade_stations_from_qpr.csv` to within 0.015 mm at r = 150, 300, 450 and 550 mm.
- The size of the twist agrees to within 0.08°.
- The SD7062 shape fits exactly.
- Pitch axis at x/c = 0.303, precone 2.50°.

**What doesn't:** in every section the convex suction side of the SD7062 faces +Z, but the leading edge sits on the +Z side of the trailing edge (LE "up", toward the suction side). For a wind turbine the leading edge has to be on the upwind side, which is the side opposite the suction side. The BEM convention (α = φ − θ) assumes this.
- As modelled, R3 is the design blade with its twist applied with the opposite sign.
- Equivalently, it is the design blade with the airfoil mirrored top-to-bottom.
- At r = 300 mm and the design point, the sections would see about 18° angle of attack instead of about 4°.

**What's needed before printing:** mirror the twist (rotate each section the other way about the pitch axis, by 2θ), or flip the airfoil camber, so that the LE sits on the upwind side. The figure `figures\S1_overlay_r300.png` shows the as-built section.

**Effect on the CFD:** Badr decided to run the CFD on the corrected (turbine-correct) blade. It keeps R3's planform, pitch axis, precone, hinge axis and flap ends. The surface-pressure export for the structures lead (Case 3) therefore fits the corrected blade, not the current R3 shell.

**Flap sign:** CAD positive flap moves the TE toward local −Z. On the corrected blade the pressure side faces −Z, so **CAD +δ = aero +δ (adds lift)**. This is still to be confirmed with the Case 1 flap runs.
