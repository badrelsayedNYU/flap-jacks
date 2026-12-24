# CAD and mechanical design

**Owner: Zezhong "John" An**, CAD and fabrication lead. All CAD in this section is his.<br>
*SolidWorks, exported to STEP. The native and STEP files are not published here; this page shows the design and its checks.*

> **Status (11 Dec 2026):** R3 is the released design used for analysis and the BOM. **In progress:** R9 (20 Dec 2026) is the newest design and is in fit review; it is shown below and has not replaced R3 for analysis. Open before printing: widen the flap-to-shell clearance to 2 mm and apply the blade-twist correction from the [aero geometry check](../aero/cfd/Stage1_geometry/NOTE_R3_twist_for_CAD.md).

The rotor went through several layout revisions before the R3 design used for analysis and the concept BOM:

| Revision | Date | What changed |
|---|---|---|
| Rev A–C | Autumn 2026 | First layouts: hub plates, blade envelopes, servo and bearing placeholders |
| Rev G | 10 Nov 2026 | Three blade roots with servo pockets and the first pushrod route; packaging and clearance problems found here |
| R3 | 24 Nov 2026 | Full three-blade rotor: root-mounted flap servo with pushrod and bellcrank, hub pitch servo per blade |
| R9 (in review) | 20 Dec 2026 | Flap driven by a shaft with two flexible couplings in place of the pushrod and bellcrank; three-piece printed spinner; removable covers over the flap drive |

<table>
<tr>
<td width="50%" valign="top"><img src="figures/RevC_rotor_concept.jpg" alt="Rev C rotor concept"><br><sub>Early rotor concept (Rev C).</sub></td>
<td width="50%" valign="top"><img src="figures/RevG_three_root_overview.png" alt="Rev G three-root overview"><br><sub>Rev G: three blade roots with servo pockets and the first pushrod layout.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="figures/R3_hub_topview_by_function.png" alt="R3 hub top view by function"><br><sub>R3 hub, top view, coloured by function.</sub></td>
<td width="50%" valign="top"><img src="figures/R3_one_blade_pitch_and_flap_drives.png" alt="One blade pitch and flap drives"><br><sub>One R3 blade: the hub pitch servo turns the whole blade; the root flap servo drives the flap through a pushrod and bellcrank, so pitching does not move the flap.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="figures/D131_three_pose_overlay.png" alt="Flap drive in three poses"><br><sub>D131MW flap drive at three flap angles.</sub></td>
<td width="50%" valign="top"><img src="figures/Hinge_R2_sections.png" alt="Flap hinge sections"><br><sub>Flap hinge sections.</sub></td>
</tr>
<tr>
<td colspan="2" valign="top"><img src="figures/Blade_root_section.png" alt="Blade root section"><br><sub>Blade root section: pitch shaft, bearings and carrier.</sub></td>
</tr>
<tr>
<td width="50%" valign="top"><img src="figures/R9_flap_drive_covers_removed.png" alt="R9 flap drive with the covers lifted"><br><sub>R9 (in review): the flap drive shaft along the blade, with the two covers lifted off.</sub></td>
<td width="50%" valign="top"><img src="figures/R9_flap_drive_couplings.png" alt="R9 flap drive couplings"><br><sub>R9 (in review): the two flexible couplings and the bearing block between them, leading to the flap.</sub></td>
</tr>
</table>

## R3 mechanical review (24 Nov 2026)

- **Mass:** rotor 1.234 kg; one blade module with both servos 357.4 g; shared hub 161.9 g. Shaft-axis inertia 0.0421 kg·m². Integrated from the reopened STEP over 443 component occurrences ([`data/Mass_properties_by_component.csv`](data/Mass_properties_by_component.csv), [`data/Mass_properties_summary.json`](data/Mass_properties_summary.json)). The printed shell and flap use an assumed effective density of 1.20 g/cm³; a 10 % change moves the rotor mass by about 20 g.
- **Flap linkage:** 404.9 mm pushrod and 32.0 mm short link between ball centres, with a 13 mm bellcrank. Across 401 poses from −20° to +20° the linkage always closes, and the minimum effective arm is 8.97 mm, so the ±10° operating range sits well inside the travel ([`data/D131_angles.csv`](data/D131_angles.csv)).
- **Interference and clearance:** at 41 whole-degree poses the only overlap is a nominal servo centre-screw interface. Minimum flap-to-shell clearance is 0.55 mm, to be widened to at least 2 mm before printing ([`data/Flap_and_horn_clearance.csv`](data/Flap_and_horn_clearance.csv)).
- **Still to verify on hardware:** servo torque and speed under load, printed and bonded joint strength, tolerances, physical balance and rotating operation.
