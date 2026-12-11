# Bill of materials and budget

**Owner: Tyler Morris** (BOM, budget and procurement), part of [Integration, electronics and BOM](../).

> **Status (11 Dec 2026): in progress, under team review.** Numbers may change before the final version. Allowance lines (slip ring, generator, load, e-stop) still need quotes, and the first servo samples will confirm the horn fits.

Concept-stage BOM for the Flap Jacks model turbine, Senior Design I (December 2026), structured as the FJ-0000 assembly (Rev A is the submitted revision). Prices are USD.

## Summary (FJ-0000 Rev A, 11 Dec 2026)

| | Cost ($) |
|---|---:|
| **Parts, at current vendor prices** | **1,423.20** |
| Shipping (consolidated orders) | 25.00 |
| Reserve | 40.00 |
| **Planning total** | **1,488.20** |
| Budget limit | 1,500.00 |
| Margin | 11.80 |

Estimated mass of the full build: 4,583 g.

**Changes since Draft 2 (30 Nov, $1,497.51):**
- Sensor boards moved from generic estimates to real vendor prices: AS5600 angle sensors as HiLetgo 2-packs with magnets, TCA9548A multiplexer from Adafruit ($6.95), Raspberry Pi Pico 2 ($5.75).
- Flap hinge pivot bushing decided: bronze.
- Flap pushrod (FJ-1150) now runs inside the blade: 404.9 mm rod with a 13 mm bellcrank.
- Spar lengths set by the R3 clash check (161, 205 and 190 mm), and the ball-joint packs, hinge pin set and I2C/logger boards became their own part numbers.
- The $60 rework contingency became a $40 reserve, which keeps the plan under $1,500.

Machine-readable copy of the Draft 2 line items: [`BOM.csv`](BOM.csv). The line-item table below is still Draft 2; it will be replaced with the Rev A line prices.

Assumes NYU tax-exempt purchasing (at 9 % tax the total would rise by about $127) and a borrowed 24 V bench supply.

## Mass (R3 CAD, 24 Nov 2026)

| Item | Mass (g) |
|---|---:|
| Blade module incl. pitch and flap servos (each) | 357.4 |
| Three blade modules | 1,072.2 |
| Shared hub | 161.9 |
| **Rotor total** | **1,234.1** |

Not in the rotor mass: main shaft and flange, slip ring, wiring, hub electronics, nacelle, drivetrain, tower and base.

## Line items (Draft 2, 30 Nov; being updated to Rev A)

| Line | Part no. | Item | Qty | Unit $ | Ext. $ | Basis |
|---|---|---|---:|---:|---:|---|
| ACT-01 | FJ-1140 | Hitec D131MW flap servo (retail 36131S) | 3 ea | 89.99 | 269.97 | Published price |
| ACT-02 | FJ-1160 | Hitec D145SW pitch servo (retail 36145S) | 3 ea | 75.99 | 227.97 | Published price |
| MEC-01 | FJ-1140 | D131 output horn (use horn supplied with servo) | 3 ea | 0.00 | 0.00 | Included with servo |
| MEC-02 | FJ-1161 | D145 output horn and retention (use horn supplied with servo) | 3 set | 0.00 | 0.00 | Included with servo |
| MEC-03 | FJ-1150 / FJ-1162 | M2 ball joints, DU-BRO 2133 (2-packs) | 18 ea | 2.90 | 52.20 | Published price |
| MEC-04 | FJ-1170 | 6900 deep-groove bearing 10x22x6 mm | 6 ea | 4.00 | 24.00 | Published price |
| MEC-05 | FJ-1190 / FJ-1300 | Metric fastener, washer, nut, dowel, pivot lots (M1.6-M3) | 1 lot | 30.00 | 30.00 | Allowance |
| MEC-06 | FJ-R1200 / R1220 / R1141 / R1172 | Hub plate, root carrier, pitch shaft and bracket raw stock (6061-T6, 1018) | 1 lot | 45.00 | 45.00 | Allowance |
| MEC-07 | FJ-R1110 / R1120 / R1114-R1116 | Blade shell filament, flap panel and CF spar tube stock (3 blades) | 1 lot | 55.00 | 55.00 | Allowance |
| MEC-08 | FJ-R1150 / R1162 | Pushrod tube, threaded ends, short-link stock | 1 lot | 12.00 | 12.00 | Allowance |
| MEC-09 | FJ-1130 | Flap hinge pins, bushings, collars, retainers | 1 lot | 10.00 | 10.00 | Allowance |
| MEC-10 | FJ-1230 | Hub standoffs, 54 mm (3) | 1 lot | 10.00 | 10.00 | Allowance |
| MEC-11 | FJ-1118 | Epoxy, thread locker, bonding consumables | 1 lot | 20.00 | 20.00 | Allowance |
| DRV-01 | FJ-2100 / 2200 / 2400 | Main shaft, main bearings, coupling, drive interface | 1 lot | 45.00 | 45.00 | Allowance |
| DRV-02 | FJ-3100 / 3200 / 2700 / 2710 | Tower, base, nacelle frame and tray, coupling cover material | 1 lot | 40.00 | 40.00 | Allowance |
| SYS-01 | FJ-4110 | Teensy 4.1 microcontroller | 1 ea | 31.50 | 31.50 | Published price |
| SYS-02 | FJ-4500 | Raspberry Pi Pico 2 (stationary logger/interface) | 1 ea | 5.00 | 5.00 | Published price |
| SYS-03 | FJ-4200 | Waveshare ADS1256 24-bit AD/DA board | 1 ea | 34.99 | 34.99 | Indexed listing |
| SYS-04 | FJ-1180 | Strain gauges and bonding kit, 3 blade roots | 1 lot | 40.00 | 40.00 | Allowance |
| SYS-05 | FJ-4200 | Bridge completion, reference, excitation, filters | 1 lot | 20.00 | 20.00 | Allowance |
| SYS-06 | FJ-1181 / FJ-2500 | AS5600 magnetic angle sensor boards (6 blade + 1 azimuth) | 7 ea | 2.50 | 17.50 | Estimate (generic) |
| SYS-07 | FJ-4100 | TCA9548A I2C multiplexer board | 1 ea | 2.50 | 2.50 | Estimate (generic) |
| SYS-08 | FJ-1181 / FJ-2510 | Encoder magnets and mounts | 1 lot | 10.00 | 10.00 | Allowance |
| SYS-09 | FJ-4710 / 4720 | Adafruit INA260 current/voltage boards | 2 ea | 9.95 | 19.90 | Published price |
| SYS-10 | FJ-4600 | RS485 interface pair | 1 set | 10.00 | 10.00 | Allowance |
| SYS-11 | FJ-4500 | microSD, USB lead, small accessories | 1 lot | 10.00 | 10.00 | Allowance |
| SYS-12 | FJ-2600 | Slip ring rated >= 660 rpm (power + signal) | 1 ea | 100.00 | 100.00 | Allowance |
| SYS-13 | FJ-5100 | 24 V, 120-150 W bench power supply (department, borrowed) | 1 ea | 0.00 | 0.00 | Borrowed |
| SYS-14 | FJ-5200 | Hobbywing UBEC 10 A (two independent servo banks) | 2 ea | 24.99 | 49.98 | Published price |
| SYS-15 | FJ-5200 | Logic regulation, decoupling, protection | 1 lot | 10.00 | 10.00 | Allowance |
| SYS-16 | FJ-2300 | Generator (direct-drive BLDC preferred) | 1 ea | 60.00 | 60.00 | Allowance |
| SYS-17 | FJ-2310 | Generator load, brake resistor, heatsink | 1 set | 45.00 | 45.00 | Allowance |
| SYS-18 | FJ-4400 | Independent hardware e-stop and interlock | 1 set | 50.00 | 50.00 | Allowance |
| SYS-19 | FJ-4600 / FJ-5300 | Harness, cable, connectors, fuses | 1 lot | 35.00 | 35.00 | Allowance |
| SYS-20 | FJ-1400 | Removable rotating electronics tray and enclosure | 1 ea | 20.00 | 20.00 | Allowance |

## Open assumptions

1. Tax-exempt purchasing through NYU. Confirm with the department.
2. Horns supplied with the servos fit the 10 mm (D131) and 19.1 mm (D145) arm radii. Check on the first samples.
3. Sensor-board prices are now vendor prices (Rev A); the allowance lines are still estimates.
4. Slip ring, generator, load/brake and e-stop are allowances without a qualified design. Quote them before ordering the remaining servos.
5. AS5600 accuracy is 0.4° advertised against a ±0.2° target. Calibrate against a reference.
6. The ADS1256 must sample three strain bridges at ≥ 1 kHz each. Bench-test it.
7. Test facilities, calibration instruments and computers are outside the $1,500.
