# Integration, electronics and BOM

**Owner: Tyler Morris**, integration, electronics and budget lead. The electronics architecture, procurement plan and bill of materials in this section are his work; the flap-servo sizing was done with Zezhong "John" An.

> **Status (11 Dec 2026): in progress.** The architecture is chosen and costed; nothing has been bought or bench-tested yet. The [BOM](bom/) is **in progress, under team review**.

## Electronics architecture (planned)

| Side | What it does | Parts |
|---|---|---|
| Rotating hub (FJ-1400 tray) | Runs the control loop and drives six servos by PWM | Teensy 4.1 (FJ-4110) |
| | Reads three root strain-gauge full bridges | ADS1256 24-bit ADC (FJ-4200) |
| | Measures 3 pitch angles, 3 flap angles and rotor azimuth | 7 × AS5600 magnetic angle sensors through a TCA9548A I²C mux; once-per-rev Hall zero |
| | Talks to the ground | RS485 through the slip ring |
| Actuators (per blade) | Flap and pitch | Hitec D131MW flap servo (10 mm arm), Hitec D145SW pitch servo (19.1 mm arm) |
| Power (FJ-5000) | 24 V bus to the hub, two independent servo banks | Borrowed 24 V bench supply → hardware e-stop and contactor → slip ring rated ≥ 660 rpm → two 10 A UBECs |
| Stationary (FJ-4000) | Logging and generator power | Raspberry Pi Pico 2 logger with microSD; two INA260 boards for generator voltage and current |
| Drivetrain | Converts and absorbs power, brakes the rotor | Direct-drive BLDC generator into a rectifier and resistor load / brake |

Sensing targets: root moment ≤ 1 % of full scale at ≥ 1 kHz per channel; azimuth ≤ 0.1°; pitch and flap angle ±0.2°; generator V/I ±2 % at ≥ 1 kHz; all channels on one timestamp. The hardware e-stop is independent of software, and reset must not restart motion.

## Flap servo sizing

- **Torque is not a concern.** The CFD hinge moment peaks at 0.96 N·mm (1.39 N·mm worst case at 600 rpm, +10° flap), about 0.5 % of the D131MW's catalog torque.
- **Speed is marginal at the design point.** ±10° at 8.84 Hz needs about 555 °/s against 545 °/s catalog (102 %). At the rig (5.3 Hz, flap commands under 1°) there is ample margin. The loaded servo will be measured on the bench before the bulk order.

## Bill of materials and budget

The concept BOM (FJ-0000 Rev A, current vendor prices) totals **$1,423.20 in parts, $1,488.20 with $25 shipping and a $40 reserve**, $11.80 under the $1,500 cap. The full build is estimated at 4,583 g. It holds only with NYU tax-exempt purchasing and a borrowed 24 V supply. Full line items, mass and assumptions: [`bom/`](bom/) (**in progress, under team review**).

## Open items

1. Quotes for the allowance lines: slip ring ($100), generator ($60), load and brake ($45), e-stop ($50).
2. Confirm the ADS1256 can sample three bridges at ≥ 1 kHz each.
3. Calibrate the AS5600 (0.4° advertised against the ±0.2° target).
4. Choose RS485 through the slip ring or a wireless hub link, and define the latency budget.

## Spring 2027 purchase plan

Settle the no-cost questions first, then buy one reusable blade module and interface trials (about $550: one D131MW, one D145SW, one Teensy, two AS5600, one UBEC). Bench-test loaded tracking at 8.8–10 Hz and sensor accuracy, then buy the other two modules.
