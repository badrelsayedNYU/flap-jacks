r"""Case 2: write the flap-motion profile (Fluent transient profile for rigid-body motion of the flap zone).

Flap rotates about the R3 hinge axis (post_case1.HINGE_PT / HINGE_DIR). Aero sign: +delta = TE toward the pressure
side (-Z, upwind) = positive rotation about +HINGE_DIR (checked in the smoke test from the flap node positions).
Motions:
  ramp : 0 -> +10 deg over 5 time steps, then hold (C2-1)
  sine : +-10 deg sinusoid at f Hz (C2-2, if run), delta = A sin(2 pi f t)
  smoke: 0 -> +10 deg over 10 steps, back to 0 over 10 steps (20-step smoke test, flap angles 0/+5/+10)
Usage: python scripts\case2_profile.py --motion ramp --dt 6.2832e-4 --out case2\profiles\flap_ramp.prof
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import post_case1 as pc  # noqa: E402

HD = pc.HINGE_DIR / np.linalg.norm(pc.HINGE_DIR)


def rate_points(motion, dt, amp_deg=10.0, nsteps=5, f_hz=8.84, t_end=1.0, t0=0.0):
    """(t, ddelta/dt [deg/s]) breakpoints; piecewise constant within each step (step k: [k dt, (k+1) dt]).
    t0: hold at 0 deg until t0 (ramp only; the hold steps are the consistency check at delta 0)."""
    if motion == "ramp":
        w = amp_deg / (nsteps * dt)
        pts = ([(0.0, 0.0), (t0 - 1e-9, 0.0)] if t0 > 0 else []) + \
            [(t0, w), (t0 + nsteps * dt - 1e-9, w), (t0 + nsteps * dt, 0.0), (t_end, 0.0)]
        return pts, lambda t: amp_deg * np.clip((t - t0) / (nsteps * dt), 0, 1)
    if motion == "smoke":
        w = amp_deg / (10 * dt)
        return [(0.0, w), (10 * dt - 1e-9, w), (10 * dt, -w), (20 * dt - 1e-9, -w), (20 * dt, 0.0), (t_end, 0.0)], \
            lambda t: amp_deg * np.where(t <= 10 * dt, t / (10 * dt), np.clip(2 - t / (10 * dt), 0, 1))
    if motion == "sine":
        t = np.arange(0, t_end + dt, dt / 4)
        return list(zip(t, amp_deg * 2 * np.pi * f_hz * np.cos(2 * np.pi * f_hz * t))), lambda tt: amp_deg * np.sin(2 * np.pi * f_hz * tt)
    raise ValueError(motion)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--motion", default="ramp"); ap.add_argument("--dt", type=float, required=True)
    ap.add_argument("--amp", type=float, default=10.0); ap.add_argument("--f", type=float, default=8.84)
    ap.add_argument("--t-end", type=float, default=1.0); ap.add_argument("--name", default="flapmotion")
    ap.add_argument("--hold-steps", type=int, default=0, help="ramp: steps at 0 deg before the ramp starts")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pts, delta = rate_points(a.motion, a.dt, a.amp, f_hz=a.f, t_end=a.t_end, t0=a.hold_steps * a.dt)
    t = np.array([p[0] for p in pts]); w = np.radians(np.array([p[1] for p in pts]))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w") as f:
        f.write("((%s transient %d 0)\n" % (a.name, len(t)))
        for nm, vals in (("time", t), ("v_x", 0 * t), ("v_y", 0 * t), ("v_z", 0 * t),
                         ("omega_x", w * HD[0]), ("omega_y", w * HD[1]), ("omega_z", w * HD[2])):
            f.write("(%s\n%s)\n" % (nm, "\n".join("%.10e" % v for v in vals)))
        f.write(")\n")
    meta = dict(motion=a.motion, dt=a.dt, amp_deg=a.amp, f_hz=a.f, hold_steps=a.hold_steps, hinge_point_m=pc.HINGE_PT.tolist(),
                hinge_dir=HD.tolist(), name=a.name, n_points=len(t))
    json.dump(meta, open(os.path.splitext(a.out)[0] + "_meta.json", "w"), indent=1)
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
