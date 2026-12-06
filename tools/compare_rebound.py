"""Run the same systems in IBScript and in REBOUND and compare the results.

    python tools/compare_rebound.py          # needs `pip install rebound`

Every case starts REBOUND from IBScript's own initial state (positions,
velocities and masses of snapshot 0), so any difference comes from the
integration alone. Units are AU, Julian yr and Msun in both, with IBScript's G. The table
this prints is the one in docs/PHYSICS.md, "Agreement with REBOUND".
"""
from __future__ import annotations

import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import rebound                                    # noqa: E402

import ibscript                                   # noqa: E402

from ibscript.units import G          # noqa: E402  (SI G, M_sun and Julian year: 4 pi^2 (1 - 7.5e-6))

OUTER = """system {
  body Sun { preset sun }
  body Jupiter { preset jupiter }
  body Saturn { preset saturn }
  body Uranus { preset uranus }
  body Neptune { preset neptune }
}
"""

PYTHAGOREAN = """system {
  frame origin
  body A { mass 3 Msun; at (1 AU, 3 AU, 0); velocity (0, 0, 0) }
  body B { mass 4 Msun; at (-2 AU, -1 AU, 0); velocity (0, 0, 0) }
  body C { mass 5 Msun; at (1 AU, -1 AU, 0); velocity (0, 0, 0) }
}
"""

ECCENTRIC = """system {
  body Star { mass 1 Msun }
  body P { mass 1 Mjup; orbit Star { a 1 AU; e 0.999 } }
}
"""

ENCOUNTER = """system {
  body Sun { mass 1 Msun }
  body A { mass 1 Mjup; orbit Sun { a 1 AU } }
  body B { mass 1 Mjup; orbit Sun { a 1.08 AU; anomaly 15 deg } }
}
"""

KOZAI = """system {
  body Star { mass 1 Msun }
  body Planet { mass 1e-3 Msun; orbit Star { a 2 AU; e 0.02; i 68 deg } }
  body Companion { mass 1 Msun; orbit Star { a 22 AU } }
}
"""

# name, system, duration (yr), IBScript integrator, REBOUND integrator, REBOUND dt
CASES = [
    ("Outer planets, 10 kyr", OUTER, 10000.0, "whfast step 0.5 yr", "whfast", 0.5),
    ("Outer planets, 10 kyr", OUTER, 10000.0, "ias15", "ias15", None),
    ("Kepler orbit e = 0.999, 50 orbits", ECCENTRIC, 50.0, "ias15", "ias15", None),
    ("Jupiter pair, 0.033 AU encounter", ENCOUNTER, 30.0, "ias15", "ias15", None),
    ("Kozai cycle, wide binary", KOZAI, 3000.0, "ias15", "ias15", None),
    ("Pythagorean 3-body to t = 10", PYTHAGOREAN, 10 / (2 * math.pi), "ias15", "ias15", None),
]


def energy(masses, pos, vel):
    n = len(masses)
    e = 0.0
    for i in range(n):
        e += 0.5 * masses[i] * sum(c * c for c in vel[i])
        for j in range(i):
            d = math.dist(pos[i], pos[j])
            e -= G * masses[i] * masses[j] / d
    return e


def run_ibscript(system, duration, using):
    src = system + "simulate %r yr using %s sample %r yr\n" % (duration, using, duration)
    t = time.perf_counter()
    interp = ibscript.run_source(src, quiet=True)
    wall = time.perf_counter() - t
    tr = interp.run
    return tr, wall


def run_rebound(tr, duration, integrator, dt):
    sim = rebound.Simulation()
    sim.G = G
    for m, p, v in zip(tr.masses, tr.pos[0], tr.vel[0]):
        sim.add(m=m, x=p[0], y=p[1], z=p[2], vx=v[0], vy=v[1], vz=v[2])
    sim.integrator = integrator
    if dt:
        sim.dt = dt
    if integrator == "whfast":
        sim.integrator.coordinates = "democraticheliocentric"
    e0 = sim.energy()
    t = time.perf_counter()
    sim.integrate(duration, exact_finish_time=1)
    wall = time.perf_counter() - t
    pos = [(p.x, p.y, p.z) for p in sim.particles]
    vel = [(p.vx, p.vy, p.vz) for p in sim.particles]
    return pos, vel, abs((sim.energy() - e0) / e0), wall


def main():
    rows = []
    for name, system, duration, using, rb_int, rb_dt in CASES:
        tr, w1 = run_ibscript(system, duration, using)
        pos, vel, rb_drift, w2 = run_rebound(tr, duration, rb_int, rb_dt)
        ib_pos = tr.pos[-1]
        dpos = max(math.dist(a, b) for a, b in zip(ib_pos, pos))
        scale = max(math.hypot(*p) for p in pos)
        ib_drift = tr.energy_drift()
        rows.append((name, using.split()[0], dpos, dpos / scale, ib_drift, rb_drift, w1, w2))
        print("%-36s %-7s  |dr| %.2e AU (%.1e rel)   dE/E %.1e vs %.1e   %.2fs vs %.2fs"
              % rows[-1], flush=True)
    return rows


if __name__ == "__main__":
    main()
