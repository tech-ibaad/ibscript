"""`ibs validate`: classic problems with known answers, run on this install.

Each case runs a small IBScript model and compares one number with an
analytic result or a published one. The suite takes about ten seconds with
the compiled core and is meant to be run after installing, after upgrading,
and before trusting a new machine with a long job. `docs/PHYSICS.md` lists
the same cases, and `tools/compare_rebound.py` compares against REBOUND.
"""
from __future__ import annotations

import math
import time

from . import units
from .errors import IBScriptError, PhysicsError
from .physics import kepler

G = units.G
TU = 1.0 / math.sqrt(G)          # the time unit of G = 1 problems, in years


def _run(src):
    from .interpreter import run_source
    return run_source(src, quiet=True)


def _body(name, mass, pos, vel):
    return ("  body %s { mass %r Msun; at (%r AU, %r AU, 0); "
            "velocity (%r AU/yr, %r AU/yr, 0) }\n" % ((name, mass) + tuple(pos) + tuple(vel)))


class Case:
    def __init__(self, name, reference, source, fn):
        self.name = name
        self.reference = reference
        self.source = source              # where the reference comes from
        self.fn = fn


# -- the cases ---------------------------------------------------------------

def kepler_eccentric():
    """A Kepler orbit at e = 0.999 closes on itself after every period."""
    a, e, m = 1.0, 0.999, 1e-12
    period = 2 * math.pi * math.sqrt(a ** 3 / (G * (1 + m)))
    n = 20
    tr = _run("system {\n  body Star { mass 1 Msun }\n"
              "  body P { mass %r Msun; orbit Star { a %r AU; e %r } }\n}\n"
              "simulate %r yr using ias15 sample %r yr\n"
              % (m, a, e, n * period, period)).run
    r = [tr.pos[i][1][k] - tr.pos[i][0][k] for i in (0, -1) for k in range(3)]
    miss = math.dist(r[:3], r[3:])
    return miss < 1e-8, "returns within %.1e AU, dE/E %.0e" % (miss, tr.energy_drift())


def figure_eight():
    """Chenciner & Montgomery's three-body choreography is periodic."""
    s = math.sqrt(G)                  # G = 1 velocities to AU/yr
    x, y = 0.97000436, -0.24308753
    vx, vy = -0.93240737 * s, -0.86473146 * s
    period = 6.32591 * TU
    src = ("system {\n  frame origin\n"
           + _body("A", 1.0, (x, y), (-vx / 2, -vy / 2))
           + _body("B", 1.0, (-x, -y), (-vx / 2, -vy / 2))
           + _body("C", 1.0, (0.0, 0.0), (vx, vy))
           + "}\nsimulate %r yr using ias15 sample %r yr\n" % (period, period))
    tr = _run(src).run
    miss = max(math.dist(tr.pos[0][i], tr.pos[-1][i]) for i in range(3))
    # the published period has six digits: 5e-6 of a period is ~1e-5 AU
    return miss < 1e-4, "returns within %.1e AU after one period" % miss


def pythagorean():
    """Burrau's problem: masses 3, 4, 5 at rest on a 3-4-5 triangle."""
    src = ("system {\n  frame origin\n"
           + _body("A", 3.0, (1.0, 3.0), (0.0, 0.0))
           + _body("B", 4.0, (-2.0, -1.0), (0.0, 0.0))
           + _body("C", 5.0, (1.0, -1.0), (0.0, 0.0))
           + "}\nsimulate %r yr using ias15 sample %r yr\n" % (70 * TU, 0.1 * TU))
    tr = _run(src).run
    p, v, m = tr.pos[-1], tr.vel[-1], tr.masses
    # the binary BC and whether A is bound to it
    mb = m[1] + m[2]
    cb = [(m[1] * p[1][k] + m[2] * p[2][k]) / mb for k in range(3)]
    vb = [(m[1] * v[1][k] + m[2] * v[2][k]) / mb for k in range(3)]
    rel_r = math.dist(p[0], cb)
    rel_v = math.dist(v[0], vb)
    e_a = 0.5 * rel_v ** 2 - G * (m[0] + mb) / rel_r
    rr = [p[1][k] - p[2][k] for k in range(3)]
    vv = [v[1][k] - v[2][k] for k in range(3)]
    e_bc = 0.5 * sum(c * c for c in vv) - G * mb / math.sqrt(sum(c * c for c in rr))
    ok = e_a > 0 and e_bc < 0 and tr.energy_drift() < 1e-8
    return ok, ("mass 3 %s, masses 4 + 5 %s; dE/E %.0e"
                % ("escapes" if e_a > 0 else "stays bound",
                   "bound" if e_bc < 0 else "unbound", tr.energy_drift()))


def _trojan_swing(mu, a=5.2, years=3000.0):
    w = math.sqrt(G / a ** 3)
    kick = 1.002                      # 0.2% off the exact point, to excite libration
    pts = [("Sun", 1 - mu, (-mu * a, 0.0)), ("Planet", mu, ((1 - mu) * a, 0.0)),
           ("Trojan", 1e-12, ((0.5 - mu) * a * kick, a * math.sqrt(3) / 2 * kick))]
    src = "system {\n  frame origin\n"
    for name, m, (x, y) in pts:
        src += _body(name, m, (x, y), (-w * y, w * x))
    src += "}\nsimulate %r yr using ias15 sample 1 yr\n" % years
    try:
        tr = _run(src).run
    except PhysicsError:
        return 180.0                  # it met the planet: certainly not librating
    worst = 0.0
    for s, j, x in tr.pos:
        d = (math.atan2(x[1] - s[1], x[0] - s[0])
             - math.atan2(j[1] - s[1], j[0] - s[0]))
        d = math.degrees((d + math.pi) % (2 * math.pi) - math.pi)
        worst = max(worst, abs(d - 60.0))
    return worst


def trojans():
    """L4 is stable below the Routh mass ratio 0.0385 and unstable above."""
    below, above = _trojan_swing(0.035), _trojan_swing(0.042)
    ok = below < 20.0 and above > 60.0
    return ok, "mu 0.035 swings %.0f deg; mu 0.042 swings %.0f deg" % (below, above)


def kozai():
    """Test-particle Kozai-Lidov cycle: e_max = sqrt(1 - 5/3 cos^2 i0)."""
    i0 = 65.0
    want = math.sqrt(1 - 5.0 / 3.0 * math.cos(math.radians(i0)) ** 2)
    interp = _run("system {\n  body Star { mass 1 Msun }\n"
                  "  body P { mass 1e-9 Msun; orbit Star { a 2 AU; e 0.001; i %r deg } }\n"
                  "  body C { mass 1 Msun; orbit Star { a 30 AU } }\n}\n"
                  "simulate 12000 yr step 0.01 yr using whfast sample 5 yr\n"
                  "let emax = max(series(eccentricity(P)))\n" % i0)
    got = interp.env["emax"].value
    # the quadrupole formula ignores terms of order (a/a_out) ~ 7%
    return abs(got / want - 1) < 0.01, "e_max %.4f (formula %.4f)" % (got, want)


def mercury():
    """The 1PN perihelion advance of Mercury."""
    tr = _run('system {\n  body Sun { mass 1 Msun }\n'
              '  body Mercury { mass 1.66012e-7 Msun\n'
              '    orbit Sun { a 0.38709893 AU; e 0.20563069 } }\n}\n'
              'simulate 120 yr step 2 day using whfast relativity sample 0.5 yr\n').run
    mu = G * (1.0 + 1.66012e-7)
    peri = []
    for p, v in zip(tr.pos, tr.vel):
        r = [p[1][k] - p[0][k] for k in range(3)]
        u = [v[1][k] - v[0][k] for k in range(3)]
        w = kepler.state_to_elements(mu, r, u)["peri"]
        if peri:
            w += 2 * math.pi * round((peri[-1] - w) / (2 * math.pi))
        peri.append(w)
    # least-squares slope, robust to the short-period wiggle
    t = tr.times
    mt, mw = sum(t) / len(t), sum(peri) / len(peri)
    slope = (sum((a - mt) * (b - mw) for a, b in zip(t, peri))
             / sum((a - mt) ** 2 for a in t))
    rate = math.degrees(slope) * 3600 * 100
    return abs(rate - 42.98) < 0.15, "%.2f arcsec/century" % rate


def lunar_recession():
    """Tidal recession of the Moon with Earth's k2 and Q."""
    src = ('system {\n'
           '  body Terra { mass 1 Mearth; radius 6371 km; k2 0.299; q 12\n'
           '    rotation 23.9345 hour; tilt 0 deg; inertia 0.3307 }\n'
           '  body Selene { mass 0.0123000371 Mearth\n'
           '    orbit Terra { a 384748 km; e 0.0549; i 5.145 deg } }\n}\n'
           'simulate 40 yr using bs tolerance 1e-13 sample 0.2 yr\n')
    tr = _run(src).run
    mu = G * (tr.masses[0] + tr.masses[1])
    ys = []
    for p, v in zip(tr.pos, tr.vel):
        r = [p[1][k] - p[0][k] for k in range(3)]
        u = [v[1][k] - v[0][k] for k in range(3)]
        ys.append(kepler.state_to_elements(mu, r, u)["a"])
    t = tr.times
    mt, my = sum(t) / len(t), sum(ys) / len(ys)
    slope = (sum((a - mt) * (b - my) for a, b in zip(t, ys))
             / sum((a - mt) ** 2 for a in t))
    rate = slope * units.AU_M * 100.0
    return abs(rate - 3.83) < 0.25, "%.2f cm/yr" % rate


def edelbaum():
    """A slow tangential spiral costs exactly the difference of the circular
    speeds (Edelbaum 1961), and the rocket equation books the fuel."""
    interp = _run("system {\n  body Earth { preset earth }\n"
                  "  body Probe { mass 1000 kg; orbit Earth { a 7000 km } }\n}\n"
                  "simulate 1 hour step 30 s using rk4\n"
                  "thrust Probe 0.5 N for 20 day prograde isp 3000 s\n"
                  "let a = semimajor(Probe, Earth)\nlet m = mass(Probe)\n")
    mu = G * (3.00348959632e-6 + 1000 / units.MSUN_KG)
    v0 = math.sqrt(mu / (7000e3 / units.AU_M))
    v1 = math.sqrt(mu / interp.env["a"].value)
    kms = units.AU_M / units.YR_S / 1e3
    m1 = interp.env["m"].value * units.MSUN_KG
    rocket = 3000 * 9.80665 * math.log(1000 / m1) / 1e3
    orbit = (v0 - v1) * kms
    return abs(orbit / rocket - 1) < 0.005, \
        "%.4f km/s from the orbits, %.4f km/s burned" % (orbit, rocket)


def eclipse():
    """A circular 400 km orbit with the Sun in its plane spends asin(R/r)/pi of
    each orbit in the Earth's shadow."""
    a = 6771e3 / units.AU_M
    period = 2 * math.pi * math.sqrt(a ** 3 / (G * 3.00348959632e-6))
    interp = _run("system {\n  body Sun { preset sun }\n  body Earth { preset earth }\n"
                  "  body Sat { mass 1000 kg; area 4 m^2; reflectivity 1.3\n"
                  "    orbit Earth { a 6771 km } }\n}\n"
                  "simulate %r yr step 4 s using rk4 sample 4 s\n"
                  "let dark = 1 - mean(series(sunlit(Sat)))\n" % (3 * period))
    got = interp.env["dark"].value
    want = math.asin(6371.0 / 6771.0) / math.pi
    return abs(got - want) < 0.002, "%.4f of each orbit in shadow (geometry %.4f)" % (
        got, want)


CASES = [
    Case("Kepler orbit at e = 0.999, 20 periods", "closes to rounding", "analytic",
         kepler_eccentric),
    Case("Figure-eight choreography", "periodic, T = 6.32591", "Chenciner & Montgomery 2000",
         figure_eight),
    Case("Pythagorean three-body problem", "mass 3 escapes, 4 + 5 bound",
         "Szebehely & Peters 1967", pythagorean),
    Case("Trojans and the Routh criterion", "stable only for mu < 0.0385",
         "Routh 1875", trojans),
    Case("Kozai-Lidov cycle at i = 65 deg", "e_max = 0.838", "Kozai 1962; Lidov 1962",
         kozai),
    Case("Mercury's perihelion advance (1PN)", "42.98 arcsec/century", "Einstein 1915",
         mercury),
    Case("Tidal recession of the Moon", "3.83 cm/yr", "lunar laser ranging",
         lunar_recession),
    Case("Low-thrust spiral", "delta-v = v0 - v1", "Edelbaum 1961", edelbaum),
    Case("Eclipses of a 400 km orbit", "0.3900 of each orbit", "geometry", eclipse),
]


def run(names=None, out=print):
    """Run the cases (all, or those whose name contains one of `names`) and
    print a table. Returns the number that failed."""
    cases = [c for c in CASES
             if not names or any(n.lower() in c.name.lower() for n in names)]
    if not cases:
        out("no case matches %s" % ", ".join(names))
        return 1
    failed = 0
    width = max(len(c.name) for c in cases)
    total = time.perf_counter()
    for c in cases:
        t = time.perf_counter()
        try:
            ok, measured = c.fn()
        except IBScriptError as exc:          # report, keep going
            ok, measured = False, "error: %s" % exc.message
        failed += not ok
        out("%s  %-*s  %s" % ("ok  " if ok else "FAIL", width, c.name, measured))
        out("      %-*s  expected %s (%s)  [%.1fs]"
            % (width, "", c.reference, c.source, time.perf_counter() - t))
    out("%d of %d passed in %.1fs" % (len(cases) - failed, len(cases),
                                      time.perf_counter() - total))
    return failed
