"""Single-star structure/evolution fits and stellar-population sampling.

These are *analytic approximations*, not a stellar-evolution code: broken
power-law main-sequence relations, a crude giant phase, and standard remnant
prescriptions.  They are accurate enough to give an HR diagram the right shape
and a cluster the right turn-off, and they are labelled as approximate
everywhere they surface in a report.
"""
from __future__ import annotations

import math
import random as _random

from ..errors import PhysicsError
from ..units import G, LSUN, RSUN, TSUN

TSUN_K = 5772.0
TMS_SUN_GYR = 10.0
HAYASHI_TEFF = 3500.0    # cool end of the giant branch


# --- main sequence ---------------------------------------------------------
def ms_luminosity(m):
    """L/Lsun on the zero-age main sequence (broken power law)."""
    if m <= 0:
        raise PhysicsError("stellar mass must be positive")
    if m < 0.43:
        return 0.23 * m ** 2.3
    if m < 2.0:
        return m ** 4.0
    if m < 55.0:
        return 1.4 * m ** 3.5
    return 32000.0 * m


def ms_radius(m):
    """R/Rsun on the main sequence."""
    if m < 1.0:
        return m ** 0.8
    return m ** 0.57


def teff_from(l_sun, r_sun):
    """Effective temperature in K from L/Lsun and R/Rsun."""
    return TSUN_K * (l_sun / max(r_sun * r_sun, 1e-12)) ** 0.25


def ms_teff(m):
    return teff_from(ms_luminosity(m), ms_radius(m))


def ms_lifetime(m):
    """Main-sequence lifetime in years.

    Nuclear-timescale scaling (10 Gyr * M/L) plus a ~3 Myr floor, which keeps
    the most massive stars from coming out implausibly short-lived.  Good to
    roughly 30% against detailed grids between 0.5 and 60 Msun.
    """
    return TMS_SUN_GYR * 1e9 * m / ms_luminosity(m) + 3.0e6


def turnoff_mass(age_yr, lo=0.08, hi=150.0):
    """The mass whose main-sequence lifetime equals `age` - the cluster turn-off."""
    if age_yr <= 0:
        return hi
    if ms_lifetime(lo) <= age_yr:
        return lo
    if ms_lifetime(hi) >= age_yr:
        return hi
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if ms_lifetime(mid) > age_yr:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def color_index(teff):
    """Rough B-V from effective temperature (Ballesteros' formula, inverted)."""
    t = max(teff, 1500.0)
    # Ballesteros: T = 4600 * (1/(0.92 bv + 1.7) + 1/(0.92 bv + 0.62))
    lo, hi = -0.5, 2.5
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        tm = 4600.0 * (1.0 / (0.92 * mid + 1.7) + 1.0 / (0.92 * mid + 0.62))
        if tm > t:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


SPECTRAL_BINS = ((30000, "O"), (10000, "B"), (7500, "A"), (6000, "F"),
                 (5200, "G"), (3700, "K"), (0, "M"))


def spectral_type(teff):
    for tmin, letter in SPECTRAL_BINS:
        if teff >= tmin:
            return letter
    return "M"


# --- remnants --------------------------------------------------------------
def remnant(m):
    """(kind, remnant mass in Msun) for an initial mass `m`. Crude but standard."""
    if m < 0.8:
        return ("main sequence", m)          # still burning at the age of the Universe
    if m < 8.0:
        return ("white dwarf", min(1.38, 0.109 * m + 0.394))
    if m < 25.0:
        return ("neutron star", 1.4)
    return ("black hole", max(3.0, 0.15 * m))


# --- a simple evolutionary track -------------------------------------------
def state_at(m, age_yr):
    """Approximate (phase, L/Lsun, R/Rsun, Teff, mass) for a star of mass m at `age`."""
    t_ms = ms_lifetime(m)
    l0, r0 = ms_luminosity(m), ms_radius(m)
    if age_yr <= 0:
        f = 0.0
    else:
        f = age_yr / t_ms
    if f <= 1.0:
        # luminosity creeps up by ~60% across the main sequence (solar-like)
        lum = l0 * (1.0 + 0.6 * f)
        rad = r0 * (1.0 + 0.4 * f)
        return ("main sequence", lum, rad, teff_from(lum, rad), m)
    # Post-main-sequence phases are a larger fraction of the life of a massive star.
    t_post = t_ms * (0.10 + 0.15 * min(1.0, m / 20.0))
    g = (age_yr - t_ms) / t_post
    if g <= 1.0:
        # Leave the main sequence and climb the giant branch at roughly constant
        # mass: the luminosity boost is large for low-mass stars and small for
        # massive ones, while Teff slides down towards the Hayashi limit.
        l_end, r_end = 1.6 * l0, 1.4 * r0
        t_end = teff_from(l_end, r_end)
        boost = max(2.0, min(2000.0, 500.0 * m ** -2.6))
        lum = l_end * (1.0 + (boost - 1.0) * g * g)
        teff = t_end * (HAYASHI_TEFF / t_end) ** min(1.0, g ** 0.7)
        rad = math.sqrt(lum) * (TSUN_K / teff) ** 2
        return ("giant", lum, rad, teff, m)
    kind, mrem = remnant(m)
    if kind == "white dwarf":
        cool = max(age_yr - t_ms - t_post, 1.0)
        lum = 1e-1 * (cool / 1e7) ** -1.3
        lum = max(min(lum, 1e-1), 1e-6)
        rad = 0.0127 * mrem ** (-1.0 / 3.0)
        return ("white dwarf", lum, rad, teff_from(lum, rad), mrem)
    if kind == "neutron star":
        r_ns = 1.2e4 / 6.957e8                 # ~12 km, in Rsun
        return ("neutron star", 1e-6, r_ns, teff_from(1e-6, r_ns), mrem)
    if kind == "black hole":
        return ("black hole", 0.0, 0.0, 0.0, mrem)
    return ("main sequence", l0, r0, teff_from(l0, r0), m)


def track(m, until_yr, points=200):
    """A list of (age, phase, L, R, Teff, mass) samples over a star's life."""
    out = []
    for k in range(points + 1):
        age = until_yr * k / points
        phase, lum, rad, teff, mass = state_at(m, age)
        out.append((age, phase, lum, rad, teff, mass))
    return out


# --- mass loss, for coupling a star's evolution to its planets' orbits -----
_TABLES = {}


def evolution(m):
    """A star's life as a table of (age yr, mass Msun, radius Rsun, L Lsun),
    ages increasing; interpolate with `evolve_at`.

    The track is `state_at`'s. Mass is lost on the giant branch by a Reimers
    wind, dM/dt = -eta 4e-13 L R / M, which integrates to

        M^2 = M0^2 - (M0^2 - M_end^2) I(t) / I(t_end),   I = integral of L R dt,

    with eta set so that the star ends at its remnant mass (the initial-final
    mass relation of `remnant`): most of the mass goes near the tip, where the
    star is largest and brightest. A star that ends as a neutron star or black
    hole loses winds down to 70% of its mass (or its remnant, if heavier) and
    the rest at once, in its supernova.
    """
    key = round(m, 12)
    if key in _TABLES:
        return _TABLES[key]
    t_ms = ms_lifetime(m)
    t_post = t_ms * (0.10 + 0.15 * min(1.0, m / 20.0))
    kind, mrem = remnant(m)
    if kind == "main sequence":           # (too light to finish in time)
        kind, mrem = "white dwarf", min(m, 0.109 * m + 0.394)
    m_end = mrem if kind == "white dwarf" else max(mrem, 0.7 * m)
    rows = []
    for k in range(41):
        age = t_ms * k / 40.0
        _, lum, rad, _, _ = state_at(m, age)
        rows.append([age, m, rad, lum])
    # the giant branch, sampled ever more finely toward its tip
    n = 600
    ages = [t_ms + t_post * (1.0 - (1.0 - u / n) ** 3) for u in range(1, n + 1)]
    lr, cum = [], [0.0]
    prev_age, prev = t_ms, rows[-1][2] * rows[-1][3]
    for age in ages:
        _, lum, rad, _, _ = state_at(m, min(age, t_ms + t_post * (1 - 1e-12)))
        lr.append((age, rad, lum))
        cum.append(cum[-1] + 0.5 * (prev + rad * lum) * (age - prev_age))
        prev_age, prev = age, rad * lum
    total = cum[-1] or 1.0
    for (age, rad, lum), c in zip(lr, cum[1:]):
        mass = math.sqrt(max(m * m - (m * m - m_end * m_end) * c / total, m_end * m_end))
        rows.append([age, mass, rad, lum])
    t_end = t_ms + t_post
    _, lum, rad, _, mfin = state_at(m, t_end * (1 + 1e-9) + 1.0)
    rows.append([t_end, mrem, rad, lum])       # the remnant (a jump if a supernova)
    _TABLES[key] = rows
    return rows


def evolve_at(m, age):
    """(mass Msun, radius Rsun, L Lsun) of a star of initial mass m at `age`."""
    rows = evolution(m)
    if age <= rows[0][0]:
        return tuple(rows[0][1:])
    if age >= rows[-1][0]:
        _, lum, rad, _, mass = state_at(m, age)
        return (rows[-1][1], rad, lum)
    lo, hi = 0, len(rows) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if rows[mid][0] <= age:
            lo = mid
        else:
            hi = mid
    a, b = rows[lo], rows[hi]
    span = b[0] - a[0]
    f = (age - a[0]) / span if span > 0 else 1.0
    return tuple(a[i] + f * (b[i] - a[i]) for i in (1, 2, 3))


# --- initial mass functions ------------------------------------------------
def _sample_power_law(rng, alpha, lo, hi):
    """Sample m ~ m^-alpha on [lo, hi] by inverse transform."""
    u = rng.random()
    if abs(alpha - 1.0) < 1e-9:
        return lo * (hi / lo) ** u
    p = 1.0 - alpha
    return (lo ** p + u * (hi ** p - lo ** p)) ** (1.0 / p)


def sample_imf(name, n, lo=0.08, hi=120.0, slope=2.35, seed=None):
    """Draw `n` stellar masses (Msun) from an initial mass function."""
    rng = _random.Random(seed)
    name = (name or "kroupa").lower()
    out = []
    if name in ("salpeter", "power", "powerlaw"):
        for _ in range(n):
            out.append(_sample_power_law(rng, slope, lo, hi))
    elif name == "flat" or name == "uniform":
        for _ in range(n):
            out.append(lo + (hi - lo) * rng.random())
    elif name in ("kroupa", "chabrier"):
        # Kroupa (2001) broken power law, segments joined continuously.
        edges = [(max(lo, 0.01), min(hi, 0.08), 0.3),
                 (max(lo, 0.08), min(hi, 0.5), 1.3),
                 (max(lo, 0.5), hi, 2.3)]
        segs = []
        amp = 1.0
        prev_alpha = None
        prev_edge = None
        total = 0.0
        for a, b, alpha in edges:
            if prev_alpha is not None and prev_edge is not None:
                amp *= prev_edge ** (alpha - prev_alpha)   # continuity at the break
            prev_alpha, prev_edge = alpha, b
            if b <= a:
                continue
            p_ = 1.0 - alpha
            w = abs((b ** p_ - a ** p_) / p_) if abs(p_) > 1e-9 else math.log(b / a)
            w *= amp
            segs.append((a, b, alpha, w))
            total += w
        if not segs:
            raise PhysicsError("IMF mass range is empty")
        for _ in range(n):
            u = rng.random() * total
            acc = 0.0
            for seg in segs:
                acc += seg[3]
                if u <= acc or seg is segs[-1]:
                    out.append(_sample_power_law(rng, seg[2], seg[0], seg[1]))
                    break
    else:
        raise PhysicsError("unknown IMF %r (try salpeter, kroupa, chabrier, flat)" % name)
    return out


# --- spatial / kinematic profiles -----------------------------------------
def plummer_sphere(masses, scale_radius, seed=None, virial=True):
    """Positions and velocities for a Plummer sphere (Aarseth et al. 1974)."""
    rng = _random.Random(seed)
    n = len(masses)
    mtot = sum(masses)
    a = scale_radius
    pos, vel = [], []
    for _ in range(n):
        m_frac = rng.random() * 0.999
        r = a / math.sqrt(m_frac ** (-2.0 / 3.0) - 1.0)
        pos.append(_random_direction(rng, r))
    if virial:
        for p in pos:
            r = math.sqrt(sum(c * c for c in p))
            ve = math.sqrt(2.0 * G * mtot) * (r * r + a * a) ** -0.25
            # rejection-sample g(q) = q^2 (1-q^2)^{7/2}
            while True:
                q = rng.random()
                g = q * q * (1.0 - q * q) ** 3.5
                if 0.1 * rng.random() < g:
                    break
            vel.append(_random_direction(rng, q * ve))
    else:
        vel = [(0.0, 0.0, 0.0)] * n
    return _recenter(pos, vel, masses)


def uniform_sphere(masses, radius, seed=None, dispersion=None):
    rng = _random.Random(seed)
    mtot = sum(masses)
    pos = []
    for _ in range(len(masses)):
        r = radius * rng.random() ** (1.0 / 3.0)
        pos.append(_random_direction(rng, r))
    if dispersion is None:
        dispersion = math.sqrt(0.6 * G * mtot / radius) if radius > 0 else 0.0
    vel = [_random_direction(rng, abs(rng.gauss(0.0, dispersion))) for _ in masses]
    return _recenter(pos, vel, masses)


def _random_direction(rng, r):
    u = 2.0 * rng.random() - 1.0
    phi = 2.0 * math.pi * rng.random()
    s = math.sqrt(max(0.0, 1.0 - u * u))
    return (r * s * math.cos(phi), r * s * math.sin(phi), r * u)


def _recenter(pos, vel, masses):
    mtot = sum(masses) or 1.0
    cx = [sum(m * p[k] for m, p in zip(masses, pos)) / mtot for k in range(3)]
    cv = [sum(m * v[k] for m, v in zip(masses, vel)) / mtot for k in range(3)]
    pos = [tuple(p[k] - cx[k] for k in range(3)) for p in pos]
    vel = [tuple(v[k] - cv[k] for k in range(3)) for v in vel]
    return pos, vel


def half_mass_radius(pos, masses):
    order = sorted(range(len(masses)),
                   key=lambda i: sum(c * c for c in pos[i]))
    mtot = sum(masses)
    acc = 0.0
    for i in order:
        acc += masses[i]
        if acc >= 0.5 * mtot:
            return math.sqrt(sum(c * c for c in pos[i]))
    return 0.0


def crossing_time(mtot, radius):
    if mtot <= 0 or radius <= 0:
        return float("inf")
    return math.sqrt(radius ** 3 / (G * mtot))


def relaxation_time(n, mtot, radius):
    tc = crossing_time(mtot, radius)
    if n < 2:
        return float("inf")
    return 0.1 * n / math.log(max(n, 2)) * tc
