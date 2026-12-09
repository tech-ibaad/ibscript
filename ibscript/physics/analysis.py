"""Diagnostics that turn a trajectory into an answer.

Chaos indicators, resonance identification, secular stability criteria, period
searches in unevenly sampled data, and the standard cluster statistics.
"""
from __future__ import annotations

import math

from ..errors import PhysicsError
from ..units import G
from . import kepler

TWO_PI = 2.0 * math.pi


# --- chaos: MEGNO and the Lyapunov time -----------------------------------
def variational_accel(pos, dev, masses, soft2, out):
    """Linearised gravity: how a small displacement grows.

        d(a_i) = sum_j G m_j [ d / r^3 - 3 (r.d) r / r^5 ]
    """
    n = len(masses)
    for i in range(n):
        out[i][0] = out[i][1] = out[i][2] = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx = pos[j][0] - pos[i][0]
            dy = pos[j][1] - pos[i][1]
            dz = pos[j][2] - pos[i][2]
            ex = dev[j][0] - dev[i][0]
            ey = dev[j][1] - dev[i][1]
            ez = dev[j][2] - dev[i][2]
            r2 = dx * dx + dy * dy + dz * dz + soft2
            r = math.sqrt(r2)
            r3 = r2 * r
            r5 = r3 * r2
            dot = dx * ex + dy * ey + dz * ez
            tx = ex / r3 - 3.0 * dot * dx / r5
            ty = ey / r3 - 3.0 * dot * dy / r5
            tz = ez / r3 - 3.0 * dot * dz / r5
            gi = G * masses[j]
            gj = G * masses[i]
            out[i][0] += gi * tx
            out[i][1] += gi * ty
            out[i][2] += gi * tz
            out[j][0] -= gj * tx
            out[j][1] -= gj * ty
            out[j][2] -= gj * tz
    return out


def megno(system, duration, dt, seed=12345, samples=400):
    """Mean Exponential Growth of Nearby Orbits (Cincotta & Simo 2000).

    Integrates the tangent equations alongside the orbit.  A quasi-periodic
    orbit gives MEGNO -> 2; a chaotic one grows linearly, and the growth rate
    is the largest Lyapunov exponent.

    Returns a dict with the running curve and the final estimates.
    """
    import random as _random
    rng = _random.Random(seed)
    bodies = system.bodies
    n = len(bodies)
    if n < 2:
        raise PhysicsError("MEGNO needs at least two bodies")
    masses = [b.mass for b in bodies]
    pos = [list(b.position) for b in bodies]
    vel = [list(b.velocity) for b in bodies]
    from .nbody import _check_distinct
    _check_distinct(bodies)
    dev = [[rng.gauss(0, 1) for _ in range(3)] for _ in range(n)]
    dvel = [[rng.gauss(0, 1) for _ in range(3)] for _ in range(n)]
    norm = math.sqrt(sum(c * c for r in dev for c in r)
                     + sum(c * c for r in dvel for c in r))
    for r in dev:
        for k in range(3):
            r[k] /= norm
    for r in dvel:
        for k in range(3):
            r[k] /= norm

    from .forces import newtonian_py
    acc = [[0.0, 0.0, 0.0] for _ in range(n)]
    dacc = [[0.0, 0.0, 0.0] for _ in range(n)]

    def forces():
        for i in range(n):
            acc[i][0] = acc[i][1] = acc[i][2] = 0.0
        newtonian_py(pos, masses, 0.0, acc)
        variational_accel(pos, dev, masses, 0.0, dacc)

    nsteps = max(1, int(round(duration / dt)))
    dt = duration / nsteps
    every = max(1, nsteps // samples)
    forces()
    y1 = 0.0                      # integral of s * (ddot . d)/|d|^2
    y2 = 0.0                      # integral of Y
    t = 0.0
    times, curve, lam = [], [], []
    for step in range(1, nsteps + 1):
        # leapfrog on the orbit and its tangent together
        for i in range(n):
            for k in range(3):
                vel[i][k] += acc[i][k] * 0.5 * dt
                dvel[i][k] += dacc[i][k] * 0.5 * dt
        for i in range(n):
            for k in range(3):
                pos[i][k] += vel[i][k] * dt
                dev[i][k] += dvel[i][k] * dt
        forces()
        for i in range(n):
            for k in range(3):
                vel[i][k] += acc[i][k] * 0.5 * dt
                dvel[i][k] += dacc[i][k] * 0.5 * dt
        t += dt

        d2 = sum(c * c for r in dev for c in r)
        dd = sum(dev[i][k] * dvel[i][k] for i in range(n) for k in range(3))
        if d2 <= 0.0:
            continue
        y1 += t * (dd / d2) * dt
        Y = 2.0 * y1 / t
        y2 += Y * dt
        if step % every == 0 or step == nsteps:
            times.append(t)
            curve.append(y2 / t)
            lam.append(math.log(math.sqrt(d2)) / t if d2 > 0 else 0.0)
        # renormalise to keep the tangent vector from overflowing
        if d2 > 1e100 or d2 < 1e-100:
            scale = 1.0 / math.sqrt(d2)
            for i in range(n):
                for k in range(3):
                    dev[i][k] *= scale
                    dvel[i][k] *= scale

    final = curve[-1] if curve else float("nan")
    # a chaotic orbit has MEGNO ~ lam*t/2; a regular one sits at 2
    slope = 0.0
    if len(curve) > 8:
        half = len(curve) // 2
        dtv = times[-1] - times[half]
        if dtv > 0:
            slope = (curve[-1] - curve[half]) / dtv
    lyap_time = (1.0 / (2.0 * slope)) if slope > 1e-12 else float("inf")
    return {"times": times, "megno": curve, "final": final,
            "slope": slope, "lyapunov_time": lyap_time,
            "chaotic": final > 3.0 and slope > 1e-9,
            "lyapunov_exponent": 2.0 * slope}


# --- resonances -----------------------------------------------------------
def find_resonances(periods, names, max_order=3, max_int=12, tolerance=0.02):
    """Integer period commensurabilities, strongest (lowest order) first."""
    out = []
    for i in range(len(periods)):
        for j in range(i + 1, len(periods)):
            pi, pj = periods[i], periods[j]
            if not (pi > 0 and pj > 0):
                continue
            inner, outer = (i, j) if pi < pj else (j, i)
            ratio = max(pi, pj) / min(pi, pj)
            best = None
            for q in range(1, max_int + 1):
                p = int(round(q * ratio))
                if p <= q or p > max_int:
                    continue
                if p - q > max_order:
                    continue
                err = abs(ratio - p / q) / ratio
                if err < tolerance and (best is None or err < best[2]):
                    best = (p, q, err)
            if best:
                p, q, err = best
                out.append({"inner": names[inner], "outer": names[outer],
                            "p": p, "q": q, "order": p - q,
                            "ratio": ratio, "offset": err})
    out.sort(key=lambda d: (d["order"], d["offset"]))
    return out


def resonant_angle(p, q, lam_inner, lam_outer, peri_inner):
    """phi = p*lambda_outer - q*lambda_inner - (p-q)*varpi_inner, wrapped."""
    phi = p * lam_outer - q * lam_inner - (p - q) * peri_inner
    return (phi + math.pi) % TWO_PI - math.pi


def libration_amplitude(angles):
    """Half the peak-to-peak spread of a resonant angle, in radians.

    Near 180 deg means the angle circulates rather than librates, so the pair
    is not actually locked in the resonance.
    """
    if not angles:
        return float("nan")
    # measure the spread about the circular mean
    sx = sum(math.cos(a) for a in angles) / len(angles)
    sy = sum(math.sin(a) for a in angles) / len(angles)
    centre = math.atan2(sy, sx)
    dev = [abs((a - centre + math.pi) % TWO_PI - math.pi) for a in angles]
    return max(dev)


# --- secular stability ----------------------------------------------------
def angular_momentum_deficit(mstar, planets):
    """AMD = sum Lambda_k (1 - sqrt(1-e^2) cos i) (Laskar 1997).

    `planets` is a sequence of (mass, a, e, i).  AMD is conserved by secular
    dynamics, so it caps how much eccentricity the system can ever develop.
    """
    total = 0.0
    parts = []
    for m, a, e, inc in planets:
        lam = m * math.sqrt(G * mstar * a)
        c = lam * (1.0 - math.sqrt(max(1.0 - e * e, 0.0)) * math.cos(inc))
        parts.append(c)
        total += c
    return total, parts


def amd_critical(alpha, gamma):
    """Critical *relative* AMD of a neighbouring pair (Laskar & Petit 2017).

    `alpha` is a_inner / a_outer and `gamma` is m_inner / m_outer.  Below this
    value the pair's orbits cannot be brought to crossing by secular exchange,
    however the eccentricities are shared out.  Dimensionless, in units of the
    outer planet's circular angular momentum.
    """
    if not (0.0 < alpha < 1.0) or gamma <= 0.0:
        return float("inf")
    g = gamma * math.sqrt(alpha)

    def imbalance(e_in):
        e_out = 1.0 - alpha - alpha * e_in
        if e_out <= 0.0:
            return float("inf")
        return (g * e_in / math.sqrt(1.0 - e_in * e_in)
                - e_out / math.sqrt(1.0 - e_out * e_out))

    lo, hi = 0.0, (1.0 - alpha) / alpha * (1.0 - 1e-12)
    hi = min(hi, 1.0 - 1e-12)
    if imbalance(hi) < 0.0:
        e_in = hi
    else:
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if imbalance(mid) > 0.0:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-14:
                break
        e_in = 0.5 * (lo + hi)
    e_out = max(0.0, 1.0 - alpha - alpha * e_in)
    return (g * (1.0 - math.sqrt(max(0.0, 1.0 - e_in * e_in)))
            + (1.0 - math.sqrt(max(0.0, 1.0 - e_out * e_out))))


def amd_stability(mstar, planets):
    """Per-pair AMD stability coefficient.

    `planets` is a sequence of (name, mass, a, e, inclination), sorted or not.
    Returns one entry per adjacent pair; `beta` below 1 means the pair is AMD
    stable, so no secular redistribution of the system's angular momentum
    deficit can make their orbits cross.
    """
    ps = sorted(planets, key=lambda p: p[2])
    total, _ = angular_momentum_deficit(mstar, [(m, a, e, i) for _n, m, a, e, i in ps])
    out = []
    for k in range(len(ps) - 1):
        n_in, m_in, a_in, _e1, _i1 = ps[k]
        n_out, m_out, a_out, _e2, _i2 = ps[k + 1]
        alpha = a_in / a_out
        gamma = m_in / m_out
        cc = amd_critical(alpha, gamma)
        lam_out = m_out * math.sqrt(G * mstar * a_out)
        beta = total / (cc * lam_out) if cc > 0 and lam_out > 0 else float("inf")
        out.append({"inner": n_in, "outer": n_out, "alpha": alpha, "gamma": gamma,
                    "critical": cc, "beta": beta, "stable": beta < 1.0,
                    "hill": hill_separation(mstar, m_in, a_in, m_out, a_out)})
    return total, out


def mutual_hill_radius(mstar, m1, a1, m2, a2):
    return ((m1 + m2) / (3.0 * mstar)) ** (1.0 / 3.0) * 0.5 * (a1 + a2)


def hill_separation(mstar, m1, a1, m2, a2):
    """Separation of a neighbouring pair in mutual Hill radii.

    Two planets are Hill stable above 2*sqrt(3) ~ 3.46; multi-planet systems
    empirically need roughly 10 to survive for a long time.
    """
    rh = mutual_hill_radius(mstar, m1, a1, m2, a2)
    if rh <= 0:
        return float("inf")
    return abs(a2 - a1) / rh


def hill_radius(mstar, m, a, e=0.0):
    return a * (1.0 - e) * (m / (3.0 * mstar)) ** (1.0 / 3.0)


def roche_limit(m_primary, r_primary, density_ratio=1.0):
    """Rigid-body Roche limit, in the primary's radii."""
    return 1.26 * r_primary * density_ratio ** (1.0 / 3.0)


# --- period searches ------------------------------------------------------
def lomb_scargle(times, values, min_period=None, max_period=None, samples=4000):
    """Classical Lomb-Scargle periodogram for unevenly sampled data.

    Returns (periods, power) with the standard normalisation, so the power is
    the fraction of the variance a sinusoid at that period explains: 0 is
    nothing, 1 is a perfect fit.
    """
    n = len(times)
    if n < 4:
        raise PhysicsError("a periodogram needs at least four samples")
    span = times[-1] - times[0]
    if span <= 0:
        raise PhysicsError("times must increase")
    mean = sum(values) / n
    var = sum((v - mean) ** 2 for v in values) / n
    if var <= 0:
        raise PhysicsError("the signal is constant; nothing to find")
    gaps = [times[i + 1] - times[i] for i in range(n - 1)]
    dt_min = min(gaps) or span / n
    regular = max(gaps) <= 1.01 * dt_min
    if min_period:
        pmin = min_period
    elif regular:
        pmin = max(2.0 * dt_min, span / n)        # the Nyquist period
    else:
        # uneven sampling has no Nyquist limit: look down to a day (the usual
        # floor of a ground-based search), or twice the closest spacing
        pmin = max(2.0 * dt_min, min(span / n, 1.0 / 365.25))
    pmax = max_period or span
    if pmax <= pmin:
        raise PhysicsError("the period range is empty")
    # evenly in frequency, five points across each peak (width 1 / span),
    # within a sensible amount of work
    want = int(5.0 * span * (1.0 / pmin - 1.0 / pmax)) + 1
    count = max(samples, min(want, 200000, max(samples, int(3e7 / n))))
    f_lo, f_hi = 1.0 / pmax, 1.0 / pmin
    periods, power = [], []
    for k in range(count):
        p = 1.0 / (f_hi - (f_hi - f_lo) * k / (count - 1.0))
        w = TWO_PI / p
        s2 = sum(math.sin(2.0 * w * t) for t in times)
        c2 = sum(math.cos(2.0 * w * t) for t in times)
        tau = math.atan2(s2, c2) / (2.0 * w)
        cc = ss = cs = sc = 0.0
        for t, v in zip(times, values):
            ct = math.cos(w * (t - tau))
            st = math.sin(w * (t - tau))
            cc += ct * ct
            ss += st * st
            cs += (v - mean) * ct
            sc += (v - mean) * st
        term = 0.0
        if cc > 0:
            term += cs * cs / cc
        if ss > 0:
            term += sc * sc / ss
        periods.append(p)
        power.append(term / (n * var))
    return periods, power


def false_alarm_probability(power, n, n_independent=None):
    """Rough analytic FAP for a peak of the standard-normalised periodogram.

    Treats the trials as independent, which over-states significance a little;
    it is a sanity threshold, not a substitute for a bootstrap.
    """
    if n <= 4 or not (0.0 <= power < 1.0):
        return float("nan")
    single = (1.0 - power) ** ((n - 3) / 2.0)
    m = n_independent or n
    return 1.0 - (1.0 - single) ** m


def best_period(times, values, **kw):
    """Strongest period, its power, its false-alarm probability, and the curve."""
    periods, power = lomb_scargle(times, values, **kw)
    i = max(range(len(power)), key=lambda k: power[k])
    fap = false_alarm_probability(power[i], len(times))
    return periods[i], power[i], fap, periods, power


# --- transit timing -------------------------------------------------------
def linear_ephemeris(mid_times):
    """Least-squares fit of T(n) = T0 + n P to a list of transit mid-times.

    Returns (T0, P, epochs, residuals).  The residuals are the transit timing
    variations: departures from a strictly periodic clock, caused by the other
    planets tugging on this one.
    """
    n = len(mid_times)
    if n < 3:
        raise PhysicsError("transit timing needs at least three transits")
    # epochs are consecutive if no transit was missed; check the spacing
    gaps = [mid_times[i + 1] - mid_times[i] for i in range(n - 1)]
    unit = sorted(gaps)[len(gaps) // 2]
    if unit <= 0:
        raise PhysicsError("transit times must increase")
    epochs, k = [0], 0
    for g in gaps:
        k += max(1, int(round(g / unit)))
        epochs.append(k)
    sx = sum(epochs)
    sy = sum(mid_times)
    sxx = sum(e * e for e in epochs)
    sxy = sum(e * t for e, t in zip(epochs, mid_times))
    den = n * sxx - sx * sx
    if den == 0:
        raise PhysicsError("cannot fit an ephemeris to these transits")
    period = (n * sxy - sx * sy) / den
    t0 = (sy - period * sx) / n
    resid = [t - (t0 + period * e) for t, e in zip(mid_times, epochs)]
    return t0, period, epochs, resid


def ttv_summary(mid_times):
    t0, period, epochs, resid = linear_ephemeris(mid_times)
    minutes = [r * 365.25 * 24 * 60 for r in resid]
    rms = math.sqrt(sum(m * m for m in minutes) / len(minutes))
    return {"t0": t0, "period": period, "epochs": epochs,
            "residuals": resid, "minutes": minutes,
            "rms_minutes": rms,
            "amplitude_minutes": (max(minutes) - min(minutes)) / 2.0,
            "transits": len(mid_times)}


# --- clusters -------------------------------------------------------------
def virial_ratio(pos, vel, masses, soft2=0.0):
    """2T/|U| for the internal motion. One means virial equilibrium.

    The kinetic energy is measured in the centre-of-mass frame, so a cluster
    that is also orbiting inside a galaxy is judged on its own internal state
    rather than on its bulk motion.
    """
    from .forces import newtonian_potential
    mtot = sum(masses) or 1.0
    cov = [sum(m * v[k] for m, v in zip(masses, vel)) / mtot for k in range(3)]
    t = sum(0.5 * m * sum((v[k] - cov[k]) ** 2 for k in range(3))
            for m, v in zip(masses, vel))
    u = newtonian_potential(pos, masses, soft2)
    if u == 0:
        return float("inf")
    return 2.0 * t / abs(u)


def lagrangian_radii(pos, masses, fractions=(0.01, 0.1, 0.25, 0.5, 0.75, 0.9)):
    """Radii enclosing given mass fractions, about the centre of mass."""
    mtot = sum(masses)
    if mtot <= 0:
        return {f: 0.0 for f in fractions}
    com = [sum(m * p[k] for m, p in zip(masses, pos)) / mtot for k in range(3)]
    radii = sorted((math.sqrt(sum((p[k] - com[k]) ** 2 for k in range(3))), m)
                   for p, m in zip(pos, masses))
    out, acc, idx = {}, 0.0, 0
    for f in sorted(fractions):
        target = f * mtot
        while idx < len(radii) and acc < target:
            acc += radii[idx][1]
            idx += 1
        out[f] = radii[min(idx, len(radii)) - 1][0] if radii else 0.0
    return out


def mass_segregation(pos, masses, bins=4):
    """Mean stellar mass in successive equal-count radial shells.

    A segregated cluster has its heaviest stars in the innermost shell.
    """
    mtot = sum(masses)
    com = [sum(m * p[k] for m, p in zip(masses, pos)) / mtot for k in range(3)]
    order = sorted(range(len(masses)),
                   key=lambda i: sum((pos[i][k] - com[k]) ** 2 for k in range(3)))
    per = max(1, len(order) // bins)
    out = []
    for b in range(bins):
        chunk = order[b * per:(b + 1) * per] if b < bins - 1 else order[b * per:]
        if not chunk:
            continue
        rs = [math.sqrt(sum((pos[i][k] - com[k]) ** 2 for k in range(3)))
              for i in chunk]
        out.append({"shell": b + 1, "n": len(chunk),
                    "r_min": min(rs), "r_max": max(rs),
                    "mean_mass": sum(masses[i] for i in chunk) / len(chunk),
                    "max_mass": max(masses[i] for i in chunk)})
    return out


def escapers(pos, vel, masses, soft2=0.0):
    """Indices of bodies with positive energy relative to the rest."""
    mtot = sum(masses)
    com = [sum(m * p[k] for m, p in zip(masses, pos)) / mtot for k in range(3)]
    cov = [sum(m * v[k] for m, v in zip(masses, vel)) / mtot for k in range(3)]
    out = []
    for i in range(len(masses)):
        ke = 0.5 * sum((vel[i][k] - cov[k]) ** 2 for k in range(3))
        pe = 0.0
        for j in range(len(masses)):
            if i == j:
                continue
            r = math.sqrt(sum((pos[i][k] - pos[j][k]) ** 2 for k in range(3)) + soft2)
            if r > 0:
                pe -= G * masses[j] / r
        if ke + pe > 0:
            out.append(i)
    return out


def half_mass_relaxation(n, mtot, r_half):
    """Spitzer's half-mass relaxation time."""
    if n < 2 or r_half <= 0 or mtot <= 0:
        return float("inf")
    return (0.138 * n * math.sqrt(r_half ** 3 / (G * mtot))
            / math.log(0.4 * n))
