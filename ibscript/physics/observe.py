"""Turning a simulated system into what an observer would actually measure:
transits, light curves, radial velocities and sky tracks.
"""
from __future__ import annotations

import math

from ..errors import PhysicsError
from ..units import AU_M, C, YR_S


def normalize(v):
    n = math.sqrt(sum(c * c for c in v))
    if n == 0:
        raise PhysicsError("direction vector cannot be zero")
    return tuple(c / n for c in v)


def sky_basis(direction):
    """Orthonormal (e1, e2, d) with d pointing from the system to the observer."""
    d = normalize(direction)
    ref = (0.0, 0.0, 1.0)
    if abs(d[2]) > 0.9:
        ref = (0.0, 1.0, 0.0)
    e1 = _cross(ref, d)
    e1 = normalize(e1)
    e2 = _cross(d, e1)
    return e1, e2, d


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def project(vec, basis):
    e1, e2, d = basis
    return (_dot(vec, e1), _dot(vec, e2), _dot(vec, d))


# --- disk overlap ----------------------------------------------------------
def overlap_area(d, r1, r2):
    """Area of intersection of two circles of radii r1, r2 with centre distance d."""
    if r1 <= 0 or r2 <= 0:
        return 0.0
    if d >= r1 + r2:
        return 0.0
    if d <= abs(r1 - r2):
        return math.pi * min(r1, r2) ** 2
    a1 = math.acos(max(-1.0, min(1.0, (d * d + r1 * r1 - r2 * r2) / (2 * d * r1))))
    a2 = math.acos(max(-1.0, min(1.0, (d * d + r2 * r2 - r1 * r1) / (2 * d * r2))))
    return (r1 * r1 * (a1 - math.sin(2 * a1) / 2) +
            r2 * r2 * (a2 - math.sin(2 * a2) / 2))


def blocked_fraction(d, r_star, r_planet, u1=0.0, u2=0.0, nr=20, nt=40):
    """Fraction of the star's flux hidden by a planet at projected distance `d`.

    Uniform disk (u1 = u2 = 0) uses the exact overlap area; a limb-darkened
    star is integrated numerically over the planet's disk.
    """
    if r_star <= 0 or r_planet <= 0 or d >= r_star + r_planet:
        return 0.0
    if u1 == 0.0 and u2 == 0.0:
        return overlap_area(d, r_star, r_planet) / (math.pi * r_star * r_star)
    # total flux of the limb-darkened disk
    norm = math.pi * (1.0 - u1 / 3.0 - u2 / 6.0)
    total = 0.0
    for i in range(nr):
        rp = r_planet * (i + 0.5) / nr
        dA = r_planet * r_planet * ((i + 1) ** 2 - i ** 2) / (nr * nr) * math.pi / nt
        for j in range(nt):
            th = 2 * math.pi * (j + 0.5) / nt
            x = d + rp * math.cos(th)
            y = rp * math.sin(th)
            s = math.hypot(x, y)
            if s >= r_star:
                continue
            mu = math.sqrt(max(0.0, 1.0 - (s / r_star) ** 2))
            inten = 1.0 - u1 * (1.0 - mu) - u2 * (1.0 - mu) ** 2
            total += inten * dA
    return total / (norm * r_star * r_star)


# --- transits --------------------------------------------------------------
def transit_series(traj, planet, star, direction, u1=0.0, u2=0.0):
    """Per-snapshot projected separation and blocked fraction."""
    basis = sky_basis(direction)
    ip = traj.body_index(planet)
    istar = traj.body_index(star)
    rs = traj.radii[istar]
    rp = traj.radii[ip]
    if not rs or not rp:
        raise PhysicsError(
            "transits need radii: give both %s and %s a `radius` (e.g. radius 1 Rsun)"
            % (star, planet))
    times, seps, blocked = [], [], []
    for t, snap in zip(traj.times, traj.pos):
        rel = tuple(snap[ip][k] - snap[istar][k] for k in range(3))
        u, v, w = project(rel, basis)
        s = math.hypot(u, v)
        times.append(t)
        seps.append(s)
        blocked.append(blocked_fraction(s, rs, rp, u1, u2) if w > 0 else 0.0)
    return times, seps, blocked


def find_transits(traj, planet, star, direction, u1=0.0, u2=0.0):
    """Detect transit events; returns a list of dicts (times in yr).

    The snapshots only bracket each event. Between them the planet's motion
    relative to the star is filled in by cubic Hermite interpolation of the
    positions and velocities, and the mid-time (least projected separation)
    and the first and last contacts are found on that curve, so the timing
    does not depend on how often the run was sampled.
    """
    times, seps, blocked = transit_series(traj, planet, star, direction, u1, u2)
    istar = traj.body_index(star)
    ip = traj.body_index(planet)
    rs = traj.radii[istar]
    rp = traj.radii[ip]
    events = []
    inside = False
    start = None
    spans = []
    for i in range(len(times)):
        now = blocked[i] > 0
        if now and not inside:
            inside = True
            start = i
        elif not now and inside:
            inside = False
            spans.append((start, i - 1))
    if inside:
        spans.append((start, len(times) - 1))
    sky = _SkyMotion(traj, ip, istar, sky_basis(direction))
    for i0, i1 in spans:
        ev = _summarize(times, seps, blocked, i0, i1, rs)
        if sky.ok:
            ev.update(sky.refine(i0, i1, rs, rp, u1, u2, ev))
        if i0 == 0 or i1 == len(times) - 1:
            # under way when the run began, or still going when it ended: its
            # duration is unknown and its middle may lie outside the run
            ev["partial"] = True
            ev["duration"] = float("nan")
        events.append(ev)
    if sky.ok:
        # a transit shorter than the sample spacing can fall between two
        # snapshots and block nothing at either: look for those on the curve
        for i in range(len(times) - 1):
            if blocked[i] == 0 and blocked[i + 1] == 0:
                ev = sky.between(i, rs, rp, u1, u2)
                if ev is not None:
                    events.append(ev)
        events.sort(key=lambda e: e["mid"])
    return events


class _SkyMotion:
    """The planet's projected position relative to the star between snapshots."""

    def __init__(self, traj, ip, istar, basis):
        self.traj, self.ip, self.istar, self.basis = traj, ip, istar, basis
        vel = getattr(traj, "vel", None)
        self.ok = bool(vel) and len(vel) == len(traj.times) and len(traj.times) > 1

    def _rel(self, i):
        p, v = self.traj.pos[i], self.traj.vel[i]
        if len(p) <= max(self.ip, self.istar):
            return None
        return ([p[self.ip][k] - p[self.istar][k] for k in range(3)],
                [v[self.ip][k] - v[self.istar][k] for k in range(3)])

    def at(self, i, t):
        """(projected separation, depth along the line of sight) at time t in
        [t_i, t_{i+1}]."""
        times = self.traj.times
        a, b = self._rel(i), self._rel(i + 1)
        h = times[i + 1] - times[i]
        if a is None or b is None or not h > 0:
            return None
        u = (t - times[i]) / h
        u2, u3 = u * u, u * u * u
        h00, h10, h01, h11 = 2 * u3 - 3 * u2 + 1, u3 - 2 * u2 + u, -2 * u3 + 3 * u2, u3 - u2
        r = [h00 * a[0][k] + h10 * h * a[1][k] + h01 * b[0][k] + h11 * h * b[1][k]
             for k in range(3)]
        x, y, w = project(r, self.basis)
        return math.hypot(x, y), w

    def _minimum(self, lo, hi):
        """Golden-section search for the least projected separation in [lo, hi]."""
        g = (math.sqrt(5.0) - 1.0) / 2.0
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        fa, fb = self.sep(a), self.sep(b)
        for _ in range(48):                 # 0.618^48: 1e-10 of the gap
            if fa < fb:
                hi, b, fb = b, a, fa
                a = hi - g * (hi - lo)
                fa = self.sep(a)
            else:
                lo, a, fa = a, b, fb
                b = lo + g * (hi - lo)
                fb = self.sep(b)
        return (a, fa) if fa < fb else (b, fb)

    def _contact(self, t_out, t_in, reach):
        """Bisect for the moment the discs first (or last) touch."""
        if not (self.sep(t_out) >= reach > self.sep(t_in)):
            return None
        for _ in range(60):
            m = 0.5 * (t_out + t_in)
            if self.sep(m) >= reach:
                t_out = m
            else:
                t_in = m
        return 0.5 * (t_out + t_in)

    def between(self, i, rs, rp, u1, u2):
        """A transit wholly between snapshots i and i+1, or None."""
        a, b = self._rel(i), self._rel(i + 1)
        if a is None or b is None:
            return None
        xa, ya, wa = project(a[0], self.basis)
        xb, yb, wb = project(b[0], self.basis)
        if wa <= 0 and wb <= 0:
            return None
        reach = rs + rp
        times = self.traj.times
        t0, t1 = times[i], times[i + 1]
        h = t1 - t0
        # A cheap, exact first test. The Hermite curve is the chord plus
        # h10(u) h (va - c) + h11(u) h (vb - c), c the chord's velocity, and
        # |h10|, |h11| never exceed 4/27: so it stays within that of the chord.
        dx, dy = xb - xa, yb - ya
        L2 = dx * dx + dy * dy
        f = 0.0 if L2 == 0 else max(0.0, min(1.0, -(xa * dx + ya * dy) / L2))
        vax, vay, _ = project(a[1], self.basis)
        vbx, vby, _ = project(b[1], self.basis)
        cx, cy = (dx / h, dy / h) if h > 0 else (0.0, 0.0)
        bow = 4.0 / 27.0 * h * (math.hypot(vax - cx, vay - cy) + math.hypot(vbx - cx, vby - cy))
        if math.hypot(xa + f * dx, ya + f * dy) > reach + bow:
            return None
        t_mid, s_min = self._minimum(t0, t1)
        if not s_min < reach:
            return None
        start, end = self._contact(t0, t_mid, reach), self._contact(t1, t_mid, reach)
        if start is None or end is None:
            return None
        return {"start": start, "end": end, "mid": t_mid, "duration": end - start,
                "depth": blocked_fraction(s_min, rs, rp, u1, u2),
                "impact_parameter": s_min / rs if rs else float("nan"),
                "min_separation": s_min}

    def sep(self, t):
        times = self.traj.times
        i = min(max(_bisect(times, t) - 1, 0), len(times) - 2)
        got = self.at(i, t)
        return float("inf") if got is None or got[1] <= 0 else got[0]

    def refine(self, i0, i1, rs, rp, u1, u2, ev):
        times = self.traj.times
        n = len(times)
        kmin = min(range(i0, i1 + 1), key=lambda k: abs(ev["mid"] - times[k]))
        lo, hi = times[max(kmin - 1, 0)], times[min(kmin + 1, n - 1)]
        g = (math.sqrt(5.0) - 1.0) / 2.0
        a, b = hi - g * (hi - lo), lo + g * (hi - lo)
        fa, fb = self.sep(a), self.sep(b)
        for _ in range(60):
            if fa < fb:
                hi, b, fb = b, a, fa
                a = hi - g * (hi - lo)
                fa = self.sep(a)
            else:
                lo, a, fa = a, b, fb
                b = lo + g * (hi - lo)
                fb = self.sep(b)
        t_mid, s_min = (a, fa) if fa < fb else (b, fb)
        out = {}
        if math.isfinite(s_min) and s_min <= ev["min_separation"]:
            out.update(mid=t_mid, min_separation=s_min,
                       impact_parameter=s_min / rs if rs else float("nan"),
                       depth=max(ev["depth"], blocked_fraction(s_min, rs, rp, u1, u2)))
        reach = rs + rp

        def contact(t_out, t_in):
            """Bisect for the moment the discs first (or last) touch."""
            if not (self.sep(t_out) >= reach > self.sep(t_in)):
                return None
            for _ in range(60):
                m = 0.5 * (t_out + t_in)
                if self.sep(m) >= reach:
                    t_out = m
                else:
                    t_in = m
            return 0.5 * (t_out + t_in)
        start = contact(times[i0 - 1], times[i0]) if i0 > 0 else None
        end = contact(times[i1 + 1], times[i1]) if i1 + 1 < n else None
        if start is not None:
            out["start"] = start
        if end is not None:
            out["end"] = end
        if start is not None and end is not None:
            out["duration"] = end - start
        return out


def _bisect(times, t):
    lo, hi = 0, len(times)
    while lo < hi:
        mid = (lo + hi) // 2
        if times[mid] <= t:
            lo = mid + 1
        else:
            hi = mid
    return lo


def _summarize(times, seps, blocked, i0, i1, r_star):
    seg = range(i0, i1 + 1)
    kmax = max(seg, key=lambda k: blocked[k])
    kmin = min(seg, key=lambda k: seps[k])
    dur = times[i1] - times[i0]
    return {
        "start": times[i0],
        "end": times[i1],
        "mid": times[kmin],
        "duration": dur,
        "depth": blocked[kmax],
        "impact_parameter": seps[kmin] / r_star if r_star else float("nan"),
        "min_separation": seps[kmin],
    }


def light_curve(traj, star, planets, direction, u1=0.0, u2=0.0):
    """Normalised flux of `star` with one or more transiting `planets`."""
    flux = [1.0] * len(traj.times)
    for p in planets:
        _, _, blocked = transit_series(traj, p, star, direction, u1, u2)
        for i, b in enumerate(blocked):
            flux[i] -= b
    return list(traj.times), flux


# --- radial velocity -------------------------------------------------------
def radial_velocity(traj, body, direction, relative_to_barycentre=True):
    """Line-of-sight velocity in AU/yr; positive = receding from the observer."""
    d = normalize(direction)
    k = traj.body_index(body)
    out = []
    for i, snap in enumerate(traj.vel):
        v = snap[k]
        masses = traj.masses_at(i) if hasattr(traj, "masses_at") else traj.masses
        mtot = sum(masses)
        if relative_to_barycentre and mtot > 0:
            vb = [sum(m * s[j] for m, s in zip(masses, snap)) / mtot for j in range(3)]
            v = tuple(v[j] - vb[j] for j in range(3))
        out.append(-_dot(v, d))
    return list(traj.times), out


def to_m_per_s(v_au_yr):
    return v_au_yr * AU_M / YR_S


# --- sky geometry ----------------------------------------------------------
def sky_track(traj, target, observer_body=None, observer_position=None):
    """Longitude/latitude (radians) and distance (AU) of `target` from an observer."""
    it = traj.body_index(target)
    io = traj.body_index(observer_body) if observer_body else None
    lons, lats, dists = [], [], []
    for snap in traj.pos:
        if io is not None:
            origin = snap[io]
        elif observer_position is not None:
            origin = observer_position
        else:
            origin = (0.0, 0.0, 0.0)
        x = snap[it][0] - origin[0]
        y = snap[it][1] - origin[1]
        z = snap[it][2] - origin[2]
        r = math.sqrt(x * x + y * y + z * z)
        lons.append(math.atan2(y, x) % (2 * math.pi))
        lats.append(math.asin(z / r) if r else 0.0)
        dists.append(r)
    return list(traj.times), lons, lats, dists


def angular_separation(traj, a, b, observer_body):
    """Angular separation (radians) of two bodies seen from a third."""
    ia, ib = traj.body_index(a), traj.body_index(b)
    io = traj.body_index(observer_body)
    out = []
    for snap in traj.pos:
        va = tuple(snap[ia][k] - snap[io][k] for k in range(3))
        vb = tuple(snap[ib][k] - snap[io][k] for k in range(3))
        na = math.sqrt(_dot(va, va))
        nb = math.sqrt(_dot(vb, vb))
        if na == 0 or nb == 0:
            out.append(0.0)
            continue
        out.append(math.acos(max(-1.0, min(1.0, _dot(va, vb) / (na * nb)))))
    return list(traj.times), out


def rv_semi_amplitude(m_star, m_planet, a, e=0.0, inclination=math.pi / 2):
    """Analytic K for a two-body orbit, in AU/yr."""
    from ..units import G
    if a <= 0:
        raise PhysicsError("semi-major axis must be positive")
    n = math.sqrt(G * (m_star + m_planet) / a ** 3)
    return (m_planet * n * a * math.sin(inclination) /
            ((m_star + m_planet) * math.sqrt(1 - e * e)))
