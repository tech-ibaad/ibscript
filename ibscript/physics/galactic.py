"""The Galaxy's pull on a planetary system: its tide, and stars passing by.

Far from the Sun - in the Oort cloud, or for wide binaries - the Galaxy is not
negligible. Two effects dominate (Heisler & Tremaine 1986; Rickman et al.
2008):

The **Galactic tide**, the difference between the Galaxy's pull on a body and
on the Sun. In axes toward the Galactic centre (x), along the Galactic
rotation (y) and to the north Galactic pole (z), turning with the Sun's orbit
at Omega = A - B, the tidal acceleration of a body at r from the Sun is

    a_x =  (A - B)(3A + B) x
    a_y = -(A - B)^2 y
    a_z = -[4 pi G rho0 + 2 (A^2 - B^2)] z

with the Oort constants A, B and the local density rho0 (the last term from
Poisson's equation). The vertical part, which the disc's density dominates,
drives the slow oscillations of Oort-cloud perihelia that send comets inward.

**Passing stars**, which kick the cloud's comets impulsively. Each is a point
mass on a straight line, felt while it is inside a sphere of radius `reach`
around the Sun (fading in and out smoothly over the outer fifth of its
passage, which leaves its far-off pull, already small, a little smaller).
With a fixed-step integrator each passage is instead one instant kick, the
impulse approximation integrated over the whole straight path. Field stars are drawn with the local density, a Kroupa mass
function and Gaussian velocities offset by the Sun's own motion, at the rate
at which they cross the sphere (faster stars cross more often).
"""
from __future__ import annotations

import math
import random as _random

from ..units import AU_M, G, PC_M, YR_S

PC = PC_M / AU_M                                   # AU
KMS = 1000.0 * YR_S / AU_M                         # AU/yr in one km/s
KMS_KPC = KMS / (1000.0 * PC)                      # 1/yr in one km/s/kpc
RHO0_DEFAULT = 0.1 / PC ** 3                       # Msun/AU^3 (Holmberg & Flynn 2000)
A_DEFAULT = 15.3 * KMS_KPC                         # Bovy (2017)
B_DEFAULT = -11.9 * KMS_KPC
STAR_DENSITY = 0.1 / PC ** 3                       # stars per AU^3 near the Sun
SIGMA_V = 30.0 * KMS                               # per component, field stars
SUN_PECULIAR = 18.0 * KMS                          # the Sun's speed relative to them


def _unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return tuple(c / n for c in v)


def _radec(ra_deg, dec_deg):
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    return (math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec))


def galactic_axes():
    """Unit vectors toward the Galactic centre, along the rotation and to the
    north Galactic pole, in the J2000 ecliptic frame of the integration."""
    from ..catalog import _equ_to_ecl
    centre = _equ_to_ecl(_radec(266.40499, -28.93617))
    pole = _equ_to_ecl(_radec(192.85948, 27.12825))
    z = _unit(pole)
    d = sum(a * b for a, b in zip(centre, z))
    x = _unit(tuple(c - d * p for c, p in zip(centre, z)))
    y = (z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0])
    return x, y, z


class GalacticTide:
    def __init__(self, sun, rho0=RHO0_DEFAULT, A=A_DEFAULT, B=B_DEFAULT, axes=None,
                 label="the Sun"):
        self.s = sun
        self.rho0, self.A, self.B = rho0, A, B
        self.axes = axes or galactic_axes()
        self.omega = A - B
        self.kx = (A - B) * (3.0 * A + B)
        self.ky = -(A - B) ** 2
        self.kz = -(4.0 * math.pi * G * rho0 + 2.0 * (A * A - B * B))
        self.label = label

    def frame(self, t):
        x0, y0, z = self.axes
        c, s = math.cos(self.omega * t), math.sin(self.omega * t)
        x = tuple(c * a + s * b for a, b in zip(x0, y0))
        y = tuple(-s * a + c * b for a, b in zip(x0, y0))
        return x, y, z

    def apply(self, pos, vel, t, masses, acc):
        x, y, z = self.frame(t)
        ps = pos[self.s]
        for k in range(len(pos)):
            if k == self.s:
                continue
            r = (pos[k][0] - ps[0], pos[k][1] - ps[1], pos[k][2] - ps[2])
            cx = self.kx * (r[0] * x[0] + r[1] * x[1] + r[2] * x[2])
            cy = self.ky * (r[0] * y[0] + r[1] * y[1] + r[2] * y[2])
            cz = self.kz * (r[0] * z[0] + r[1] * z[1] + r[2] * z[2])
            for i in range(3):
                acc[k][i] += cx * x[i] + cy * y[i] + cz * z[i]

    def remap(self, index):
        if self.s not in index:
            return None
        return GalacticTide(index[self.s], self.rho0, self.A, self.B, self.axes, self.label)

    def describe(self):
        return "galactic tide on bodies around %s (rho0 %.3g Msun/pc^3)" % (
            self.label, self.rho0 * PC ** 3)


class PassingStars:
    """`stars`: (mass, closest-approach vector b, velocity v, time t0), so the
    star is at r_ref + b + v (t - t0) - where r_ref is the reference body's
    position at the start - felt while within `reach` of it."""

    def __init__(self, ref, stars, reach, origin, label="the Sun", step=None):
        self.s = ref
        self.stars = list(stars)
        self.reach = reach
        self.origin = tuple(origin)
        self.label = label
        self.step = step                 # set for fixed-step runs: see make_impulsive
        self.speed2 = [sum(c * c for c in v) for m, b, v, t0 in self.stars]
        # the stretch of time during which each is inside the sphere
        self.windows = []
        for m, b, v, t0 in self.stars:
            vv = math.sqrt(sum(c * c for c in v))
            bb = math.sqrt(sum(c * c for c in b))
            half = math.sqrt(max(reach * reach - bb * bb, 0.0)) / vv if vv > 0 else 0.0
            self.windows.append((t0 - half, t0 + half))

    def position(self, k, t):
        m, b, v, t0 = self.stars[k]
        return tuple(self.origin[i] + b[i] + v[i] * (t - t0) for i in range(3))

    def make_impulsive(self, step):
        """For a fixed-step integrator, every passage is one instant kick at
        closest approach (the impulse approximation of Oort-cloud work, e.g.
        Rickman et al. 2008), integrated over the star's whole straight path.
        Sampled once a step, a passage of a few steps - and its fading in and
        out at the edge of the sphere - would come out wrong; the kick is
        independent of the step, and exact when the passage is short compared
        with the orbits it disturbs, as it is for comets. Adaptive integrators
        follow the passage as a force instead."""
        self.step = step
        self._cache = self._cache_wide = None

    def _pair(self, k, r):
        """(vector from body to the star's path, its square, the time of
        closest approach) for star k and a body at r, taken as still while
        the star passes."""
        m, b, v, t0 = self.stars[k]
        vv2 = self.speed2[k]
        p0 = self.position(k, t0)
        d = [p0[i] - r[i] for i in range(3)]
        along = sum(d[i] * v[i] for i in range(3)) / vv2
        d = [d[i] - along * v[i] for i in range(3)]
        return d, sum(c * c for c in d), t0 - along

    def kicks(self, t_from, t_to, pos):
        """Velocity changes in (t_from, t_to] from passages whose closest
        approach to a body falls in that time: 2 G M / (b v) toward the star's
        path (the impulse approximation)."""
        out = None
        for k in self._active(t_to, every=True):
            m = self.stars[k][0]
            vv = math.sqrt(self.speed2[k])
            for j, r in enumerate(pos):
                d, d2, tj = self._pair(k, r)
                if not t_from < tj <= t_to:
                    continue
                if out is None:
                    out = [[0.0, 0.0, 0.0] for _ in pos]
                f = 2.0 * G * m / (vv * (d2 + 1e-6))
                for i in range(3):
                    out[j][i] += f * d[i]
        return out

    def _active(self, t, every=False):
        """The stars inside the sphere at time t (with `every`, within twice
        its radius, where a body far out may still be passing closest to
        them). The set only changes when one enters or leaves, so it is kept
        until the next such moment."""
        name = "_cache_wide" if every else "_cache"
        cache = getattr(self, name, None)
        if cache is not None and cache[0] <= t < cache[1]:
            return cache[2]
        if every and not hasattr(self, "wide"):
            self.wide = []
            for k, (m, b, v, t0) in enumerate(self.stars):
                half = 2.0 * self.reach / math.sqrt(self.speed2[k]) \
                    if self.speed2[k] > 0 else 0.0
                self.wide.append((t0 - half, t0 + half))
        windows = self.wide if every else self.windows
        active, start, end = [], -float("inf"), float("inf")
        for k, (lo, hi) in enumerate(windows):
            if lo < t < hi:
                active.append(k)
                end = min(end, hi)
            elif lo >= t:
                end = min(end, lo)
            else:
                start = max(start, hi)
        for k in active:
            start = max(start, windows[k][0])
        setattr(self, name, (start, end, active))
        return active

    def apply(self, pos, vel, t, masses, acc):
        if self.step:
            return                               # given as kicks instead
        for k in self._active(t):
            m, b, v, t0 = self.stars[k]
            lo, hi = self.windows[k]
            # the pull fades in and out smoothly (smootherstep) over the outer
            # fifth of the passage: an adaptive integrator cannot step across
            # a force that switches on at once
            u = abs(t - t0) / (0.5 * (hi - lo)) if hi > lo else 0.0
            w = 1.0
            if u > 0.8:
                x = (1.0 - u) / 0.2
                w = x * x * x * (x * (6.0 * x - 15.0) + 10.0)
            p = self.position(k, t)
            gm = G * m * w
            for j in range(len(pos)):
                dx, dy, dz = p[0] - pos[j][0], p[1] - pos[j][1], p[2] - pos[j][2]
                d2 = dx * dx + dy * dy + dz * dz + 1e-6
                f = gm / (d2 * math.sqrt(d2))
                acc[j][0] += f * dx
                acc[j][1] += f * dy
                acc[j][2] += f * dz

    def remap(self, index):
        if self.s not in index:
            return None
        return PassingStars(index[self.s], self.stars, self.reach, self.origin, self.label,
                            self.step)

    def describe(self):
        n = len(self.stars)
        if not n:
            return "no passing stars"
        k = min(range(n), key=lambda i: sum(c * c for c in self.stars[i][1]))
        m, b, v, t0 = self.stars[k]
        bb = math.sqrt(sum(c * c for c in b))
        vv = math.sqrt(sum(c * c for c in v))
        text = ("%d passing star%s (closest: %.2g Msun, %.3g pc at %.3g km/s, t = %.4g yr)"
                % (n, "" if n == 1 else "s", m, bb / PC, vv / KMS, t0))
        if self.step:
            text += ", each an instant kick (impulse approximation)"
        return text


def sample_encounters(t_start, t_end, reach, rng, density=STAR_DENSITY,
                      sigma=SIGMA_V, sun_speed=SUN_PECULIAR, apex=None,
                      lo=0.08, hi=3.0):
    """Field stars passing within `reach` between t_start and t_end, as
    (mass, b, v, t0). The count is Poisson with mean
    n pi reach^2 <|v|> (t_end - t_start); speeds are weighted by |v|, the
    rate at which stars of that speed come by."""
    from .stellar import sample_imf
    apex = apex or galactic_axes()[1]              # the Sun moves roughly with rotation
    vs = tuple(sun_speed * c for c in apex)

    def draw_v():
        return tuple(rng.gauss(0.0, sigma) - vs[i] for i in range(3))

    probe = [math.sqrt(sum(c * c for c in draw_v())) for _ in range(2000)]
    mean_v = sum(probe) / len(probe)
    vmax = max(probe) * 1.2
    lam = density * math.pi * reach * reach * mean_v * (t_end - t_start)
    # Poisson count (Knuth for small means, normal above)
    if lam < 30:
        n, p, limit = 0, 1.0, math.exp(-lam)
        while True:
            p *= rng.random()
            if p < limit:
                break
            n += 1
    else:
        n = max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    masses = sample_imf("kroupa", n, lo, hi, seed=rng.randrange(2 ** 31))
    out = []
    for m in masses:
        while True:
            v = draw_v()
            speed = math.sqrt(sum(c * c for c in v))
            if rng.random() * vmax < speed:
                break
        u = _unit(v)
        # a direction perpendicular to v, at a random angle round it
        trial = (0.0, 0.0, 1.0) if abs(u[2]) < 0.9 else (1.0, 0.0, 0.0)
        e1 = _unit((u[1] * trial[2] - u[2] * trial[1], u[2] * trial[0] - u[0] * trial[2],
                    u[0] * trial[1] - u[1] * trial[0]))
        e2 = (u[1] * e1[2] - u[2] * e1[1], u[2] * e1[0] - u[0] * e1[2],
              u[0] * e1[1] - u[1] * e1[0])
        phi = rng.uniform(0.0, 2.0 * math.pi)
        bmag = reach * math.sqrt(rng.random())
        b = tuple(bmag * (math.cos(phi) * e1[i] + math.sin(phi) * e2[i]) for i in range(3))
        out.append((m, b, v, rng.uniform(t_start, t_end)))
    return out


def flyby(mass, closest, speed, t0, incoming=None, offset=None):
    """One star by design: it comes from direction `incoming` (default: from
    the -x side, in the ecliptic) and passes `closest` from the reference
    body, on the side given by `offset` (default: perpendicular to its path,
    in the ecliptic plane)."""
    d = _unit(incoming) if incoming else (-1.0, 0.0, 0.0)
    v = tuple(-speed * c for c in d)            # it moves away from where it came from
    u = tuple(-c for c in d)
    if offset:
        o = offset
    else:
        o = (-u[1], u[0], 0.0) if abs(u[2]) < 0.99 else (1.0, 0.0, 0.0)
    dot = sum(a * b for a, b in zip(o, u))
    o = _unit(tuple(o[i] - dot * u[i] for i in range(3)))
    b = tuple(closest * c for c in o)
    return (mass, b, v, t0)
