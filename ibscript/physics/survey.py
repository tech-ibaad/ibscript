"""What a real survey gets to see of a simulation.

A run is sampled where the integrator chose to stop; a telescope observes when
it can. This module turns one into the other:

* cadence: observations every so often (`every 3 day`), or at N random epochs
  (`epochs 40`), the way radial-velocity campaigns are scheduled;
* gaps: only at night (an eight-hour window each day, `nights`) and only while
  the target is above the horizon at night for part of the year
  (`season 6 month`);
* light travel time: a body further from us along the line of sight is seen
  later, by r.n / c (the Roemer delay); for a binary star it is minutes, for
  the Sun's wobble about the barycentre seconds;
* noise: a Gaussian error of given size on every measurement.

Positions and velocities between snapshots are filled in by cubic Hermite
interpolation, which is accurate to fourth order in the snapshot spacing, so
the observables (a transit's sharp edges included) are computed at the
observing times themselves, not interpolated from a coarser series.
"""
from __future__ import annotations

import bisect
import math

from ..errors import PhysicsError
from ..units import C

DAY = 1.0 / 365.25
NIGHT = 8.0 / 24.0               # of each day


def observing_times(t0, t1, every=None, epochs=None, rng=None, nights=False,
                    season=None):
    """The times observations are made: evenly spaced (those that fall in a
    gap are lost), N random epochs (all inside the windows, as a campaign
    schedules them), or None to keep the run's own snapshots."""
    if every is not None:
        if not every > 0.0:
            raise PhysicsError("the cadence must be positive")
        n = int(math.floor((t1 - t0) / every * (1.0 + 1e-12))) + 1
        if n > 2000000:
            raise PhysicsError("observing every %g days for %g yr is %d observations; "
                               "the limit is 2,000,000" % (every * 365.25, t1 - t0, n))
        return [t0 + k * every for k in range(n)]
    if epochs is not None:
        if epochs < 1 or epochs != int(epochs):
            raise PhysicsError("`epochs` needs a whole number, at least 1")
        if epochs > 2000000:
            raise PhysicsError("%d epochs is more than the limit of 2,000,000" % epochs)
        out = []
        for _ in range(1000 * int(epochs)):
            t = rng.uniform(t0, t1)
            if visible(t - t0, nights, season):
                out.append(t)
                if len(out) == epochs:
                    return sorted(out)
        raise PhysicsError("the observing windows leave almost no time to observe in")
    return None


def visible(t, nights=False, season=None):
    """Whether time t (yr since the start) falls in an observing window: the
    first eight hours of each day if `nights`, and the first `season` years
    of each year if a season is given."""
    if nights and (t / DAY) % 1.0 >= NIGHT:
        return False
    if season is not None and t % 1.0 >= season:
        return False
    return True


class Resampled:
    """A trajectory seen at other times: the parts of a nbody.Trajectory the
    observables read, interpolated between snapshots.

    With the run's force model at hand, the acceleration at each snapshot is
    worked out too, and positions follow the quintic Hermite curve through
    position, velocity and acceleration at both ends (error of order h^6),
    velocities its slope (h^5).
    Without it, the cubic through positions and velocities, and its slope.
    """

    def __init__(self, traj, times):
        self.system = traj.system
        self.names = traj.names
        self.radii = traj.radii
        self.masses = traj.masses
        self._src = traj
        self._force = getattr(traj, "force", None)
        self._acc = {}
        src_t = traj.times
        t_lo, t_hi = src_t[0], src_t[-1]
        self.times, self.pos, self.vel, self._snap = [], [], [], []
        for t in times:
            if t < t_lo - 1e-12 or t > t_hi + 1e-12:
                continue
            i = min(max(bisect.bisect_right(src_t, t) - 1, 0), max(len(src_t) - 2, 0))
            p, v = self._at(i, t)
            self.times.append(t)
            self.pos.append(p)
            self.vel.append(v)
            self._snap.append(i)

    def _accel(self, i):
        """The acceleration of every body at snapshot i, or None."""
        if i in self._acc:
            return self._acc[i]
        a = None
        f, traj = self._force, self._src
        if f is not None and len(traj.pos[i]) == getattr(f, "n", -1) \
                and not getattr(traj, "collisions", None):
            try:
                a = f.accel([list(r) for r in traj.pos[i]], [list(v) for v in traj.vel[i]],
                            traj.times[i])
                a = [list(row) for row in a]
            except Exception:
                a = None
        self._acc[i] = a
        return a

    def _at(self, i, t):
        traj = self._src
        times = traj.times
        if len(times) < 2:
            return traj.pos[0], traj.vel[0]
        t0, t1 = times[i], times[i + 1]
        p0, p1, v0, v1 = traj.pos[i], traj.pos[i + 1], traj.vel[i], traj.vel[i + 1]
        h = t1 - t0
        if not h > 0.0 or len(p0) != len(p1):
            near = i if t - t0 <= t1 - t else i + 1
            return traj.pos[near], traj.vel[near]
        u = (t - t0) / h
        a0, a1 = self._accel(i), self._accel(i + 1)
        pos, vel = [], []
        if a0 is not None and a1 is not None:
            u2, u3, u4, u5 = u * u, u ** 3, u ** 4, u ** 5
            # quintic Hermite basis (position)
            q0 = 1 - 10 * u3 + 15 * u4 - 6 * u5
            q1 = u - 6 * u3 + 8 * u4 - 3 * u5
            q2 = 0.5 * (u2 - 3 * u3 + 3 * u4 - u5)
            q3 = 10 * u3 - 15 * u4 + 6 * u5
            q4 = -4 * u3 + 7 * u4 - 3 * u5
            q5 = 0.5 * (u3 - 2 * u4 + u5)
            # ... and its slope, for the velocity: d/dt = (1/h) d/du
            e0 = (-30 * u2 + 60 * u3 - 30 * u4) / h
            e1 = 1 - 18 * u2 + 32 * u3 - 15 * u4
            e2 = 0.5 * (2 * u - 9 * u2 + 12 * u3 - 5 * u4) * h
            e3 = (30 * u2 - 60 * u3 + 30 * u4) / h
            e4 = -12 * u2 + 28 * u3 - 15 * u4
            e5 = 0.5 * (3 * u2 - 8 * u3 + 5 * u4) * h
            hh = h * h
            for b in range(len(p0)):
                pa, pb, va, vb, aa, ab = p0[b], p1[b], v0[b], v1[b], a0[b], a1[b]
                pos.append([q0 * pa[k] + q1 * h * va[k] + q2 * hh * aa[k]
                            + q3 * pb[k] + q4 * h * vb[k] + q5 * hh * ab[k]
                            for k in range(3)])
                vel.append([e0 * pa[k] + e1 * va[k] + e2 * aa[k]
                            + e3 * pb[k] + e4 * vb[k] + e5 * ab[k]
                            for k in range(3)])
            return pos, vel
        u2, u3 = u * u, u * u * u
        h00, h10, h01, h11 = 2 * u3 - 3 * u2 + 1, u3 - 2 * u2 + u, -2 * u3 + 3 * u2, u3 - u2
        d00, d10, d01, d11 = (6 * u2 - 6 * u) / h, 3 * u2 - 4 * u + 1, \
            (-6 * u2 + 6 * u) / h, 3 * u2 - 2 * u
        for a, b, va, vb in zip(p0, p1, v0, v1):
            pos.append([h00 * a[k] + h10 * h * va[k] + h01 * b[k] + h11 * h * vb[k]
                        for k in range(3)])
            vel.append([d00 * a[k] + d10 * va[k] + d01 * b[k] + d11 * vb[k]
                        for k in range(3)])
        return pos, vel

    def masses_at(self, i):
        return self._src.masses_at(self._snap[i])

    def body_index(self, name):
        return self._src.body_index(name)


def light_delay(traj, k, i, direction):
    """How much later than the barycentre body k is seen at sample i: minus
    its distance toward the observer, over c (yr)."""
    snap = traj.pos[i]
    masses = traj.masses_at(i)
    mtot = sum(masses)
    n = math.sqrt(sum(c * c for c in direction)) or 1.0
    d = [c / n for c in direction]
    if mtot > 0:
        bary = [sum(m * p[j] for m, p in zip(masses, snap)) / mtot for j in range(3)]
    else:
        bary = [0.0, 0.0, 0.0]
    toward = sum((snap[k][j] - bary[j]) * d[j] for j in range(3))
    return -toward / C


def add_noise(values, sigma, rng):
    if not sigma:
        return list(values)
    return [v + rng.gauss(0.0, sigma) for v in values]
