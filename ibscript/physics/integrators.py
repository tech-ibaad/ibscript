"""Time integrators.

Three families, because astrophysics asks for three different things:

*fixed-step symplectic* (`leapfrog`, `yoshida`, `pefrl`) - bounded energy error
over very long spans, cheap per step, but the step must resolve the closest
approach in the problem;

*adaptive* (`bs`, `dp54`) - error controlled to a tolerance you choose, so
eccentric orbits and close encounters look after themselves;

*Wisdom-Holman* (`whfast`) - splits the Hamiltonian into exact Kepler motion
about the dominant mass plus small interaction kicks, which is what makes
million-year planetary integrations affordable.

Each stepper owns its state; the driver in `nbody` asks for snapshots.
"""
from __future__ import annotations

import math

from ..errors import PhysicsError
from . import kepler
from . import fast
from .ias15 import IAS15
from .forces import G

try:                                        # pragma: no cover
    import numpy as _np
except Exception:                           # pragma: no cover
    _np = None


def _copy(v):
    return [list(r) for r in v]


class Stepper:
    name = "stepper"
    adaptive = False
    symplectic = False
    needs_velocity = True

    def __init__(self, force, dt=None, tolerance=None):
        self.force = force
        self.dt = dt
        self.tolerance = tolerance
        self.rejected = 0
        self.accepted = 0

    def begin(self, pos, vel, t0=0.0):
        self.pos = _copy(pos)
        self.vel = _copy(vel)
        self.t = t0

    def state(self):
        return self.pos, self.vel

    def step(self, dt):
        raise NotImplementedError


# --- fixed-step symplectic ------------------------------------------------
_W1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
_W0 = -(2.0 ** (1.0 / 3.0)) * _W1
YOSHIDA_C = (_W1 / 2, (_W0 + _W1) / 2, (_W0 + _W1) / 2, _W1 / 2)
YOSHIDA_D = (_W1, _W0, _W1, 0.0)
# Omelyan, Mryglod & Folk (2002); chi is -0.6626...E-01, not -0.6626...
PEFRL = (0.1786178958448091, -0.2123418310626054, -0.06626458266981849)


class Symplectic(Stepper):
    """Operator-split integrators built from drift and kick."""
    symplectic = True

    def __init__(self, force, dt=None, tolerance=None, scheme="leapfrog"):
        Stepper.__init__(self, force, dt, tolerance)
        self.scheme = scheme
        self.name = scheme
        self.order = {"euler": 1, "leapfrog": 2, "yoshida": 4, "pefrl": 4}[scheme]

    def begin(self, pos, vel, t0=0.0):
        Stepper.begin(self, pos, vel, t0)
        self._a = self.force.accel(self.pos, self.vel, self.t)

    def _kick(self, a, h):
        vel = self.vel
        for i in range(len(vel)):
            vel[i][0] += a[i][0] * h
            vel[i][1] += a[i][1] * h
            vel[i][2] += a[i][2] * h

    def _drift(self, h):
        pos, vel = self.pos, self.vel
        for i in range(len(pos)):
            pos[i][0] += vel[i][0] * h
            pos[i][1] += vel[i][1] * h
            pos[i][2] += vel[i][2] * h

    def step(self, dt):
        f = self.force
        if self.scheme == "euler":
            self._a = f.accel(self.pos, self.vel, self.t)
            self._kick(self._a, dt)
            self._drift(dt)
        elif self.scheme == "leapfrog":
            self._kick(self._a, 0.5 * dt)
            self._drift(dt)
            self._a = f.accel(self.pos, self.vel, self.t + dt)
            self._kick(self._a, 0.5 * dt)
        elif self.scheme == "yoshida":
            tt = self.t
            for c, d in zip(YOSHIDA_C, YOSHIDA_D):
                self._drift(c * dt)
                tt += c * dt
                if d:
                    self._a = f.accel(self.pos, self.vel, tt)
                    self._kick(self._a, d * dt)
        else:                                    # pefrl
            xi, lam, chi = PEFRL
            # each force is evaluated at the time its positions belong to,
            # which matters for forces that change in time (an engine)
            t1 = self.t + xi * dt
            t2 = t1 + chi * dt
            t3 = t2 + (1 - 2 * (chi + xi)) * dt
            t4 = t3 + chi * dt
            self._drift(xi * dt)
            self._a = f.accel(self.pos, self.vel, t1)
            self._kick(self._a, (1 - 2 * lam) * dt / 2)
            self._drift(chi * dt)
            self._a = f.accel(self.pos, self.vel, t2)
            self._kick(self._a, lam * dt)
            self._drift((1 - 2 * (chi + xi)) * dt)
            self._a = f.accel(self.pos, self.vel, t3)
            self._kick(self._a, lam * dt)
            self._drift(chi * dt)
            self._a = f.accel(self.pos, self.vel, t4)
            self._kick(self._a, (1 - 2 * lam) * dt / 2)
            self._drift(xi * dt)
        self.t += dt
        self.accepted += 1
        return dt, dt

    EVALS = {"euler": 1, "leapfrog": 1, "yoshida": 3, "pefrl": 4}

    def run_fast(self, dt, k):
        """k steps in the compiled core (pure point-mass gravity only)."""
        f = self.force
        a = self._a.tolist() if hasattr(self._a, "tolist") else self._a
        self.pos, self.vel, a = fast.symplectic(
            self.scheme, self.pos, self.vel, a, f.masses, f.soft2, G, f.frozen, dt, k)
        self._a = a
        for _ in range(k):
            self.t += dt
        self.accepted += k
        f.evaluations += k * self.EVALS[self.scheme]


# --- flat-vector helpers for the Runge-Kutta family -----------------------
def _flatten(pos, vel):
    y = []
    for r in pos:
        y.extend(r)
    for v in vel:
        y.extend(v)
    return y


def _unflatten(y, n):
    pos = [[y[3 * i], y[3 * i + 1], y[3 * i + 2]] for i in range(n)]
    off = 3 * n
    vel = [[y[off + 3 * i], y[off + 3 * i + 1], y[off + 3 * i + 2]] for i in range(n)]
    return pos, vel


class RKStepper(Stepper):
    def _deriv(self, t, y):
        n = self.n
        pos, vel = _unflatten(y, n)
        acc = self.force.accel(pos, vel, t)
        dy = [0.0] * (6 * n)
        off = 3 * n
        for i in range(n):
            dy[3 * i] = vel[i][0]
            dy[3 * i + 1] = vel[i][1]
            dy[3 * i + 2] = vel[i][2]
            dy[off + 3 * i] = acc[i][0]
            dy[off + 3 * i + 1] = acc[i][1]
            dy[off + 3 * i + 2] = acc[i][2]
        return dy

    def begin(self, pos, vel, t0=0.0):
        Stepper.begin(self, pos, vel, t0)
        self.n = len(pos)
        self.y = _flatten(self.pos, self.vel)

    def state(self):
        self.pos, self.vel = _unflatten(self.y, self.n)
        return self.pos, self.vel

    def _error_norm(self, y, ynew, err):
        rtol = self.tolerance
        atol = rtol * 1e-3
        worst = 0.0
        for i in range(len(y)):
            size = max(abs(y[i]), abs(ynew[i]))
            scale = atol + rtol * size
            if scale > 0.0:
                # a difference at the level of rounding is no error the step
                # size can cure: without this a tolerance near 1e-13 shrinks
                # the step until time itself stops advancing
                e = max(abs(err[i]) - 64.0 * 2.2e-16 * size, 0.0) / scale
                if e > worst:
                    worst = e
        return worst


class RK4Fixed(RKStepper):
    """Classical fixed-step Runge-Kutta. Accurate per step, but not symplectic,
    so its energy error grows secularly over long runs."""
    name = "rk4"
    order = 4

    def step(self, dt):
        y, t, m = self.y, self.t, len(self.y)
        k1 = self._deriv(t, y)
        y2 = [y[i] + 0.5 * dt * k1[i] for i in range(m)]
        k2 = self._deriv(t + 0.5 * dt, y2)
        y3 = [y[i] + 0.5 * dt * k2[i] for i in range(m)]
        k3 = self._deriv(t + 0.5 * dt, y3)
        y4 = [y[i] + dt * k3[i] for i in range(m)]
        k4 = self._deriv(t + dt, y4)
        self.y = [y[i] + (dt / 6.0) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i])
                  for i in range(m)]
        self.t = t + dt
        self.accepted += 1
        return dt, dt


# --- Dormand-Prince 5(4) --------------------------------------------------
_DP_C = (0.0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1.0, 1.0)
_DP_A = (
    (),
    (1 / 5,),
    (3 / 40, 9 / 40),
    (44 / 45, -56 / 15, 32 / 9),
    (19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729),
    (9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656),
    (35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84),
)
_DP_B5 = (35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0.0)
_DP_B4 = (5179 / 57600, 0.0, 7571 / 16695, 393 / 640, -92097 / 339200,
          187 / 2100, 1 / 40)


class DormandPrince54(RKStepper):
    """The classic adaptive Runge-Kutta. Cheap, robust, not symplectic."""
    name = "dp54"
    adaptive = True
    order = 5

    def step(self, dt):
        y, t, m = self.y, self.t, len(self.y)
        safety, minf, maxf = 0.9, 0.2, 5.0
        for _ in range(60):
            k = []
            for stage in range(7):
                if stage == 0:
                    ys = y
                else:
                    ys = list(y)
                    for j, a in enumerate(_DP_A[stage]):
                        if a:
                            kj = k[j]
                            for i in range(m):
                                ys[i] += dt * a * kj[i]
                k.append(self._deriv(t + _DP_C[stage] * dt, ys))
            ynew = list(y)
            err = [0.0] * m
            for j in range(7):
                b5, b4 = _DP_B5[j], _DP_B4[j]
                if b5 or b4:
                    kj = k[j]
                    for i in range(m):
                        ynew[i] += dt * b5 * kj[i]
                        err[i] += dt * (b5 - b4) * kj[i]
            e = self._error_norm(y, ynew, err)
            if e <= 1.0 or dt <= 0.0:
                self.y = ynew
                self.t = t + dt
                self.accepted += 1
                fac = safety * (1.0 / max(e, 1e-16)) ** 0.2
                return dt, dt * min(maxf, max(minf, fac))
            self.rejected += 1
            dt *= max(minf, safety * (1.0 / e) ** 0.2)
        raise PhysicsError("dp54 could not reach the requested tolerance; "
                           "try a looser `tolerance`")


# --- Gragg-Bulirsch-Stoer -------------------------------------------------
_BS_SEQ = (2, 4, 6, 8, 10, 12, 14, 16)


class BulirschStoer(RKStepper):
    """Modified midpoint plus Richardson extrapolation.

    Very high order when the solution is smooth, which makes it the right tool
    for close encounters and highly eccentric orbits.
    """
    name = "bs"
    adaptive = True
    order = 16

    def _mmid(self, t, y, dydt, H, nsub):
        m = len(y)
        h = H / nsub
        ym = list(y)
        yn = [y[i] + h * dydt[i] for i in range(m)]
        x = t + h
        dy = self._deriv(x, yn)
        for _ in range(2, nsub + 1):
            for i in range(m):
                swap = ym[i] + 2.0 * h * dy[i]
                ym[i] = yn[i]
                yn[i] = swap
            x += h
            dy = self._deriv(x, yn)
        return [0.5 * (ym[i] + yn[i] + h * dy[i]) for i in range(m)]

    def step(self, dt):
        y, t, m = self.y, self.t, len(self.y)
        floor = 1e-13 * max(1.0, abs(t))
        for _ in range(40):
            dydt = self._deriv(t, y)
            table = []
            for k, nsub in enumerate(_BS_SEQ):
                tk = self._mmid(t, y, dydt, dt, nsub)
                # Neville extrapolation in h^2 towards h = 0
                row = [tk]
                for j in range(1, k + 1):
                    ratio = (_BS_SEQ[k] / _BS_SEQ[k - j]) ** 2
                    prev, cur = table[k - 1][j - 1], row[j - 1]
                    row.append([cur[i] + (cur[i] - prev[i]) / (ratio - 1.0)
                                for i in range(m)])
                table.append(row)
                if k >= 2:
                    best = row[k]
                    err = [best[i] - row[k - 1][i] for i in range(m)]
                    e = self._error_norm(y, best, err)
                    if e <= 1.0 or (dt <= floor and k == len(_BS_SEQ) - 1):
                        self.y = best
                        self.t = t + dt
                        self.accepted += 1
                        expo = 1.0 / (2 * k + 1)
                        fac = 0.94 * (1.0 / max(e, 1e-18)) ** expo
                        return dt, dt * min(4.0, max(0.15, fac))
            self.rejected += 1
            dt *= 0.35
        raise PhysicsError("bs could not reach the requested tolerance; "
                           "try a looser `tolerance`")


# --- Wisdom-Holman --------------------------------------------------------
class WHFast(Stepper):
    """Wisdom-Holman mapping in democratic heliocentric coordinates.

    The Hamiltonian splits into exact Kepler motion of each body about the
    dominant mass, the (small) mutual interactions, and the momentum coupling
    of the central body.  Errors stay bounded and are O(m_planet / m_star)
    smaller than a plain leapfrog at the same step, which is why planetary
    systems are integrated this way.

    Non-Keplerian forces - oblateness, relativity, radiation, an external
    potential - are applied inside the interaction kick.
    """
    name = "whfast"
    symplectic = True
    order = 2

    def __init__(self, force, dt=None, tolerance=None, centre=None):
        Stepper.__init__(self, force, dt, tolerance)
        masses = force.masses
        if len(masses) < 2:
            raise PhysicsError("whfast needs at least two bodies")
        self.centre = centre if centre is not None else max(
            range(len(masses)), key=lambda i: masses[i])
        self.m = list(masses)
        self.mtot = sum(self.m)
        self.mu = G * self.m[self.centre]
        heaviest_other = max(m for i, m in enumerate(self.m) if i != self.centre)
        if heaviest_other > 0.1 * self.m[self.centre]:
            self.warning = ("whfast assumes one dominant mass; the heaviest "
                            "companion here is %.0f%% of it, so its error will "
                            "be large" % (100.0 * heaviest_other / self.m[self.centre]))
        else:
            self.warning = None

    def begin(self, pos, vel, t0=0.0):
        self.t = t0
        self.n = len(pos)
        c = self.centre
        self.q0 = list(pos[c])
        self.Q = [[pos[i][k] - pos[c][k] for k in range(3)] for i in range(self.n)]
        self.V = [list(vel[i]) for i in range(self.n)]
        ptot = [sum(self.m[i] * vel[i][k] for i in range(self.n)) for k in range(3)]
        self.vcom = [p / self.mtot for p in ptot]
        for i in range(self.n):
            for k in range(3):
                self.V[i][k] -= self.vcom[k]
        # `state` puts the centre of mass at rcom + vcom t, so rcom is where it
        # was at t = 0, not where it is now at t0
        self.rcom = [sum(self.m[i] * pos[i][k] for i in range(self.n)) / self.mtot
                     - self.vcom[k] * t0 for k in range(3)]
        self.Q[c] = [0.0, 0.0, 0.0]
        self.V[c] = [0.0, 0.0, 0.0]
        self._chi = [None] * self.n
        self._checks = 0
        self.closest_hill = float("inf")
        self.pos, self.vel = self.state()

    def state(self):
        """Rebuild inertial coordinates from the democratic heliocentric ones."""
        c, n, m = self.centre, self.n, self.m
        rcom = [self.rcom[k] + self.vcom[k] * (self.t - 0.0) for k in range(3)]
        shift = [sum(m[i] * self.Q[i][k] for i in range(n) if i != c) / self.mtot
                 for k in range(3)]
        q0 = [rcom[k] - shift[k] for k in range(3)]
        pos = [[q0[k] + self.Q[i][k] for k in range(3)] for i in range(n)]
        vsum = [sum(m[i] * self.V[i][k] for i in range(n) if i != c) for k in range(3)]
        vel = []
        for i in range(n):
            if i == c:
                vel.append([-vsum[k] / m[c] + self.vcom[k] for k in range(3)])
            else:
                vel.append([self.V[i][k] + self.vcom[k] for k in range(3)])
        pos[c] = list(q0)
        self.pos, self.vel = pos, vel
        return pos, vel

    def _kick(self, h, t=None):
        pos, vel = self.state()
        self.force.evaluations += 1
        acc = self.force.accel_interaction(pos, vel, self.centre,
                                           self.t if t is None else t)
        # Forces between the bodies leave the total momentum alone, and the
        # centre's velocity follows from it. A force from outside (a passing
        # star, the Galaxy, a potential) also moves the centre of mass: that
        # mean acceleration A goes to the centre of mass, and only what is
        # left, a_i - A, to the barycentric velocities. Otherwise each body
        # would feel the whole outside pull instead of the difference from
        # the star's.
        c, m = self.centre, self.m
        mean = [sum(m[i] * acc[i][k] for i in range(self.n)) / self.mtot
                for k in range(3)]
        if any(mean):
            for k in range(3):
                dv = mean[k] * h
                self.rcom[k] -= dv * self.t      # keep r_com(t) = rcom + vcom t continuous
                self.vcom[k] += dv
        for i in range(self.n):
            if i == c:
                continue
            for k in range(3):
                self.V[i][k] += (acc[i][k] - mean[k]) * h

    def _jump(self, h):
        c, m = self.centre, self.m
        s = [h * sum(m[i] * self.V[i][k] for i in range(self.n) if i != c) / m[c]
             for k in range(3)]
        for i in range(self.n):
            if i == c:
                continue
            for k in range(3):
                self.Q[i][k] += s[k]

    def _kepler(self, h):
        mu = self.mu
        for i in range(self.n):
            if i == self.centre:
                continue
            g = self._chi[i]
            if g is None:
                q, v = kepler.kepler_step(mu, self.Q[i], self.V[i], h)
                # seed the cache so later steps converge in a couple of passes
                _, _, chi = kepler.kepler_step(mu, self.Q[i], self.V[i], h, guess=0.0)
                self._chi[i] = chi
            else:
                q, v, chi = kepler.kepler_step(mu, self.Q[i], self.V[i], h, guess=g)
                self._chi[i] = chi
            self.Q[i] = list(q)
            self.V[i] = list(v)

    def _watch_encounters(self):
        """WHFast assumes clean Kepler orbits. Notice when that stops being true.

        Sampled rather than checked every step: a close approach lasts many
        steps, so this cannot miss one that matters.
        """
        m, c = self.m, self.centre
        for i in range(self.n):
            if i == c:
                continue
            ri = math.sqrt(sum(x * x for x in self.Q[i]))
            for j in range(i + 1, self.n):
                if j == c:
                    continue
                rj = math.sqrt(sum(x * x for x in self.Q[j]))
                hill = (((m[i] + m[j]) / (3.0 * m[c])) ** (1.0 / 3.0)
                        * 0.5 * (ri + rj))
                if hill <= 0:
                    continue
                d = math.sqrt(sum((self.Q[i][k] - self.Q[j][k]) ** 2
                                  for k in range(3)))
                self.closest_hill = min(self.closest_hill, d / hill)

    def run_fast(self, dt, k):
        """k steps in the compiled core (pure point-mass gravity only)."""
        self.Q, self.V, self._chi, self.closest_hill, self._checks = fast.whfast(
            self.m, self.centre, self.force.soft2, G, self.Q, self.V, self._chi, dt, k,
            self.closest_hill, self._checks)
        for _ in range(k):
            self.t += dt
        self.accepted += k
        self.force.evaluations += k

    def step(self, dt):
        # drift-kick-drift, as REBOUND does: the leading error term is half
        # that of kick-drift-kick, and it costs one force evaluation, not two
        self._kepler(0.5 * dt)
        self._jump(0.5 * dt)
        self._kick(dt, self.t + 0.5 * dt)
        self._jump(0.5 * dt)
        self._kepler(0.5 * dt)
        self.t += dt
        self.accepted += 1
        self._checks += 1
        if self.n > 2 and self._checks % 16 == 0:
            self._watch_encounters()
        return dt, dt


class Hybrid(Stepper):
    """Wisdom-Holman normally, Bulirsch-Stoer through close encounters.

    WHFast is far the cheaper way to carry a planetary system for a long time,
    but it assumes each body is on a clean Kepler orbit about the star and
    fails outright when two bodies meet.  This watches the mutual Hill radii
    and, for any step in which a pair comes within `r_crit` of them, integrates
    that whole step with the adaptive scheme instead, then hands back.

    The switch is a change of method, not a smooth change of Hamiltonian, so
    each encounter costs a small energy jump; away from encounters the error
    stays bounded as it would under plain WHFast.  `report forces` says how
    many steps were spent in encounter mode.
    """
    name = "hybrid"
    symplectic = True
    order = 2

    def __init__(self, force, dt=None, tolerance=None, r_crit=3.0):
        Stepper.__init__(self, force, dt, tolerance)
        self.r_crit = r_crit
        self.wh = WHFast(force, dt=dt)
        self.bs = BulirschStoer(force, dt=dt, tolerance=tolerance or 1e-11)
        self.centre = self.wh.centre
        self.warning = self.wh.warning
        self.encounter_steps = 0
        self.encounters = 0
        self._in_encounter = False
        self._active = self.wh

    def begin(self, pos, vel, t0=0.0):
        self.t = t0
        self.n = len(pos)
        self.wh.begin(pos, vel, t0)
        self._active = self.wh
        self._in_encounter = False

    def state(self):
        self.pos, self.vel = self._active.state()
        return self.pos, self.vel

    def _close(self, pos, vel, dt):
        """Is any pair within r_crit mutual Hill radii, now or within the step?"""
        m = self.force.masses
        c = self.centre
        mc = m[c]
        n = self.n
        for i in range(n):
            if i == c:
                continue
            ri = math.sqrt(sum((pos[i][k] - pos[c][k]) ** 2 for k in range(3)))
            for j in range(i + 1, n):
                if j == c:
                    continue
                rj = math.sqrt(sum((pos[j][k] - pos[c][k]) ** 2 for k in range(3)))
                hill = (((m[i] + m[j]) / (3.0 * mc)) ** (1.0 / 3.0)
                        * 0.5 * (ri + rj))
                reach = self.r_crit * hill
                dx = [pos[i][k] - pos[j][k] for k in range(3)]
                d2 = dx[0] ** 2 + dx[1] ** 2 + dx[2] ** 2
                if d2 <= reach * reach:
                    return True
                dv = [vel[i][k] - vel[j][k] for k in range(3)]
                v2 = dv[0] ** 2 + dv[1] ** 2 + dv[2] ** 2
                if v2 > 0.0 and dt > 0.0:
                    tau = -(dx[0] * dv[0] + dx[1] * dv[1] + dx[2] * dv[2]) / v2
                    if 0.0 < tau < dt:
                        closest = sum((dx[k] + dv[k] * tau) ** 2 for k in range(3))
                        if closest <= reach * reach:
                            return True
        return False

    def _switch_to(self, target):
        if self._active is target:
            return
        pos, vel = self._active.state()
        target.begin(pos, vel, self.t)
        self._active = target

    def step(self, dt):
        pos, vel = self._active.state()
        close = self._close(pos, vel, dt)
        if close:
            if not self._in_encounter:
                self.encounters += 1
                self._in_encounter = True
            self._switch_to(self.bs)
            # the adaptive scheme chooses its own sub-steps; drive it to the
            # end of this step so the two methods stay on the same clock
            end = self.t + dt
            guard = 0
            while self.bs.t < end - 1e-14 * max(abs(end), 1.0):
                remaining = end - self.bs.t
                trial = min(getattr(self, "_bs_dt", remaining), remaining)
                used, self._bs_dt = self.bs.step(trial)
                guard += 1
                if guard > 10000:
                    raise PhysicsError(
                        "the encounter integrator made no progress",
                        hint="loosen `tolerance`, or give the bodies a radius "
                             "and turn on `collisions`")
            self.encounter_steps += 1
        else:
            self._in_encounter = False
            self._bs_dt = dt
            self._switch_to(self.wh)
            self.wh.step(dt)
        self.t += dt
        self.accepted += 1
        self.rejected = self.bs.rejected
        return dt, dt


SCHEMES = {
    "euler": lambda f, **kw: Symplectic(f, scheme="euler", **kw),
    "leapfrog": lambda f, **kw: Symplectic(f, scheme="leapfrog", **kw),
    "verlet": lambda f, **kw: Symplectic(f, scheme="leapfrog", **kw),
    "kdk": lambda f, **kw: Symplectic(f, scheme="leapfrog", **kw),
    "yoshida": lambda f, **kw: Symplectic(f, scheme="yoshida", **kw),
    "yoshida4": lambda f, **kw: Symplectic(f, scheme="yoshida", **kw),
    "pefrl": lambda f, **kw: Symplectic(f, scheme="pefrl", **kw),
    "rk4": RK4Fixed,
    "dp54": DormandPrince54,
    "rk45": DormandPrince54,
    "bs": BulirschStoer,
    "bulirsch": BulirschStoer,
    "whfast": WHFast,
    "wh": WHFast,
    "hybrid": Hybrid,
    "mercurius": Hybrid,
    "ias15": IAS15,
}
ADAPTIVE = {"dp54", "rk45", "bs", "bulirsch", "ias15"}
