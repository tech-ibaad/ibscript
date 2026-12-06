"""IAS15: a 15th-order adaptive integrator (Rein & Spiegel 2015, MNRAS 446, 1424).

The acceleration over a step is written as a polynomial in the step fraction
tau and pinned down at the seven Gauss-Radau nodes by predictor-corrector
iteration, which converges to machine precision for smooth forces. The step
then grows or shrinks so that the last polynomial coefficient stays at the
size of the rounding error, which makes the scheme accurate to machine
precision over long runs and through close encounters, with nothing to tune.

The nodes and the conversion between the Newton (divided-difference) and
power-series forms of the polynomial are computed here from first principles
rather than copied as tables.
"""
from __future__ import annotations

import math

from ..errors import PhysicsError
from . import fast as _fast
from .forces import G as _G

_ORDER = 7                       # polynomial terms beyond a0


def _legendre(n, x):
    """P_n(x) and P_n'(x) by the three-term recurrence."""
    p0, p1 = 1.0, x
    if n == 0:
        return 1.0, 0.0
    for k in range(2, n + 1):
        p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
    dp = n * (x * p1 - p0) / (x * x - 1.0)
    return p1, dp


def _radau_nodes(n=8):
    """The n Gauss-Radau nodes on [0, 1] that include 0: the endpoint, and the
    roots of (P_{n-1} + P_n) / (1 + x) mapped from [-1, 1]."""
    roots = []
    for k in range(1, n):
        # Chebyshev-Radau starting guesses, then Newton on P_{n-1} + P_n
        x = -math.cos(2.0 * math.pi * k / (2 * n - 1))
        for _ in range(100):
            a, da = _legendre(n - 1, x)
            b, db = _legendre(n, x)
            f, df = a + b, da + db
            step = f / df
            x -= step
            if abs(step) < 1e-17:
                break
        roots.append(x)
    return [0.0] + sorted((r + 1.0) / 2.0 for r in roots)


H = _radau_nodes()               # H[0] = 0, then seven interior nodes


def _newton_to_power():
    """C[k][j]: the coefficient of tau^(k+1) in the Newton basis polynomial
    phi_j(tau) = tau * prod_{i=1..j} (tau - H[i]), for j, k = 0..6."""
    C = [[0.0] * _ORDER for _ in range(_ORDER)]
    for j in range(_ORDER):
        poly = [1.0]                              # coefficients of prod (tau - H[i])
        for i in range(1, j + 1):
            nxt = [0.0] * (len(poly) + 1)
            for d, c in enumerate(poly):
                nxt[d + 1] += c
                nxt[d] -= c * H[i]
            poly = nxt
        for d, c in enumerate(poly):              # times tau: degree d -> d + 1
            C[d][j] = c
    return C


C = _newton_to_power()
_BINOM = [[math.comb(n, k) for k in range(9)] for n in range(9)]


class IAS15:
    G = _G
    name = "ias15"
    adaptive = True
    symplectic = False
    order = 15
    SAFETY = 0.25                # reject a step that should have been 4x shorter
    MAX_ITER = 12

    def __init__(self, force, dt=None, tolerance=None):
        self.force = force
        self.dt = dt
        self.tolerance = tolerance or 1e-9      # REBOUND's epsilon
        self.rejected = 0
        self.accepted = 0
        self.iterations = 0
        self._planned = None

    def begin(self, pos, vel, t0=0.0):
        self.n = len(pos)
        self.x = [c for row in pos for c in row]
        self.v = [c for row in vel for c in row]
        self.cx = [0.0] * len(self.x)           # compensated-summation residues
        self.cv = [0.0] * len(self.v)
        self.t = t0
        m = 3 * self.n
        self.g = [[0.0] * m for _ in range(_ORDER)]
        self.b = [[0.0] * m for _ in range(_ORDER)]
        self.a0 = self._accel(self.x, self.v, t0)
        self.pos, self.vel = self.state()
        # the first step: a small fraction of the shortest two-body timescale.
        # Starting from a long step is not safe: on a nearly radial orbit the
        # predictor-corrector can converge on a wrong solution whose error
        # estimate still looks small
        guess = self._timescale(pos, vel) / 100.0
        if self.dt:
            guess = min(guess, self.dt)
        self._planned = guess if math.isfinite(guess) and guess > 0 else self.dt

    def _timescale(self, pos, vel):
        masses = getattr(self.force, "masses", None)
        n = len(pos)
        best = float("inf")
        for i in range(n):
            for j in range(i):
                d = [pos[i][k] - pos[j][k] for k in range(3)]
                r = math.sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
                if r == 0.0:
                    continue
                dv = [vel[i][k] - vel[j][k] for k in range(3)]
                w = math.sqrt(dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2])
                if w > 0:
                    best = min(best, r / w)
                if masses is not None:
                    mu = self.G * (masses[i] + masses[j])
                    if mu > 0:
                        best = min(best, math.sqrt(r ** 3 / mu))
            if n > 200 and i > 200:
                break                     # a guess: the first pairs are enough
        return best

    def state(self):
        n = self.n
        pos = [self.x[3 * i:3 * i + 3] for i in range(n)]
        vel = [self.v[3 * i:3 * i + 3] for i in range(n)]
        return pos, vel

    def _accel(self, x, v, t):
        n = self.n
        pos = [x[3 * i:3 * i + 3] for i in range(n)]
        vel = [v[3 * i:3 * i + 3] for i in range(n)]
        a = self.force.accel(pos, vel, t)
        if hasattr(a, "tolist"):
            a = a.tolist()
        return [c for row in a for c in row]

    def _predict(self, h, dt):
        """Position and velocity at fraction h of the step from the current b."""
        x0, v0, a0, b = self.x, self.v, self.a0, self.b
        m = len(x0)
        hp = [h ** (k + 2) for k in range(_ORDER + 1)]     # h^2 .. h^9
        xs, vs = [0.0] * m, [0.0] * m
        for i in range(m):
            sx = a0[i] * hp[0] / 2.0
            sv = a0[i] * h
            for k in range(_ORDER):
                bk = b[k][i]
                sx += bk * hp[k + 1] / ((k + 2) * (k + 3))
                sv += bk * hp[k] / (k + 2)
            xs[i] = x0[i] + v0[i] * h * dt + sx * dt * dt - self.cx[i]
            vs[i] = v0[i] + sv * dt - self.cv[i]
        return xs, vs

    def _try(self, dt):
        """Converge the predictor-corrector for one step of length dt. Returns
        the error estimate |b6| / |a|."""
        m = len(self.x)
        g, b, a0 = self.g, self.b, self.a0
        # g from the current (predicted) b: invert the triangular C
        for j in range(_ORDER - 1, -1, -1):
            for i in range(m):
                s = b[j][i]
                for k in range(j + 1, _ORDER):
                    s -= C[j][k] * g[k][i]
                g[j][i] = s / C[j][j]
        previous = float("inf")
        for it in range(self.MAX_ITER):
            self.iterations += 1
            b6_old = list(b[_ORDER - 1])
            for n in range(1, 8):
                h = H[n]
                xs, vs = self._predict(h, dt)
                a = self._accel(xs, vs, self.t + h * dt)
                gn = g[n - 1]
                for i in range(m):
                    r = (a[i] - a0[i]) / h
                    for j in range(1, n):
                        r = (r - g[j - 1][i]) / (h - H[j])
                    gn[i] = r
                # power-series coefficients from the Newton ones
                for k in range(_ORDER):
                    row = C[k]
                    bk = b[k]
                    for i in range(m):
                        s = 0.0
                        for j in range(k, _ORDER):
                            s += row[j] * g[j][i]
                        bk[i] = s
            amax = max(abs(c) for c in a0) or 1.0
            change = max(abs(b[_ORDER - 1][i] - b6_old[i]) for i in range(m)) / amax
            if not math.isfinite(change):
                raise PhysicsError(
                    "ias15 broke down at t = %g yr: the forces became infinite" % self.t,
                    hint="two bodies may have collided; add `collisions` or `softening`")
            if change < 1e-16 or (it >= 2 and change >= previous):
                break
            previous = change
        amax = max(abs(c) for c in a0) or 1.0
        return max(abs(c) for c in b[_ORDER - 1]) / amax

    def step(self, dt):
        if dt <= 0:
            raise PhysicsError("ias15 was asked for a non-positive step")
        if self._planned and dt != self._planned:
            r = dt / self._planned            # the loop shortened the step
            for k in range(_ORDER):
                f = r ** (k + 1)
                self.b[k] = [c * f for c in self.b[k]]
        saved_b = [list(r) for r in self.b]
        while True:
            self._try(dt)
            new = self._next_step(dt)
            if new < dt * self.SAFETY:
                # too ambitious: retry the same step, shorter
                self.rejected += 1
                self.b = [list(r) for r in saved_b]
                self.g = [[0.0] * len(self.x) for _ in range(_ORDER)]
                dt = new
                if dt < 1e-14 * max(1.0, abs(self.t)):
                    raise PhysicsError(
                        "ias15 needed a step below 1e-14 yr at t = %g yr" % self.t,
                        hint="usually a collision between point masses; add "
                             "`collisions` with radii, or `softening`")
                continue
            break
        self._finish(dt)
        if new < 1e-14 * max(1.0, abs(self.t)):
            # the next step would not move the clock: a point-mass collision
            raise PhysicsError(
                "ias15 needed a step below 1e-14 yr at t = %g yr" % self.t,
                hint="usually a collision between point masses; add "
                     "`collisions` with radii, or `softening`")
        new = min(new, dt / self.SAFETY)
        self._extrapolate(new / dt)
        self._planned = new
        self.accepted += 1
        return dt, new

    def _next_step(self, dt):
        """The step that the converged polynomial asks for next.

        Pham, Rein & Spiegel (2024), REBOUND's default since version 4: for
        each body, a timescale from its acceleration and the first two
        derivatives at the end of the step,

            tau^2 = 2 |a|^2 / (|a'|^2 + |a| |a''|),

        and the next step is dt * min(tau) * (7! eps)^(1/7), with tau^2 never
        below |a'|^2 / |a''|^2 (see below). Unlike the older
        |b6| / |a| it uses well-determined low derivatives, so rounding cannot
        hold it down: that older estimate stalls at about 1e-9 for a satellite
        near a planet that is itself an AU from the origin."""
        a0, b = self.a0, self.b
        best = float("inf")
        # A body pulled equally every way (the remnant at the centre of a
        # ring of collision debris) has an acceleration made of rounding
        # error, whose wild derivatives would demand ever shorter steps; a
        # body pulled 1e10 times less than the hardest-pulled one cannot set
        # the step, so it is left out.
        floor = 1e-20 * max(a0[k] * a0[k] for k in range(len(a0))) if a0 else 0.0
        for i in range(self.n):
            y2 = y3 = y4 = 0.0
            for k in range(3 * i, 3 * i + 3):
                b0, b1, b2, b3, b4, b5, b6 = (b[0][k], b[1][k], b[2][k], b[3][k],
                                              b[4][k], b[5][k], b[6][k])
                end = a0[k] + b0 + b1 + b2 + b3 + b4 + b5 + b6
                d1 = b0 + 2 * b1 + 3 * b2 + 4 * b3 + 5 * b4 + 6 * b5 + 7 * b6
                d2 = 2 * b1 + 6 * b2 + 12 * b3 + 20 * b4 + 30 * b5 + 42 * b6
                y2 += end * end
                y3 += d1 * d1
                y4 += d2 * d2
            if not (y4 > 0.0 and math.isfinite(y4)):
                continue                   # no curvature: a body nothing pulls
            if y2 + y3 + y4 < floor:
                continue
            tau2 = 2.0 * y2 / (y3 + math.sqrt(y4 * y2))
            # where a body's acceleration passes through zero (the middle
            # body of the figure-eight, by symmetry) that ratio goes to zero
            # with it; the timescale of the derivative stays finite
            tau2 = max(tau2, y3 / y4)
            if tau2 < best:
                best = tau2
        if not (best < float("inf")) or not math.isfinite(best):
            return dt / self.SAFETY
        return math.sqrt(best) * dt * (self.tolerance * 5040.0) ** (1.0 / 7.0)

    def run_until(self, t_end):
        """Step to t_end in the compiled core (pure point-mass gravity)."""
        rc = _fast.ias15(self, t_end)
        if rc == 2:
            raise PhysicsError(
                "ias15 needed a step below 1e-14 yr near t = %g yr" % self.t,
                hint="usually a collision between point masses; add `collisions` "
                     "with radii, or `softening`")
        if rc:
            raise PhysicsError(
                "ias15 broke down near t = %g yr: the forces became infinite" % self.t,
                hint="two bodies may have collided; add `collisions` or `softening`")
        self.pos, self.vel = self.state()

    def _finish(self, dt):
        """Advance x and v to the end of the step with compensated sums."""
        x, v, a0, b = self.x, self.v, self.a0, self.b
        for i in range(len(x)):
            dx = dt * v[i] + dt * dt * (a0[i] / 2.0 + sum(
                b[k][i] / ((k + 2) * (k + 3)) for k in range(_ORDER)))
            dv = dt * (a0[i] + sum(b[k][i] / (k + 2) for k in range(_ORDER)))
            # Kahan summation: cx holds what the addition lost (true = x - cx)
            y = dx - self.cx[i]
            s = x[i] + y
            self.cx[i] = (s - x[i]) - y
            x[i] = s
            y = dv - self.cv[i]
            s = v[i] + y
            self.cv[i] = (s - v[i]) - y
            v[i] = s
        self.t += dt
        self.a0 = self._accel(self.x, self.v, self.t)
        self.pos, self.vel = self.state()

    def _extrapolate(self, q):
        """Predict the next step's polynomial from this one, shifted to start
        at tau = 1 and rescaled by q = dt_next / dt."""
        b = self.b
        m = len(self.x)
        new = [[0.0] * m for _ in range(_ORDER)]
        for p in range(1, _ORDER + 1):            # coefficient of tau'^p
            qp = q ** p
            for k in range(p - 1, _ORDER):        # b_k multiplies (1 + q tau')^(k+1)
                coef = _BINOM[k + 1][p] * qp
                bk = b[k]
                out = new[p - 1]
                for i in range(m):
                    out[i] += coef * bk[i]
        self.b = new
