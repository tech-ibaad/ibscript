"""The force model: everything that can pull on a body.

One object gathers Newtonian gravity (direct or tree), oblateness, the
first-order post-Newtonian correction, radiation pressure with
Poynting-Robertson drag, and any number of smooth external potentials, and
hands the integrators a single `accel(pos, vel, t)`.

Accelerations that depend on velocity (relativity, radiation drag) make the
symplectic integrators only approximately symplectic; the adaptive ones handle
them exactly.  `simulate` says so when it matters.
"""
from __future__ import annotations

import math

from ..units import C, G

try:                                       # pragma: no cover
    import numpy as _np
except Exception:                          # pragma: no cover
    _np = None

NUMPY_MIN_BODIES = 12
C2 = C * C


# --- Newtonian ------------------------------------------------------------
def newtonian_py(pos, masses, soft2, acc):
    n = len(masses)
    for i in range(n):
        xi, yi, zi = pos[i][0], pos[i][1], pos[i][2]
        mi = masses[i]
        for j in range(i + 1, n):
            dx = pos[j][0] - xi
            dy = pos[j][1] - yi
            dz = pos[j][2] - zi
            r2 = dx * dx + dy * dy + dz * dz + soft2
            inv = 1.0 / (r2 * math.sqrt(r2))
            fi = G * masses[j] * inv
            fj = G * mi * inv
            acc[i][0] += fi * dx
            acc[i][1] += fi * dy
            acc[i][2] += fi * dz
            acc[j][0] -= fj * dx
            acc[j][1] -= fj * dy
            acc[j][2] -= fj * dz
    return acc


# an N x N x 3 array of 8-byte floats is 24 N^2 bytes, which stops being
# reasonable somewhere above a few thousand bodies; work in row blocks instead
_CHUNK_BYTES = 64 << 20


from . import fast as _fast
from .spacecraft import shadow_factor


def newtonian_np(pos, masses, soft2):
    n = len(masses)
    rows = max(1, min(n, int(_CHUNK_BYTES // (24 * max(n, 1)))))
    if rows >= n:
        d = pos[_np.newaxis, :, :] - pos[:, _np.newaxis, :]
        r2 = (d * d).sum(-1) + soft2
        _np.fill_diagonal(r2, _np.inf)
        inv = r2 ** -1.5
        return G * (d * (masses[_np.newaxis, :, _np.newaxis]
                         * inv[:, :, _np.newaxis])).sum(1)
    out = _np.empty((n, 3))
    for start in range(0, n, rows):
        stop = min(start + rows, n)
        d = pos[_np.newaxis, :, :] - pos[start:stop, _np.newaxis, :]
        r2 = (d * d).sum(-1) + soft2
        for k in range(start, stop):
            r2[k - start, k] = _np.inf
        inv = r2 ** -1.5
        out[start:stop] = G * (d * (masses[_np.newaxis, :, _np.newaxis]
                                    * inv[:, :, _np.newaxis])).sum(1)
    return out


def newtonian_potential(pos, masses, soft2=0.0):
    n = len(masses)
    if _np is not None and n >= NUMPY_MIN_BODIES:
        p = _np.asarray(pos, dtype=float)
        m = _np.asarray(masses, dtype=float)
        rows = max(1, min(n, int(_CHUNK_BYTES // (24 * max(n, 1)))))
        total = 0.0
        for start in range(0, n, rows):
            stop = min(start + rows, n)
            d = p[_np.newaxis, :, :] - p[start:stop, _np.newaxis, :]
            r = _np.sqrt((d * d).sum(-1) + soft2)
            for k in range(start, stop):
                r[k - start, k] = _np.inf
            total += float((m[start:stop, None] * m[None, :] / r).sum())
        return -G * 0.5 * total
    u = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            dx = pos[j][0] - pos[i][0]
            dy = pos[j][1] - pos[i][1]
            dz = pos[j][2] - pos[i][2]
            u -= G * masses[i] * masses[j] / math.sqrt(dx * dx + dy * dy + dz * dz + soft2)
    return u


# --- oblateness -----------------------------------------------------------
def j2_accel(pos, masses, oblate, acc):
    """a = -(3 J2 G M R^2)/(2 r^4) [ (1 - 5s^2) rhat + 2 s phat ],  s = rhat.phat"""
    n = len(masses)
    for i, j2, radius, pole in oblate:
        back = [0.0, 0.0, 0.0]
        pref0 = -1.5 * j2 * G * masses[i] * radius * radius
        for k in range(n):
            if k == i:
                continue
            dx = pos[k][0] - pos[i][0]
            dy = pos[k][1] - pos[i][1]
            dz = pos[k][2] - pos[i][2]
            r2 = dx * dx + dy * dy + dz * dz
            if r2 == 0.0:
                continue
            r = math.sqrt(r2)
            hx, hy, hz = dx / r, dy / r, dz / r
            s = hx * pole[0] + hy * pole[1] + hz * pole[2]
            pref = pref0 / (r2 * r2)
            c1 = 1.0 - 5.0 * s * s
            ax = pref * (c1 * hx + 2.0 * s * pole[0])
            ay = pref * (c1 * hy + 2.0 * s * pole[1])
            az = pref * (c1 * hz + 2.0 * s * pole[2])
            acc[k][0] += ax
            acc[k][1] += ay
            acc[k][2] += az
            back[0] += masses[k] * ax
            back[1] += masses[k] * ay
            back[2] += masses[k] * az
        acc[i][0] -= back[0] / masses[i]
        acc[i][1] -= back[1] / masses[i]
        acc[i][2] -= back[2] / masses[i]
    return acc


def j2_potential(pos, masses, oblate):
    u = 0.0
    for i, j2, radius, pole in oblate:
        for k in range(len(masses)):
            if k == i:
                continue
            d = [pos[k][c] - pos[i][c] for c in range(3)]
            r = math.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2)
            if r == 0:
                continue
            s = (d[0] * pole[0] + d[1] * pole[1] + d[2] * pole[2]) / r
            u += (G * masses[i] * masses[k] * j2 * radius * radius *
                  (3.0 * s * s - 1.0) / (2.0 * r ** 3))
    return u


# --- first-order post-Newtonian ------------------------------------------
def gr_accel(pos, vel, masses, sources, acc):
    """1PN correction between each `source` and every other body.

    Each pair is the two-body problem at first post-Newtonian order, in
    harmonic gauge (Kidder 1995, PRD 52, 821, eq. 2.2b): with M the pair's
    total mass, eta = m_s m_k / M^2, n = r/|r| and rdot = n.v,

        a = GM/(c^2 r^2) [ (2(2 + eta) GM/r - (1 + 3 eta) v^2 + 1.5 eta rdot^2) n
                           + 2 (2 - eta) rdot v ]

    shared between the two in inverse proportion to their masses. It gives
    the apsidal advance 6 pi GM / (c^2 a (1-e^2)) per orbit for any mass
    ratio (4.23 deg/yr for the Hulse-Taylor pulsar), and for a light body it
    is the familiar GM/(c^2 r^3) [(4GM/r - v^2) r + 4 (r.v) v]. Pairs that
    do not include a source get no correction: this is not the full EIH
    problem.
    """
    n = len(masses)
    for s in sources:
        ms = masses[s]
        for k in range(n):
            if k == s:
                continue
            mk = masses[k]
            m = ms + mk
            if not m > 0.0:
                continue
            rx = pos[k][0] - pos[s][0]
            ry = pos[k][1] - pos[s][1]
            rz = pos[k][2] - pos[s][2]
            r2 = rx * rx + ry * ry + rz * rz
            if r2 == 0.0:
                continue
            vx = vel[k][0] - vel[s][0]
            vy = vel[k][1] - vel[s][1]
            vz = vel[k][2] - vel[s][2]
            r = math.sqrt(r2)
            gm = G * m
            eta = ms * mk / (m * m)
            v2 = vx * vx + vy * vy + vz * vz
            rdot = (rx * vx + ry * vy + rz * vz) / r
            pref = gm / (C2 * r2)
            cn = (2.0 * (2.0 + eta) * gm / r - (1.0 + 3.0 * eta) * v2
                  + 1.5 * eta * rdot * rdot) / r
            cv = 2.0 * (2.0 - eta) * rdot
            ax = pref * (cn * rx + cv * vx)
            ay = pref * (cn * ry + cv * vy)
            az = pref * (cn * rz + cv * vz)
            fk, fs = ms / m, mk / m
            acc[k][0] += fk * ax
            acc[k][1] += fk * ay
            acc[k][2] += fk * az
            acc[s][0] -= fs * ax
            acc[s][1] -= fs * ay
            acc[s][2] -= fs * az
    return acc


# --- radiation pressure and Poynting-Robertson drag ----------------------
def radiation_accel(pos, vel, masses, sources, betas, acc, occulters=(),
                    source_radii=None):
    """Burns, Lamy & Soter (1979):

        a = beta GM / r^2 [ (1 - rdot/c) rhat - v/c ]

    The first term is radiation pressure, the rest is the drag that spirals
    dust inwards on a timescale of about 400 a^2 / beta years. Bodies with a
    radius cast shadows: behind one, the force falls in proportion to the part
    of the source's disc that is hidden.
    """
    for k, beta in betas.items():
        if beta == 0.0:
            continue
        for s in sources:
            lit = 1.0
            if occulters:
                lit = shadow_factor(pos[k], pos[s], (source_radii or {}).get(s, 0.0),
                                    occulters, pos, (k, s))
                if lit == 0.0:
                    continue
            gm = G * masses[s]
            rx = pos[k][0] - pos[s][0]
            ry = pos[k][1] - pos[s][1]
            rz = pos[k][2] - pos[s][2]
            r2 = rx * rx + ry * ry + rz * rz
            if r2 == 0.0:
                continue
            r = math.sqrt(r2)
            hx, hy, hz = rx / r, ry / r, rz / r
            vx = vel[k][0] - vel[s][0]
            vy = vel[k][1] - vel[s][1]
            vz = vel[k][2] - vel[s][2]
            rdot = hx * vx + hy * vy + hz * vz
            pref = beta * gm / r2 * lit
            f = 1.0 - rdot / C
            acc[k][0] += pref * (f * hx - vx / C)
            acc[k][1] += pref * (f * hy - vy / C)
            acc[k][2] += pref * (f * hz - vz / C)
    return acc


# --- equilibrium tides ----------------------------------------------------
def tidal_accel(pos, vel, masses, tidal, spins, acc, torques=None):
    """Equilibrium tides with a lag (Mignard 1979; Hut 1981).

    For the tide raised on body i by body j, at separation r,

        F_c = -3 k2 G m_j^2 R^5 / r^7  * rhat                 (the static bulge)
        F_d = -(3 k2 dt G m_j^2 R^5 / r^10)
              * [ 2 r (r.v) + r^2 ( r x Omega + v ) ]          (the lag)

    The static part precesses the apsides; the lagged part exchanges angular
    momentum between spin and orbit, which is what circularises close orbits
    and pushes the Moon away from the Earth.  The reaction torque is applied
    to the spinning body, so total angular momentum is conserved.
    """
    n = len(masses)
    for slot, (i, k2, radius, lag, quality, _alpha) in enumerate(tidal):
        if k2 <= 0.0 or radius <= 0.0:
            continue
        omega = spins[slot]
        pref_i = 3.0 * k2 * G * radius ** 5
        for j in range(n):
            if j == i:
                continue
            rx = pos[j][0] - pos[i][0]
            ry = pos[j][1] - pos[i][1]
            rz = pos[j][2] - pos[i][2]
            r2 = rx * rx + ry * ry + rz * rz
            if r2 == 0.0:
                continue
            r = math.sqrt(r2)
            vx = vel[j][0] - vel[i][0]
            vy = vel[j][1] - vel[i][1]
            vz = vel[j][2] - vel[i][2]
            mj2 = masses[j] * masses[j]

            # the static bulge: an extra inward pull on j
            fc = -pref_i * mj2 / (r2 * r2 * r2 * r)
            fx, fy, fz = fc * rx / r, fc * ry / r, fc * rz / r

            # the lag, as a time or as a quality factor at the tidal frequency
            if lag:
                delta_t = lag
            elif quality:
                mean_motion = math.sqrt(G * (masses[i] + masses[j]) / (r2 * r))
                spin_along = ((omega[0] * (ry * vz - rz * vy)
                               + omega[1] * (rz * vx - rx * vz)
                               + omega[2] * (rx * vy - ry * vx))
                              / max(math.sqrt((ry * vz - rz * vy) ** 2
                                              + (rz * vx - rx * vz) ** 2
                                              + (rx * vy - ry * vx) ** 2), 1e-300))
                # The dominant semidiurnal frequency is 2|Omega - n|, but that
                # goes to zero at synchronous rotation and would send the lag to
                # infinity.  The eccentricity tides run at about n, so floor it
                # there; for a fast rotator like the Earth this changes nothing.
                freq = max(2.0 * abs(spin_along - mean_motion), mean_motion)
                if freq <= 0.0:
                    continue
                delta_t = 1.0 / (quality * freq)
            else:
                continue

            rv = rx * vx + ry * vy + rz * vz
            # r x Omega
            cx = ry * omega[2] - rz * omega[1]
            cy = rz * omega[0] - rx * omega[2]
            cz = rx * omega[1] - ry * omega[0]
            pref_d = -pref_i * delta_t * mj2 / (r2 ** 5)
            dx = pref_d * (2.0 * rx * rv + r2 * (cx + vx))
            dy = pref_d * (2.0 * ry * rv + r2 * (cy + vy))
            dz = pref_d * (2.0 * rz * rv + r2 * (cz + vz))
            fx += dx
            fy += dy
            fz += dz

            acc[j][0] += fx / masses[j]
            acc[j][1] += fy / masses[j]
            acc[j][2] += fz / masses[j]
            acc[i][0] -= fx / masses[i]
            acc[i][1] -= fy / masses[i]
            acc[i][2] -= fz / masses[i]

            if torques is not None:
                # whatever angular momentum the orbit gains, the spin loses
                torques[slot][0] -= (ry * dz - rz * dy)
                torques[slot][1] -= (rz * dx - rx * dz)
                torques[slot][2] -= (rx * dy - ry * dx)
    return acc


# --- the model ------------------------------------------------------------
class ForceModel:
    def __init__(self, masses, softening=0.0, oblate=(), gr_sources=(),
                 potentials=(), betas=None, light_sources=(), frozen=None,
                 tree=None, tidal=(), spins=None, extras=(), occulters=(),
                 source_radii=None):
        self.masses = list(masses)
        self.n = len(self.masses)
        self.softening = softening
        self.soft2 = softening * softening
        self.oblate = list(oblate)
        self.gr_sources = list(gr_sources)
        self.potentials = list(potentials)
        self.betas = dict(betas or {})
        self.light_sources = list(light_sources)
        self.frozen = list(frozen or [False] * self.n)
        self.tree = tree
        self.tidal = list(tidal)
        self.spins = [list(s) for s in (spins or [])]
        self.any_frozen = any(self.frozen)
        self.extras = [e for e in extras if e is not None]
        self.occulters = list(occulters) if self.betas else []
        self.source_radii = dict(source_radii or {})
        self.velocity_dependent = bool(self.gr_sources or self.betas or self.tidal
                                       or self.extras)
        # point masses and nothing else: the compiled core can take over
        self.pure = not (self.oblate or self.gr_sources or self.betas or self.tidal
                         or self.potentials or tree is not None or self.extras)
        self.evaluations = 0
        self._use_np = (_np is not None and self.n >= NUMPY_MIN_BODIES
                        and not self.oblate and not self.gr_sources
                        and not self.betas and not self.tidal and tree is None
                        and not self.extras)
        if self._use_np:
            self._m = _np.asarray(self.masses, dtype=float)
            self._free = _np.asarray([0.0 if f else 1.0 for f in self.frozen]).reshape(-1, 1)

    # -- acceleration -------------------------------------------------
    def accel(self, pos, vel=None, t=0.0):
        self.evaluations += 1
        if self.pure and self.n >= NUMPY_MIN_BODIES and _fast.available():
            plist = pos.tolist() if hasattr(pos, "tolist") else pos
            return _fast.accel(plist, self.masses, self.soft2, G, self.frozen)
        if self._use_np:
            p = pos if hasattr(pos, "shape") else _np.asarray(pos, dtype=float)
            a = newtonian_np(p, self._m, self.soft2)
            if self.potentials:
                a = a + _np.asarray([self._external(row) for row in p])
            return a * self._free

        plist = pos.tolist() if hasattr(pos, "tolist") else pos
        vlist = (vel.tolist() if hasattr(vel, "tolist") else vel) if vel is not None else None
        acc = [[0.0, 0.0, 0.0] for _ in range(self.n)]
        if self.tree is not None:
            self.tree.accel(plist, self.masses, self.soft2, acc)
        else:
            newtonian_py(plist, self.masses, self.soft2, acc)
        if self.oblate:
            j2_accel(plist, self.masses, self.oblate, acc)
        if self.gr_sources and vlist is not None:
            gr_accel(plist, vlist, self.masses, self.gr_sources, acc)
        if self.betas and vlist is not None:
            radiation_accel(plist, vlist, self.masses, self.light_sources,
                            self.betas, acc, self.occulters, self.source_radii)
        if self.extras and vlist is not None:
            for extra in self.extras:
                extra.apply(plist, vlist, t, self.masses, acc)
        if self.tidal and vlist is not None:
            tidal_accel(plist, vlist, self.masses, self.tidal, self.spins, acc)
        if self.potentials:
            for i in range(self.n):
                ex = self._external(plist[i])
                acc[i][0] += ex[0]
                acc[i][1] += ex[1]
                acc[i][2] += ex[2]
        if self.any_frozen:
            for i, f in enumerate(self.frozen):
                if f:
                    acc[i] = [0.0, 0.0, 0.0]
        if hasattr(pos, "shape"):
            return _np.asarray(acc)
        return acc

    def accel_interaction(self, pos, vel, centre, t=0.0):
        """Everything except the Newtonian pull between `centre` and the rest.

        This is the kick half of a Wisdom-Holman mapping: the star-planet terms
        live in the Kepler half, so they must not be counted twice here.
        """
        n = self.n
        acc = [[0.0, 0.0, 0.0] for _ in range(n)]
        for i in range(n):
            if i == centre:
                continue
            for j in range(i + 1, n):
                if j == centre:
                    continue
                dx = pos[j][0] - pos[i][0]
                dy = pos[j][1] - pos[i][1]
                dz = pos[j][2] - pos[i][2]
                r2 = dx * dx + dy * dy + dz * dz + self.soft2
                inv = 1.0 / (r2 * math.sqrt(r2))
                fi = G * self.masses[j] * inv
                fj = G * self.masses[i] * inv
                acc[i][0] += fi * dx
                acc[i][1] += fi * dy
                acc[i][2] += fi * dz
                acc[j][0] -= fj * dx
                acc[j][1] -= fj * dy
                acc[j][2] -= fj * dz
        if self.oblate:
            j2_accel(pos, self.masses, self.oblate, acc)
        if self.gr_sources and vel is not None:
            gr_accel(pos, vel, self.masses, self.gr_sources, acc)
        if self.betas and vel is not None:
            radiation_accel(pos, vel, self.masses, self.light_sources, self.betas, acc,
                            self.occulters, self.source_radii)
        if self.extras and vel is not None:
            for extra in self.extras:
                extra.apply(pos, vel, t, self.masses, acc)
        if self.tidal and vel is not None:
            tidal_accel(pos, vel, self.masses, self.tidal, self.spins, acc)
        if self.potentials:
            for i in range(n):
                ex = self._external(pos[i])
                acc[i][0] += ex[0]
                acc[i][1] += ex[1]
                acc[i][2] += ex[2]
        if self.any_frozen:
            for i, f in enumerate(self.frozen):
                if f:
                    acc[i] = [0.0, 0.0, 0.0]
        return acc

    def advance_spin(self, pos, vel, dt):
        """Step the spin of every tidally deformed body by the reaction torque.

        Spin changes far more slowly than the orbit, so it is split off and
        advanced once per step rather than inside every stage.
        """
        if not self.tidal:
            return
        torques = [[0.0, 0.0, 0.0] for _ in self.tidal]
        scratch = [[0.0, 0.0, 0.0] for _ in range(self.n)]
        tidal_accel(pos, vel, self.masses, self.tidal, self.spins, scratch, torques)
        for slot, (i, _k2, radius, _lag, _q, alpha) in enumerate(self.tidal):
            inertia = alpha * self.masses[i] * radius * radius
            if inertia <= 0.0:
                continue
            for k in range(3):
                self.spins[slot][k] += torques[slot][k] / inertia * dt

    def spin_period(self, slot):
        w = math.sqrt(sum(c * c for c in self.spins[slot]))
        return (2.0 * math.pi / w) if w > 0 else float("inf")

    def _external(self, p):
        ax = ay = az = 0.0
        for pot in self.potentials:
            a = pot.accel(p[0], p[1], p[2])
            ax += a[0]
            ay += a[1]
            az += a[2]
        return (ax, ay, az)

    # -- energy -------------------------------------------------------
    def kinetic(self, vel):
        return sum(0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
                   for m, v in zip(self.masses, vel))

    def potential(self, pos):
        u = newtonian_potential(pos, self.masses, self.soft2)
        if self.oblate:
            u += j2_potential(pos, self.masses, self.oblate)
        for pot in self.potentials:
            for m, p in zip(self.masses, pos):
                u += m * pot.phi(p[0], p[1], p[2])
        for extra in self.extras:
            if hasattr(extra, "potential"):
                u += extra.potential(pos, self.masses)
        return u

    def energy(self, pos, vel):
        return self.kinetic(vel) + self.potential(pos)

    def describe(self):
        bits = []
        if self.softening:
            bits.append("softening %.4g AU" % self.softening)
        if self.oblate:
            bits.append("J2 on %d bod%s" % (len(self.oblate),
                                            "y" if len(self.oblate) == 1 else "ies"))
        if self.gr_sources:
            bits.append("1PN relativity")
        if self.betas:
            bits.append("radiation on %d%s" % (len(self.betas),
                                               ", with shadows" if self.occulters else ""))
        for extra in self.extras:
            bits.append(extra.describe())
        if self.tidal:
            bits.append("equilibrium tides on %d bod%s"
                        % (len(self.tidal), "y" if len(self.tidal) == 1 else "ies"))
        for p in self.potentials:
            bits.append(p.describe())
        if self.tree is not None:
            bits.append("Barnes-Hut tree")
        return ", ".join(bits) or "Newtonian point masses"
