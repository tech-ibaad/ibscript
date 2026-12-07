"""Relativity beyond the first post-Newtonian order: the orbit's loss of energy
to gravitational waves, and the dragging of inertial frames by a spinning body.

`relativity` (forces.gr_accel) adds the conservative 1PN pull of the heaviest
body, which turns orbits (Mercury's 43"/century). Two more effects matter for
compact objects:

* Radiation reaction, at 2.5PN order. In harmonic gauge (Kidder 1995, PRD 52,
  821, eq. 2.2c), for the relative orbit r = x_i - x_j, v = v_i - v_j, with
  M = m_i + m_j, eta = m_i m_j / M^2, n = r/|r| and rdot = n.v,

      a = (8/5) eta (GM)^2 / (c^5 r^3) [ (18 v^2 + (2/3) GM/r - 25 rdot^2) rdot n
                                          - (6 v^2 - 2 GM/r - 15 rdot^2) v ]

  shared between the two bodies in inverse proportion to their masses, so the
  total momentum is kept. Averaged over an orbit it gives Peters' (1964)
  rates, which `peters_rates` returns, and a circular binary merges after
  (5/256) c^5 a^4 / (G^3 m_i m_j M).

* Frame dragging (Lense & Thirring 1918). A body with spin angular momentum J
  pulls on a body moving at v relative to it, distance r away, with

      a = 2G / (c^2 r^3) [ 3 (J.r)(r x v) / r^2 + v x J ]

  and the orbit's node advances at 2 G J / (c^2 a^3 (1 - e^2)^1.5). A black
  hole's J is chi G M^2 / c with chi its dimensionless spin, at most 1.

Both act on every pair of bodies with mass (radiation reaction) or every body
around a spinning one (frame dragging). For planets either is tiny; they are
meant for binary pulsars, white dwarf and black hole binaries, and stars
around Sgr A*.
"""
from __future__ import annotations

import math

from ..units import C, G

C2 = C * C
C5 = C2 * C2 * C


def peters_rates(m1, m2, a, e):
    """Orbit-averaged da/dt and de/dt (Peters 1964) for a binary of m1 and m2
    with semi-major axis a and eccentricity e."""
    m = m1 + m2
    k = G ** 3 * m1 * m2 * m / C5
    e2 = e * e
    dadt = (-64.0 / 5.0 * k / (a ** 3 * (1.0 - e2) ** 3.5)
            * (1.0 + 73.0 / 24.0 * e2 + 37.0 / 96.0 * e2 * e2))
    dedt = (-304.0 / 15.0 * e * k / (a ** 4 * (1.0 - e2) ** 2.5)
            * (1.0 + 121.0 / 304.0 * e2))
    return dadt, dedt


def merger_time(m1, m2, a, e=0.0):
    """How long a binary takes to merge by gravitational waves. Exact for a
    circular orbit; for an eccentric one, Peters' integral is approximated
    after Mandel (2021, RNAAS 5, 223), good to a few per cent for e < 0.99."""
    m = m1 + m2
    t_c = 5.0 / 256.0 * C5 * a ** 4 / (G ** 3 * m1 * m2 * m)
    if e <= 0.0:
        return t_c
    e2 = e * e
    return t_c * (1.0 + 0.27 * e2 ** 5 + 0.33 * e2 ** 10 + 0.2 * e2 ** 500) \
        * (1.0 - e2) ** 3.5


class RadiationReaction:
    """2.5PN radiation reaction between each listed pair (i, j)."""

    def __init__(self, pairs, label=None):
        self.pairs = [tuple(p) for p in pairs]
        self.label = label

    def apply(self, pos, vel, t, masses, acc):
        for i, j in self.pairs:
            mi, mj = masses[i], masses[j]
            if not (mi > 0.0 and mj > 0.0):
                continue
            m = mi + mj
            rx = pos[i][0] - pos[j][0]
            ry = pos[i][1] - pos[j][1]
            rz = pos[i][2] - pos[j][2]
            r2 = rx * rx + ry * ry + rz * rz
            if r2 == 0.0:
                continue
            vx = vel[i][0] - vel[j][0]
            vy = vel[i][1] - vel[j][1]
            vz = vel[i][2] - vel[j][2]
            r = math.sqrt(r2)
            gm = G * m
            v2 = vx * vx + vy * vy + vz * vz
            rdot = (rx * vx + ry * vy + rz * vz) / r
            pref = 1.6 * (mi * mj / (m * m)) * gm * gm / (C5 * r2 * r)
            cn = (18.0 * v2 + 2.0 / 3.0 * gm / r - 25.0 * rdot * rdot) * rdot / r
            cv = -(6.0 * v2 - 2.0 * gm / r - 15.0 * rdot * rdot)
            ax = pref * (cn * rx + cv * vx)
            ay = pref * (cn * ry + cv * vy)
            az = pref * (cn * rz + cv * vz)
            fi, fj = mj / m, mi / m
            acc[i][0] += fi * ax
            acc[i][1] += fi * ay
            acc[i][2] += fi * az
            acc[j][0] -= fj * ax
            acc[j][1] -= fj * ay
            acc[j][2] -= fj * az

    def remap(self, index):
        pairs = [(index[i], index[j]) for i, j in self.pairs
                 if i in index and j in index]
        return RadiationReaction(pairs, self.label) if pairs else None

    def describe(self):
        n = len(self.pairs)
        return ("2.5PN gravitational-wave radiation reaction (%s)"
                % (self.label if n == 1 and self.label else
                   "%d pair%s" % (n, "" if n == 1 else "s")))


class FrameDragging:
    """Lense-Thirring acceleration about each spinning body: `spinners` is a
    list of (index, J) with J the spin angular momentum, Msun AU^2 / yr."""

    def __init__(self, spinners, labels=()):
        self.spinners = [(s, tuple(j)) for s, j in spinners]
        self.labels = list(labels)

    def apply(self, pos, vel, t, masses, acc):
        n = len(masses)
        for s, (jx, jy, jz) in self.spinners:
            bx = by = bz = 0.0
            for k in range(n):
                if k == s:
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
                pref = 2.0 * G / (C2 * r2 * r)
                jr = 3.0 * (jx * rx + jy * ry + jz * rz) / r2
                ax = pref * (jr * (ry * vz - rz * vy) + (vy * jz - vz * jy))
                ay = pref * (jr * (rz * vx - rx * vz) + (vz * jx - vx * jz))
                az = pref * (jr * (rx * vy - ry * vx) + (vx * jy - vy * jx))
                acc[k][0] += ax
                acc[k][1] += ay
                acc[k][2] += az
                bx += masses[k] * ax
                by += masses[k] * ay
                bz += masses[k] * az
            if masses[s] > 0.0:
                acc[s][0] -= bx / masses[s]
                acc[s][1] -= by / masses[s]
                acc[s][2] -= bz / masses[s]

    def remap(self, index):
        keep = [(index[s], j, lab) for (s, j), lab in
                zip(self.spinners, self.labels or [None] * len(self.spinners))
                if s in index]
        if not keep:
            return None
        return FrameDragging([(s, j) for s, j, _ in keep], [lab for _, _, lab in keep])

    def describe(self):
        names = [lab for lab in self.labels if lab]
        return "Lense-Thirring frame dragging by %s" % (
            ", ".join(names) if names else "%d bodies" % len(self.spinners))


def kerr_spin(mass, chi, pole):
    """Spin angular momentum of a black hole of `mass` with dimensionless spin
    `chi` about the unit vector `pole`."""
    j = chi * G * mass * mass / C
    return tuple(j * c for c in pole)


def solid_spin(mass, radius, period, inertia_factor, pole):
    """Spin angular momentum of a rotating body: k M R^2 (2 pi / P)."""
    j = inertia_factor * mass * radius * radius * 2.0 * math.pi / period
    return tuple(j * c for c in pole)
