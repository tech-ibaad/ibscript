"""Non-gravitational forces on small bodies: comet outgassing and Yarkovsky.

Both are the standard parametric models of orbit determination (JPL's small
body database gives A1, A2, A3 with every comet orbit and A2 with the
asteroids whose drift is measured), written in the body's radial-transverse-
normal frame about the Sun:

    a = g(r) (A1 r_hat + A2 t_hat + A3 n_hat)

with n_hat along the orbital angular momentum and t_hat = n_hat x r_hat,
in the direction of motion.

Comets (Marsden, Sekanina & Yeomans 1973) use the water-ice sublimation law

    g(r) = alpha (r/r0)^-m (1 + (r/r0)^n)^-k
    alpha = 0.1112620426, r0 = 2.808 AU, m = 2.15, n = 5.093, k = 4.6142

normalised to g(1 AU) = 1. Asteroids' Yarkovsky effect (Farnocchia et al.
2013) is a transverse A2 with g(r) = (1 AU / r)^2, which averages to a steady
drift in semi-major axis

    da/dt = 2 A2 (1 AU)^2 / (sqrt(mu a) (1 - e^2)).
"""
from __future__ import annotations

import math

ALPHA, R0, M_EXP, N_EXP, K_EXP = 0.1112620426, 2.808, 2.15, 5.093, 4.6142


def g_comet(r):
    x = r / R0
    return ALPHA * x ** -M_EXP * (1.0 + x ** N_EXP) ** -K_EXP


def g_yarkovsky(r):
    return 1.0 / (r * r)


def a2_from_drift(dadt, mu, a, e):
    """The A2 (at 1 AU, r^-2 law) that makes the semi-major axis drift at
    `dadt` on an orbit (a, e) about a body of gravitational parameter `mu`."""
    return dadt * math.sqrt(mu * a) * (1.0 - e * e) / 2.0


def drift_from_a2(a2, mu, a, e):
    return 2.0 * a2 / (math.sqrt(mu * a) * (1.0 - e * e))


class NonGrav:
    """`entries`: index -> (A1, A2, A3, law) with law "comet" or "r2"."""

    def __init__(self, sun, entries, label="the Sun"):
        self.s = sun
        self.entries = dict(entries)
        self.label = label

    def apply(self, pos, vel, t, masses, acc):
        s = self.s
        for k, (a1, a2, a3, law) in self.entries.items():
            rx, ry, rz = (pos[k][0] - pos[s][0], pos[k][1] - pos[s][1],
                          pos[k][2] - pos[s][2])
            vx, vy, vz = (vel[k][0] - vel[s][0], vel[k][1] - vel[s][1],
                          vel[k][2] - vel[s][2])
            r = math.sqrt(rx * rx + ry * ry + rz * rz)
            if r == 0.0:
                continue
            g = g_comet(r) if law == "comet" else g_yarkovsky(r)
            ux, uy, uz = rx / r, ry / r, rz / r
            hx, hy, hz = ry * vz - rz * vy, rz * vx - rx * vz, rx * vy - ry * vx
            h = math.sqrt(hx * hx + hy * hy + hz * hz)
            if h == 0.0:                  # radial motion: only A1 has a direction
                nx = ny = nz = tx = ty = tz = 0.0
            else:
                nx, ny, nz = hx / h, hy / h, hz / h
                tx, ty, tz = ny * uz - nz * uy, nz * ux - nx * uz, nx * uy - ny * ux
            acc[k][0] += g * (a1 * ux + a2 * tx + a3 * nx)
            acc[k][1] += g * (a1 * uy + a2 * ty + a3 * ny)
            acc[k][2] += g * (a1 * uz + a2 * tz + a3 * nz)

    def remap(self, index):
        if self.s not in index:
            return None
        entries = {index[k]: v for k, v in self.entries.items() if k in index}
        return NonGrav(index[self.s], entries, self.label) if entries else None

    def describe(self):
        laws = {v[3] for v in self.entries.values()}
        bits = []
        if "comet" in laws:
            bits.append("comet outgassing (A1, A2, A3)")
        if "r2" in laws:
            bits.append("Yarkovsky drift")
        return "%s from %s on %d bod%s" % (" and ".join(bits), self.label,
                                          len(self.entries),
                                          "y" if len(self.entries) == 1 else "ies")
