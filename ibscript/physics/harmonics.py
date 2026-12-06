"""Gravity beyond J2: zonal harmonics J3..J6 and the sectoral C22/S22 term.

The field of a body is written about its centre with its spin pole p,

    Phi = -GM/r [ 1 - sum_n J_n (R/r)^n P_n(s) ]
          - 3 GM R^2 / r^5 [ C22 (x'^2 - y'^2) + 2 S22 x' y' ]

with s = r.p / r and (x', y') the position in the body-fixed frame, whose x'
axis is the prime meridian turning with the body. Coefficients are the
unnormalised ones, referred to the body's own `radius`; the published fields
below are rescaled from their reference radius when loaded. J2 itself stays in
forces.j2_accel, as before.

Like every "extra" force this one acts on every other body and pushes back on
the body that owns the field, so momentum is conserved.
"""
from __future__ import annotations

import math

from ..units import G

KM_AU = 1e3 / 1.495978707e11

# Unnormalised coefficients and the reference radius (km) they belong to.
FIELDS = {
    # EGM2008 (Pavlis et al. 2012)
    "earth": {"radius": 6378.1363, "j": {2: 1.0826359e-3, 3: -2.5324e-6, 4: -1.6199e-6,
                                         5: -2.2795e-7, 6: 5.4068e-7},
              "c22": 1.5745e-6, "s22": -9.0387e-7},
    # GRAIL GL0660B (Konopliv et al. 2013), principal-axis frame
    "moon": {"radius": 1738.0, "j": {2: 2.0330e-4, 3: 8.476e-6}, "c22": 2.2382e-5,
             "s22": 0.0},
    # GMM-3 (Genova et al. 2016)
    "mars": {"radius": 3396.0, "j": {2: 1.95545e-3, 3: 3.1450e-5, 4: -1.5377e-5}},
    # Juno (Durante et al. 2020)
    "jupiter": {"radius": 71492.0, "j": {2: 1.469643e-2, 4: -5.8661e-4, 6: 3.424e-5}},
    # Cassini Grand Finale (Iess et al. 2019)
    "saturn": {"radius": 60330.0, "j": {2: 1.629057e-2, 4: -9.3531e-4, 6: 8.634e-5}},
}


def field_for(name, radius_au):
    """(J2, {n: Jn for n >= 3}, C22, S22) for a named field, referred to a body
    of radius `radius_au`, or None if there is no such field."""
    f = FIELDS.get(name.lower())
    if f is None:
        return None
    ratio = f["radius"] * KM_AU / radius_au
    j = {n: v * ratio ** n for n, v in f["j"].items()}
    return (j.pop(2, 0.0), j, f.get("c22", 0.0) * ratio ** 2,
            f.get("s22", 0.0) * ratio ** 2)


def legendre(n_max, s):
    """P_n(s) and P_n'(s) for n = 0..n_max."""
    p = [1.0, s]
    d = [0.0, 1.0]
    for n in range(2, n_max + 1):
        p.append(((2 * n - 1) * s * p[n - 1] - (n - 1) * p[n - 2]) / n)
        d.append(n * p[n - 1] + s * d[n - 1])
    return p, d


class Harmonics:
    """Zonal terms J3.. and C22/S22 of body i. `prime` is the prime meridian at
    t = 0 (perpendicular to the pole), `rate` the spin rate in rad/yr, `w0`
    the meridian angle at t = 0."""

    def __init__(self, i, radius, pole, zonal, c22=0.0, s22=0.0, prime=None,
                 rate=0.0, w0=0.0, label=""):
        self.i, self.radius, self.pole = i, radius, tuple(pole)
        self.zonal = {n: v for n, v in sorted(zonal.items()) if v}
        self.c22, self.s22 = c22, s22
        self.rate, self.w0, self.label = rate, w0, label
        if prime is None:
            # any direction perpendicular to the pole will do for a body with
            # no published orientation
            px, py, pz = self.pole
            helper = (1.0, 0.0, 0.0) if abs(px) < 0.9 else (0.0, 1.0, 0.0)
            dot = helper[0] * px + helper[1] * py + helper[2] * pz
            prime = [helper[k] - dot * self.pole[k] for k in range(3)]
        n = math.sqrt(sum(c * c for c in prime)) or 1.0
        self.prime = tuple(c / n for c in prime)
        p, q = self.pole, self.prime
        self.third = (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2],
                      p[0] * q[1] - p[1] * q[0])
        self.n_max = max(self.zonal) if self.zonal else 0
        self._t = 0.0

    def axes(self, t):
        """Body-fixed x' and y' at time t."""
        w = self.w0 + self.rate * t
        c, s = math.cos(w), math.sin(w)
        e1 = tuple(c * self.prime[k] + s * self.third[k] for k in range(3))
        e2 = tuple(-s * self.prime[k] + c * self.third[k] for k in range(3))
        return e1, e2

    def apply(self, pos, vel, t, masses, acc):
        self._t = t
        i = self.i
        gm = G * masses[i]
        if gm == 0.0:
            return
        p = self.pole
        R = self.radius
        tesseral = bool(self.c22 or self.s22)
        if tesseral:
            e1, e2 = self.axes(t)
        back = [0.0, 0.0, 0.0]
        for k in range(len(masses)):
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
            ax = ay = az = 0.0
            if self.zonal:
                s = hx * p[0] + hy * p[1] + hz * p[2]
                P, D = legendre(self.n_max, s)
                rr = R / r
                for n, jn in self.zonal.items():
                    # a_n = GM Jn R^n / r^(n+2) [((n+1) Pn + s Pn') rhat - Pn' p]
                    f = gm * jn * rr ** n / r2
                    radial = (n + 1) * P[n] + s * D[n]
                    ax += f * (radial * hx - D[n] * p[0])
                    ay += f * (radial * hy - D[n] * p[1])
                    az += f * (radial * hz - D[n] * p[2])
            if tesseral:
                x1 = dx * e1[0] + dy * e1[1] + dz * e1[2]
                y1 = dx * e2[0] + dy * e2[1] + dz * e2[2]
                quad = self.c22 * (x1 * x1 - y1 * y1) + 2.0 * self.s22 * x1 * y1
                gx = 2.0 * (self.c22 * x1 + self.s22 * y1)
                gy = 2.0 * (-self.c22 * y1 + self.s22 * x1)
                r5 = r2 * r2 * r
                f = 3.0 * gm * R * R
                # a = 3 GM R^2 [ grad(Q) / r^5 - 5 Q r / r^7 ]
                ax += f * ((gx * e1[0] + gy * e2[0]) / r5 - 5.0 * quad * dx / (r5 * r2))
                ay += f * ((gx * e1[1] + gy * e2[1]) / r5 - 5.0 * quad * dy / (r5 * r2))
                az += f * ((gx * e1[2] + gy * e2[2]) / r5 - 5.0 * quad * dz / (r5 * r2))
            acc[k][0] += ax
            acc[k][1] += ay
            acc[k][2] += az
            back[0] += masses[k] * ax
            back[1] += masses[k] * ay
            back[2] += masses[k] * az
        if masses[i] > 0:
            acc[i][0] -= back[0] / masses[i]
            acc[i][1] -= back[1] / masses[i]
            acc[i][2] -= back[2] / masses[i]

    def potential(self, pos, masses):
        """The extra potential energy, at the time of the last force call."""
        i = self.i
        gm = G * masses[i]
        u = 0.0
        if self.c22 or self.s22:
            e1, e2 = self.axes(self._t)
        for k in range(len(masses)):
            if k == i:
                continue
            d = [pos[k][c] - pos[i][c] for c in range(3)]
            r = math.sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
            if r == 0.0:
                continue
            if self.zonal:
                s = (d[0] * self.pole[0] + d[1] * self.pole[1] + d[2] * self.pole[2]) / r
                P, _ = legendre(self.n_max, s)
                for n, jn in self.zonal.items():
                    u += masses[k] * gm / r * jn * (self.radius / r) ** n * P[n]
            if self.c22 or self.s22:
                x1 = sum(d[c] * e1[c] for c in range(3))
                y1 = sum(d[c] * e2[c] for c in range(3))
                quad = self.c22 * (x1 * x1 - y1 * y1) + 2.0 * self.s22 * x1 * y1
                u -= masses[k] * 3.0 * gm * self.radius ** 2 * quad / r ** 5
        return u

    def remap(self, index):
        if self.i not in index:
            return None
        h = Harmonics(index[self.i], self.radius, self.pole, self.zonal, self.c22,
                      self.s22, self.prime, self.rate, self.w0, self.label)
        h._t = self._t
        return h

    def describe(self):
        bits = ["J%d" % n for n in self.zonal]
        if self.c22 or self.s22:
            bits.append("C22")
        return "%s of %s" % ("/".join(bits), self.label)
