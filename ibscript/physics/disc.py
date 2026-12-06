"""A gas disc around a star: migration, damping and aerodynamic drag.

The disc is not simulated; it is a fixed, smooth background

    Sigma(r, t) = Sigma0 (r / r0)^-p  exp(-t / tau)   between its two edges
    h(r) = H / r = h0 (r / r0)^f

that acts on the bodies in two ways.

Planets feel the disc's tides, in the prescription of Cresswell & Nelson
(2008, A&A 482, 677), which fits hydrodynamical simulations: with
t_wave = (M/m) (M / Sigma a^2) h^4 / Omega (Tanaka & Ward 2004),

    a_mig = -v / t_m                    t_m = 2 t_wave h^-2 / (2.7 + 1.1 p) * P(e, i)
    a_ecc = -2 (v.r) r / (r^2 t_e)      t_e = t_wave / 0.780 * (1 - 0.14 e^2 + ...)
    a_inc = -2 (v.n) n / t_i             t_i = t_wave / 0.544 * (1 - 0.30 i^2 + ...)

with e and i in units of h. Inward migration (isothermal Type I), and the
damping that makes convergent migration capture planets into resonance. A
planet heavy enough to open a gap sees the gas at the gap's bottom, Sigma /
(1 + 0.04 K) with K = q^2 h^-5 / alpha (Kanagawa et al. 2018), which slows
giant planets toward Type II rates. Inside the inner edge the gas is gone, so
migration stalls there.

Small bodies with a radius feel aerodynamic drag against gas that orbits a
little slower than Kepler, v_gas = v_K (1 - eta), eta = h^2 (p + 2 - f) / 2,
in the Epstein regime when they are smaller than 9/4 of the mean free path
and with Weidenschilling's (1977) drag coefficient otherwise. That makes
pebbles and planetesimals drift inward and damps their orbits.

Neither force acts back on the star: the disc takes up the angular momentum.
"""
from __future__ import annotations

import math

from ..units import AU_M, G, MSUN_KG

M_H_KG = 1.6735575e-27
SIGMA_H2_M2 = 2.0e-19           # collision cross-section of H2
MU_GAS = 2.34                   # mean molecular weight of solar-composition gas


class GasDisc:
    def __init__(self, star, sigma0, r0=1.0, p=1.0, h0=0.05, f=0.25, alpha=1e-3,
                 tau=float("inf"), r_in=0.0, r_out=float("inf"), pole=(0.0, 0.0, 1.0),
                 migration=1.0, damping=1.0, drag=(), label="the star"):
        self.s = star
        self.sigma0, self.r0, self.p, self.h0, self.f = sigma0, r0, p, h0, f
        self.alpha, self.tau, self.r_in, self.r_out = alpha, tau, r_in, r_out
        n = math.sqrt(sum(c * c for c in pole)) or 1.0
        self.pole = tuple(c / n for c in pole)
        self.migration, self.damping = migration, damping
        self.drag = dict(drag)              # index -> (radius AU, density Msun/AU^3)
        self.label = label
        self.eta_factor = 0.5 * (p + 2.0 - f)

    # -- the disc itself ----------------------------------------------------
    def aspect(self, r):
        return self.h0 * (r / self.r0) ** self.f

    def sigma(self, r, t):
        if r <= 0.0:
            return 0.0
        s = self.sigma0 * (r / self.r0) ** -self.p
        if self.tau != float("inf"):
            s *= math.exp(-max(t, 0.0) / self.tau)
        if self.r_in > 0.0:
            w = self.aspect(self.r_in) * self.r_in
            s *= 0.5 * (1.0 + math.tanh((r - self.r_in) / w))
        if self.r_out != float("inf"):
            w = self.aspect(self.r_out) * self.r_out
            s *= 0.5 * (1.0 - math.tanh((r - self.r_out) / w))
        return s

    # -- forces ---------------------------------------------------------------
    def apply(self, pos, vel, t, masses, acc):
        s = self.s
        ms = masses[s]
        if ms <= 0.0:
            return
        n = self.pole
        for k in range(len(masses)):
            if k == s:
                continue
            rx, ry, rz = (pos[k][0] - pos[s][0], pos[k][1] - pos[s][1],
                          pos[k][2] - pos[s][2])
            vx, vy, vz = (vel[k][0] - vel[s][0], vel[k][1] - vel[s][1],
                          vel[k][2] - vel[s][2])
            z = rx * n[0] + ry * n[1] + rz * n[2]
            r2 = rx * rx + ry * ry + rz * rz
            big_r = math.sqrt(max(r2 - z * z, 0.0))
            if big_r == 0.0:
                continue
            sig = self.sigma(big_r, t)
            if sig <= 0.0:
                continue
            h = self.aspect(big_r)
            m = masses[k]
            if m > 0.0 and (self.migration or self.damping):
                self._tides(k, m, ms, rx, ry, rz, vx, vy, vz, r2, big_r, sig, h, acc)
            if k in self.drag:
                self._drag(k, ms, rx, ry, rz, vx, vy, vz, z, big_r, sig, h, acc)

    def _tides(self, k, m, ms, rx, ry, rz, vx, vy, vz, r2, big_r, sig, h, acc):
        n = self.pole
        mu = G * (ms + m)
        r = math.sqrt(r2)
        v2 = vx * vx + vy * vy + vz * vz
        rv = rx * vx + ry * vy + rz * vz
        inv_a = 2.0 / r - v2 / mu
        a = 1.0 / inv_a if inv_a > 0.0 else big_r
        # eccentricity vector and inclination to the disc's plane
        c1 = v2 / mu - 1.0 / r
        ex, ey, ez = c1 * rx - rv * vx / mu, c1 * ry - rv * vy / mu, c1 * rz - rv * vz / mu
        e = math.sqrt(ex * ex + ey * ey + ez * ez)
        lx, ly, lz = ry * vz - rz * vy, rz * vx - rx * vz, rx * vy - ry * vx
        lmag = math.sqrt(lx * lx + ly * ly + lz * lz) or 1.0
        inc = math.acos(max(-1.0, min(1.0, (lx * n[0] + ly * n[1] + lz * n[2]) / lmag)))
        q = m / ms
        sig_a = sig                              # the gas where the planet is
        if self.alpha > 0.0:
            kk = q * q * h ** -5 / self.alpha
            sig_a = sig / (1.0 + 0.04 * kk)
        omega = math.sqrt(G * ms / a ** 3)
        t_wave = (ms / m) * (ms / (sig_a * a * a)) * h ** 4 / omega
        eh, ih = e / h, inc / h
        ax = ay = az = 0.0
        if self.damping:
            t_e = t_wave / 0.780 * (1.0 - 0.14 * eh ** 2 + 0.06 * eh ** 3 + 0.18 * eh * ih ** 2)
            t_i = t_wave / 0.544 * (1.0 - 0.30 * ih ** 2 + 0.24 * ih ** 3 + 0.14 * eh ** 2 * ih)
            t_e = max(t_e, 1e-3 * t_wave) / self.damping
            t_i = max(t_i, 1e-3 * t_wave) / self.damping
            f = -2.0 * rv / (r2 * t_e)
            ax, ay, az = f * rx, f * ry, f * rz
            # twice CN08's -v_z / t_i, which damps the vertical velocity at
            # 1/t_i and so the inclination only at 1/(2 t_i); Tanaka & Ward's
            # t_i is the inclination's own timescale (as in REBOUNDx)
            vn = vx * n[0] + vy * n[1] + vz * n[2]
            ax -= 2.0 * vn * n[0] / t_i
            ay -= 2.0 * vn * n[1] / t_i
            az -= 2.0 * vn * n[2] / t_i
        if self.migration:
            den = 1.0 - (eh / 2.02) ** 4
            den = den if abs(den) > 1e-3 else math.copysign(1e-3, den)
            pe = (1.0 + (eh / 2.25) ** 1.2 + (eh / 2.84) ** 6) / den
            corr = 0.070 * ih + 0.085 * ih ** 4 - 0.080 * eh * ih ** 2
            factor = pe + math.copysign(1.0, pe) * corr
            t_m = 2.0 * t_wave / (2.7 + 1.1 * self.p) / (h * h) * factor / self.migration
            ax -= vx / t_m
            ay -= vy / t_m
            az -= vz / t_m
        acc[k][0] += ax
        acc[k][1] += ay
        acc[k][2] += az

    def _drag(self, k, ms, rx, ry, rz, vx, vy, vz, z, big_r, sig, h, acc):
        radius, rho_s = self.drag[k]
        n = self.pole
        height = h * big_r
        rho_g = sig / (math.sqrt(2.0 * math.pi) * height) * math.exp(-0.5 * (z / height) ** 2)
        if rho_g <= 0.0:
            return
        omega = math.sqrt(G * ms / big_r ** 3)
        cs = height * omega
        # the gas turns about the pole, a little slower than Kepler
        px, py, pz = rx - z * n[0], ry - z * n[1], rz - z * n[2]
        phx = (n[1] * pz - n[2] * py) / big_r
        phy = (n[2] * px - n[0] * pz) / big_r
        phz = (n[0] * py - n[1] * px) / big_r
        vgas = omega * big_r * (1.0 - self.eta_factor * h * h)
        dx, dy, dz = vx - vgas * phx, vy - vgas * phy, vz - vgas * phz
        dv = math.sqrt(dx * dx + dy * dy + dz * dz)
        if dv == 0.0:
            return
        vth = math.sqrt(8.0 / math.pi) * cs
        # mean free path, in AU
        rho_si = rho_g * MSUN_KG / AU_M ** 3
        lam = MU_GAS * M_H_KG / (rho_si * SIGMA_H2_M2) / AU_M
        if radius < 2.25 * lam:
            coef = rho_g * vth / (rho_s * radius)                      # Epstein
        else:
            nu = 0.5 * vth * lam
            re = 2.0 * radius * dv / nu
            if re < 1.0:
                cd = 24.0 / re
            elif re < 800.0:
                cd = 24.0 * re ** -0.6
            else:
                cd = 0.44
            coef = 3.0 * cd * rho_g * dv / (8.0 * rho_s * radius)
        acc[k][0] -= coef * dx
        acc[k][1] -= coef * dy
        acc[k][2] -= coef * dz

    # -- bookkeeping ------------------------------------------------------------
    def remap(self, index):
        if self.s not in index:
            return None
        d = GasDisc(index[self.s], self.sigma0, self.r0, self.p, self.h0, self.f,
                    self.alpha, self.tau, self.r_in, self.r_out, self.pole,
                    self.migration, self.damping,
                    {index[k]: v for k, v in self.drag.items() if k in index}, self.label)
        return d

    def describe(self):
        g_cm2 = self.sigma0 * MSUN_KG * 1e3 / (AU_M * 100) ** 2
        bits = ["gas disc around %s (%.3g g/cm^2 at %.3g AU, h = %.3g)"
                % (self.label, g_cm2, self.r0, self.h0)]
        if self.drag:
            bits.append("gas drag on %d" % len(self.drag))
        return ", ".join(bits)
