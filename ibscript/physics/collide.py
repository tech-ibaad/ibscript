"""What happens when two bodies touch.

`outcome` classifies an impact with the scaling laws of Leinhardt & Stewart
(2012, ApJ 745, 79), fitted to hundreds of hydrodynamical simulations of
colliding planetesimals and planets, in the form Childs & Steffen (2022,
MNRAS 511, 3814) use them for N-body work:

* slower than the mutual escape speed: the bodies merge;
* a grazing impact (impact parameter above R_t / (R_t + R_p)) slower than
  Genda et al.'s (2012) critical speed: graze-and-merge, otherwise a
  hit-and-run, in which the target is untouched and the projectile may be
  stripped;
* anything else loses mass by the specific impact energy Q_R compared with the
  catastrophic disruption threshold Q'*_RD:

      M_lr = M_tot (1 - Q_R / (2 Q'*_RD))                  Q_R < 1.8 Q'*_RD
      M_lr = M_tot 0.1 (Q_R / (1.8 Q'*_RD))^-1.5           above (super-catastrophic)

  partial accretion when the largest remnant outweighs the target, erosion
  when it does not.

Q*_RD for equal masses is c* (4/5) pi rho1 G R_C1^2 with c* = 1.9 and
rho1 = 1 g/cm^3 (LS12's "weak aggregate" values, sensible for planetesimals
and gravity-dominated planets alike); it is corrected for unequal masses and
for the fraction of the projectile that actually hits.

The mass not in the remnants is debris, which the caller cuts into fragments
of at least the smallest mass worth following.
"""
from __future__ import annotations

import math

from ..units import AU_M, G, MSUN_KG

C_STAR = 1.9
MU_BAR = 0.36                     # velocity exponent of the coupling parameter
RHO1 = 1000.0 * AU_M ** 3 / MSUN_KG       # 1 g/cm^3 in Msun / AU^3
SUPER = 1.8                       # Q_R / Q'*_RD beyond which it is super-catastrophic
ETA = -1.5


def _interacting_fraction(r_small, ell):
    """The part of a sphere of radius r_small inside a slab of depth ell."""
    if ell >= 2.0 * r_small:
        return 1.0
    if ell <= 0.0:
        return 0.0
    return (3.0 * r_small * ell * ell - ell ** 3) / (4.0 * r_small ** 3)


def _q_star(m_tot, gamma, mu, mu_alpha):
    """LS12's catastrophic disruption threshold, corrected for the mass ratio
    (eq. 23) and for the part of the projectile that misses (eq. 15)."""
    r_c1 = (3.0 * m_tot / (4.0 * math.pi * RHO1)) ** (1.0 / 3.0)
    q0 = C_STAR * 0.8 * math.pi * RHO1 * G * r_c1 * r_c1
    q = q0 * (0.25 * (gamma + 1.0) ** 2 / gamma) ** (2.0 / (3.0 * MU_BAR) - 1.0)
    if mu_alpha > 0.0:
        q *= (mu / mu_alpha) ** (2.0 - 1.5 * MU_BAR)
    return q


def _largest_remnant(m_tot, q_r, q_star):
    if q_r < SUPER * q_star:
        return m_tot * (1.0 - q_r / (2.0 * q_star))
    return m_tot * 0.1 / SUPER ** ETA * (q_r / q_star) ** ETA


def critical_graze_speed(m_t, m_p, b):
    """Genda et al. (2012): below this multiple of the escape speed a grazing
    impact still ends in a merger."""
    g2 = ((m_t - m_p) / (m_t + m_p)) ** 2
    theta = (1.0 - b) ** 2.5
    return 2.43 * g2 * theta - 0.0408 * g2 + 1.86 * theta + 1.08


def outcome(m_t, m_p, r_t, r_p, dr, dv):
    """Classify the impact of projectile p on target t (m_t >= m_p).

    `dr` and `dv` are the projectile's position and velocity relative to the
    target at contact. Returns a dict with `type` (merge, graze_merge,
    hit_and_run, partial_accretion, erosion, super_catastrophic), `m_lr` (the
    largest remnant), `m_slr` (the second, 0 if none), `v_esc` and `b`.
    """
    m_tot = m_t + m_p
    v2 = dv[0] ** 2 + dv[1] ** 2 + dv[2] ** 2
    v = math.sqrt(v2)
    reach = r_t + r_p
    v_esc = math.sqrt(2.0 * G * m_tot / reach)
    d = math.sqrt(dr[0] ** 2 + dr[1] ** 2 + dr[2] ** 2) or reach
    # impact parameter: sine of the angle between the line of centres and the
    # velocity, at contact
    if v > 0.0:
        cos_t = abs(dr[0] * dv[0] + dr[1] * dv[1] + dr[2] * dv[2]) / (d * v)
        b = math.sqrt(max(0.0, 1.0 - cos_t * cos_t))
    else:
        b = 0.0
    res = {"v_esc": v_esc, "b": b, "speed": v, "m_lr": m_tot, "m_slr": 0.0}
    if v <= v_esc or m_p <= 0.0:
        res["type"] = "merge"
        return res

    gamma = m_p / m_t
    mu = m_t * m_p / m_tot
    ell = reach * (1.0 - b)
    alpha = _interacting_fraction(r_p, ell)
    m_int = alpha * m_p
    mu_alpha = m_int * m_t / (m_int + m_t) if m_int > 0.0 else 0.0
    q_r = 0.5 * mu * v2 / m_tot
    q_star = _q_star(m_tot, gamma, mu, mu_alpha)
    m_lr = max(0.0, min(m_tot, _largest_remnant(m_tot, q_r, q_star)))
    grazing = b > r_t / reach

    if grazing and m_lr >= m_t:
        if v < critical_graze_speed(m_t, m_p, b) * v_esc:
            res["type"] = "graze_merge"
            return res
        # hit-and-run: the target is intact; the projectile meets the part of
        # the target in its path and may lose mass (LS12's reverse impact)
        res["type"] = "hit_and_run"
        res["m_lr"] = m_t
        m_t_int = _interacting_fraction(r_t, ell) * m_t
        m_slr = m_p
        if m_t_int > 0.0:
            m_tot2 = m_p + m_t_int
            big, small = max(m_p, m_t_int), min(m_p, m_t_int)
            mu2 = m_p * m_t_int / m_tot2
            q_r2 = 0.5 * mu2 * v2 / m_tot2
            q2 = _q_star(m_tot2, small / big, mu2, mu2)
            m_slr = min(m_p, max(0.0, _largest_remnant(m_tot2, q_r2, q2)))
        res["m_slr"] = m_slr
        return res

    if m_lr >= m_t:
        res["type"] = "partial_accretion"
    elif q_r < SUPER * q_star:
        res["type"] = "erosion"
    else:
        res["type"] = "super_catastrophic"
    res["m_lr"] = m_lr
    return res


def ring(n, radius, speed, normal, start):
    """`n` points evenly round a circle in the plane perpendicular to `normal`,
    the first along `start`, each moving straight outward at `speed`."""
    nx, ny, nz = normal
    ex, ey, ez = start
    fx, fy, fz = ny * ez - nz * ey, nz * ex - nx * ez, nx * ey - ny * ex
    out = []
    for k in range(n):
        a = 2.0 * math.pi * (k + 0.5) / n
        c, s = math.cos(a), math.sin(a)
        ux, uy, uz = c * ex + s * fx, c * ey + s * fy, c * ez + s * fz
        out.append(((radius * ux, radius * uy, radius * uz),
                    (speed * ux, speed * uy, speed * uz)))
    return out


def plane(dr, dv):
    """A unit normal to the plane of the impact and a unit vector in it."""
    def unit(x):
        n = math.sqrt(x[0] ** 2 + x[1] ** 2 + x[2] ** 2)
        return (x[0] / n, x[1] / n, x[2] / n) if n > 0.0 else None
    e = unit(dr) or unit(dv) or (1.0, 0.0, 0.0)
    nrm = unit((dr[1] * dv[2] - dr[2] * dv[1], dr[2] * dv[0] - dr[0] * dv[2],
                dr[0] * dv[1] - dr[1] * dv[0]))
    if nrm is None:              # head-on: any plane through the line will do
        trial = (0.0, 0.0, 1.0) if abs(e[2]) < 0.9 else (1.0, 0.0, 0.0)
        nrm = unit((e[1] * trial[2] - e[2] * trial[1], e[2] * trial[0] - e[0] * trial[2],
                    e[0] * trial[1] - e[1] * trial[0]))
    return nrm, e
