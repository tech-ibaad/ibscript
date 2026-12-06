"""Two-body (Keplerian) orbit mathematics, in IBScript base units."""
from __future__ import annotations

import math

from ..errors import PhysicsError
from ..units import G

TWO_PI = 2.0 * math.pi


def solve_kepler(M, e, tol=1e-13, maxiter=80):
    """Eccentric anomaly from mean anomaly, for elliptic or hyperbolic orbits."""
    if e < 1.0:
        M = math.fmod(M, TWO_PI)
        if M < 0:
            M += TWO_PI
        E = M if e < 0.8 else math.pi
        for _ in range(maxiter):
            f = E - e * math.sin(E) - M
            fp = 1.0 - e * math.cos(E)
            dE = -f / fp
            E += dE
            if abs(dE) < tol:
                return E
        return E
    # hyperbolic
    H = math.asinh(M / max(e, 1.0000001))
    for _ in range(maxiter):
        f = e * math.sinh(H) - H - M
        fp = e * math.cosh(H) - 1.0
        dH = -f / fp
        H += dH
        if abs(dH) < tol:
            return H
    return H


def true_from_eccentric(E, e):
    if e < 1.0:
        return 2.0 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2.0),
                                math.sqrt(1 - e) * math.cos(E / 2.0))
    return 2.0 * math.atan2(math.sqrt(e + 1) * math.sinh(E / 2.0),
                            math.sqrt(e - 1) * math.cosh(E / 2.0))


def eccentric_from_true(nu, e):
    if e < 1.0:
        return 2.0 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2.0),
                                math.sqrt(1 + e) * math.cos(nu / 2.0))
    return 2.0 * math.atanh(math.sqrt((e - 1) / (e + 1)) * math.tan(nu / 2.0))


def _rotate(vec, i, node, peri):
    """Rotate perifocal -> reference frame by R_z(node) R_x(i) R_z(peri)."""
    x, y, z = vec
    cw, sw = math.cos(peri), math.sin(peri)
    x1 = x * cw - y * sw
    y1 = x * sw + y * cw
    z1 = z
    ci, si = math.cos(i), math.sin(i)
    x2 = x1
    y2 = y1 * ci - z1 * si
    z2 = y1 * si + z1 * ci
    cO, sO = math.cos(node), math.sin(node)
    return (x2 * cO - y2 * sO, x2 * sO + y2 * cO, z2)


PARABOLIC_TOL = 1e-9


def elements_to_state(mu, a=None, e=0.0, i=0.0, node=0.0, peri=0.0, anomaly=0.0,
                      period=None, q=None, apo=None, true_anomaly=None,
                      since_periapsis=None):
    """Orbital elements -> (position, velocity) relative to the focus.

    Angles are radians, `a` in AU, `mu = G(M+m)` in AU^3/yr^2. Elliptic,
    parabolic (e = 1, which needs `q`) and hyperbolic orbits are all accepted.
    For a hyperbola `a` may be given either sign. `since_periapsis` places the
    body that long after periapsis (negative: still approaching), for any e.
    """
    if e < 0:
        raise PhysicsError("eccentricity cannot be negative")
    if not mu > 0:
        raise PhysicsError("an orbit needs mass to orbit: the two bodies' masses add "
                           "up to zero")
    parabolic = abs(e - 1.0) < PARABOLIC_TOL
    if parabolic:
        if a is not None or period is not None:
            raise PhysicsError("a parabolic orbit (e = 1) has no semi-major axis or "
                               "period; give its periapsis distance `q` instead")
        if q is None:
            raise PhysicsError("a parabolic orbit (e = 1) has no semi-major axis; "
                               "give its periapsis distance `q`")
        if q <= 0:
            raise PhysicsError("periapsis distance must be positive")
        if since_periapsis is not None or true_anomaly is not None:
            nu = 0.0 if since_periapsis is not None else true_anomaly
        else:
            nu = parabolic_true_anomaly(anomaly)
        if abs(nu) >= math.pi:
            raise PhysicsError("a parabola only reaches true anomalies between "
                               "-180 and 180 degrees")
        p = 2.0 * q
        r = p / (1.0 + math.cos(nu))
        pos_pf = (r * math.cos(nu), r * math.sin(nu), 0.0)
        vf = math.sqrt(mu / p)
        vel_pf = (-vf * math.sin(nu), vf * (1.0 + math.cos(nu)), 0.0)
        return _finish(mu, pos_pf, vel_pf, i, node, peri, since_periapsis)
    if a is None and period is not None:
        if e >= 1.0:
            raise PhysicsError("an unbound orbit (e >= 1) has no period")
        a = (mu * (period / TWO_PI) ** 2) ** (1.0 / 3.0)
    if a is None and q is not None:
        a = q / (1.0 - e)                   # negative for a hyperbola, as it should be
    if a is None and apo is not None:
        if e >= 1.0:
            raise PhysicsError("an unbound orbit (e >= 1) has no apoapsis")
        a = apo / (1.0 + e)
    if a is None:
        raise PhysicsError("an orbit needs a semi-major axis `a`, a `period`, or `q`")
    if e < 1.0 and not a > 0:
        raise PhysicsError("the semi-major axis of a closed orbit must be positive "
                           "(got %g AU)" % a)
    if e > 1.0 and a == 0:
        raise PhysicsError("a hyperbolic orbit needs a non-zero `a` or a positive `q`")
    if since_periapsis is not None:
        anomaly, true_anomaly = 0.0, None

    if true_anomaly is not None:
        E = eccentric_from_true(true_anomaly, e)
    else:
        E = solve_kepler(anomaly, e)
    # written so that nothing cancels as e -> 1: 1 - e^2 as (1 - e)(1 + e),
    # 1 - cos E as 2 sin^2(E/2). At e = 0.999 the direct forms lose about five
    # digits, which shows up as a 3e-11 error in the semi-major axis
    if e < 1.0:
        cosE, sinE = math.cos(E), math.sin(E)
        one_m_cos = 2.0 * math.sin(0.5 * E) ** 2
        root = math.sqrt((1.0 - e) * (1.0 + e))
        r = a * ((1.0 - e) + e * one_m_cos)
        pos_pf = (a * ((1.0 - e) - one_m_cos), a * root * sinE, 0.0)
        fac = math.sqrt(mu * a) / r
        vel_pf = (-fac * sinE, fac * root * cosE, 0.0)
    else:
        a = -abs(a)
        coshH, sinhH = math.cosh(E), math.sinh(E)
        cosh_m1 = 2.0 * math.sinh(0.5 * E) ** 2
        root = math.sqrt((e - 1.0) * (e + 1.0))
        r = a * ((1.0 - e) - e * cosh_m1)
        pos_pf = (a * (cosh_m1 + (1.0 - e)), -a * root * sinhH, 0.0)
        fac = math.sqrt(-mu * a) / r
        vel_pf = (-fac * sinhH, fac * root * coshH, 0.0)
    return _finish(mu, pos_pf, vel_pf, i, node, peri, since_periapsis)


def _finish(mu, pos_pf, vel_pf, i, node, peri, since_periapsis):
    r, v = _rotate(pos_pf, i, node, peri), _rotate(vel_pf, i, node, peri)
    if since_periapsis:
        r, v = kepler_step(mu, r, v, since_periapsis)
    return r, v


def parabolic_true_anomaly(M):
    """Barker's equation: true anomaly from the parabolic mean anomaly
    M = sqrt(mu / (2 q^3)) (t - T), solving tan(nu/2) + tan^3(nu/2)/3 = M."""
    w = 1.5 * M
    y = (w + math.sqrt(w * w + 1.0)) ** (1.0 / 3.0)
    return 2.0 * math.atan(y - 1.0 / y)


def state_to_elements(mu, r, v):
    """(position, velocity) -> a dict of osculating elements. Angles in radians."""
    rx, ry, rz = r
    vx, vy, vz = v
    rmag = math.sqrt(rx * rx + ry * ry + rz * rz)
    v2 = vx * vx + vy * vy + vz * vz
    if rmag == 0:
        raise PhysicsError("cannot compute elements at zero separation")
    hx = ry * vz - rz * vy
    hy = rz * vx - rx * vz
    hz = rx * vy - ry * vx
    h = math.sqrt(hx * hx + hy * hy + hz * hz)
    energy = 0.5 * v2 - mu / rmag
    if abs(energy) < 1e-18:
        a = float("inf")
    else:
        a = -mu / (2.0 * energy)
    ex = (v2 / mu - 1.0 / rmag) * rx - (rx * vx + ry * vy + rz * vz) / mu * vx
    ey = (v2 / mu - 1.0 / rmag) * ry - (rx * vx + ry * vy + rz * vz) / mu * vy
    ez = (v2 / mu - 1.0 / rmag) * rz - (rx * vx + ry * vy + rz * vz) / mu * vz
    e = math.sqrt(ex * ex + ey * ey + ez * ez)
    inc = math.acos(max(-1.0, min(1.0, hz / h))) if h > 0 else 0.0
    nx, ny = -hy, hx
    nmag = math.hypot(nx, ny)
    if nmag > 1e-12:
        node = math.atan2(ny, nx) % TWO_PI
    else:
        node = 0.0
    if nmag > 1e-12 and e > 1e-12:
        peri = math.acos(max(-1.0, min(1.0, (nx * ex + ny * ey) / (nmag * e))))
        if ez < 0:
            peri = TWO_PI - peri
    elif e > 1e-12:
        peri = math.atan2(ey, ex) % TWO_PI
    else:
        peri = 0.0
    if e > 1e-12:
        nu = math.acos(max(-1.0, min(1.0, (ex * rx + ey * ry + ez * rz) / (e * rmag))))
        if rx * vx + ry * vy + rz * vz < 0:
            nu = TWO_PI - nu
    else:
        # circular: periapsis is undefined, so measure the argument of latitude
        # from the ascending node instead and report it as the anomaly.
        cn, sn = math.cos(node), math.sin(node)
        along = rx * cn + ry * sn
        if abs(math.sin(inc)) > 1e-12:
            nu = math.atan2(rz / math.sin(inc), along) % TWO_PI
        else:
            nu = (math.atan2(ry, rx) - node) % TWO_PI
    out = {
        "a": a, "e": e, "i": inc, "node": node, "peri": peri, "true_anomaly": nu,
        "r": rmag, "speed": math.sqrt(v2), "h": h, "energy": energy,
    }
    if e < 1.0 and a > 0:
        E = eccentric_from_true(nu, e)
        out["anomaly"] = (E - e * math.sin(E)) % TWO_PI
        out["period"] = TWO_PI * math.sqrt(a ** 3 / mu)
        out["q"] = a * (1 - e)
        out["apo"] = a * (1 + e)
    else:
        out["anomaly"] = float("nan")
        out["period"] = float("inf")
        # h^2 / (mu (1 + e)) holds for every conic, including the parabola,
        # where a(1 - e) would be infinity times zero
        out["q"] = h * h / (mu * (1.0 + e))
        out["apo"] = float("inf")
    return out


# --- universal-variable propagation --------------------------------------
def _stumpff(psi):
    """C2 and C3 of the Stumpff series, valid for elliptic, parabolic and
    hyperbolic arcs alike."""
    if psi > 1e-10:
        sq = math.sqrt(psi)
        return (1.0 - math.cos(sq)) / psi, (sq - math.sin(sq)) / (psi * sq)
    if psi < -1e-10:
        sq = math.sqrt(-psi)
        return ((math.cosh(sq) - 1.0) / (-psi),
                (math.sinh(sq) - sq) / ((-psi) * sq))
    # series about zero
    return (0.5 - psi / 24.0 + psi * psi / 720.0,
            1.0 / 6.0 - psi / 120.0 + psi * psi / 5040.0)


def kepler_step(mu, r0, v0, dt, tol=1e-13, maxiter=60, guess=None):
    """Propagate a two-body state exactly through `dt` (Bate-Mueller-White).

    Works for any eccentricity, including hyperbolic and near-parabolic arcs,
    which is what makes it usable inside a Wisdom-Holman mapping.
    """
    try:
        return _kepler_step(mu, r0, v0, dt, tol, maxiter, guess)
    except OverflowError:
        raise PhysicsError(
            "the two-body propagation overflowed during a close encounter",
            hint="Wisdom-Holman assumes well-separated Kepler orbits, and two bodies came "
                 "within a few mutual Hill radii of each other: use `using hybrid`, "
                 "or `using ias15`") from None


def _kepler_step(mu, r0, v0, dt, tol, maxiter, guess):
    if dt == 0.0:
        return tuple(r0), tuple(v0)
    r0m = math.sqrt(r0[0] ** 2 + r0[1] ** 2 + r0[2] ** 2)
    if r0m == 0.0:
        raise PhysicsError("cannot propagate a state at zero separation")
    v0sq = v0[0] ** 2 + v0[1] ** 2 + v0[2] ** 2
    sqmu = math.sqrt(mu)
    alpha = 2.0 / r0m - v0sq / mu                 # = 1/a
    sigma0 = (r0[0] * v0[0] + r0[1] * v0[1] + r0[2] * v0[2]) / sqmu

    if alpha > 1e-12:
        # Elliptic: the orbit is periodic, so fold multi-revolution steps into
        # one revolution.  Exact, and it keeps the solver well conditioned.
        span = sqmu * dt * alpha ** 1.5
        if span > TWO_PI or span < -TWO_PI:
            period = TWO_PI / (sqmu * alpha ** 1.5)
            dt -= math.floor(dt / period) * period
        chi = guess if guess is not None else sqmu * dt * alpha
    elif alpha < -1e-12:                          # hyperbolic
        a = 1.0 / alpha
        sign = 1.0 if dt >= 0 else -1.0
        arg = (-2.0 * mu * alpha * dt /
               (sigma0 * sqmu + sign * math.sqrt(-mu * a) * (1.0 - r0m * alpha)))
        chi = sign * math.sqrt(-a) * math.log(max(arg, 1e-300))
    else:                                         # near-parabolic
        chi = sqmu * dt / r0m

    def residual(x):
        psi = alpha * x * x
        c2, c3 = _stumpff(psi)
        f = (sigma0 * x * x * c2 + (1.0 - alpha * r0m) * x ** 3 * c3
             + r0m * x - sqmu * dt)
        # d f / d chi is the radius, which is strictly positive, so f is
        # monotonic in chi and a bracketed search can never fail
        dfdx = (x * x * c2 + sigma0 * x * (1.0 - psi * c3)
                + r0m * (1.0 - psi * c2))
        return f, dfdx

    converged = False
    target = sqmu * dt
    one_minus = 1.0 - alpha * r0m
    for _ in range(maxiter):
        psi = alpha * chi * chi
        if psi > 1e-10:                       # inlined Stumpff, this is the hot path
            sq = math.sqrt(psi)
            c2 = (1.0 - math.cos(sq)) / psi
            c3 = (sq - math.sin(sq)) / (psi * sq)
        elif psi < -1e-10:
            sq = math.sqrt(-psi)
            c2 = (math.cosh(sq) - 1.0) / (-psi)
            c3 = (math.sinh(sq) - sq) / ((-psi) * sq)
        else:
            c2 = 0.5 - psi / 24.0 + psi * psi / 720.0
            c3 = 1.0 / 6.0 - psi / 120.0 + psi * psi / 5040.0
        chi2 = chi * chi
        f = sigma0 * chi2 * c2 + one_minus * chi2 * chi * c3 + r0m * chi - target
        dfdx = chi2 * c2 + sigma0 * chi * (1.0 - psi * c3) + r0m * (1.0 - psi * c2)
        if dfdx <= 0.0:
            break
        dchi = -f / dfdx
        chi += dchi
        if abs(dchi) < tol * (1.0 + abs(chi)):
            converged = True
            break

    if not converged:
        # bisection on a monotonic residual: always gets there
        lo = 0.0 if dt >= 0 else -1.0
        hi = 1.0 if dt >= 0 else 0.0
        step = max(abs(sqmu * dt / max(r0m, 1e-30)), 1.0)
        for _ in range(200):
            if dt >= 0:
                hi = step
                if residual(hi)[0] > 0.0:
                    break
            else:
                lo = -step
                if residual(lo)[0] < 0.0:
                    break
            step *= 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            fm = residual(mid)[0]
            if fm > 0.0:
                hi = mid
            else:
                lo = mid
            if hi - lo < tol * (1.0 + abs(mid)):
                break
        chi = 0.5 * (lo + hi)
        for _ in range(12):                       # polish
            f, dfdx = residual(chi)
            if dfdx <= 0.0:
                break
            chi -= f / dfdx

    if not (chi == chi) or abs(chi) > 1e150:
        raise PhysicsError(
            "the two-body propagation blew up (the orbit is unbound or the "
            "bodies are effectively on top of each other)",
            hint="a Wisdom-Holman mapping cannot follow a close encounter; "
                 "use `using bs tolerance 1e-12` for systems that have them")
    psi = alpha * chi * chi
    c2, c3 = _stumpff(psi)
    ff = 1.0 - chi * chi * c2 / r0m
    gg = dt - chi ** 3 * c3 / sqmu
    try:
        r1 = tuple(ff * r0[k] + gg * v0[k] for k in range(3))
        r1m = math.sqrt(r1[0] ** 2 + r1[1] ** 2 + r1[2] ** 2)
    except OverflowError:
        raise PhysicsError(
            "the two-body propagation overflowed during a close encounter",
            hint="Wisdom-Holman assumes well-separated Kepler orbits, and two bodies came "
                 "within a few mutual Hill radii of each other: use `using hybrid`, "
                 "or `using ias15`") from None
    if r1m == 0.0:
        raise PhysicsError("two-body propagation reached the singularity")
    if not (r1m == r1m) or r1m == 0.0 or r1m > 1e150:
        raise PhysicsError(
            "the two-body propagation left the domain of the solver",
            hint="use `using bs tolerance 1e-12`, which adapts its step through "
                 "close encounters")
    gdot = 1.0 - chi * chi * c2 / r1m
    fdot = sqmu * chi * (psi * c3 - 1.0) / (r0m * r1m)
    v1 = tuple(fdot * r0[k] + gdot * v0[k] for k in range(3))
    if guess is not None:
        return r1, v1, chi
    return r1, v1


def circular_velocity(mu, r_vec, normal=(0.0, 0.0, 1.0)):
    """A velocity giving a circular orbit of radius |r| about the focus."""
    rx, ry, rz = r_vec
    rmag = math.sqrt(rx * rx + ry * ry + rz * rz)
    if rmag == 0:
        raise PhysicsError("a circular orbit needs a non-zero separation")
    nx, ny, nz = normal
    tx = ny * rz - nz * ry
    ty = nz * rx - nx * rz
    tz = nx * ry - ny * rx
    tmag = math.sqrt(tx * tx + ty * ty + tz * tz)
    if tmag < 1e-15:                     # r parallel to the normal: pick another axis
        tx, ty, tz = -rz, 0.0, rx
        tmag = math.sqrt(tx * tx + ty * ty + tz * tz)
    v = math.sqrt(mu / rmag)
    return (v * tx / tmag, v * ty / tmag, v * tz / tmag)


def orbital_period(mu, a):
    return TWO_PI * math.sqrt(a ** 3 / mu)


def mu_for(m1, m2=0.0):
    return G * (m1 + m2)
