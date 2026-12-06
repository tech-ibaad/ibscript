"""Forces on spacecraft: atmospheric drag, engine thrust, and the shadows that
switch radiation pressure off.

All three plug into ForceModel as "extras": objects with

    apply(pos, vel, t, masses, acc)    add accelerations in place
    remap(index_map)                   follow the bodies through a merger
    describe()                         one phrase for `report forces`

Everything works in IBScript's base units (AU, Msun, yr).
"""
from __future__ import annotations

import math

from ..errors import PhysicsError
from ..units import AU_M, MSUN_KG, YR_S, G0_SI

KG_M3 = AU_M ** 3 / MSUN_KG               # kg/m^3 -> Msun/AU^3
G0 = G0_SI * YR_S ** 2 / AU_M             # standard gravity in AU/yr^2

# Vallado (2013), Table 8-4: the exponential model fitted to the CIRA-72
# atmosphere in bands. Base altitude (km), density there (kg/m^3), scale
# height (km). Mean solar activity; real densities above ~200 km swing by a
# factor of several over the solar cycle.
EARTH_TABLE = (
    (0, 1.225, 7.249), (25, 3.899e-2, 6.349), (30, 1.774e-2, 6.682),
    (40, 3.972e-3, 7.554), (50, 1.057e-3, 8.382), (60, 3.206e-4, 7.714),
    (70, 8.770e-5, 6.549), (80, 1.905e-5, 5.799), (90, 3.396e-6, 5.382),
    (100, 5.297e-7, 5.877), (110, 9.661e-8, 7.263), (120, 2.438e-8, 9.473),
    (130, 8.484e-9, 12.636), (140, 3.845e-9, 16.149), (150, 2.070e-9, 22.523),
    (180, 5.464e-10, 29.740), (200, 2.789e-10, 37.105), (250, 7.248e-11, 45.546),
    (300, 2.418e-11, 53.628), (350, 9.518e-12, 53.298), (400, 3.725e-12, 58.515),
    (450, 1.585e-12, 60.828), (500, 6.967e-13, 63.822), (600, 1.454e-13, 71.835),
    (700, 3.614e-14, 88.667), (800, 1.170e-14, 124.64), (900, 5.245e-15, 181.05),
    (1000, 3.019e-15, 268.00),
)

# single exponentials from the NASA planetary fact sheets: surface density
# (kg/m^3) and scale height (km)
EXPONENTIAL = {
    "mars": (0.020, 11.1),
    "venus": (65.0, 15.9),
    "titan": (5.3, 21.0),
}

TOP_KM = 2500.0       # above this nothing is left worth integrating


class AirModel:
    """Density against altitude above a body's surface."""

    def __init__(self, name, table):
        self.name = name
        self.table = table               # ((h0 km, rho0 kg/m^3, H km), ...)
        self.flattening = 0.0            # of the planet: heights over its ellipsoid

    @classmethod
    def named(cls, name):
        key = name.lower()
        if key == "earth":
            return cls("earth", EARTH_TABLE)
        if key in EXPONENTIAL:
            rho, h = EXPONENTIAL[key]
            return cls(key, ((0.0, rho, h),))
        return None

    @classmethod
    def exponential(cls, rho0_kg_m3, scale_km):
        if not rho0_kg_m3 > 0 or not scale_km > 0:
            raise PhysicsError("an exponential atmosphere needs a positive density "
                               "and scale height")
        return cls("exponential", ((0.0, rho0_kg_m3, scale_km),))

    def density_si(self, h_km):
        """kg/m^3 at altitude h_km; below the surface, the surface value.

        Between two tabulated altitudes the density is interpolated in its
        logarithm, so it passes through every tabulated value and never jumps:
        the bands of the published fit do not quite meet, and an adaptive
        integrator cannot step across a jump in the force. Above the last
        row, its scale height carries on."""
        if h_km > TOP_KM:
            return 0.0
        h = max(h_km, 0.0)
        rows = self.table
        for (h0, rho0, scale), nxt in zip(rows, rows[1:] + (None,)):
            if nxt is None or h < nxt[0]:
                if nxt is None:
                    return rho0 * math.exp(-(h - h0) / scale)
                f = (h - h0) / (nxt[0] - h0)
                return rho0 * (nxt[1] / rho0) ** f
        return rows[0][1]

    def describe(self):
        if self.name == "exponential" or len(self.table) == 1:
            h0, rho, scale = self.table[0]
            return "%s (%.3g kg/m^3, H = %.3g km)" % (self.name, rho, scale)
        return "%s (CIRA-72 bands, Vallado 2013)" % self.name


def flattened(model, f):
    """`model` for a planet of flattening f (a copy if it has to change)."""
    f = f or 0.0
    if model is None or model.flattening == f:
        return model
    out = AirModel(model.name, model.table)
    out.flattening = f
    return out


def height_km(model, rx, ry, rz, r, radius, axis):
    """Altitude in km over the planet's ellipsoid (a sphere if it has no
    flattening or no known spin axis). `radius` is the mean radius; within
    100 m of the exact geodetic height, far below what the air can tell."""
    f = model.flattening
    if f and axis is not None:
        n = math.sqrt(axis[0] ** 2 + axis[1] ** 2 + axis[2] ** 2)
        if n > 0.0:
            s = (rx * axis[0] + ry * axis[1] + rz * axis[2]) / (r * n)
            a = radius / (1.0 - f / 3.0)
            return (r - a * (1.0 - f * s * s)) * AU_M / 1e3
    return (r - radius) * AU_M / 1e3


# --- drag -----------------------------------------------------------------
class Drag:
    """a = -1/2 rho (Cd A / m) |v_rel| v_rel, relative to air that turns with
    the planet. `craft` holds (index, Cd*A in AU^2); `airs` holds (index,
    AirModel, radius in AU, angular velocity vector in rad/yr)."""

    def __init__(self, craft, airs):
        self.craft = list(craft)
        self.airs = list(airs)

    def apply(self, pos, vel, t, masses, acc):
        for k, cda in self.craft:
            m = masses[k]
            if m <= 0.0:
                continue
            for i, model, radius, w in self.airs:
                if i == k:
                    continue
                rx = pos[k][0] - pos[i][0]
                ry = pos[k][1] - pos[i][1]
                rz = pos[k][2] - pos[i][2]
                r = math.sqrt(rx * rx + ry * ry + rz * rz)
                h_km = height_km(model, rx, ry, rz, r, radius, w)
                if h_km > TOP_KM:
                    continue
                rho = model.density_si(h_km) * KG_M3
                # velocity relative to the co-rotating air: v - w x r
                vx = vel[k][0] - vel[i][0] - (w[1] * rz - w[2] * ry)
                vy = vel[k][1] - vel[i][1] - (w[2] * rx - w[0] * rz)
                vz = vel[k][2] - vel[i][2] - (w[0] * ry - w[1] * rx)
                speed = math.sqrt(vx * vx + vy * vy + vz * vz)
                f = -0.5 * rho * cda / m * speed
                acc[k][0] += f * vx
                acc[k][1] += f * vy
                acc[k][2] += f * vz

    def remap(self, index):
        craft = [(index[k], c) for k, c in self.craft if k in index]
        airs = [(index[i],) + tuple(rest) for i, *rest in self.airs if i in index]
        return Drag(craft, airs) if craft and airs else None

    def describe(self):
        return "drag on %d in %s" % (len(self.craft), ", ".join(
            a[1].describe() for a in self.airs))


def air_density(pos, airs, k):
    """kg/m^3 at body k from every atmosphere (for the `air_density` function)."""
    total = 0.0
    for i, model, radius, axis in airs:
        if i == k:
            continue
        d = [pos[k][c] - pos[i][c] for c in range(3)]
        r = math.sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
        total += model.density_si(height_km(model, d[0], d[1], d[2], r, radius, axis))
    return total


# --- thrust ---------------------------------------------------------------
DIRECTIONS = ("prograde", "retrograde", "radial", "inward", "normal", "antinormal")


class Thrust:
    """A constant thrust F (Msun AU/yr^2) on body k, steered relative to body
    `ref`. With an exhaust speed ve = Isp g0 the mass falls as m0 - F t / ve,
    and the engine stops when it reaches `dry`."""

    def __init__(self, k, force, direction, ref, t0, m0, ve=None, dry=0.0, label=""):
        if direction not in DIRECTIONS:
            raise PhysicsError("unknown thrust direction %r" % direction)
        self.k, self.force, self.direction, self.ref = k, force, direction, ref
        self.t0, self.m0, self.ve, self.dry = t0, m0, ve, dry
        self.label = label
        self.mdot = force / ve if ve else 0.0
        if self.mdot > 0 and dry > 0:
            self.t_out = t0 + (m0 - dry) / self.mdot
        else:
            self.t_out = float("inf")

    def mass(self, t):
        if not self.mdot:
            return self.m0
        return max(self.m0 - self.mdot * (min(t, self.t_out) - self.t0), self.dry or 0.0)

    def apply(self, pos, vel, t, masses, acc):
        if t >= self.t_out or t < self.t0 - 1e-12:
            return
        k, j = self.k, self.ref
        r = [pos[k][c] - pos[j][c] for c in range(3)]
        v = [vel[k][c] - vel[j][c] for c in range(3)]
        d = self.direction
        if d in ("prograde", "retrograde"):
            u = v
        elif d in ("radial", "inward"):
            u = r
        else:
            u = [r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2],
                 r[0] * v[1] - r[1] * v[0]]
        n = math.sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2])
        if n == 0.0:
            return
        m = self.mass(t)
        if m <= 0.0:
            return
        sign = -1.0 if d in ("retrograde", "inward", "antinormal") else 1.0
        a = sign * self.force / m / n
        acc[k][0] += a * u[0]
        acc[k][1] += a * u[1]
        acc[k][2] += a * u[2]

    def remap(self, index):
        if self.k not in index or self.ref not in index:
            return None
        t = Thrust(index[self.k], self.force, self.direction, index[self.ref],
                   self.t0, self.m0, self.ve, self.dry, self.label)
        return t

    def describe(self):
        return "thrust on %s" % (self.label or "a body")


# --- shadows --------------------------------------------------------------
def shadow_factor(p, ps, rs, occulters, pos, skip):
    """Fraction of the light source (centre ps, radius rs, which may be 0) seen
    from p, behind every occulter (index, radius) in turn.

    The conical model of Montenbruck & Gill (2000, sec. 3.4.2): umbra,
    penumbra and annular eclipses from the overlap of two discs on the sky.
    """
    sx, sy, sz = ps[0] - p[0], ps[1] - p[1], ps[2] - p[2]
    ds = math.sqrt(sx * sx + sy * sy + sz * sz)
    if ds == 0.0:
        return 1.0
    a = math.asin(min(1.0, rs / ds)) if rs else 0.0
    lit = 1.0
    for o, ro in occulters:
        if o in skip:
            continue
        ox, oy, oz = pos[o][0] - p[0], pos[o][1] - p[1], pos[o][2] - p[2]
        do = math.sqrt(ox * ox + oy * oy + oz * oz)
        if do >= ds or do == 0.0:
            continue                       # behind the source, or the body itself
        if ox * sx + oy * sy + oz * sz <= 0.0:
            continue                       # on the far side from the source
        if do <= ro:
            return 0.0                     # inside it
        b = math.asin(ro / do)
        cosc = (ox * sx + oy * sy + oz * sz) / (do * ds)
        c = math.acos(max(-1.0, min(1.0, cosc)))
        if c >= a + b:
            continue                       # clear
        if a == 0.0:
            return 0.0                     # a point source behind the disc
        if c <= b - a:
            return 0.0                     # total
        if c <= a - b:
            lit *= 1.0 - (b * b) / (a * a)  # annular
            continue
        x = (c * c + a * a - b * b) / (2.0 * c)
        y = math.sqrt(max(a * a - x * x, 0.0))
        area = (a * a * math.acos(max(-1.0, min(1.0, x / a)))
                + b * b * math.acos(max(-1.0, min(1.0, (c - x) / b))) - c * y)
        lit *= max(0.0, 1.0 - area / (math.pi * a * a))
    return lit
