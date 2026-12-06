"""Smooth external potentials, for problems where the mass is a field rather
than a list of bodies: a star orbiting in a galaxy, a cluster dissolving in a
tidal field, a satellite in a dark-matter halo.

Every potential exposes

    accel(x, y, z)  -> (ax, ay, az)      base units, AU/yr^2
    phi(x, y, z)    -> float             potential energy per unit mass
    v_circ(R)       -> float             circular speed in the mid-plane

and is written in IBScript base units (AU, Msun, yr), so G = 4*pi^2.
"""
from __future__ import annotations

import math

from ..errors import PhysicsError
from ..units import G

KPC = 206264806.247     # AU
KMS = 0.2109495261      # AU/yr per km/s


class Potential:
    name = "potential"

    def accel(self, x, y, z):
        raise NotImplementedError

    def phi(self, x, y, z):
        raise NotImplementedError

    def v_circ(self, R):
        ax, ay, az = self.accel(R, 0.0, 0.0)
        return math.sqrt(max(-ax * R, 0.0))

    def enclosed_mass(self, R):
        """Mass inside R implied by the mid-plane radial force."""
        ax, _, _ = self.accel(R, 0.0, 0.0)
        return max(-ax, 0.0) * R * R / G

    def describe(self):
        return self.name


class PointMass(Potential):
    name = "point mass"

    def __init__(self, mass):
        if mass <= 0:
            raise PhysicsError("a point-mass potential needs a positive mass")
        self.mass = mass

    def accel(self, x, y, z):
        r2 = x * x + y * y + z * z
        if r2 == 0:
            return (0.0, 0.0, 0.0)
        f = -G * self.mass / (r2 * math.sqrt(r2))
        return (f * x, f * y, f * z)

    def phi(self, x, y, z):
        r = math.sqrt(x * x + y * y + z * z)
        return -G * self.mass / r if r else -float("inf")

    def describe(self):
        return "point mass, M = %.4g Msun" % self.mass


class Plummer(Potential):
    name = "plummer"

    def __init__(self, mass, scale):
        self.mass, self.a = mass, scale

    def accel(self, x, y, z):
        s = x * x + y * y + z * z + self.a * self.a
        f = -G * self.mass / (s * math.sqrt(s))
        return (f * x, f * y, f * z)

    def phi(self, x, y, z):
        return -G * self.mass / math.sqrt(x * x + y * y + z * z + self.a * self.a)

    def describe(self):
        return "Plummer, M = %.4g Msun, a = %.4g AU" % (self.mass, self.a)


class Hernquist(Potential):
    name = "hernquist"

    def __init__(self, mass, scale):
        self.mass, self.a = mass, scale

    def accel(self, x, y, z):
        r = math.sqrt(x * x + y * y + z * z)
        if r == 0:
            return (0.0, 0.0, 0.0)
        f = -G * self.mass / ((r + self.a) ** 2) / r
        return (f * x, f * y, f * z)

    def phi(self, x, y, z):
        r = math.sqrt(x * x + y * y + z * z)
        return -G * self.mass / (r + self.a)

    def describe(self):
        return "Hernquist, M = %.4g Msun, a = %.4g AU" % (self.mass, self.a)


class MiyamotoNagai(Potential):
    """A flattened disc (Miyamoto & Nagai 1975)."""
    name = "miyamoto-nagai"

    def __init__(self, mass, a, b):
        self.mass, self.a, self.b = mass, a, b

    def accel(self, x, y, z):
        zeta = math.sqrt(z * z + self.b * self.b)
        w = self.a + zeta
        d2 = x * x + y * y + w * w
        d3 = d2 * math.sqrt(d2)
        gm = G * self.mass
        return (-gm * x / d3, -gm * y / d3, -gm * z * w / (zeta * d3))

    def phi(self, x, y, z):
        zeta = math.sqrt(z * z + self.b * self.b)
        return -G * self.mass / math.sqrt(x * x + y * y + (self.a + zeta) ** 2)

    def describe(self):
        return ("Miyamoto-Nagai disc, M = %.4g Msun, a = %.4g AU, b = %.4g AU"
                % (self.mass, self.a, self.b))


class NFW(Potential):
    """Navarro-Frenk-White halo, parametrised by the scale mass and radius.

    `mass` is 4*pi*rho_s*rs^3, so the mass inside r is
    M(r) = mass * [ln(1+r/rs) - (r/rs)/(1+r/rs)].
    """
    name = "nfw"

    def __init__(self, mass, scale):
        self.mass, self.rs = mass, scale

    def accel(self, x, y, z):
        r = math.sqrt(x * x + y * y + z * z)
        if r == 0:
            return (0.0, 0.0, 0.0)
        u = r / self.rs
        menc = self.mass * (math.log1p(u) - u / (1.0 + u))
        f = -G * menc / (r * r * r)
        return (f * x, f * y, f * z)

    def phi(self, x, y, z):
        r = math.sqrt(x * x + y * y + z * z)
        if r == 0:
            return -G * self.mass / self.rs
        return -G * self.mass * math.log1p(r / self.rs) / r

    def describe(self):
        return "NFW halo, Ms = %.4g Msun, rs = %.4g AU" % (self.mass, self.rs)


class LogarithmicHalo(Potential):
    """Flat-rotation-curve halo: phi = v0^2/2 * ln(R^2 + z^2/q^2 + d^2)."""
    name = "logarithmic"

    def __init__(self, v0, d, q=1.0):
        self.v0, self.d, self.q = v0, d, q

    def accel(self, x, y, z):
        s = x * x + y * y + (z / self.q) ** 2 + self.d * self.d
        f = -self.v0 * self.v0 / s
        return (f * x, f * y, f * z / (self.q * self.q))

    def phi(self, x, y, z):
        s = x * x + y * y + (z / self.q) ** 2 + self.d * self.d
        return 0.5 * self.v0 * self.v0 * math.log(s)

    def describe(self):
        return ("logarithmic halo, v0 = %.4g km/s, d = %.4g AU, q = %.3g"
                % (self.v0 / KMS, self.d, self.q))


class Isothermal(Potential):
    name = "isothermal"

    def __init__(self, v0, core=0.0):
        self.v0, self.core = v0, core

    def accel(self, x, y, z):
        r2 = x * x + y * y + z * z + self.core * self.core
        f = -self.v0 * self.v0 / r2
        return (f * x, f * y, f * z)

    def phi(self, x, y, z):
        return 0.5 * self.v0 * self.v0 * math.log(
            x * x + y * y + z * z + self.core * self.core)

    def describe(self):
        return "isothermal sphere, v0 = %.4g km/s" % (self.v0 / KMS)


class Composite(Potential):
    name = "composite"

    def __init__(self, parts, label=None):
        self.parts = list(parts)
        self.label = label

    def accel(self, x, y, z):
        ax = ay = az = 0.0
        for p in self.parts:
            a = p.accel(x, y, z)
            ax += a[0]
            ay += a[1]
            az += a[2]
        return (ax, ay, az)

    def phi(self, x, y, z):
        return sum(p.phi(x, y, z) for p in self.parts)

    def describe(self):
        inner = "; ".join(p.describe() for p in self.parts)
        return "%s = %s" % (self.label or "composite", inner)


def milky_way():
    """A standard three-component Milky Way.

    Hernquist bulge + Miyamoto-Nagai disc + logarithmic halo, with the
    parameters of Johnston, Spergel & Hernquist (1995) as used by Law &
    Majewski (2005).  Gives v_circ ~ 220 km/s at the solar radius.
    """
    return Composite([
        Hernquist(3.4e10, 0.7 * KPC),
        MiyamotoNagai(1.0e11, 6.5 * KPC, 0.26 * KPC),
        LogarithmicHalo(128.0 * KMS, 12.0 * KPC),
    ], label="Milky Way (Johnston+95)")


BUILDERS = {
    "point": PointMass, "point_mass": PointMass, "kepler": PointMass,
    "plummer": Plummer, "hernquist": Hernquist,
    "miyamoto_nagai": MiyamotoNagai, "disc": MiyamotoNagai, "disk": MiyamotoNagai,
    "nfw": NFW, "logarithmic": LogarithmicHalo, "log": LogarithmicHalo,
    "isothermal": Isothermal,
}
