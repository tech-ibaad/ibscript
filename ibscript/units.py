"""Dimensional quantities for IBScript.

Everything is stored internally in the *base* system

    length  AU
    mass    Msun
    time    yr        (Julian year, 365.25 d)
    angle   rad
    temp    K

which makes G ~ 4*pi^2 and keeps solar-system integrations numerically sweet.
A :class:`Quantity` carries a value (a float, or a 3-tuple for vectors) plus a
dimension exponent vector, so ``1 AU + 3 kg`` is caught before it reaches the
integrator.
"""
from __future__ import annotations

import math

from .errors import UnitError

DIM_NAMES = ("length", "mass", "time", "angle", "temperature")
BASE_SYMBOLS = ("AU", "Msun", "yr", "rad", "K")

DIMLESS = (0.0, 0.0, 0.0, 0.0, 0.0)
LENGTH = (1.0, 0.0, 0.0, 0.0, 0.0)
MASS = (0.0, 1.0, 0.0, 0.0, 0.0)
TIME = (0.0, 0.0, 1.0, 0.0, 0.0)
ANGLE = (0.0, 0.0, 0.0, 1.0, 0.0)
TEMPERATURE = (0.0, 0.0, 0.0, 0.0, 1.0)
VELOCITY = (1.0, 0.0, -1.0, 0.0, 0.0)
ACCELERATION = (1.0, 0.0, -2.0, 0.0, 0.0)
LUMINOSITY = (2.0, 1.0, -3.0, 0.0, 0.0)
PRESSURE = (-1.0, 1.0, -2.0, 0.0, 0.0)
DENSITY = (-3.0, 1.0, 0.0, 0.0, 0.0)
FORCE = (1.0, 1.0, -2.0, 0.0, 0.0)
AREA = (2.0, 0.0, 0.0, 0.0, 0.0)
FLUX = (0.0, 1.0, -3.0, 0.0, 0.0)
# Magnetic fields use Gaussian units, where B^2/(8 pi) is an energy density, so
# a field has the dimensions of the square root of a pressure.
FIELD = (-0.5, 0.5, -1.0, 0.0, 0.0)

# --- physical constants, SI ------------------------------------------------
AU_M = 1.495978707e11
YR_S = 3.15576e7
DAY_S = 86400.0
G_SI = 6.67430e-11
# The Sun's GM is known to 1e-10 but G only to 2e-5, so the solar mass in kg
# is defined from them: G * Msun is then exact, and so is every GM given as a
# mass ratio (the planets' are). Taking a kilogram figure for the Sun instead
# makes every period 1.5e-5 short: eight minutes a year.
GM_SUN_SI = 1.32712440041e20              # IAU 2015 B3, TDB-compatible
MSUN_KG = GM_SUN_SI / G_SI
LSUN_W = 3.828e26
RSUN_M = 6.957e8
PC_M = 3.0856775814913673e16
SIGMA_SB_SI = 5.670374419e-8
C_SI = 299792458.0

# --- the same constants, in base units -------------------------------------
G = G_SI * MSUN_KG * YR_S ** 2 / AU_M ** 3          # AU^3 Msun^-1 yr^-2
C = C_SI * YR_S / AU_M                              # AU/yr
LSUN = LSUN_W * YR_S ** 3 / (MSUN_KG * AU_M ** 2)   # Msun AU^2 yr^-3
RSUN = RSUN_M / AU_M                                # AU
TSUN = 5772.0                                       # K

# --- the unit table --------------------------------------------------------
# name -> (factor to base, dims)
UNITS = {}


def _add(names, factor, dims):
    for n in names:
        UNITS[n] = (float(factor), dims)


# length
_add(("m", "metre", "meter", "metres", "meters"), 1.0 / AU_M, LENGTH)
_add(("km", "kilometre", "kilometer", "kilometres", "kilometers"), 1e3 / AU_M, LENGTH)
_add(("cm",), 1e-2 / AU_M, LENGTH)
_add(("mm", "millimetre", "millimetres", "millimeter", "millimeters"), 1e-3 / AU_M, LENGTH)
_add(("um", "micron", "microns", "micrometre", "micrometres", "micrometer"), 1e-6 / AU_M, LENGTH)
_add(("nm", "nanometre", "nanometres", "nanometer"), 1e-9 / AU_M, LENGTH)
_add(("AU", "au", "astronomical_unit"), 1.0, LENGTH)
_add(("Rsun", "rsun", "solar_radius", "Rsol"), RSUN, LENGTH)
_add(("Rearth", "rearth"), 6.371e6 / AU_M, LENGTH)
_add(("Rjup", "rjup", "Rjupiter"), 6.9911e7 / AU_M, LENGTH)
_add(("pc", "parsec", "parsecs"), PC_M / AU_M, LENGTH)
_add(("kpc",), 1e3 * PC_M / AU_M, LENGTH)
_add(("Mpc",), 1e6 * PC_M / AU_M, LENGTH)
_add(("ly", "lightyear", "lightyears"), C_SI * YR_S / AU_M, LENGTH)

# mass
_add(("kg", "kilogram", "kilograms"), 1.0 / MSUN_KG, MASS)
_add(("g", "gram", "grams"), 1e-3 / MSUN_KG, MASS)
_add(("Msun", "msun", "solar_mass", "Msol"), 1.0, MASS)
_add(("Mearth", "mearth"), 5.97217e24 / MSUN_KG, MASS)
_add(("Mjup", "mjup", "Mjupiter"), 1.89812e27 / MSUN_KG, MASS)
_add(("Mmoon",), 7.342e22 / MSUN_KG, MASS)

# time
_add(("s", "sec", "second", "seconds"), 1.0 / YR_S, TIME)
_add(("min", "minute", "minutes"), 60.0 / YR_S, TIME)
_add(("h", "hr", "hour", "hours"), 3600.0 / YR_S, TIME)
_add(("d", "day", "days"), DAY_S / YR_S, TIME)
_add(("week", "weeks"), 7.0 * DAY_S / YR_S, TIME)
_add(("month", "months"), 1.0 / 12.0, TIME)           # a twelfth of a Julian year
_add(("yr", "y", "year", "years"), 1.0, TIME)
_add(("kyr", "kyrs"), 1e3, TIME)
_add(("Myr", "myr"), 1e6, TIME)
_add(("Gyr", "gyr"), 1e9, TIME)

# angle
_add(("rad", "radian", "radians"), 1.0, ANGLE)
_add(("deg", "degree", "degrees"), math.pi / 180.0, ANGLE)
_add(("arcmin",), math.pi / (180.0 * 60.0), ANGLE)
_add(("arcsec", "as"), math.pi / (180.0 * 3600.0), ANGLE)
_add(("mas",), math.pi / (180.0 * 3600.0 * 1e3), ANGLE)
_add(("turn", "turns", "rev"), 2.0 * math.pi, ANGLE)

# temperature
_add(("K", "kelvin"), 1.0, TEMPERATURE)

# luminosity
_add(("Lsun", "lsun", "solar_luminosity"), LSUN, LUMINOSITY)
_add(("W", "watt", "watts"), LSUN / LSUN_W, LUMINOSITY)

# pressure
_PA = AU_M * YR_S ** 2 / MSUN_KG
_add(("Pa", "pascal", "pascals"), _PA, PRESSURE)
_add(("hPa",), 1e2 * _PA, PRESSURE)
_add(("kPa",), 1e3 * _PA, PRESSURE)
_add(("MPa",), 1e6 * _PA, PRESSURE)
_add(("GPa",), 1e9 * _PA, PRESSURE)
_add(("TPa",), 1e12 * _PA, PRESSURE)
_add(("bar", "bars"), 1e5 * _PA, PRESSURE)
_add(("mbar", "millibar"), 1e2 * _PA, PRESSURE)
_add(("atm", "atmosphere_unit"), 101325.0 * _PA, PRESSURE)

# force: thrust
_N = MSUN_KG ** -1 * AU_M ** -1 * YR_S ** 2
_add(("N", "newton", "newtons"), _N, FORCE)
_add(("mN", "millinewton", "millinewtons"), 1e-3 * _N, FORCE)
_add(("uN", "micronewton", "micronewtons"), 1e-6 * _N, FORCE)
_add(("kN", "kilonewton", "kilonewtons"), 1e3 * _N, FORCE)
_add(("MN", "meganewton", "meganewtons"), 1e6 * _N, FORCE)
_add(("tonne", "tonnes"), 1e3 / MSUN_KG, MASS)
G0_SI = 9.80665                                   # standard gravity, for Isp

# irradiance: the solar constant at the Earth as a unit
_add(("Searth", "S_earth", "searth"), 1361.0 * (LSUN / LSUN_W) * AU_M ** 2, FLUX)

# magnetic field, Gaussian: 1 G = 1 g^1/2 cm^-1/2 s^-1
_GAUSS = math.sqrt(1e-3 / MSUN_KG) / math.sqrt(1e-2 / AU_M) * YR_S
_add(("gauss", "Gauss"), _GAUSS, FIELD)
_add(("mG", "milligauss"), 1e-3 * _GAUSS, FIELD)
_add(("tesla", "Tesla"), 1e4 * _GAUSS, FIELD)
_add(("mT",), 10.0 * _GAUSS, FIELD)
_add(("uT", "microtesla"), 1e-2 * _GAUSS, FIELD)
_add(("nT", "nanotesla"), 1e-5 * _GAUSS, FIELD)

# dimensionless
_add(("percent",), 0.01, DIMLESS)
_add(("ppm",), 1e-6, DIMLESS)


def is_unit(name):
    return name in UNITS


def parse_unit_expr(text, line=None, col=None):
    """Parse a compound unit string such as "km/s", "W/m^2" or "g/cm^3".

    An exponent binds to the unit immediately before it, so "W/m^2" is watts
    per square metre, not (watts per metre) squared.
    """
    import re
    toks = re.findall(r"[A-Za-z_]+|-?\d+(?:\.\d+)?|[/*^]", text)
    factor, dims = 1.0, DIMLESS
    op = "*"
    i = 0
    while i < len(toks):
        tok = toks[i]
        if tok in ("*", "/"):
            op = tok
            i += 1
            continue
        try:
            f, d = UNITS[tok]
        except KeyError:
            raise UnitError("unknown unit %r in %r" % (tok, text), line=line, col=col) from None
        i += 1
        if i + 1 < len(toks) + 1 and i < len(toks) and toks[i] == "^":
            power = float(toks[i + 1])
            f, d = f ** power, pow_dims(d, power)
            i += 2
        if op == "/":
            factor /= f
            dims = div_dims(dims, d)
        else:
            factor *= f
            dims = mul_dims(dims, d)
        op = "*"
    return factor, dims


def lookup_unit(name, line=None, col=None):
    try:
        return UNITS[name]
    except KeyError:
        if any(c in name for c in "/*^"):
            return parse_unit_expr(name, line, col)
        raise UnitError("unknown unit %r" % name, line=line, col=col,
                        hint="known units include AU, km, pc, Msun, Mearth, "
                             "yr, day, Myr, deg, K, Lsun") from None


def mul_dims(a, b):
    return tuple(x + y for x, y in zip(a, b))


def div_dims(a, b):
    return tuple(x - y for x, y in zip(a, b))


def pow_dims(a, n):
    return tuple(x * n for x in a)


def dims_label(dims):
    """Human-readable name for a dimension vector."""
    named = {
        DIMLESS: "dimensionless", LENGTH: "length", MASS: "mass", TIME: "time",
        ANGLE: "angle", TEMPERATURE: "temperature", VELOCITY: "velocity",
        ACCELERATION: "acceleration", LUMINOSITY: "luminosity",
        FORCE: "force", AREA: "area",
        PRESSURE: "pressure", DENSITY: "density", FLUX: "irradiance",
        FIELD: "magnetic field",
    }
    key = tuple(float(d) for d in dims)
    if key in named:
        return named[key]
    parts = []
    for sym, e in zip(BASE_SYMBOLS, dims):
        if e == 0:
            continue
        if e == 1:
            parts.append(sym)
        else:
            parts.append("%s^%g" % (sym, e))
    return " ".join(parts) or "dimensionless"


# preferred display unit per dimension
_DISPLAY = {
    LENGTH: ("AU", 1.0),
    MASS: ("Msun", 1.0),
    TIME: ("yr", 1.0),
    ANGLE: ("deg", math.pi / 180.0),
    TEMPERATURE: ("K", 1.0),
    VELOCITY: ("AU/yr", 1.0),
    ACCELERATION: ("AU/yr^2", 1.0),
    LUMINOSITY: ("Lsun", LSUN),
    PRESSURE: ("bar", 1e5 * AU_M * YR_S ** 2 / MSUN_KG),
    FIELD: ("gauss", math.sqrt(1e-3 / MSUN_KG) / math.sqrt(1e-2 / AU_M) * YR_S),
}


class Quantity:
    """A number (or 3-vector) tagged with physical dimensions."""

    __slots__ = ("value", "dims")

    def __init__(self, value, dims=DIMLESS):
        if isinstance(value, Quantity):
            dims = value.dims
            value = value.value
        if isinstance(value, (list, tuple)):
            self.value = tuple(float(v) for v in value)
        else:
            self.value = float(value)
        self.dims = tuple(float(d) for d in dims)

    # -- helpers ------------------------------------------------------
    @property
    def is_vector(self):
        return isinstance(self.value, tuple)

    @property
    def dimensionless(self):
        return all(d == 0 for d in self.dims)

    def same_dims(self, other):
        return all(abs(a - b) < 1e-9 for a, b in zip(self.dims, other.dims))

    def check(self, dims, what="value", line=None, col=None):
        """Return the base-unit value, asserting the dimension."""
        if not all(abs(a - b) < 1e-9 for a, b in zip(self.dims, dims)):
            raise UnitError(
                "%s must be a %s, got %s" % (what, dims_label(dims), dims_label(self.dims)),
                line=line, col=col)
        return self.value

    def scalar(self, dims=None, what="value", line=None, col=None):
        if self.is_vector:
            raise UnitError("%s must be a single number, got a vector" % what,
                            line=line, col=col)
        if dims is not None:
            return self.check(dims, what, line, col)
        return self.value

    def vector(self, dims=None, what="value", line=None, col=None):
        if not self.is_vector:
            raise UnitError("%s must be a vector like (x, y, z)" % what, line=line, col=col)
        if dims is not None:
            return self.check(dims, what, line, col)
        return self.value

    def to(self, unit_name, line=None, col=None):
        factor, dims = lookup_unit(unit_name, line, col)
        if not self.same_dims(Quantity(1.0, dims)):
            raise UnitError("cannot express %s as %s" % (dims_label(self.dims), unit_name),
                            line=line, col=col)
        if self.is_vector:
            return tuple(v / factor for v in self.value)
        return self.value / factor

    def magnitude(self):
        if self.is_vector:
            x, y, z = self.value
            return Quantity(math.sqrt(x * x + y * y + z * z), self.dims)
        return Quantity(abs(self.value), self.dims)

    # -- arithmetic ---------------------------------------------------
    def _binary_add(self, other, sign):
        other = as_quantity(other)
        if not self.same_dims(other):
            raise UnitError("cannot add %s and %s" %
                            (dims_label(self.dims), dims_label(other.dims)))
        if self.is_vector != other.is_vector:
            raise UnitError("cannot add a vector and a scalar")
        if self.is_vector:
            return Quantity(tuple(a + sign * b for a, b in zip(self.value, other.value)), self.dims)
        return Quantity(self.value + sign * other.value, self.dims)

    def __add__(self, other):
        return self._binary_add(other, 1.0)

    def __sub__(self, other):
        return self._binary_add(other, -1.0)

    def __neg__(self):
        if self.is_vector:
            return Quantity(tuple(-v for v in self.value), self.dims)
        return Quantity(-self.value, self.dims)

    def __mul__(self, other):
        other = as_quantity(other)
        dims = mul_dims(self.dims, other.dims)
        if self.is_vector and other.is_vector:
            raise UnitError("cannot multiply two vectors (use dot() or cross())")
        if self.is_vector:
            return Quantity(tuple(v * other.value for v in self.value), dims)
        if other.is_vector:
            return Quantity(tuple(self.value * v for v in other.value), dims)
        return Quantity(self.value * other.value, dims)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_quantity(other)
        if other.is_vector:
            raise UnitError("cannot divide by a vector")
        if other.value == 0:
            raise UnitError("division by zero")
        dims = div_dims(self.dims, other.dims)
        if self.is_vector:
            return Quantity(tuple(v / other.value for v in self.value), dims)
        return Quantity(self.value / other.value, dims)

    def __rtruediv__(self, other):
        return as_quantity(other) / self

    def __pow__(self, n):
        n = as_quantity(n)
        if not n.dimensionless or n.is_vector:
            raise UnitError("exponent must be a plain number")
        if self.is_vector:
            raise UnitError("cannot raise a vector to a power")
        return Quantity(self.value ** n.value, pow_dims(self.dims, n.value))

    def __eq__(self, other):
        if not isinstance(other, Quantity):
            return NotImplemented
        return self.value == other.value and self.same_dims(other)

    def __hash__(self):
        return hash((self.value, self.dims))

    def __lt__(self, other):
        other = as_quantity(other)
        if not self.same_dims(other):
            raise UnitError("cannot compare %s with %s" %
                            (dims_label(self.dims), dims_label(other.dims)))
        return self.value < other.value

    # -- display ------------------------------------------------------
    def display_unit(self):
        """(factor, symbol) of the unit `display` would choose."""
        key = tuple(self.dims)
        if key in _DISPLAY:
            sym, factor = _DISPLAY[key]
            return factor, sym
        if all(d == 0 for d in self.dims):
            return 1.0, ""
        return 1.0, _base_symbol(self.dims)

    def display(self, unit=None):
        key = tuple(self.dims)
        if unit is not None:
            factor, _ = lookup_unit(unit)
            sym = unit
        elif key in _DISPLAY:
            sym, factor = _DISPLAY[key]
        elif all(d == 0 for d in self.dims):
            sym, factor = "", 1.0
        else:
            sym, factor = _base_symbol(self.dims), 1.0
        if self.is_vector:
            body = "(" + ", ".join(_fmt(v / factor) for v in self.value) + ")"
        else:
            body = _fmt(self.value / factor)
        return (body + " " + sym).strip()

    def __repr__(self):
        return "<%s>" % self.display()

    __str__ = display


def _base_symbol(dims):
    parts = []
    for sym, e in zip(BASE_SYMBOLS, dims):
        if e == 0:
            continue
        parts.append(sym if e == 1 else "%s^%g" % (sym, e))
    return " ".join(parts)


def _fmt(x):
    if x == 0:
        return "0"
    ax = abs(x)
    if ax >= 1e6 or ax < 1e-4:
        return "%.6g" % x
    return ("%.6f" % x).rstrip("0").rstrip(".")


def as_quantity(x):
    if isinstance(x, Quantity):
        return x
    if isinstance(x, (int, float)):
        return Quantity(float(x))
    if isinstance(x, (list, tuple)) and len(x) == 3:
        return Quantity(tuple(x))
    raise UnitError("expected a number or quantity, got %r" % (x,))


def quantity(value, unit_name, line=None, col=None):
    factor, dims = lookup_unit(unit_name, line, col)
    if isinstance(value, (list, tuple)):
        return Quantity(tuple(v * factor for v in value), dims)
    return Quantity(value * factor, dims)


def dot(a, b):
    a, b = as_quantity(a), as_quantity(b)
    if not (a.is_vector and b.is_vector):
        raise UnitError("dot() needs two vectors")
    return Quantity(sum(x * y for x, y in zip(a.value, b.value)), mul_dims(a.dims, b.dims))


def cross(a, b):
    a, b = as_quantity(a), as_quantity(b)
    if not (a.is_vector and b.is_vector):
        raise UnitError("cross() needs two vectors")
    (ax, ay, az), (bx, by, bz) = a.value, b.value
    return Quantity((ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx),
                    mul_dims(a.dims, b.dims))
