"""Calendar dates, time scales, and the orientation of the Earth.

A run starts at an epoch, held internally as a Julian date in TDB, the time
scale of the planetary ephemerides. Dates are written and read in UTC unless
they say otherwise:

    "2026-12-06"                      midnight UTC
    "2026-12-06 14:30"                also "2026-12-06T14:30:00.25Z"
    "2026-12-06 14:30 TT"             or TAI, TDB, UTC
    "JD 2461015.5", "MJD 61015"       Julian dates, in UTC unless a scale follows
    "J2000"                           2000-01-01 12:00 TT

UTC runs with leap seconds; TAI = UTC + (leap seconds); TT = TAI + 32.184 s;
TDB differs from TT by under 2 ms (Fairhead & Bretagnon's leading terms). UT1,
the angle of the Earth, is taken equal to UTC: they differ by under 0.9 s,
which puts a ground track out by up to 400 m at the equator.

The Earth's orientation is IAU 1976 precession, the leading terms of IAU 1980
nutation (good to about 0.5 arcsec) and Greenwich sidereal time, which is what
the TEME frame of a TLE is defined against.
"""
from __future__ import annotations

import math
import re

J2000 = 2451545.0               # 2000-01-01 12:00 TT, as a Julian date
MJD0 = 2400000.5
SECOND = 1.0 / 86400.0
TT_TAI = 32.184                  # seconds
ARCSEC = math.pi / (180.0 * 3600.0)

# TAI - UTC from 1972, when whole leap seconds began. (year, month, seconds)
# from that month's first day. No leap second has been added since 2017; this
# table is current to the IERS Bulletin C of 2026.
LEAP_SECONDS = (
    (1972, 1, 10), (1972, 7, 11), (1973, 1, 12), (1974, 1, 13), (1975, 1, 14),
    (1976, 1, 15), (1977, 1, 16), (1978, 1, 17), (1979, 1, 18), (1980, 1, 19),
    (1981, 7, 20), (1982, 7, 21), (1983, 7, 22), (1985, 7, 23), (1988, 1, 24),
    (1990, 1, 25), (1991, 1, 26), (1992, 7, 27), (1993, 7, 28), (1994, 7, 29),
    (1996, 1, 30), (1997, 7, 31), (1999, 1, 32), (2006, 1, 33), (2009, 1, 34),
    (2012, 7, 35), (2015, 7, 36), (2017, 1, 37),
)

SCALES = ("UTC", "UT", "UT1", "TAI", "TT", "TDB", "TDT", "GPS")


class DateError(ValueError):
    pass


# --- the calendar ---------------------------------------------------------
def calendar_to_jd(year, month, day, hour=0, minute=0, second=0.0):
    """Julian date of a Gregorian calendar date (Meeus, ch. 7)."""
    if not 1 <= month <= 12:
        raise DateError("month %d is not 1 to 12" % month)
    if not 1 <= day <= _days_in(year, month):
        raise DateError("%04d-%02d has no day %d" % (year, month, day))
    if not (0 <= hour <= 24 and 0 <= minute < 60 and 0 <= second < 61):
        raise DateError("%02d:%02d:%g is not a time of day" % (hour, minute, second))
    y, m = (year - 1, month + 12) if month <= 2 else (year, month)
    a = y // 100
    b = 2 - a + a // 4
    jd0 = math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1)) + day + b - 1524.5
    return jd0 + (hour + minute / 60.0 + second / 3600.0) / 24.0


def jd_to_calendar(jd):
    """(year, month, day, hour, minute, second) of a Julian date."""
    z = math.floor(jd + 0.5)
    f = jd + 0.5 - z
    if z >= 2299161:
        alpha = math.floor((z - 1867216.25) / 36524.25)
        a = z + 1 + alpha - alpha // 4
    else:
        a = z
    b = a + 1524
    c = math.floor((b - 122.1) / 365.25)
    d = math.floor(365.25 * c)
    e = math.floor((b - d) / 30.6001)
    day = int(b - d - math.floor(30.6001 * e))
    month = int(e - 1 if e < 14 else e - 13)
    year = int(c - 4716 if month > 2 else c - 4715)
    secs = f * 86400.0
    secs = round(secs, 6)
    if secs >= 86400.0:
        # rounding carried into the next day
        return jd_to_calendar(math.floor(jd + 0.5) + 0.5)
    hour = int(secs // 3600)
    minute = int((secs - hour * 3600) // 60)
    second = secs - hour * 3600 - minute * 60
    return year, month, day, hour, minute, second


def _days_in(year, month):
    if month == 2:
        leap = year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)
        return 29 if leap else 28
    return 30 if month in (4, 6, 9, 11) else 31


# --- time scales ----------------------------------------------------------
def tai_minus_utc(jd_utc):
    """Leap seconds in force at a UTC Julian date (10 s before 1972)."""
    value = 10
    for year, month, sec in LEAP_SECONDS:
        if jd_utc >= calendar_to_jd(year, month, 1):
            value = sec
        else:
            break
    return value


def _tdb_minus_tt(jd_tt):
    g = math.radians(357.53 + 0.98560028 * (jd_tt - J2000))
    return 0.001657 * math.sin(g) + 0.000014 * math.sin(2 * g)


def to_tdb(jd, scale="UTC"):
    """Convert a Julian date on `scale` to TDB."""
    scale = scale.upper()
    if scale in ("UTC", "UT", "UT1"):
        jd_tt = jd + (tai_minus_utc(jd) + TT_TAI) * SECOND
    elif scale == "TAI":
        jd_tt = jd + TT_TAI * SECOND
    elif scale == "GPS":
        jd_tt = jd + (19.0 + TT_TAI) * SECOND
    elif scale in ("TT", "TDT"):
        jd_tt = jd
    elif scale == "TDB":
        return jd
    else:
        raise DateError("unknown time scale %r (use one of %s)" % (scale, ", ".join(SCALES)))
    return jd_tt + _tdb_minus_tt(jd_tt) * SECOND


def tdb_to_tt(jd_tdb):
    return jd_tdb - _tdb_minus_tt(jd_tdb) * SECOND


def tdb_to_utc(jd_tdb):
    """UTC Julian date of a TDB one (the inverse of to_tdb)."""
    jd_tt = tdb_to_tt(jd_tdb)
    guess = jd_tt - (37 + TT_TAI) * SECOND
    for _ in range(3):
        guess = jd_tt - (tai_minus_utc(guess) + TT_TAI) * SECOND
    return guess


# --- reading and writing dates --------------------------------------------
_DATE = re.compile(
    r"^\s*(?P<y>[-+]?\d{1,5})-(?P<mo>\d{1,2})-(?P<d>\d{1,2})"
    r"(?:[T\s]+(?P<h>\d{1,2}):(?P<mi>\d{2})(?::(?P<s>\d{1,2}(?:\.\d*)?))?)?"
    r"\s*(?P<z>Z)?\s*(?P<scale>[A-Za-z][A-Za-z0-9]*)?\s*$")
_JD = re.compile(r"^\s*(?P<kind>JD|MJD)\s*(?P<v>[-+]?\d+(?:\.\d*)?)\s*(?P<scale>[A-Za-z]+)?\s*$",
                 re.I)


def parse(text):
    """TDB Julian date of a written date; raises DateError if it is not one."""
    s = text.strip()
    if re.match(r"^J2000(\.0)?$", s, re.I):
        return to_tdb(J2000, "TT")
    m = _JD.match(s)
    if m:
        v = float(m.group("v"))
        if m.group("kind").upper() == "MJD":
            v += MJD0
        return to_tdb(v, m.group("scale") or "UTC")
    m = _DATE.match(s)
    if not m:
        raise DateError("%r is not a date: write \"2026-12-06\", \"2026-12-06 14:30 UTC\", "
                        "\"JD 2461015.5\" or \"J2000\"" % text)
    scale = (m.group("scale") or "UTC").upper()
    if m.group("z") and scale != "UTC":
        raise DateError("%r gives both Z (UTC) and %s" % (text, scale))
    if scale not in SCALES:
        raise DateError("unknown time scale %r in %r (use one of %s)"
                        % (m.group("scale"), text, ", ".join(SCALES)))
    jd = calendar_to_jd(int(m.group("y")), int(m.group("mo")), int(m.group("d")),
                        int(m.group("h") or 0), int(m.group("mi") or 0),
                        float(m.group("s") or 0.0))
    return to_tdb(jd, scale)


def format_utc(jd_tdb, decimals=0):
    """'2026-12-06 14:30:00 UTC' for a TDB Julian date, rounded to `decimals`
    places of a second."""
    scale = 10 ** decimals
    y, mo, d, h, mi, s = jd_to_calendar(tdb_to_utc(jd_tdb) + 0.5 / scale * SECOND)
    s = math.floor(s * scale + 1e-6) / scale
    sec = "%0*.*f" % (3 + decimals, decimals, s) if decimals else "%02d" % int(s)
    return "%04d-%02d-%02d %02d:%02d:%s UTC" % (y, mo, d, h, mi, sec)


# --- the Earth's orientation ----------------------------------------------
def _rx(a):
    c, s = math.cos(a), math.sin(a)
    return ((1.0, 0.0, 0.0), (0.0, c, s), (0.0, -s, c))


def _ry(a):
    c, s = math.cos(a), math.sin(a)
    return ((c, 0.0, -s), (0.0, 1.0, 0.0), (s, 0.0, c))


def _rz(a):
    c, s = math.cos(a), math.sin(a)
    return ((c, s, 0.0), (-s, c, 0.0), (0.0, 0.0, 1.0))


def _mul(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3))
                 for i in range(3))


def _t(a):
    return tuple(tuple(a[j][i] for j in range(3)) for i in range(3))


def apply(m, v):
    return tuple(m[i][0] * v[0] + m[i][1] * v[1] + m[i][2] * v[2] for i in range(3))


def precession(jd_tt):
    """J2000 mean equator -> mean equator of date (IAU 1976)."""
    t = (jd_tt - J2000) / 36525.0
    zeta = (2306.2181 * t + 0.30188 * t * t + 0.017998 * t ** 3) * ARCSEC
    theta = (2004.3109 * t - 0.42665 * t * t - 0.041833 * t ** 3) * ARCSEC
    z = (2306.2181 * t + 1.09468 * t * t + 0.018203 * t ** 3) * ARCSEC
    return _mul(_rz(-z), _mul(_ry(theta), _rz(-zeta)))


def mean_obliquity(jd_tt):
    t = (jd_tt - J2000) / 36525.0
    return (84381.448 - 46.8150 * t - 0.00059 * t * t + 0.001813 * t ** 3) * ARCSEC


def nutation_angles(jd_tt):
    """(dpsi, deps) in radians: the largest terms of IAU 1980 nutation."""
    t = (jd_tt - J2000) / 36525.0
    om = math.radians(125.04452 - 1934.136261 * t)       # Moon's node
    ls = math.radians(280.4665 + 36000.7698 * t)         # Sun's mean longitude
    lm = math.radians(218.3165 + 481267.8813 * t)        # Moon's mean longitude
    dpsi = (-17.20 * math.sin(om) - 1.32 * math.sin(2 * ls)
            - 0.23 * math.sin(2 * lm) + 0.21 * math.sin(2 * om))
    deps = (9.20 * math.cos(om) + 0.57 * math.cos(2 * ls)
            + 0.10 * math.cos(2 * lm) - 0.09 * math.cos(2 * om))
    return dpsi * ARCSEC, deps * ARCSEC


def nutation(jd_tt):
    """Mean equator of date -> true equator of date."""
    eps = mean_obliquity(jd_tt)
    dpsi, deps = nutation_angles(jd_tt)
    return _mul(_rx(-(eps + deps)), _mul(_rz(-dpsi), _rx(eps)))


def equation_of_equinoxes(jd_tt):
    dpsi, _ = nutation_angles(jd_tt)
    return dpsi * math.cos(mean_obliquity(jd_tt))


def gmst(jd_ut1):
    """Greenwich mean sidereal time (IAU 1982), radians: the angle TEME uses."""
    t = (jd_ut1 - J2000) / 36525.0
    sec = (67310.54841 + (876600.0 * 3600 + 8640184.812866) * t
           + 0.093104 * t * t - 6.2e-6 * t ** 3)
    return math.radians((sec % 86400.0) / 240.0) % (2 * math.pi)


def gast(jd_ut1, jd_tt):
    return (gmst(jd_ut1) + equation_of_equinoxes(jd_tt)) % (2 * math.pi)


# sidereal rotation of the Earth, rad per day of UT1
EARTH_RATE = 2 * math.pi * 1.00273781191135448


def teme_to_j2000(jd_tdb):
    """Matrix from the TEME frame of a TLE at that date to the J2000 mean
    equator and equinox."""
    jd_tt = tdb_to_tt(jd_tdb)
    eqeq = equation_of_equinoxes(jd_tt)
    tod_from_teme = _rz(-eqeq)
    mod_from_tod = _t(nutation(jd_tt))
    j2000_from_mod = _t(precession(jd_tt))
    return _mul(j2000_from_mod, _mul(mod_from_tod, tod_from_teme))


def true_of_date_to_j2000(jd_tdb):
    jd_tt = tdb_to_tt(jd_tdb)
    return _mul(_t(precession(jd_tt)), _t(nutation(jd_tt)))


def earth_orientation(jd_tdb):
    """(pole, prime axis, W0): the Earth's true pole of date and the direction
    of the true equinox of date, both in J2000 equatorial coordinates, and the
    angle (GAST) from that equinox to the Greenwich meridian at this moment.
    The Earth turns at EARTH_RATE about the pole from here."""
    m = true_of_date_to_j2000(jd_tdb)
    pole = apply(m, (0.0, 0.0, 1.0))
    xaxis = apply(m, (1.0, 0.0, 0.0))
    return pole, xaxis, gast(tdb_to_utc(jd_tdb), tdb_to_tt(jd_tdb))


# --- WGS84 ----------------------------------------------------------------
WGS84_A_KM = 6378.137
WGS84_F = 1.0 / 298.257223563


def geodetic(x, y, z, a, f):
    """(latitude, longitude, height) of a body-fixed point above an ellipsoid of
    equatorial radius a and flattening f (Bowring's method, two passes: good to
    well under a millimetre for any point above the surface)."""
    lon = math.atan2(y, x)
    p = math.hypot(x, y)
    if f == 0.0:
        r = math.sqrt(p * p + z * z)
        return math.atan2(z, p), lon, r - a
    e2 = f * (2 - f)
    b = a * (1 - f)
    ep2 = e2 / (1 - e2)
    lat = math.atan2(z, p * (1 - e2))
    for _ in range(3):
        beta = math.atan2((1 - f) * math.sin(lat), math.cos(lat))
        lat = math.atan2(z + ep2 * b * math.sin(beta) ** 3,
                         p - e2 * a * math.cos(beta) ** 3)
    s = math.sin(lat)
    n = a / math.sqrt(1 - e2 * s * s)
    if abs(lat) < math.radians(80):
        h = p / math.cos(lat) - n
    else:
        h = z / s - n * (1 - e2)
    return lat, lon, h
