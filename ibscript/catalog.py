"""Built-in presets: solar-system bodies and a handful of familiar stars.

Planetary elements are the J2000 mean elements from JPL's approximate
ephemerides (Standish), heliocentric ecliptic.  Masses are in Msun, radii in
AU, angles in degrees as written and converted on use.
"""
from __future__ import annotations

import math

from .units import RSUN

KM = 1.0 / 1.495978707e8          # km -> AU


DAY = 1.0 / 365.25            # days -> yr
OBLIQUITY = math.radians(23.4392911)

# IAU/WGCCRE 2015 rotation elements: (alpha0, delta0, W0, Wdot)
# alpha0/delta0 are the north-pole right ascension and declination in ICRF
# equatorial J2000 degrees; W0 is the prime-meridian angle at J2000 and Wdot its
# rate in degrees per day.  Small secular and periodic terms are dropped.
IAU_ROTATION = {
    "sun":     (286.13,     63.87,      84.176,      14.1844000),
    "mercury": (281.0103,   61.4155,   329.5988,      6.1385108),
    "venus":   (272.76,     67.16,     160.20,       -1.4813688),
    "earth":   (  0.00,     90.00,     190.147,     360.9856235),
    "moon":    (269.9949,   66.5392,    38.3213,      13.17635815),
    "mars":    (317.269,    54.432,    176.049863,  350.891982443297),
    "jupiter": (268.056595, 64.495303, 284.95,      870.5360000),
    "saturn":  ( 40.589,    83.537,     38.90,      810.7939024),
    "uranus":  (257.311,   -15.175,    203.81,     -501.1600928),
    "neptune": (299.36,     43.46,     253.18,      536.3128492),
    "pluto":   (132.993,    -6.163,    302.695,      56.3625225),
}


def _equ_to_ecl(vec):
    x, y, z = vec
    c, s = math.cos(OBLIQUITY), math.sin(OBLIQUITY)
    return (x, y * c + z * s, -y * s + z * c)


def rotation_frame(name):
    """(pole, prime-meridian axis, signed rotation period in years, W0 radians).

    Both axes are unit vectors in ecliptic J2000.  The prime-meridian axis is the
    ascending node of the body's equator on the ICRF equator, which is where the
    IAU angle W is measured from.
    """
    row = IAU_ROTATION.get((name or "").lower().replace(" ", "_"))
    if row is None:
        return None
    a0, d0, w0, wdot = row
    ra, dec = math.radians(a0), math.radians(d0)
    pole = _equ_to_ecl((math.cos(dec) * math.cos(ra),
                        math.cos(dec) * math.sin(ra),
                        math.sin(dec)))
    node = _equ_to_ecl((math.cos(ra + math.pi / 2), math.sin(ra + math.pi / 2), 0.0))
    n = math.sqrt(sum(c * c for c in node)) or 1.0
    node = tuple(c / n for c in node)
    period_days = 360.0 / wdot          # signed: negative means retrograde
    return pole, node, period_days * DAY, math.radians(w0)


def _planet(mass, radius_km, a, e, i, node, varpi, L, color, look="rocky",
            surf=("#8a8175", "#4d463d"), atmo=0.0, rings=None, rot_days=1.0, tilt=0.0):
    """JPL-style row: varpi is the longitude of perihelion, L the mean longitude."""
    return {
        "mass": mass,
        "radius": radius_km * KM,
        "look": look, "surf1": surf[0], "surf2": surf[1],
        "atmosphere": atmo, "rings": rings,
        "rotation": rot_days * DAY,
        "tilt": math.radians(tilt),
        "orbit": {
            "a": a, "e": e,
            "i": math.radians(i),
            "node": math.radians(node),
            "peri": math.radians(varpi - node),
            "anomaly": math.radians((L - varpi) % 360.0),
        },
        "color": color,
        "parent": "Sun",
    }


BODIES = {
    "sun": {"mass": 1.0, "radius": 695700 * KM, "color": "#f5b301",
            "luminosity": 1.0, "temperature": 5772.0,
            "look": "star", "surf1": "#fff4d6", "surf2": "#ff9c33",
            "rotation": 25.38 * DAY, "tilt": math.radians(7.25)},
    "mercury": _planet(1.66012e-7, 2439.7, 0.38709927, 0.20563593, 7.00497902,
                       48.33076593, 77.45779628, 252.25032350, "#9a8c7a",
                     look="moon", surf=("#9a8f80","#5d5449"), rot_days=58.646, tilt=0.03),
    "venus": _planet(2.44784e-6, 6051.8, 0.72333566, 0.00677672, 3.39467605,
                     76.67984255, 131.60246718, 181.97909950, "#d9a441",
                     look="rocky", surf=("#e8d9a8","#c8a96a"), atmo=0.055, rot_days=-243.02, tilt=177.36),
    "earth": _planet(3.00348959632e-6, 6371.0, 1.00000261, 0.01671123, -0.00001531,
                     0.0, 102.93768193, 100.46457166, "#2a7ec4",
                     look="rocky", surf=("#4e7a3a","#0f3566"), atmo=0.026, rot_days=0.99727, tilt=23.44),
    "mars": _planet(3.22715e-7, 3389.5, 1.52371034, 0.09339410, 1.84969142,
                    49.55953891, -23.94362959, -4.55343205, "#c1440e",
                     look="rocky", surf=("#c4552c","#6e2f1a"), atmo=0.010, rot_days=1.02595, tilt=25.19),
    "jupiter": _planet(9.54791e-4, 69911.0, 5.20288700, 0.04838624, 1.30439695,
                       100.47390909, 14.72847983, 34.39644051, "#c88b3a",
                     look="gas", surf=("#d9b58c","#8d6242"), atmo=0.018, rot_days=0.41354, tilt=3.13),
    "saturn": _planet(2.85886e-4, 58232.0, 9.53667594, 0.05386179, 2.48599187,
                      113.66242448, 92.59887831, 49.95424423, "#e0c070",
                     look="gas", surf=("#e6ca92","#a98d5c"), atmo=0.018, rings=(1.24, 2.27), rot_days=0.44401, tilt=26.73),
    "uranus": _planet(4.36624e-5, 25362.0, 19.18916464, 0.04725744, 0.77263783,
                      74.01692503, 170.95427630, 313.23810451, "#7fd3d8",
                     look="gas", surf=("#b6e3e2","#7ab8c4"), atmo=0.018, rings=(1.64, 2.00), rot_days=-0.71833, tilt=97.77),
    "neptune": _planet(5.15139e-5, 24622.0, 30.06992276, 0.00859048, 1.77004347,
                       131.78422574, 44.96476227, -55.12002969, "#3b5bdb",
                     look="gas", surf=("#4a6fe0","#27408f"), atmo=0.018, rot_days=0.67125, tilt=28.32),
    "pluto": _planet(6.55e-9, 1188.3, 39.48211675, 0.24882730, 17.14001206,
                     110.30393684, 224.06891629, 238.92903833, "#b09070",
                     look="moon", surf=("#c9ab8e","#7b6350"), rot_days=-6.3872, tilt=122.53),
    "moon": {"mass": 3.69432e-8, "radius": 1737.4 * KM, "color": "#cccccc",
             "parent": "Earth", "look": "moon", "surf1": "#9d988f", "surf2": "#5f5a53",
             "rotation": 27.3217 * DAY, "tilt": math.radians(6.68),
             "orbit": {"a": 384400.0 * KM, "e": 0.0549, "i": math.radians(5.145),
                       "node": 0.0, "peri": 0.0, "anomaly": 0.0}},
    "ceres": _planet(4.72e-10, 469.7, 2.7658, 0.0785, 10.594,
                     80.305, 153.18, 95.99, "#8a8a8a",
                     look="moon", surf=("#8f8a83","#565049"), rot_days=0.3781, tilt=4.0),
    "halley": _planet(1.1e-16, 5.5, 17.834, 0.96714, 162.26,
                      58.42, 169.55, 38.38, "#aee",
                     look="ice", surf=("#cfd8e0","#6b7480"), rot_days=2.2, tilt=0.0),
}

# (equatorial - polar) / equatorial radius: WGS84 for the Earth, the IAU
# 2015 report for the rest. Altitude and latitude above these bodies are
# measured from the ellipsoid.
FLATTENING = {"earth": 1.0 / 298.257223563, "mars": 0.00589, "jupiter": 0.06487,
              "saturn": 0.09796, "uranus": 0.02293, "neptune": 0.01708}

ALIASES = {"terra": "earth", "sol": "sun", "luna": "moon", "jove": "jupiter"}

STARS = {
    "sun": {"mass": 1.0, "radius": RSUN, "luminosity": 1.0, "temperature": 5772.0,
            "age": 4.6e9},
    "proxima": {"mass": 0.1221, "age": 4.85e9},
    "sirius": {"mass": 2.063, "age": 2.4e8},
    "vega": {"mass": 2.135, "age": 4.55e8},
    "rigel": {"mass": 21.0, "age": 8e6},
    "betelgeuse": {"mass": 16.5, "age": 1.0e7},
    "alpha_centauri_a": {"mass": 1.0788, "age": 5.3e9},
    "alpha_centauri_b": {"mass": 0.9092, "age": 5.3e9},
}

PALETTE = ["#2a7ec4", "#e8590c", "#2f9e44", "#c2255c", "#7048e8", "#f08c00",
           "#0c8599", "#845ef7", "#d6336c", "#1098ad", "#5c940d", "#e03131"]


def get_body(name):
    key = name.lower().replace(" ", "_")
    key = ALIASES.get(key, key)
    return BODIES.get(key)


def get_star(name):
    key = name.lower().replace(" ", "_")
    return STARS.get(ALIASES.get(key, key))


def preset_names():
    return sorted(BODIES) + sorted("star:" + s for s in STARS)


# --- positions at a date --------------------------------------------------
# Rates per Julian century for the elements above (a AU, e, i deg, L deg,
# varpi deg, node deg), from the same JPL table (Standish, valid 1800-2050).
RATES = {
    "mercury": (0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081),
    "venus": (0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418),
    "earth": (0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0),
    "mars": (0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343),
    "jupiter": (-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106),
    "saturn": (-0.00125060, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794),
    "uranus": (-0.00196176, -0.00004397, -0.00242939, 428.48202785, 0.40805281, 0.04240589),
    "neptune": (0.00026291, 0.00005105, 0.00035372, 218.45945325, -0.32241464, -0.00508664),
    "pluto": (-0.00031596, 0.00005170, 0.00004818, 145.20780515, -0.04062942, -0.01183482),
}

# general precession in longitude, deg per century: turns the Moon's
# ecliptic-of-date longitudes into J2000 ones
PRECESSION_DEG = 1.396971


def elements_at(name, jd_tdb, mu):
    """Orbital elements of a catalogue body at a TDB Julian date, as the
    `orbit` dict of its preset; None if it has no orbit. Planets follow the
    JPL mean elements and their rates (arcminutes, 1800-2050); anything else
    keeps its elements and moves along its orbit at the Keplerian rate."""
    key = ALIASES.get(name.lower().replace(" ", "_"), name.lower().replace(" ", "_"))
    row = BODIES.get(key)
    if row is None or "orbit" not in row:
        return None
    orbit = dict(row["orbit"])
    t = (jd_tdb - 2451545.0) / 36525.0
    rates = RATES.get(key)
    if rates is not None:
        da, de, di, dl, dvarpi, dnode = rates
        node = orbit["node"] + math.radians(dnode * t)
        varpi0 = orbit["node"] + orbit["peri"]
        varpi = varpi0 + math.radians(dvarpi * t)
        mean_l = varpi0 + orbit["anomaly"] + math.radians(dl * t)
        orbit.update(a=orbit["a"] + da * t, e=orbit["e"] + de * t,
                     i=orbit["i"] + math.radians(di * t), node=node,
                     peri=varpi - node, anomaly=(mean_l - varpi) % (2 * math.pi))
        return orbit
    a = orbit["a"]
    n = math.sqrt(mu / a ** 3) if a > 0 and mu > 0 else 0.0
    orbit["anomaly"] = (orbit["anomaly"] + n * t * 100.0) % (2 * math.pi)
    return orbit


def moon_state(jd_tdb):
    """Geocentric position (AU) and velocity (AU/yr) of the Moon, ecliptic
    J2000, from the largest terms of Meeus' lunar theory (ch. 47): about 0.1
    deg in direction and 300 km in distance, against several degrees for mean
    elements."""
    def pos(jd):
        t = (jd - 2451545.0) / 36525.0
        lp = 218.3164477 + 481267.88123421 * t
        d = math.radians(297.8501921 + 445267.1114034 * t)
        m = math.radians(357.5291092 + 35999.0502909 * t)
        mp = math.radians(134.9633964 + 477198.8675055 * t)
        f = math.radians(93.2720950 + 483202.0175233 * t)
        lon = lp + (6.288774 * math.sin(mp) + 1.274027 * math.sin(2 * d - mp)
                    + 0.658314 * math.sin(2 * d) + 0.213618 * math.sin(2 * mp)
                    - 0.185116 * math.sin(m) - 0.114332 * math.sin(2 * f)
                    + 0.058793 * math.sin(2 * d - 2 * mp)
                    + 0.057066 * math.sin(2 * d - m - mp)
                    + 0.053322 * math.sin(2 * d + mp) + 0.045758 * math.sin(2 * d - m)
                    - 0.040923 * math.sin(m - mp) - 0.034720 * math.sin(d)
                    - 0.030383 * math.sin(m + mp))
        lat = (5.128122 * math.sin(f) + 0.280602 * math.sin(mp + f)
               + 0.277693 * math.sin(mp - f) + 0.173237 * math.sin(2 * d - f)
               + 0.055413 * math.sin(2 * d - mp + f) + 0.046271 * math.sin(2 * d - mp - f)
               + 0.032573 * math.sin(2 * d + f) + 0.017198 * math.sin(2 * mp + f))
        dist = (385000.56 - 20905.355 * math.cos(mp) - 3699.111 * math.cos(2 * d - mp)
                - 2955.968 * math.cos(2 * d) - 569.925 * math.cos(2 * mp)
                + 48.888 * math.cos(m) - 3.149 * math.cos(2 * f)
                + 246.158 * math.cos(2 * d - 2 * mp) - 152.138 * math.cos(2 * d - m - mp)
                - 170.733 * math.cos(2 * d + mp) - 204.586 * math.cos(2 * d - m)
                - 129.620 * math.cos(m - mp) + 108.743 * math.cos(d)
                + 104.755 * math.cos(m + mp))
        lon = math.radians(lon - PRECESSION_DEG * t)
        lat = math.radians(lat)
        r = dist * KM
        return (r * math.cos(lat) * math.cos(lon), r * math.cos(lat) * math.sin(lon),
                r * math.sin(lat))
    h = 0.01                                           # days
    p0, p1, p2 = pos(jd_tdb - h), pos(jd_tdb), pos(jd_tdb + h)
    v = tuple((p2[k] - p0[k]) / (2 * h * DAY) for k in range(3))
    return p1, v
