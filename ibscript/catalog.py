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
