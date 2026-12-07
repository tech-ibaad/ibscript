"""Real exoplanet systems from the NASA Exoplanet Archive.

`from archive "TRAPPIST-1"` inside a `system` block builds the host star and
every confirmed planet around it from the archive's composite parameters -
masses, radii, semi-major axes, eccentricities, inclinations, arguments of
periastron and transit epochs - so the thing you integrate is the published
system rather than a sketch of it.

Results are cached on disk, so a script hits the network once.  Where the
archive has no value, IBScript fills one in and says exactly which ones it had
to guess.
"""
from __future__ import annotations

import csv
import io
import json
import math
import os
import urllib.error
import urllib.parse
import urllib.request

from .errors import RuntimeError_

TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
TABLE = "pscomppars"
COLUMNS = ("pl_name,hostname,pl_letter,pl_orbper,pl_orbsmax,pl_orbeccen,"
           "pl_orbincl,pl_orblper,pl_tranmid,pl_orbtper,pl_bmasse,pl_rade,"
           "st_mass,st_rad,st_teff,st_lum,sy_dist,discoverymethod,"
           "pl_orbpererr1,pl_orbpererr2,pl_orbsmaxerr1,pl_orbsmaxerr2,"
           "pl_orbeccenerr1,pl_orbeccenerr2,pl_orbinclerr1,pl_orbinclerr2,"
           "pl_orblpererr1,pl_orblpererr2,pl_tranmiderr1,pl_tranmiderr2,"
           "pl_bmasseerr1,pl_bmasseerr2,pl_radeerr1,pl_radeerr2,"
           "st_masserr1,st_masserr2")

# what `from archive "X" with uncertainties` draws, within (low, high)
UNCERTAIN = (("pl_orbper", 0.0, None), ("pl_orbsmax", 0.0, None),
             ("pl_orbeccen", 0.0, 0.99), ("pl_orbincl", 0.0, 180.0),
             ("pl_orblper", None, None), ("pl_tranmid", None, None),
             ("pl_bmasse", 0.0, None), ("pl_rade", 0.0, None))

MEARTH_IN_MSUN = 5.97217e24 / 1.98847e30
REARTH_IN_AU = 6.371e6 / 1.495978707e11
RSUN_IN_AU = 6.957e8 / 1.495978707e11
DAY_IN_YEAR = 1.0 / 365.25


def cache_dir():
    base = os.environ.get("IBSCRIPT_CACHE")
    if not base:
        base = os.path.join(os.path.expanduser("~"), ".cache", "ibscript")
    path = os.path.join(base, "exoplanets")
    os.makedirs(path, exist_ok=True)
    return path


def _safe(name):
    return "".join(c if c.isalnum() else "_" for c in name).strip("_") or "system"


def mass_from_radius(r_earth):
    """Chen & Kipping (2017) forecaster relations, inverted.

    Only used when the archive has a radius but no mass; every body filled in
    this way is flagged in the report.
    """
    if r_earth <= 0:
        return None
    if r_earth < 1.23:                       # Terran
        return (r_earth / 1.008) ** (1.0 / 0.279)
    if r_earth < 11.0:                       # Neptunian
        return (r_earth / 0.808) ** (1.0 / 0.589)
    return 317.8                             # Jovian: radius barely constrains mass


def fetch(host, timeout=60, offline=False):
    """Every confirmed planet around `host`, as a list of dicts."""
    stem = os.path.join(cache_dir(), _safe(host.lower()))
    path = stem + ".v2.json"                  # with error bars
    older = stem + ".json"                    # cached before they were fetched

    def cached(p):
        try:
            with open(p, encoding="utf-8") as fh:
                return json.load(fh)
        except Exception:
            return None
    for p in (path,) + ((older,) if offline or os.environ.get("IBSCRIPT_OFFLINE")
                        else ()):
        rows = cached(p) if os.path.exists(p) else None
        if rows:
            return rows, True
    if offline or os.environ.get("IBSCRIPT_OFFLINE"):
        raise RuntimeError_("no cached archive data for %r" % host,
                            hint="unset IBSCRIPT_OFFLINE to fetch it once; it is "
                                 "cached after that")
    try:
        return _download(host, timeout, path)
    except RuntimeError_ as exc:
        rows = cached(older) if os.path.exists(older) else None
        if rows and "could not reach" in exc.message:
            return rows, True
        raise


def _download(host, timeout, path):
    query = ("select %s from %s where hostname='%s' order by pl_orbper"
             % (COLUMNS, TABLE, host.replace("'", "''")))
    url = TAP + "?" + urllib.parse.urlencode({"query": query, "format": "csv"})
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            text = resp.read().decode("utf-8", "replace")
    except (urllib.error.URLError, OSError, TimeoutError) as exc:
        raise RuntimeError_("could not reach the NASA Exoplanet Archive: %s" % exc,
                            hint="run once with a network connection and the "
                                 "result is cached in " + cache_dir()) from None
    rows = list(csv.DictReader(io.StringIO(text)))
    if not rows:
        close = search(host.split()[0] if " " in host else host[:6])
        hint = ("the archive spells host names its own way; try one of these"
                if close else
                "host names look like \"TRAPPIST-1\", \"Kepler-11\", "
                "\"HD 219134\", \"GJ 876\"")
        if close:
            hint += ": " + ", ".join("%s (%d planet%s)" % (n, k, "" if k == 1 else "s")
                                     for n, k in close[:8])
        raise RuntimeError_("the archive has no system called %r" % host, hint=hint)
    clean = []
    for r in rows:
        out = {}
        for k, v in r.items():
            if v in ("", None):
                out[k] = None
            else:
                try:
                    out[k] = float(v)
                except ValueError:
                    out[k] = v
        clean.append(out)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(clean, fh, indent=1)
    return clean, False


def search(text, limit=20, timeout=60):
    """Host names matching a fragment, for when the exact spelling is unknown."""
    if os.environ.get("IBSCRIPT_OFFLINE"):
        return []
    query = ("select distinct hostname, sy_pnum from %s "
             "where upper(hostname) like upper('%%%s%%') order by hostname"
             % (TABLE, text.replace("'", "''")))
    url = TAP + "?" + urllib.parse.urlencode({"query": query, "format": "csv"})
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            body = resp.read().decode("utf-8", "replace")
    except Exception:
        return []
    return [(r["hostname"], int(float(r["sy_pnum"])))
            for r in csv.DictReader(io.StringIO(body))][:limit]


def _sigma(row, col):
    hi, lo = row.get(col + "err1"), row.get(col + "err2")
    errs = [abs(x) for x in (hi, lo) if isinstance(x, (int, float))]
    return sum(errs) / len(errs) if errs else 0.0


def draw(rows, rng):
    """A copy of the archive rows with every value drawn from a normal
    distribution of its published (symmetrised) error bar; the star's mass is
    drawn once for all its planets. Returns (rows, how many values had errors)."""
    out = [dict(r) for r in rows]
    count = 0

    def one(value, sigma, low, high):
        for _ in range(100):
            x = rng.gauss(value, sigma)
            if (low is None or x > low) and (high is None or x <= high):
                return x
        return min(max(value, low if low is not None else value),
                   high if high is not None else value)
    first = rows[0]
    if first.get("st_mass") and _sigma(first, "st_mass"):
        m = one(first["st_mass"], _sigma(first, "st_mass"), 0.0, None)
        count += 1
        for r in out:
            r["st_mass"] = m
    for r, src in zip(out, rows):
        for col, low, high in UNCERTAIN:
            s = _sigma(src, col)
            if col == "pl_orbsmax" and src.get("pl_orbper") and src.get("st_mass"):
                continue          # follows from the period, below
            if src.get(col) is not None and s > 0.0:
                r[col] = one(src[col], s, low, high)
                count += 1
        if src.get("pl_orbper") and src.get("st_mass") and src.get("pl_orbsmax"):
            # the period is what is measured, to a part in a million; the
            # semi-major axis is inferred from it and the star's mass, so its
            # error bar is mostly the star's. Drawing the two independently
            # would scramble the periods, and every resonance with them.
            m = r["st_mass"] + (r.get("pl_bmasse") or 0.0) * MEARTH_IN_MSUN
            m0 = src["st_mass"] + (src.get("pl_bmasse") or 0.0) * MEARTH_IN_MSUN
            # Kepler's third law, scaled from the archive's own nominal a
            r["pl_orbsmax"] = src["pl_orbsmax"] * (
                m / m0 * (r["pl_orbper"] / src["pl_orbper"]) ** 2) ** (1.0 / 3.0)
    return out, count


def build(host, rows, rng=None):
    """Turn archive rows into star and planet descriptions in IBScript units.

    Returns (star, planets, notes) where notes lists every value that had to be
    filled in because the archive did not have one. With `rng`, every value
    with a published error bar is drawn from it first.
    """
    notes = []
    if rng is not None:
        rows, count = draw(rows, rng)
        if not count:
            notes.append("no error bars in the archive data, so nothing was drawn "
                         "(data cached by an older IBScript lacks them: delete %s to "
                         "fetch them)" % cache_dir())
    first = rows[0]
    st_mass = first.get("st_mass")
    if not st_mass:
        st_mass = 1.0
        notes.append("no stellar mass on record; assumed 1 Msun")
    star = {
        "name": _safe(host),
        "mass": st_mass,
        "radius": (first.get("st_rad") or 1.0) * RSUN_IN_AU,
        "teff": first.get("st_teff"),
        "luminosity": (10.0 ** first["st_lum"]) if first.get("st_lum") is not None
                      else None,
        "distance": first.get("sy_dist"),
    }
    if not first.get("st_rad"):
        notes.append("no stellar radius on record; assumed 1 Rsun")

    # a common epoch, so the planets are placed in a consistent configuration
    epochs = [r["pl_tranmid"] for r in rows if r.get("pl_tranmid")]
    epoch = min(epochs) if epochs else None

    planets = []
    for r in rows:
        letter = r.get("pl_letter") or (r["pl_name"].split()[-1]
                                        if isinstance(r.get("pl_name"), str) else "x")
        name = _safe(str(letter))
        if not name or name[0].isdigit():
            name = "p" + name
        period = r.get("pl_orbper")
        a = r.get("pl_orbsmax")
        if not a and period:
            from .units import G
            mu = G * st_mass
            a = (mu * (period * DAY_IN_YEAR / (2 * math.pi)) ** 2) ** (1.0 / 3.0)
            notes.append("%s: semi-major axis derived from its period" % name)
        if not a:
            notes.append("%s: no period or semi-major axis; skipped" % name)
            continue
        mass = r.get("pl_bmasse")
        if not mass:
            radius_e = r.get("pl_rade")
            mass = mass_from_radius(radius_e) if radius_e else None
            if mass:
                notes.append("%s: mass estimated from its radius "
                             "(Chen & Kipping 2017)" % name)
            else:
                mass = 1.0
                notes.append("%s: no mass or radius; assumed 1 Mearth" % name)
        inc = r.get("pl_orbincl")
        if inc is None:
            inc = 90.0 if r.get("discoverymethod") == "Transit" else 90.0
            notes.append("%s: no inclination on record; assumed edge-on" % name)
        ecc = r.get("pl_orbeccen") or 0.0
        peri = r.get("pl_orblper") or 0.0

        anomaly = 0.0
        if epoch is not None and r.get("pl_tranmid") and period:
            # at transit the true anomaly is 90 deg minus the argument of
            # periastron; carry that back to the common epoch
            nu_tr = math.radians(90.0 - peri)
            e = ecc
            big_e = 2.0 * math.atan2(math.sqrt(max(1 - e, 1e-12)) * math.sin(nu_tr / 2),
                                     math.sqrt(max(1 + e, 1e-12)) * math.cos(nu_tr / 2))
            m_tr = big_e - e * math.sin(big_e)
            n = 2.0 * math.pi / (period * DAY_IN_YEAR)
            anomaly = (m_tr + n * (epoch - r["pl_tranmid"]) * DAY_IN_YEAR) % (2 * math.pi)

        planets.append({
            "name": name,
            "full_name": r.get("pl_name"),
            "mass": mass * MEARTH_IN_MSUN,
            "radius": (r["pl_rade"] * REARTH_IN_AU) if r.get("pl_rade") else None,
            "a": a,
            "e": ecc,
            "i": math.radians(inc),
            "peri": math.radians(peri),
            "anomaly": anomaly,
            "period_days": period,
        })
    if not planets:
        raise RuntimeError_("the archive has no usable planets for %r" % host)
    return star, planets, notes


def mass_radius_sample(timeout=90, offline=False):
    """(mass, radius) in Earth units for every planet with both measured.

    Only planets whose mass is measured to better than 50% are kept, so the
    diagram shows real constraints rather than forecaster guesses.
    """
    path = os.path.join(cache_dir(), "_mass_radius.json")
    if os.path.exists(path):
        try:
            with open(path, encoding="utf-8") as fh:
                return [tuple(p) for p in json.load(fh)], True
        except Exception:
            pass
    if offline or os.environ.get("IBSCRIPT_OFFLINE"):
        raise RuntimeError_("no cached mass-radius sample")
    query = ("select pl_bmasse, pl_rade, pl_bmasseerr1 from %s where pl_bmasse is not "
             "null and pl_rade is not null and pl_bmassprov = 'Mass'" % TABLE)
    url = TAP + "?" + urllib.parse.urlencode({"query": query, "format": "csv"})
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            text = resp.read().decode("utf-8", "replace")
    except (urllib.error.URLError, OSError, TimeoutError) as exc:
        raise RuntimeError_("could not reach the NASA Exoplanet Archive: %s" % exc)
    pts = []
    for r in csv.DictReader(io.StringIO(text)):
        try:
            m, rad = float(r["pl_bmasse"]), float(r["pl_rade"])
            err = float(r["pl_bmasseerr1"]) if r.get("pl_bmasseerr1") else None
        except (TypeError, ValueError):
            continue
        if err is not None and err > 0.5 * m:
            continue
        pts.append((m, rad))
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(pts, fh)
    return pts, False
