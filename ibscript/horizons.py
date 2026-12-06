"""Real state vectors from JPL Horizons.

`ephemeris horizons at "2026-09-12"` inside a `system` block replaces the J2000
mean elements of every catalogue body with the actual position and velocity the
body had at that instant, straight from NASA/JPL's Horizons service.

Results are cached on disk, so a script only hits the network once; after that
it runs offline.  If the service cannot be reached and nothing is cached, the
caller is told and falls back to the mean elements.
"""
from __future__ import annotations

import json
import os
import re
import urllib.error
import urllib.parse
import urllib.request

from .errors import RuntimeError_

API = "https://ssd.jpl.nasa.gov/api/horizons.api"
SUN_CENTRE = "500@10"                 # heliocentric, Sun body centre
DAY_PER_YEAR = 365.25

# catalogue name -> Horizons COMMAND
IDS = {
    "sun": "10", "mercury": "199", "venus": "299", "earth": "399", "moon": "301",
    "mars": "499", "jupiter": "599", "saturn": "699", "uranus": "799",
    "neptune": "899", "pluto": "999", "ceres": "Ceres", "halley": "90000030",
}


def cache_dir():
    base = os.environ.get("IBSCRIPT_CACHE")
    if not base:
        base = os.path.join(os.path.expanduser("~"), ".cache", "ibscript")
    path = os.path.join(base, "horizons")
    os.makedirs(path, exist_ok=True)
    return path


def _cache_file(command, epoch, centre):
    key = "%s_%s_%s.json" % (re.sub(r"[^A-Za-z0-9]", "", command),
                             re.sub(r"[^A-Za-z0-9]", "", epoch),
                             re.sub(r"[^A-Za-z0-9]", "", centre))
    return os.path.join(cache_dir(), key)


_VEC = re.compile(
    r"X\s*=\s*([-\d.E+]+)\s+Y\s*=\s*([-\d.E+]+)\s+Z\s*=\s*([-\d.E+]+)\s*\n"
    r"\s*VX\s*=\s*([-\d.E+]+)\s+VY\s*=\s*([-\d.E+]+)\s+VZ\s*=\s*([-\d.E+]+)")


def parse_vectors(text):
    """Pull the first state vector out of a Horizons VECTORS response.

    Returns (position AU, velocity AU/yr, epoch label) in ecliptic J2000.
    """
    body = text.split("$$SOE", 1)
    if len(body) < 2:
        raise RuntimeError_("Horizons returned no ephemeris:\n" +
                            text.strip()[-400:])
    block = body[1].split("$$EOE", 1)[0]
    match = _VEC.search(block)
    if not match:
        raise RuntimeError_("could not read a state vector from the Horizons reply")
    nums = [float(g) for g in match.groups()]
    label = block.strip().splitlines()[0].strip()
    try:
        jd = float(label.split("=", 1)[0].strip())
    except (ValueError, IndexError):
        jd = None
    return (tuple(nums[0:3]),
            tuple(v * DAY_PER_YEAR for v in nums[3:6]),   # AU/day -> AU/yr
            label, jd)


def fetch(command, epoch, centre=SUN_CENTRE, timeout=45, offline=False):
    """State vector for `command` at `epoch`, from cache or from JPL."""
    path = _cache_file(command, epoch, centre)
    if os.path.exists(path):
        try:
            with open(path, encoding="utf-8") as fh:
                d = json.load(fh)
            return (tuple(d["position"]), tuple(d["velocity"]), d["epoch"],
                    d.get("jd"), True)
        except Exception:
            pass
    if offline or os.environ.get("IBSCRIPT_OFFLINE"):
        raise RuntimeError_("no cached Horizons data for %s at %s, and the network "
                            "is off (IBSCRIPT_OFFLINE is set)" % (command, epoch)
                            if not offline else
                            "no cached Horizons data for %s at %s" % (command, epoch),
                            hint="unset IBSCRIPT_OFFLINE to fetch it once; it is "
                                 "cached after that")

    stop = epoch + " 01:00" if len(epoch) <= 10 else epoch
    query = [
        ("format", "text"), ("COMMAND", "'%s'" % command), ("OBJ_DATA", "NO"),
        ("MAKE_EPHEM", "YES"), ("EPHEM_TYPE", "VECTORS"), ("CENTER", "'%s'" % centre),
        ("START_TIME", "'%s'" % epoch), ("STOP_TIME", "'%s'" % stop),
        ("STEP_SIZE", "1"), ("VEC_TABLE", "2"), ("REF_PLANE", "ECLIPTIC"),
        ("REF_SYSTEM", "ICRF"), ("OUT_UNITS", "AU-D"), ("CSV_FORMAT", "NO"),
    ]
    url = API + "?" + urllib.parse.urlencode(query)
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp:
            text = resp.read().decode("utf-8", "replace")
    except (urllib.error.URLError, OSError, TimeoutError) as exc:
        raise RuntimeError_("could not reach JPL Horizons: %s" % exc,
                            hint="run the script once with a network connection and the "
                                 "result is cached in " + cache_dir()) from None
    pos, vel, label, jd = parse_vectors(text)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({"command": command, "requested": epoch, "epoch": label, "jd": jd,
                   "centre": centre, "position": list(pos), "velocity": list(vel),
                   "units": "AU, AU/yr, ecliptic J2000, heliocentric"}, fh, indent=1)
    return pos, vel, label, jd, False


def id_for(name):
    return IDS.get((name or "").lower().replace(" ", "_"))
