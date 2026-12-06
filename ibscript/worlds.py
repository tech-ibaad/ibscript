"""Planets designed from the inside out.

`planet NAME { ... }` describes a world by what it is made of - its layers,
its air, its surface - and the physics in `physics/planet.py` works out what
that implies: radius, gravity, internal pressure and temperature, moment of
inertia, Love number and J2, the atmosphere's structure and what it can keep,
where the ice caps stop, how far the magnetosphere reaches.  The same model
then feeds the N-body run (radius, J2, k2, Q, moment factor) and the renderer
(oceans, ice line, cloud cover, sky colour, heat glow).

This module is a mixin for the Interpreter; the physics stays in physics/.
"""
from __future__ import annotations

import math

from . import archive as _archive
from .charts import PALETTE, Figure, FG, MUTED
from .errors import IBScriptError, PhysicsError, RuntimeError_, UnitError
from .physics import planet as PL
from .physics import stellar
from .units import (DIMLESS, LENGTH, LSUN, LUMINOSITY, MASS, TEMPERATURE, TIME,
                    DENSITY, FIELD, FLUX, PRESSURE, AU_M, YR_S, MSUN_KG, Quantity,
                    lookup_unit)

DEG = math.pi / 180.0
LAPSE = (-1.0, 0.0, 0.0, 0.0, 1.0)          # temperature per length

_PA = lookup_unit("Pa")[0]                  # base units per pascal
_TESLA = lookup_unit("tesla")[0]
_SEARTH = lookup_unit("Searth")[0]
_KG_M3 = MSUN_KG / AU_M ** 3                # SI density per base unit


def _si_pressure(v):
    return v / _PA


def _base_pressure(p):
    return p * _PA


def _fmt(x, sig=4):
    if x is None:
        return "-"
    if x == 0:
        return "0"
    if not math.isfinite(x):
        return str(x)
    a = abs(x)
    if 1e-3 <= a < 1e6:
        s = "%.*g" % (sig, x)
    else:
        s = "%.*e" % (max(sig - 1, 1), x)
    return s


def _pressure_text(p):
    if p >= 1e9:
        return "%s GPa" % _fmt(p / 1e9, 4)
    if p >= 1e5 * 0.5:
        return "%s bar" % _fmt(p / 1e5, 4)
    if p >= 1.0:
        return "%s mbar" % _fmt(p / 100.0, 3)
    return "%s Pa" % _fmt(p, 3)


def _probit(p):
    """Inverse normal CDF (Acklam's rational approximation)."""
    p = min(max(p, 1e-6), 1 - 1e-6)
    a = (-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00)
    b = (-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01)
    c = (-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00)
    d = (7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00)
    lo = 0.02425
    if p < lo:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
               ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    if p > 1 - lo:
        return -_probit(1 - p)
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
           (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)


def _hex(c):
    c = c.lstrip("#")
    return tuple(int(c[i:i + 2], 16) / 255.0 for i in (0, 2, 4))


def _to_hex(rgb):
    return "#%02x%02x%02x" % tuple(max(0, min(255, int(round(v * 255)))) for v in rgb)


def _mix(a, b, f):
    ca, cb = _hex(a), _hex(b)
    return _to_hex(tuple(x + (y - x) * f for x, y in zip(ca, cb)))


class PlanetDef:
    """A declared planet: the recipe (SI keyword arguments) and its model."""

    def __init__(self, name):
        self.name = name
        self.recipe = {}               # kwargs for physics.planet.build_planet
        self.model = None
        self.tilt = None
        self.color = None
        self.color2 = None
        self.explicit_light = False    # insolation fixed by the author
        self.source = None             # "preset earth", "archive TRAPPIST-1 e"
        self.guess = None              # composition picked to match a radius
        self.assumed_light = False
        self.node = None

    def build(self, **overrides):
        kw = dict(self.recipe)
        kw.update(overrides)
        mass = kw.pop("mass")
        layers = kw.pop("layers")
        name = kw.pop("name", self.name)
        return PL.build_planet(name, mass, layers, **kw)


class WorldsMixin:
    # ------------------------------------------------------------------
    # declarations
    # ------------------------------------------------------------------
    def do_planet(self, node):
        pdef = self.planet_def_from(node.name, node.props, node.blocks, node)
        self.planets[node.name.lower()] = pdef
        self.planet_solve(pdef, node)
        self.echo(self.planet_headline(pdef))

    def planet_solve(self, pdef, node, **overrides):
        try:
            pdef.model = pdef.build(**overrides)
        except PL.ModelError as exc:
            self.fail("%s: %s" % (pdef.name, exc.message), node,
                      hint=getattr(exc, "hint", None), cls=PhysicsError)
        if pdef.assumed_light:
            pdef.model.notes.append("no star given: Earth's insolation assumed "
                                    "(set `insolation`, `distance`, or put it in a system)")
        return pdef.model

    def planet_headline(self, pdef):
        pm = pdef.model
        earth = pm.mass / PL.M_EARTH
        big = earth > 30
        size = ("%s R_J" % _fmt(pm.radius / PL.R_JUP, 4)) if big else \
               ("%s R_E" % _fmt(pm.radius / PL.R_EARTH, 4))
        mass = ("%s M_J" % _fmt(pm.mass / PL.M_JUP, 4)) if big else \
               ("%s M_E" % _fmt(earth, 4))
        bits = ["%s km (%s)" % (_fmt(pm.radius / 1e3, 5), size), mass,
                "%s g/cm3" % _fmt(pm.mean_density / 1e3, 3),
                "g %s m/s2" % _fmt(pm.gravity, 3)]
        if pm.t_surface:
            bits.append("%s %s K" % ("T(1 bar)" if self.is_giant(pm) else "T_surface",
                                    _fmt(pm.t_surface, 4)))
        src = (" [%s]" % pdef.source) if pdef.source else ""
        return "planet %s%s: %s" % (pdef.name, src, ", ".join(bits))

    @staticmethod
    def is_giant(pm):
        return any(l.material.poly_k for l in pm.layers)

    # -- reading a planet description ----------------------------------
    def planet_def_from(self, name, props, blocks, node, base=None):
        """Turn `planet` properties and blocks into a PlanetDef (all SI)."""
        pdef = PlanetDef(name)
        pdef.node = node
        recipe = {"mass": None, "layers": None, "atmosphere_spec": {},
                  "surface": {}, "rotation": None, "rigidity": None,
                  "t_potential": None, "insolation": None,
                  "star_teff": PL.T_SUN, "star_luminosity": None,
                  "star_radius": None, "distance": None,
                  "observed_radius": None, "fit": None, "thermal": True}
        if base is not None:
            recipe.update({k: (dict(v) if isinstance(v, dict) else
                               list(v) if isinstance(v, list) else v)
                           for k, v in base.recipe.items()})
            pdef.tilt, pdef.color, pdef.color2 = base.tilt, base.color, base.color2
            pdef.explicit_light = base.explicit_light
            pdef.source = base.source
            pdef.guess = base.guess
        pdef.recipe = recipe

        # a preset or an archive entry is the starting point; everything
        # written in the declaration then overrides it
        for p in props:
            if p.key == "preset":
                self.planet_apply_preset(pdef, p.extra["name"], p)
            elif p.key == "from_archive":
                self.planet_apply_archive(pdef, p.extra["name"], p)
        if recipe["layers"] is None and "interior" not in blocks and \
                PL.preset(name) and base is None and \
                not any(p.key in ("preset", "from_archive") for p in props):
            self.planet_apply_preset(pdef, name, node)

        for p in props:
            k = p.key
            what = "%s of %s" % (k, name)
            if k in ("preset", "from_archive"):
                continue
            if k == "mass":
                v = self.eval(p.value)
                if v.dimensionless:
                    self.fail("give the mass of %s a unit, e.g. `mass 1.5 Mearth`" % name, p,
                              cls=UnitError)
                recipe["mass"] = self.q(p.value, MASS, what, p) * MSUN_KG
            elif k == "radius":
                recipe["observed_radius"] = self.q(p.value, LENGTH, what, p) * AU_M
            elif k == "rotation":
                recipe["rotation"] = self.q(p.value, TIME, what, p) * YR_S
            elif k == "tilt":
                pdef.tilt = self.angle(p.value, what, p)
            elif k == "insolation":
                v = self.eval(p.value)
                if v.dimensionless:
                    recipe["insolation"] = v.scalar() * PL.S_EARTH
                else:
                    recipe["insolation"] = self.q(p.value, FLUX, what, p) / _SEARTH * PL.S_EARTH
                pdef.explicit_light = True
            elif k in ("distance", "a", "orbit_distance"):
                recipe["distance"] = self.q(p.value, LENGTH, what, p) * AU_M
                pdef.explicit_light = True
            elif k == "star_temperature":
                recipe["star_teff"] = self.q(p.value, TEMPERATURE, "host temperature", p)
            elif k == "star_luminosity":
                v = self.eval(p.value)
                recipe["star_luminosity"] = v.scalar() if v.dimensionless else \
                    self.q(p.value, LUMINOSITY, "host luminosity", p) / LSUN
            elif k == "star_radius":
                recipe["star_radius"] = self.q(p.value, LENGTH, "host radius", p) * AU_M
            elif k in ("color", "colour"):
                pdef.color = self.color_of(self.planet_word(p))
            elif k == "albedo":
                recipe["surface"]["albedo"] = self.planet_fraction(p, "albedo of %s" % name)
            elif k in ("thermal",):
                recipe["thermal"] = bool(self.q(p.value, DIMLESS, "thermal", p))
            else:
                self.fail("unknown planet property %r" % k, p,
                          hint="planet properties: mass, radius, rotation, tilt, "
                               "insolation, distance, star temperature|luminosity|radius, "
                               "color, albedo, preset, from archive; blocks: interior, "
                               "atmosphere, surface")

        if "interior" in blocks:
            self.planet_interior(pdef, blocks["interior"], node)
        if "atmosphere" in blocks:
            self.planet_atmosphere(pdef, blocks["atmosphere"], node)
        if "surface" in blocks:
            self.planet_surface(pdef, blocks["surface"], node)

        if recipe["insolation"] is None and recipe["distance"]:
            lum = recipe["star_luminosity"]
            if lum is None:
                lum = self.luminosity_from(recipe["star_teff"], recipe["star_radius"])
            recipe["insolation"] = lum * PL.L_SUN / (4 * math.pi * recipe["distance"] ** 2)
        if recipe["mass"] is None:
            self.fail("planet %s needs a mass, e.g. `mass 1.2 Mearth`" % name, node)
        if recipe["layers"] is None:
            recipe["layers"] = self.default_layers(recipe)
            if recipe["observed_radius"] and recipe["fit"] is None:
                recipe["layers"], recipe["fit"] = self.guess_composition(pdef, node)
        if recipe["fit"] is not None and not recipe["observed_radius"]:
            self.fail("%s: a `fit` layer needs the observed `radius` to fit to" % name, node,
                      hint="add e.g. `radius 1.1 Rearth` to the planet")
        if recipe["insolation"] is None:
            # something has to warm the surface; a system replaces this later
            recipe["insolation"] = PL.S_EARTH
            pdef.assumed_light = True
        return pdef

    @staticmethod
    def luminosity_from(teff, radius_m):
        if radius_m:
            return (radius_m / PL.R_SUN) ** 2 * (teff / PL.T_SUN) ** 4
        # main-sequence guess from the temperature alone
        return (teff / PL.T_SUN) ** 6.5 if teff else 1.0

    def planet_word(self, p):
        if p.value is None:
            return p.extra.get("name")
        v = p.value
        name = getattr(v, "name", None) or getattr(v, "value", None)
        if isinstance(name, str):
            return name
        self.fail("expected a colour name or \"#rrggbb\"", p)

    def planet_fraction(self, p, what):
        v = self.eval(p.value)
        if not v.dimensionless:
            self.fail("%s is a plain fraction (0.3 or 30 percent)" % what, p, cls=UnitError)
        f = v.scalar()
        if f > 1.0 and f <= 100.0:
            self.fail("%s = %s is more than 1; write `%s percent` for a percentage"
                      % (what, _fmt(f), _fmt(f)), p)
        if f < 0:
            self.fail("%s cannot be negative" % what, p)
        return f

    def planet_apply_preset(self, pdef, name, node):
        pre = PL.preset(name)
        if pre is None:
            self.fail("no planet model preset %r" % name, node,
                      hint="planet presets: " + ", ".join(sorted(PL.PLANET_PRESETS)))
        r = pdef.recipe
        r["mass"] = pre["mass"]
        r["layers"] = [tuple(l) for l in pre["layers"]]
        r["rotation"] = pre.get("rotation")
        r["insolation"] = pre.get("insolation")
        atm = dict(pre.get("atmosphere") or {})
        if "gases" in atm:
            atm["gases"] = dict(atm["gases"])
        r["atmosphere_spec"] = atm
        surf = dict(pre.get("surface") or {})
        pdef.color = surf.pop("color", None) or pdef.color
        pdef.color2 = surf.pop("color2", None) or pdef.color2
        r["surface"] = surf
        pdef.source = "preset %s" % name.lower()

    def planet_apply_archive(self, pdef, full, node):
        parts = full.strip().split()
        if len(parts) < 2:
            self.fail("give the full planet name, e.g. \"TRAPPIST-1 e\"", node)
        host, letter = " ".join(parts[:-1]), parts[-1]
        try:
            rows, cached = _archive.fetch(host)
            star, planets, notes = _archive.build(host, rows)
        except IBScriptError as exc:
            self.fail(exc.message, node, hint=exc.hint)
        match = None
        for p in planets:
            if (p.get("full_name") or "").lower() == full.lower() or \
                    p["name"].lower() in (letter.lower(), "p" + letter.lower()):
                match = p
        if match is None:
            self.fail("%s has no planet %r in the archive" % (host, letter), node,
                      hint="its planets: " + ", ".join(p["full_name"] or p["name"]
                                                       for p in planets))
        r = pdef.recipe
        r["mass"] = match["mass"] * MSUN_KG
        if match.get("radius"):
            r["observed_radius"] = match["radius"] * AU_M
        r["distance"] = match["a"] * AU_M
        if star.get("teff"):
            r["star_teff"] = star["teff"]
        r["star_radius"] = star["radius"] * AU_M
        r["star_luminosity"] = star.get("luminosity") or \
            self.luminosity_from(r["star_teff"], r["star_radius"])
        r["insolation"] = None
        pdef.source = "archive %s%s" % (full, ", cached" if cached else "")
        pdef.explicit_light = True

    # -- blocks ----------------------------------------------------------
    def planet_interior(self, pdef, items, node):
        layers, fit, rest = [], None, 0
        r = pdef.recipe
        for it in items:
            if it.key == "layer":
                ex = it.extra
                try:
                    PL.material(ex["material"])
                except PL.ModelError as exc:
                    self.fail(exc.message, it, hint="materials: " + ", ".join(
                        sorted(PL.MATERIALS)) + " (or rock, ice, gas, core...)")
                frac = ex["fraction"]
                if frac == "rest":
                    f = None
                    rest += 1
                elif frac == "fit":
                    f = 0.0
                    if fit is not None:
                        self.fail("only one layer can be fitted", it)
                    fit = ex["name"]
                else:
                    f = self.planet_fraction(A_prop(it, frac), "fraction of the %s layer"
                                             % ex["name"])
                light = 0.0
                if "light" in ex:
                    light = self.planet_fraction(A_prop(it, ex["light"]),
                                                 "light-element fraction of %s" % ex["name"])
                if any(l[0].lower() == ex["name"].lower() for l in layers):
                    self.fail("there are two layers called %s" % ex["name"], it)
                layers.append((ex["name"], ex["material"], f, light))
            elif it.key == "rigidity":
                r["rigidity"] = self.q(it.value, PRESSURE, "rigidity", it) / _PA
            elif it.key == "potential":
                r["t_potential"] = self.q(it.value, TEMPERATURE, "potential temperature", it)
            elif it.key == "jump":
                r["boundary_jump"] = self.q(it.value, TEMPERATURE, "boundary jump", it)
            elif it.key == "thermal":
                r["thermal"] = bool(self.q(it.value, DIMLESS, "thermal", it))
            elif it.key in ("resolution", "steps"):
                r["steps"] = max(100, int(self.q(it.value, DIMLESS, "resolution", it)))
        if not layers:
            self.fail("the interior of %s has no layers" % pdef.name, node,
                      hint="e.g. `core alloy 32.5 percent` then `mantle silicate rest`")
        if rest > 1:
            self.fail("only one layer can be `rest`", node)
        fixed = sum(l[2] for l in layers if l[2] is not None)
        if fixed > 1.0 + 1e-9:
            self.fail("the layers of %s add up to %s percent of its mass"
                      % (pdef.name, _fmt(100 * fixed)), node)
        if fit is None:
            if rest:
                layers = [(n, m, (1.0 - fixed) if f is None else f, li)
                          for n, m, f, li in layers]
            elif abs(fixed - 1.0) > 1e-3:
                self.fail("the layers of %s add up to %s percent; make them 100 or mark "
                          "one `rest`" % (pdef.name, _fmt(100 * fixed)), node)
            else:
                layers = [(n, m, f / fixed, li) for n, m, f, li in layers]
        elif not rest:
            self.fail("fitting %s needs one other layer marked `rest`" % fit, node)
        r["layers"] = [l if l[3] else l[:3] for l in layers]
        r["fit"] = fit

    def planet_atmosphere(self, pdef, items, node):
        atm = pdef.recipe["atmosphere_spec"] = dict(pdef.recipe["atmosphere_spec"] or {})
        gases = {}
        for it in items:
            k = it.key
            if k == "gas":
                g = PL.species(it.extra["species"])
                if g is None:
                    self.fail("unknown gas %r" % it.extra["species"], it,
                              hint="gases: " + ", ".join(sorted(PL.SPECIES)))
                gases[g] = gases.get(g, 0.0) + self.planet_fraction(it, "amount of " + g)
            elif k == "pressure":
                atm["pressure"] = self.q(it.value, PRESSURE, "surface pressure", it) / _PA
            elif k == "temperature":
                atm["t_surface"] = self.q(it.value, TEMPERATURE, "surface temperature", it)
                atm.pop("greenhouse", None)
            elif k == "greenhouse":
                atm["greenhouse"] = self.q(it.value, DIMLESS, "greenhouse optical depth", it)
                atm.pop("t_surface", None)
            elif k == "lapse":
                v = self.eval(it.value)
                atm["lapse"] = v.scalar(LAPSE, "lapse rate") / AU_M if not v.dimensionless \
                    else v.scalar() / 1000.0          # bare number: K per km
            elif k == "clouds":
                atm["clouds"] = self.planet_fraction(it, "cloud cover")
            elif k == "exosphere":
                atm["t_exosphere"] = self.q(it.value, TEMPERATURE, "exosphere temperature", it)
            elif k == "albedo":
                pdef.recipe["surface"]["albedo"] = self.planet_fraction(it, "albedo")
        if gases:
            total = sum(gases.values())
            if total <= 0:
                self.fail("the atmosphere of %s has no gas in it" % pdef.name, node)
            atm["gases"] = {g: v / total for g, v in gases.items()}
        if atm.get("gases") and not atm.get("pressure"):
            self.fail("give the atmosphere of %s a surface pressure, e.g. `pressure 1 bar`"
                      % pdef.name, node)
        if atm.get("pressure") and not atm.get("gases"):
            self.fail("say what the atmosphere of %s is made of, e.g. `N2 78 percent`"
                      % pdef.name, node)

    def planet_surface(self, pdef, items, node):
        s = pdef.recipe["surface"] = dict(pdef.recipe["surface"] or {})
        for it in items:
            k = it.key
            if k == "albedo":
                s["albedo"] = self.planet_fraction(it, "albedo")
            elif k == "ocean":
                s["ocean"] = self.planet_fraction(it, "ocean cover")
            elif k == "field":
                v = self.eval(it.value)
                if v.dimensionless and v.scalar() == 0:
                    s["field"] = 0.0
                else:
                    s["field"] = self.q(it.value, FIELD, "magnetic field", it) / _TESLA
            elif k == "color":
                pdef.color = self.color_of(it.extra["name"])
            elif k == "color2":
                pdef.color2 = self.color_of(it.extra["name"])
            elif k in ("temperature",):
                pdef.recipe["atmosphere_spec"]["t_surface"] = \
                    self.q(it.value, TEMPERATURE, "surface temperature", it)
            else:
                self.fail("unknown surface property %r" % k, it,
                          hint="surface: albedo, ocean, magnetic field, color, "
                               "sea color, temperature")

    # -- sensible defaults ---------------------------------------------
    @staticmethod
    def default_layers(recipe):
        return [("core", "alloy", 0.325), ("mantle", "silicate", 0.675)]

    def guess_composition(self, pdef, node):
        """With only a mass and a radius, try rock, then water, then gas."""
        r = pdef.recipe
        trials = [
            ("rocky: iron fraction fitted",
             [("core", "alloy", 0.0), ("mantle", "silicate", None)], "core"),
            ("water world: ocean fitted over an Earth-like interior",
             [("core", "alloy", 0.10), ("mantle", "silicate", None),
              ("ocean", "water", 0.0)], "ocean"),
            ("gas-rich: H/He envelope fitted over a rocky core",
             [("core", "alloy", 0.10), ("mantle", "silicate", None),
              ("envelope", "hhe", 0.0)], "envelope"),
        ]
        p_surf = 1e5
        for label, spec, fit in trials:
            gas = any(PL.material(m).poly_k for _, m, _ in spec)
            t0, _ = PL.first_surface_temperature(
                r["mass"], gas, r["atmosphere_spec"] or {}, r["surface"],
                r["insolation"] or PL.S_EARTH)
            try:
                PL.fit_composition(r["mass"], spec, fit, r["observed_radius"],
                                   p_surf if gas else 0.0, t_surface=t0)
            except PL.ModelError:
                continue
            pdef.guess = label
            if gas and not r["atmosphere_spec"].get("gases"):
                r["atmosphere_spec"] = {"pressure": 1e5,
                                        "gases": {"H2": 0.86, "He": 0.14}}
            return spec, fit
        self.fail("no mix of iron, rock, water and hydrogen gives %s its observed radius"
                  % pdef.name, node,
                  hint="the mass or the radius may be uncertain; set an `interior` by hand")

    # ------------------------------------------------------------------
    # planets inside systems
    # ------------------------------------------------------------------
    def body_world(self, body, decl, sysdef, model_name, blocks, node):
        """Attach a planet model to a system body (after its orbit is set)."""
        base = None
        if model_name:
            base = self.planets.get(model_name.lower())
            if base is None:
                self.fail("no planet called %r has been declared" % model_name, node,
                          hint="declare it first with `planet %s { ... }`" % model_name)
        props = [p for p in decl.props if p.key in ("mass", "rotation")]
        if base is None:
            pdef = PlanetDef(body.name)
            pdef.recipe = {"mass": body.mass * MSUN_KG if body.mass else None,
                           "layers": None, "atmosphere_spec": {}, "surface": {},
                           "rotation": body.rotation * YR_S if body.rotation else None,
                           "rigidity": None, "t_potential": None, "insolation": None,
                           "star_teff": PL.T_SUN, "star_luminosity": None,
                           "star_radius": None, "distance": None,
                           "observed_radius": None, "fit": None, "thermal": True}
            if body.preset_name and PL.preset(body.preset_name):
                self.planet_apply_preset(pdef, body.preset_name, node)
                pdef.recipe["mass"] = body.mass * MSUN_KG
            for kind, items in blocks:
                getattr(self, "planet_" + kind)(pdef, items, node)
            if pdef.recipe["layers"] is None:
                pdef.recipe["layers"] = self.default_layers(pdef.recipe)
            if pdef.recipe["mass"] is None:
                self.fail("%s needs a mass before its interior can be solved" % body.name,
                          node)
        else:
            pdef = self.planet_def_from(body.name, [], dict(blocks), node, base=base)
            if any(p.key == "mass" for p in props):
                pdef.recipe["mass"] = body.mass * MSUN_KG
            if any(p.key == "rotation" for p in props):
                pdef.recipe["rotation"] = body.rotation * YR_S

        # starlight from the system itself, unless the author fixed it
        overrides = {}
        star = self.brightest_other(sysdef, body)
        if star is not None and not (base is not None and base.explicit_light and
                                     not self.same_place(base, body)):
            lum = star.luminosity if star.luminosity else \
                stellar.ms_luminosity(star.mass) if star.mass > 0 else 1.0
            d = math.sqrt(sum((body.position[k] - star.position[k]) ** 2
                              for k in range(3))) * AU_M
            if d > 0:
                overrides["insolation"] = lum * PL.L_SUN / (4 * math.pi * d * d)
                overrides["distance"] = d
                overrides["star_luminosity"] = lum
                overrides["star_teff"] = star.temperature or self.teff_of(star)
                if star.radius:
                    overrides["star_radius"] = star.radius * AU_M
        pdef.name = body.name
        if overrides:
            pdef.assumed_light = False
        elif pdef.recipe.get("insolation") is None:
            pdef.recipe["insolation"] = PL.S_EARTH
            pdef.assumed_light = True
        self.planet_solve(pdef, node, **overrides)
        self.planets[body.name.lower()] = pdef
        self.apply_world(body, pdef, explicit={p.key for p in decl.props})
        self.echo("  " + self.planet_headline(pdef))
        return pdef

    @staticmethod
    def same_place(base, body):
        return False

    @staticmethod
    def teff_of(star):
        if star.mass > 0:
            lum = stellar.ms_luminosity(star.mass)
            rad = stellar.ms_radius(star.mass)
            return PL.T_SUN * (lum / rad ** 2) ** 0.25
        return PL.T_SUN

    @staticmethod
    def brightest_other(sysdef, body):
        best, score = None, 0.0
        for b in sysdef.bodies:
            if b is body:
                continue
            lum = b.luminosity or (stellar.ms_luminosity(b.mass)
                                   if b.appearance() == "star" and b.mass > 0 else 0.0)
            if lum > score:
                best, score = b, lum
        return best

    def apply_world(self, body, pdef, explicit=()):
        """Copy what the model derived onto the N-body body and its looks."""
        pm = pdef.model
        body.world = pdef
        body.mass = pm.mass / MSUN_KG
        if "radius" not in explicit:
            body.radius = pm.radius / AU_M
        if "j2" not in explicit:
            body.j2 = pm.j2
        if "k2" not in explicit:
            body.k2 = pm.k2
        if "q" not in explicit:
            body.tidal_q = pm.q_tidal
        if "inertia" not in explicit:
            body.inertia_factor = pm.inertia
        if pm.rotation and "rotation" not in explicit:
            body.rotation = abs(pm.rotation) / YR_S
        if pdef.tilt is not None and "tilt" not in explicit:
            body.tilt = pdef.tilt
            body.pole = (math.sin(pdef.tilt), 0.0, math.cos(pdef.tilt))
            body.xaxis = None
        look, c1, c2 = self.world_look(pdef)
        if "appearance" not in explicit and not body.map:
            body.look = look
        if "surface" not in explicit and not body.map:
            body.surf1 = c1
        if "surface2" not in explicit and not body.map:
            body.surf2 = c2
        if "color" not in explicit:
            body.color = c1
        if "atmosphere" not in explicit:
            body.atmosphere = self.render_thickness(pm)
        if "rings" not in explicit and body.rings is None:
            pass

    @staticmethod
    def render_thickness(pm):
        atm = pm.atmosphere
        if not atm:
            return 0.0
        h = atm["scale_height"] / pm.radius
        return min(0.08, 20.0 * h * min(1.0, (atm["pressure"] / 1e5) ** 0.35))

    def world_look(self, pdef):
        """Appearance class and two surface colours implied by the physics."""
        pm = pdef.model
        earth = pm.mass / PL.M_EARTH
        atm = pm.atmosphere or {}
        gases = atm.get("gases", {})
        t = pm.t_surface or pm.t_eq or 100.0
        top = pm.layers[-1].material.key
        if WorldsMixin.is_giant(pm):
            if earth < 40 or gases.get("CH4", 0) > 0.01 and t < 100:
                look, c1, c2 = "gas", "#9fd3e0", "#5c9fc4"        # methane blue
                if t < 60:
                    c1, c2 = "#7fa7e8", "#3d62b8"
            elif t > 1000:
                look, c1, c2 = "gas", "#6b4a3c", "#2a1f1c"        # hot Jupiter
            elif t > 350:
                look, c1, c2 = "gas", "#c9b89a", "#8a7a64"
            else:
                look, c1, c2 = "gas", "#d9c4a0", "#a3785a"
        elif top == "water" and t < 273 and not pm.ocean:
            look, c1, c2 = "ice", "#d7e2ea", "#8a9aa8"
        elif not atm or atm.get("pressure", 0) < 100:
            look, c1, c2 = ("moon" if earth < 0.2 else "rocky"), "#9a958d", "#5f5a53"
            if earth >= 0.2:
                c2 = "#4a4a50"
        else:
            if t > 600:
                c1, c2 = "#8a5a3c", "#3a2a22"                      # scorched
            elif gases.get("CO2", 0) > 0.5 and atm.get("pressure", 0) < 5e4:
                c1, c2 = "#b5653a", "#6e3b24"                      # Mars-like
            elif pm.ocean > 0:
                c1, c2 = "#6f7f45", "#1f4f8a"
            else:
                c1, c2 = "#a08a6a", "#6a5a48"
            look = "rocky"
        if pdef.color:
            c1 = pdef.color
        if pdef.color2:
            c2 = pdef.color2
        return look, c1, c2

    def world_render(self, body):
        """Extra per-body renderer data: [sea, ice, clouds, has, r, g, b, T]."""
        pdef = getattr(body, "world", None)
        if pdef is None or pdef.model is None:
            return None
        pm = pdef.model
        atm = pm.atmosphere or {}
        if pm.ocean > 0:
            # the shader's continent noise is close to normal, mean 0.49 and
            # sd 0.107 (measured over the sphere), so this floods `ocean` of it
            sea = 0.4905 + 0.107 * _probit(pm.ocean)
        else:
            sea = -10.0
        ice = pm.ice_line if pm.ice_line is not None else 1.0
        clouds = atm.get("clouds", 0.0) if atm else 0.0
        haze = _hex(atm.get("sky", "#5f8fe8")) if atm else (0.25, 0.45, 0.95)
        return [sea, ice, clouds, 1.0, haze[0], haze[1], haze[2], pm.t_surface or 0.0]

    def view_planet(self, node, path, az, el):
        """An interactive globe of a modelled planet, lit by its star."""
        from .interpreter import Body
        from .render3d import build_scene, write_scene_html
        pdef = self.planet_for(node, "`view planet`")[0]
        pm = pdef.model
        body = Body(pdef.name)
        self.apply_world(body, pdef)
        if pdef.tilt is None:
            body.pole = (0.0, 0.0, 1.0)
        d_au = (pm.distance / AU_M) if pm.distance else (
            math.sqrt(PL.L_SUN / (4 * math.pi * pm.insolation)) / AU_M
            if pm.insolation else 1.0)
        teff = pm.star_teff or PL.T_SUN
        lum = (pm.insolation or PL.S_EARTH) * 4 * math.pi * (d_au * AU_M) ** 2 / PL.L_SUN
        from .interpreter import _teff_color
        star_col = _teff_color(teff)
        rot_days = abs(pm.rotation) / 86400.0 if pm.rotation else 1.0
        n = 240
        times = [2.0 * rot_days * k / (n - 1) for k in range(n)]
        planet_at = (0.0, 0.0, 0.0)
        star_at = (-d_au, 0.0, 0.0)
        frames = [[star_at, planet_at] for _ in times]
        look, c1, c2 = self.world_look(pdef)
        star_r = (pdef.recipe.get("star_radius") or PL.R_SUN) / AU_M
        scene = build_scene(
            ["star", pdef.name], [star_col, c1], [star_r, pm.radius / AU_M], times, frames,
            kinds=["star", body.look or look], surf1=[star_col, c1], surf2=[None, c2],
            atmospheres=[0.0, body.atmosphere], rings=[None, None],
            spins=[0.0, (pm.rotation / 86400.0) if pm.rotation else 0.0],
            poles=[(0.0, 0.0, 1.0), body.pole], luminosities=[lum, 0.0],
            maps=[None, None], cloudy=[False, False],
            worlds=[None, self.world_render(body)],
            unit="AU", time_unit="day",
            title=node.options.get("title") or pdef.name,
            subtitle="modelled planet: %s km, T %s K" % (_fmt(pm.radius / 1e3, 5),
                                                         _fmt(pm.t_surface, 4)),
            trail=0, azimuth=az, elevation=el, focus=1)
        write_scene_html(path, scene)
        self.outputs.append(path)
        self.echo("wrote %s  (interactive globe of %s)" % (node.path, pdef.name))

    # ------------------------------------------------------------------
    # functions usable in expressions
    # ------------------------------------------------------------------
    PLANET_FUNCS = {
        "radius_of": ("radius", LENGTH, 1.0 / AU_M),
        "gravity_of": ("gravity", (1.0, 0.0, -2.0, 0.0, 0.0), YR_S ** 2 / AU_M),
        "density_of": ("mean_density", DENSITY, 1.0 / _KG_M3),
        "escape_speed_of": ("escape_velocity", (1.0, 0.0, -1.0, 0.0, 0.0), YR_S / AU_M),
        "surface_temperature_of": ("t_surface", TEMPERATURE, 1.0),
        "equilibrium_temperature_of": ("t_eq", TEMPERATURE, 1.0),
        "central_pressure_of": ("central_pressure", PRESSURE, _PA),
        "central_temperature_of": ("central_temperature", TEMPERATURE, 1.0),
        "j2_of": ("j2", DIMLESS, 1.0),
        "k2_of": ("k2", DIMLESS, 1.0),
        "inertia_of": ("inertia", DIMLESS, 1.0),
        "core_radius_of": ("core_radius", LENGTH, 1.0 / AU_M),
        "scale_height_of": ("scale_height", LENGTH, 1.0 / AU_M),
        "insolation_of": ("insolation", FLUX, _SEARTH / PL.S_EARTH),
    }

    def planet_function(self, name, args, node):
        if len(args) != 1 or not isinstance(args[0], str):
            self.fail("%s() takes a planet name in quotes, e.g. %s(\"Terra\")"
                      % (name, name), node)
        pdef = self.planets.get(args[0].lower())
        if pdef is None or pdef.model is None:
            self.fail("no planet called %r has been modelled" % args[0], node)
        pm = pdef.model
        attr, dims, factor = self.PLANET_FUNCS[name]
        if attr == "core_radius":
            value = pm.layers[0].r_outer if len(pm.layers) > 1 else 0.0
        elif attr == "scale_height":
            value = pm.atmosphere["scale_height"] if pm.atmosphere else 0.0
        else:
            value = getattr(pm, attr, None)
        if value is None:
            self.fail("%s has no %s (is it lit by a star?)" % (pdef.name, attr), node)
        return Quantity(value * factor, dims)

    # ------------------------------------------------------------------
    # report planet
    # ------------------------------------------------------------------
    def planet_for(self, node, what):
        names = node.subjects
        if not names:
            if len(self.planets) == 1:
                return list(self.planets.values())
            if not self.planets:
                self.fail("%s needs a planet: declare one with `planet NAME { ... }`" % what,
                          node)
            return list(self.planets.values())
        out = []
        for n in names:
            pdef = self.planets.get(n.lower())
            if pdef is None:
                self.fail("no planet called %r has been modelled" % n, node,
                          hint="modelled planets: " + ", ".join(
                              p.name for p in self.planets.values()) if self.planets
                          else "declare one with `planet NAME { ... }`")
            out.append(pdef)
        return out

    def report_planet(self, node):
        for pdef in self.planet_for(node, "`report planet`"):
            self.report_one_planet(pdef)

    def report_one_planet(self, pdef):
        pm = pdef.model
        E = self.echo
        giant = self.is_giant(pm)
        E("planet %s%s" % (pdef.name, (" (%s)" % pdef.source) if pdef.source else ""))
        E("  bulk")
        E("    mass            %s kg = %s M_E = %s M_J"
          % (_fmt(pm.mass, 5), _fmt(pm.mass / PL.M_EARTH, 5), _fmt(pm.mass / PL.M_JUP, 4)))
        line = "    radius          %s km = %s R_E" % (_fmt(pm.radius / 1e3, 6),
                                                       _fmt(pm.radius / PL.R_EARTH, 5))
        if giant:
            line += " = %s R_J (at 1 bar)" % _fmt(pm.radius / PL.R_JUP, 4)
        E(line)
        if pm.observed_radius:
            E("    observed        %s km  (model %+.2f%%)"
              % (_fmt(pm.observed_radius / 1e3, 6),
                 100 * (pm.radius / pm.observed_radius - 1)))
        if pdef.guess:
            E("    composition     %s" % pdef.guess)
        E("    mean density    %s g/cm3" % _fmt(pm.mean_density / 1e3, 4))
        E("    surface gravity %s m/s2 = %s g"
          % (_fmt(pm.gravity, 4), _fmt(pm.gravity / 9.80665, 4)))
        E("    escape speed    %s km/s" % _fmt(pm.escape_velocity / 1e3, 4))
        if pm.thermal:
            E("    thermal         radius %+.2f%% relative to a cold interior"
              % (100 * (pm.radius / pm.cold_radius - 1)))

        E("  interior")
        rows = []
        for lay in pm.layers:
            rows.append([lay.name, lay.material.label,
                         "%.1f" % (100 * lay.fraction),
                         _fmt(lay.r_inner / 1e3, 5), _fmt(lay.r_outer / 1e3, 5),
                         _fmt(lay.mean_density / 1e3, 4),
                         _pressure_text(lay.p_bottom), _pressure_text(lay.p_top)])
        E(_table(rows, ["layer", "material", "mass%", "r_in[km]", "r_out[km]",
                        "rho[g/cm3]", "P_bottom", "P_top"], indent="    "))
        E("    centre          P %s, rho %s g/cm3, T %s K"
          % (_pressure_text(pm.central_pressure), _fmt(pm.central_density / 1e3, 4),
             _fmt(pm.central_temperature, 4)))
        if len(pm.layers) > 1:
            E("    core            %s of the radius (%s km)"
              % ("%.3f" % (pm.layers[0].r_outer / pm.radius),
                 _fmt(pm.layers[0].r_outer / 1e3, 5)))
        if pm.fitted:
            E("    fitted          " + ", ".join("%s %.1f%%" % (k, 100 * v)
                                                  for k, v in pm.fitted.items()))
        E("    moment C/MR^2   %s  (Radau-Darwin from the shape: %s)"
          % ("%.4f" % pm.inertia, "%.4f" % pm.inertia_radau))
        E("    Love k2         %s  (fluid %s, rigidity %s GPa)"
          % ("%.3f" % pm.k2, "%.3f" % pm.k2_fluid, _fmt(pm.rigidity / 1e9, 3)))
        E("    tidal Q         %s (typical for this kind of body)" % _fmt(pm.q_tidal, 3))
        if pm.rotation:
            E("    rotation        %s h%s, J2 %s, flattening 1/%s, %s%% of break-up"
              % (_fmt(abs(pm.rotation) / 3600, 5),
                 " (retrograde)" if pm.rotation < 0 else "",
                 _fmt(pm.j2, 4), _fmt(1 / pm.flattening, 4) if pm.flattening else "inf",
                 _fmt(100 * pm.breakup_fraction, 3)))
        else:
            E("    rotation        not set: no rotational bulge (J2 = 0)")

        E("  energy balance")
        if pm.insolation:
            E("    insolation      %s W/m2 = %s S_E%s"
              % (_fmt(pm.insolation, 5), _fmt(pm.insolation / PL.S_EARTH, 4),
                 ("  at %s AU" % _fmt(pm.distance / PL.AU, 5)) if pm.distance else ""))
            E("    albedo          %s  ->  T_eq %s K" % (_fmt(pm.albedo, 3),
                                                        _fmt(pm.t_eq, 4)))
        else:
            E("    no star: set `insolation`, `distance` or put the planet in a system")
        if giant:
            E("    internal heat   T_int ~ %s K  ->  T(1 bar) %s K"
              % (_fmt(pm.t_internal, 3), _fmt(pm.t_surface, 4)))
        atm = pm.atmosphere
        if atm:
            E("  atmosphere")
            gas = sorted(atm["gases"].items(), key=lambda kv: -kv[1])
            E("    composition     " + ", ".join(
                "%s %s%%" % (g, _fmt(100 * v, 3)) for g, v in gas[:8]))
            E("    surface         %s, T %s K (greenhouse tau %s)"
              % (_pressure_text(atm["pressure"]), _fmt(atm["t_surface"], 4),
                 _fmt(atm["greenhouse"], 3)))
            E("    mean mol. mass  %s g/mol, cp %s J/kg/K"
              % (_fmt(atm["mu"], 4), _fmt(atm["cp"], 4)))
            E("    scale height    %s km" % _fmt(atm["scale_height"] / 1e3, 4))
            E("    lapse rate      %s K/km, tropopause %s km at %s K"
              % (_fmt(atm["lapse"] * 1e3, 3), _fmt(atm["tropopause"] / 1e3, 3),
                 _fmt(atm["t_skin"], 4)))
            E("    column          %s kg/m2, total %s kg"
              % (_fmt(atm["column_mass"], 4), _fmt(atm["mass"], 4)))
            kept = [g for g, v, r, k in atm["escape"] if k]
            lost = [g for g, v, r, k in atm["escape"] if not k]
            E("    escape (Jeans)  exosphere %s K: keeps %s%s"
              % (_fmt(atm["t_exosphere"], 4), ", ".join(kept) or "nothing",
                 ("; loses " + ", ".join(lost)) if lost else ""))
            if atm["water"] and (pm.ocean or "H2O" in atm["gases"]):
                E("    water           %s" % atm["water"])
            if atm["transit_feature"]:
                E("    transmission    ~%s ppm per scale height of the limb"
                  % _fmt(atm["transit_feature"] / 2.0 * 1e6, 3))
        elif not giant:
            E("  atmosphere        none (airless)")

        E("  surface & environment")
        if pm.ocean:
            E("    ocean           %s%% of the surface" % _fmt(100 * pm.ocean, 3))
        top = pm.layers[-1].material.key
        if top in ("silicate", "perovskite") and (pm.t_surface or 0) > 1400:
            E("    magma ocean     the surface (%s K) is above the rock solidus (~1400 K)"
              % _fmt(pm.t_surface, 4))
        elif top == "water" and not self.is_giant(pm) and pm.t_surface:
            E("    ice shell       %s" % ("frozen surface (%s K)" % _fmt(pm.t_surface, 4)
                                          if pm.t_surface < 273 else
                                          "the water layer is liquid or vapour at the top"))
        if pm.ice_line is not None and pm.ice_line < 1.0:
            lat = math.degrees(math.asin(pm.ice_line))
            E("    ice caps        poleward of %s deg latitude" % _fmt(lat, 3)
              if pm.ice_line > 0 else "    ice caps        frozen over")
        if pm.field:
            E("    magnetic field  %s gauss at the equator; magnetopause at %s radii"
              % (_fmt(pm.field * 1e4, 3), _fmt(pm.magnetopause, 3)))
        elif not giant:
            E("    magnetic field  none set: the stellar wind reaches the atmosphere")
        if pm.hz:
            E("    habitable zone  %s (S_eff %s)" % (pm.hz, _fmt(pm.s_eff, 4)))
            lim = pm.hz_limits
            if lim and lim["runaway greenhouse"][1]:
                E("                    conservative %s-%s AU, optimistic %s-%s AU"
                  % (_fmt(lim["runaway greenhouse"][1], 3),
                     _fmt(lim["maximum greenhouse"][1], 3),
                     _fmt(lim["recent venus"][1], 3), _fmt(lim["early mars"][1], 3)))
        for n in pm.notes:
            E("    note            " + n)

    # ------------------------------------------------------------------
    # planet figures
    # ------------------------------------------------------------------
    def planet_figure(self, node):
        kind = node.kind
        if kind == "mass_radius":
            return self.mass_radius_figure(node)
        pdefs = self.planet_for(node, "`plot %s`" % kind)
        if kind == "interior":
            return self.interior_figure(node, pdefs)
        if kind == "structure":
            return StructureFigure(pdefs[0], node.options.get("title"))
        if kind == "atmosphere":
            return self.atmosphere_figure(node, pdefs)
        self.fail("cannot plot %s of a planet" % kind, node)

    def interior_figure(self, node, pdefs):
        panels = Panels(title=node.options.get("title") or
                        "Interior of " + ", ".join(p.name for p in pdefs),
                        cols=2)
        specs = [("density [g/cm3]", lambda pm, row, i: row[3] / 1e3, False),
                 ("pressure [GPa]", lambda pm, row, i: row[2] / 1e9, False),
                 ("gravity [m/s2]", lambda pm, row, i:
                  (PL.G * row[1] / row[0] ** 2 if row[0] > 0 else 0.0), False),
                 ("temperature [K]", lambda pm, row, i: pm.temperature[i], False)]
        for label, fn, ylog in specs:
            fig = Figure(title=label.split(" [")[0], xlabel="radius [km]", ylabel=label,
                         width=520, height=340, ylog=ylog)
            for j, pdef in enumerate(pdefs):
                pm = pdef.model
                xs = [row[0] / 1e3 for row in pm.profile]
                ys = [fn(pm, row, i) for i, row in enumerate(pm.profile)]
                fig.line(xs, ys, label=pdef.name if len(pdefs) > 1 else None,
                         color=PALETTE[j % len(PALETTE)], width=2.0)
                if len(pdefs) == 1:
                    for lay in pm.layers[:-1]:
                        fig.series.append(dict(kind="vline", xs=[lay.r_outer / 1e3],
                                               ys=[], label=None, color=MUTED,
                                               width=1.0, dash="4 4", alpha=1.0))
            panels.add(fig)
        return panels

    def atmosphere_figure(self, node, pdefs):
        with_air = [p for p in pdefs if p.model.atmosphere]
        if not with_air:
            self.fail("%s has no atmosphere to plot" % pdefs[0].name, node)
        fig = Figure(title=node.options.get("title") or "Atmosphere",
                     xlabel="temperature [K]", ylabel="pressure [bar]", ylog=True,
                     width=640, height=560)
        fig.invert_y = True
        for j, pdef in enumerate(with_air):
            zs, ts, ps = pdef.model.atmosphere["profile"]
            fig.line(ts, [p / 1e5 for p in ps], label=pdef.name,
                     color=PALETTE[j % len(PALETTE)])
        return fig

    def mass_radius_figure(self, node):
        fig = Figure(title=node.options.get("title") or "Mass-radius diagram",
                     xlabel="mass [M_E]", ylabel="radius [R_E]", xlog=True, ylog=True,
                     width=820, height=580,
                     subtitle="composition curves from the same interior solver")
        masses = [10 ** (-1.0 + 0.1 * k) for k in range(31)]         # 0.1 - 100 M_E
        styles = ["#6b4a3c", "#2f9e44", "#a0522d", "#1098ad", "#4263eb"]
        for (label, spec), col in zip(PL.COMPOSITIONS, styles):
            curve = PL.mass_radius_curve(spec, [m * PL.M_EARTH for m in masses])
            fig.line([m / PL.M_EARTH for m, r in curve],
                     [r / PL.R_EARTH for m, r in curve], label=label, color=col,
                     width=1.6, dash="6 3" if "water" in label else None)
        if str(node.options.get("with", "")).lower() in ("archive", "exoplanets", "known"):
            pts = self.archive_mass_radius(node)
            if pts:
                fig.scatter([p[0] for p in pts], [p[1] for p in pts],
                            label="known planets (%d)" % len(pts), color="#adb5bd",
                            size=2.6, alpha=0.7)
        solar = [("Earth", 1.0, 1.0), ("Venus", 0.815, 0.950), ("Mars", 0.107, 0.532),
                 ("Mercury", 0.0553, 0.383), ("Uranus", 14.5, 3.98),
                 ("Neptune", 17.1, 3.86)]
        fig.scatter([s[1] for s in solar], [s[2] for s in solar], label="Solar System",
                    color="#212529", size=3.5)
        for j, pdef in enumerate(self.planet_for(node, "`plot mass radius`")
                                 if (node.subjects or self.planets) else []):
            pm = pdef.model
            fig.marker(pm.mass / PL.M_EARTH, pm.radius / PL.R_EARTH, label=pdef.name,
                       color=PALETTE[(j + 1) % len(PALETTE)], size=7)
        return fig

    def archive_mass_radius(self, node):
        try:
            pts, cached = _archive.mass_radius_sample()
        except (IBScriptError, AttributeError):
            self.echo("  (archive sample unavailable offline; plotting curves only)")
            return []
        return pts


def A_prop(parent, value):
    """A throwaway Prop carrying an expression, for error positions."""
    from . import ast_nodes as A
    return A.Prop(line=parent.line, col=parent.col, key=parent.key, value=value)


def _table(rows, headers, indent="  "):
    cols = len(headers)
    srows = [[str(c) for c in r] for r in rows]
    widths = [max([len(headers[i])] + [len(r[i]) for r in srows]) for i in range(cols)]
    out = [indent + "  ".join(headers[i].ljust(widths[i]) for i in range(cols)).rstrip()]
    for cells in srows:
        out.append(indent + "  ".join(cells[i].ljust(widths[i]) for i in range(cols)).rstrip())
    return "\n".join(out)


# ----------------------------------------------------------------------------
# figures that are not x-y charts
# ----------------------------------------------------------------------------
def _esc(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


class Panels:
    """Several Figures tiled into one SVG."""

    def __init__(self, title=None, cols=2):
        self.title = title
        self.cols = cols
        self.figs = []
        self.width = None
        self.height = None

    def add(self, fig):
        self.figs.append(fig)

    def save(self, path):
        if not path.lower().endswith(".svg"):
            raise RuntimeError_("multi-panel planet plots are written as .svg")
        cols = self.cols
        rows = (len(self.figs) + cols - 1) // cols
        fw = max(f.width for f in self.figs)
        fh = max(f.height for f in self.figs)
        top = 44 if self.title else 0
        W, H = fw * cols, fh * rows + top
        out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
               'viewBox="0 0 %d %d" font-family="Helvetica, Arial, sans-serif">'
               % (W, H, W, H), '<rect width="100%" height="100%" fill="#ffffff"/>']
        if self.title:
            out.append('<text x="%d" y="30" font-size="19" font-weight="600" fill="%s" '
                       'text-anchor="middle">%s</text>' % (W // 2, FG, _esc(self.title)))
        for k, f in enumerate(self.figs):
            x, y = (k % cols) * fw, top + (k // cols) * fh
            svg = f.to_svg()
            svg = svg.replace("<svg ", '<svg x="%d" y="%d" ' % (x, y), 1)
            out.append(svg)
        out.append("</svg>")
        with open(path, "w", encoding="utf-8") as fh_:
            fh_.write("\n".join(out))
        return path


class StructureFigure:
    """A cutaway of the planet: layers to scale, annotated."""

    def __init__(self, pdef, title=None):
        self.pdef = pdef
        self.title = title
        self.width = 900
        self.height = 620

    def save(self, path):
        if not path.lower().endswith(".svg"):
            raise RuntimeError_("the planet cutaway is written as .svg")
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(self.to_svg())
        return path

    def to_svg(self):
        pdef, pm = self.pdef, self.pdef.model
        W, H = self.width, self.height
        cx, cy = 300, H / 2 + 20
        R = min(250.0, H / 2 - 60)
        scale = R / pm.radius
        out = ['<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
               'viewBox="0 0 %d %d" font-family="Helvetica, Arial, sans-serif">' % (W, H, W, H),
               '<defs><radialGradient id="shade" cx="35%" cy="35%" r="75%">'
               '<stop offset="0" stop-color="#ffffff" stop-opacity="0.18"/>'
               '<stop offset="1" stop-color="#000000" stop-opacity="0.35"/>'
               '</radialGradient></defs>',
               '<rect width="100%" height="100%" fill="#0d1117"/>']
        title = self.title or "%s - interior cutaway" % pdef.name
        out.append('<text x="24" y="36" font-size="20" font-weight="600" fill="#e6edf3">%s'
                   '</text>' % _esc(title))
        out.append('<text x="24" y="58" font-size="13" fill="#8b949e">radius %s km, '
                   'mass %s M_E, layers drawn to scale</text>'
                   % (_fmt(pm.radius / 1e3, 5), _fmt(pm.mass / PL.M_EARTH, 4)))
        atm = pm.atmosphere
        if atm:
            # exaggerated so it shows at all
            thick = max(6.0, min(40.0, atm["scale_height"] * 8 * scale))
            col = atm.get("sky", "#5f8fe8")
            out.append('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s" opacity="0.35"/>'
                       % (cx, cy, R + thick, col))
        # the outer shell as a full disc, then the cut quarter with the layers
        surface_col = WorldsMixin.world_look(None, pdef)[1]
        out.append('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s"/>' % (cx, cy, R, surface_col))
        out.append('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="url(#shade)"/>' % (cx, cy, R))
        for lay in reversed(pm.layers):
            r = lay.r_outer * scale
            c = _layer_color(lay, pdef)
            out.append('<path d="M %.1f %.1f L %.1f %.1f A %.1f %.1f 0 0 0 %.1f %.1f Z" '
                       'fill="%s" stroke="#0d1117" stroke-width="1"/>'
                       % (cx, cy, cx + r, cy, r, r, cx, cy - r, c))
        # labels on the right
        ly = 110
        for lay in reversed(pm.layers):
            rmid = 0.5 * (lay.r_inner + lay.r_outer) * scale
            ang = math.radians(45)
            px, py = cx + rmid * math.cos(ang), cy - rmid * math.sin(ang)
            out.append('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#8b949e" '
                       'stroke-width="1"/>' % (px, py, 590, ly - 4))
            out.append('<circle cx="%.1f" cy="%.1f" r="3" fill="#e6edf3"/>' % (px, py))
            out.append('<text x="600" y="%d" font-size="15" font-weight="600" '
                       'fill="#e6edf3">%s</text>' % (ly, _esc(lay.name)))
            out.append('<text x="600" y="%d" font-size="12" fill="#8b949e">%s, %.1f%% of '
                       'the mass</text>' % (ly + 17, _esc(lay.material.label),
                                            100 * lay.fraction))
            out.append('<text x="600" y="%d" font-size="12" fill="#8b949e">%s - %s km, '
                       'rho %s g/cm3</text>'
                       % (ly + 33, _fmt(lay.r_inner / 1e3, 5), _fmt(lay.r_outer / 1e3, 5),
                          _fmt(lay.mean_density / 1e3, 3)))
            out.append('<text x="600" y="%d" font-size="12" fill="#8b949e">P %s at the '
                       'bottom</text>' % (ly + 49, _esc(_pressure_text(lay.p_bottom))))
            ly += 78
        out.append('<text x="600" y="%d" font-size="12" fill="#8b949e">centre: %s, %s K</text>'
                   % (ly, _esc(_pressure_text(pm.central_pressure)),
                      _fmt(pm.central_temperature, 4)))
        if atm:
            out.append('<text x="600" y="%d" font-size="12" fill="#8b949e">air: %s at %s K, '
                       'H = %s km (shell exaggerated)</text>'
                       % (ly + 18, _esc(_pressure_text(atm["pressure"])),
                          _fmt(atm["t_surface"], 4), _fmt(atm["scale_height"] / 1e3, 3)))
        out.append("</svg>")
        return "\n".join(out)


def _layer_color(lay, pdef):
    key = lay.material.key
    base = {"iron": "#d9822b", "alloy": "#c46a28", "silicate": "#a0522d",
            "perovskite": "#7c3f22", "water": "#3f7fbf", "hhe": "#d9c4a0"}.get(key)
    if base is None:
        base = getattr(lay.material, "color", None) or "#888888"
    return base
