"""The IBScript interpreter: walks the AST and does the astronomy."""
from __future__ import annotations

import csv
import math
import os

from . import ast_nodes as A
from . import catalog
from . import archive as _archive
from . import horizons as _horizons
from . import timescales
from .charts import MUTED as MUTED_MARK, PALETTE, Figure, animated_orbits_svg
from .render3d import build_scene, has_texture as render_has_texture, write_scene_html
from .scene3d import Scene3D, animated_scene3d_svg
from .errors import (AssertionFailed, IBScriptError, ParseError, PhysicsError,
                     RuntimeError_, UnitError)
from .parser import parse
from .physics.observe import project as _project, sky_basis as _sky_basis
from .physics import analysis as anal
from .physics import kepler, nbody, observe as obsmod, potentials as pots, stellar
from .worlds import WorldsMixin
from .units import (ANGLE, DIMLESS, G, LENGTH, LSUN, LUMINOSITY, MASS, RSUN, TEMPERATURE,
                    TIME, VELOCITY, Quantity, as_quantity, cross, dot, is_unit, lookup_unit,
                    quantity, AU_M, YR_S, dims_label, AREA, DENSITY, FORCE, MSUN_KG,
                    ACCELERATION)
from .physics.spacecraft import AirModel, KG_M3

DEG = math.pi / 180.0
MAX_LIST = 1000000          # longest list a script may build
MAS = DEG / 3.6e6


# --- runtime objects -------------------------------------------------------
class Body:
    __slots__ = ("name", "mass", "radius", "position", "velocity", "color",
                 "luminosity", "temperature", "fixed", "j2", "pole",
                 "look", "surf1", "surf2", "atmosphere", "rings", "rotation", "tilt",
                 "horizons", "xaxis", "phase0", "map", "cloudy", "preset_name",
                 "beta", "k2", "tidal_q", "tidal_lag", "inertia_factor", "world",
                 "area", "drag_coefficient", "reflectivity", "dry_mass", "air",
                 "zonal", "c22", "s22", "flattening", "nongrav", "yarkovsky",
                 "age", "initial_mass", "kerr", "parent")

    def __init__(self, name):
        self.name = name
        self.mass = 0.0
        self.radius = None
        self.position = (0.0, 0.0, 0.0)
        self.velocity = (0.0, 0.0, 0.0)
        self.color = None
        self.luminosity = None
        self.temperature = None
        self.fixed = False
        self.j2 = 0.0
        self.pole = (0.0, 0.0, 1.0)
        self.look = None
        self.surf1 = None
        self.surf2 = None
        self.atmosphere = 0.0
        self.rings = None
        self.rotation = 0.0
        self.tilt = 0.0
        self.horizons = None
        self.xaxis = None
        self.phase0 = 0.0
        self.map = None
        self.cloudy = False
        self.preset_name = None
        self.beta = 0.0
        self.k2 = 0.0
        self.tidal_q = 0.0
        self.tidal_lag = 0.0
        self.inertia_factor = 0.33
        self.world = None
        self.kerr = None              # a black hole's dimensionless spin, 0 to 1
        self.age = None               # a star that evolves: its age at t = 0
        self.initial_mass = None      # ... and the mass it was born with
        self.nongrav = None           # comet (A1, A2, A3), AU/yr^2 at 1 AU
        self.yarkovsky = None         # ("drift", da/dt) or ("A2", accel at 1 AU)
        self.area = 0.0               # spacecraft: cross-section for drag and light
        self.drag_coefficient = 0.0   # 0 means the usual 2.2
        self.reflectivity = 0.0       # radiation pressure coefficient Cr, 1 to 2
        self.dry_mass = 0.0           # an engine stops when the mass falls to this
        self.air = None               # an AirModel: density against altitude
        self.zonal = {}               # {n: Jn} for n >= 3, about `radius`
        self.c22 = 0.0                # sectoral harmonic, unnormalised
        self.s22 = 0.0
        self.flattening = 0.0         # (a - c) / a, for altitude and latitude
        self.parent = None            # names of the body or bodies it was set to orbit

    def appearance(self):
        """star / gas / ice / moon / rocky, inferred from the physics if unset."""
        if self.look:
            return self.look
        if self.luminosity or (self.temperature or 0) > 2000 or self.mass >= 0.07:
            return "star"
        if self.mass >= 0.03 * 9.5458e-4:            # heavier than ~10 Earths
            return "gas"
        if self.mass < 0.02 * 3.00349e-6:            # lighter than ~0.02 Earths
            return "moon"
        return "rocky"


class SystemDef:
    def __init__(self, name):
        self.name = name
        self.bodies = []
        self.units = {"length": "AU", "time": "yr", "mass": "Msun", "angle": "deg"}
        self.frame = "barycentre"
        self.relativity = False
        self.gravitational_waves = False   # 2.5PN radiation reaction between pairs
        self.frame_dragging = False        # Lense-Thirring about spinning bodies
        self.frame_explicit = False
        self.potentials = []
        self.archive = None
        self.ephemeris = None          # (source, epoch) once resolved
        self.epoch_label = None
        self.epoch_jd = 2451545.0      # TDB Julian date at t = 0: J2000 unless set
        self.epoch_explicit = False    # set by `epoch`, an ephemeris, or a TLE
        self.gas_disc = None           # settings of a `gas_disc { }`, resolved
        self.galactic_tide = None      # settings of `galactic_tide`, resolved
        self.passing_stars = None      # settings of `passing_stars { }`
        self.flybys = []               # stars by design: (mass, b, v, t0)

    def by_name(self, name):
        for b in self.bodies:
            if b.name.lower() == name.lower():
                return b
        return None

    @property
    def total_mass(self):
        return sum(b.mass for b in self.bodies)

    def primary(self, exclude=None):
        best = None
        for b in self.bodies:
            if exclude and b.name.lower() == exclude.lower():
                continue
            if best is None or b.mass > best.mass:
                best = b
        if best is None:
            if exclude:
                raise RuntimeError_(
                    "%s has nothing to orbit: orbital elements need a second body"
                    % exclude)
            raise RuntimeError_("the system %r has no bodies" % self.name)
        return best


class _DeclaredState:
    """The system as declared, read like the last snapshot of a run: what the
    state functions see before anything has been simulated."""

    def __init__(self, sysdef):
        self.system = sysdef
        self.names = [b.name for b in sysdef.bodies]
        self.index = {n.lower(): k for k, n in enumerate(self.names)}
        self.pos = [[list(b.position) for b in sysdef.bodies]]
        self.vel = [[list(b.velocity) for b in sysdef.bodies]]
        self.masses = [b.mass for b in sysdef.bodies]
        self.radii = [b.radius or 0.0 for b in sysdef.bodies]
        self.times = [0.0]
        self.gone = {}
        self.collisions = []

    def body_index(self, name):
        try:
            return self.index[name.lower()]
        except KeyError:
            raise PhysicsError("no body named %r in this system (have: %s)"
                               % (name, ", ".join(self.names))) from None


class StarDef:
    def __init__(self, name, mass, age=0.0, metallicity=0.0142):
        self.name = name
        self.mass = mass
        self.age = age
        self.metallicity = metallicity


class PopulationDef:
    def __init__(self, name):
        self.name = name
        self.masses = []
        self.positions = []
        self.velocities = []
        self.age = 0.0
        self.imf = "kroupa"
        self.radius = None
        self.profile = "plummer"
        self.seed = None
        self.offset = (0.0, 0.0, 0.0)
        self.bulk_velocity = (0.0, 0.0, 0.0)


class ObserverDef:
    def __init__(self):
        # The x-y plane is the plane of the sky and +z points at the observer, so an
        # orbit with inclination i = 90 deg is edge-on and transits.
        self.direction = (0.0, 0.0, 1.0)
        self.distance = None
        self.u1 = 0.0
        self.u2 = 0.0


# --- helpers ---------------------------------------------------------------
def _fmt(x, sig=6):
    if x is None:
        return "-"
    if isinstance(x, str):
        return x
    if not math.isfinite(x):
        return "inf" if x > 0 else ("-inf" if x < 0 else "nan")
    a = abs(x)
    if a != 0 and (a >= 1e6 or a < 1e-4):
        return "%.*g" % (sig, x)
    return ("%.*f" % (max(0, sig - 1), x)).rstrip("0").rstrip(".") or "0"


def _fit_columns(med, minus, plus):
    """A median and its error bars, the errors to two significant figures and
    the median to the same decimal place: 0.4475 -0.0098 +0.0101."""
    err = min(e for e in (minus, plus, abs(med)) if e > 0) if (minus > 0 or plus > 0) else 0
    if err == 0 or not math.isfinite(err):
        return [_fmt(med, 6), "-" + _fmt(minus, 2), "+" + _fmt(plus, 2)]
    places = 1 - int(math.floor(math.log10(err)))
    if places < 0 or places > 12 or abs(med) >= 1e9:
        return ["%.4g" % med, "-%.2g" % minus, "+%.2g" % plus]
    return ["%.*f" % (places, med), "-%.*f" % (places, minus), "+%.*f" % (places, plus)]


def _table(rows, headers, indent="  "):
    cols = len(headers)
    widths = [len(h) for h in headers]
    srows = []
    for r in rows:
        cells = [str(c) for c in r] + [""] * (cols - len(r))
        srows.append(cells)
        for i, c in enumerate(cells):
            widths[i] = max(widths[i], len(c))
    out = [indent + "  ".join(h.ljust(widths[i]) for i, h in enumerate(headers)).rstrip()]
    out.append(indent + "  ".join("-" * widths[i] for i in range(cols)))
    for cells in srows:
        out.append(indent + "  ".join(cells[i].ljust(widths[i]) for i in range(cols)).rstrip())
    return "\n".join(out)


class Interpreter(WorldsMixin):
    def __init__(self, source="", filename=None, out_dir=None, quiet=False,
                 overrides=None):
        self.source = source
        self.filename = filename
        self.functions = {}
        self.asserts_passed = 0
        self.templates = {}          # system templates, by lower-case name
        self.namespaces = {}         # `include "x" as lib`: lib -> Namespace
        self.current_ns = None       # the namespace of the function being run
        self.seed = None             # the script's seed, once known
        self._rng = None             # the random stream in use
        self.trial_key = None        # the sweep trial being run, if any
        self.repeat_depth = 0        # inside a `repeat`: `x +- s` is drawn
        self.clone_depth = 0         # making a body's clones: likewise
        self.draw_floor = None       # the least a drawn value may be, if any
        self.fit_loglike = None      # inside a `fit`: the log-likelihood so far
        self.posteriors = {}         # after a `fit`: each parameter's samples
        self.random_used = False
        self.seed_announced = False
        self._interp_cache = {}
        self.current = None           # the statement running now, for crash reports
        self.trial_failed = False     # writing the row of a sweep trial that blew up
        self.scopes = []              # parameter bindings of user functions
        self.call_depth = 0
        self.including = []           # absolute paths of files being included
        self.live = None              # the trajectory a stop condition is watching
        self.last_collect = None      # path of the most recent collect file
        # `ibs run --set a=1.2AU`: these win over the script's own `let`
        self.overrides = dict(overrides or {})
        self.overrides_used = set()
        self.out_dir = out_dir or (os.path.dirname(os.path.abspath(filename)) if filename else os.getcwd())
        self.quiet = quiet
        self.env = {}
        self.systems = {}
        self.stars = {}
        self.populations = {}
        self.planets = {}
        self.observer = ObserverDef()
        self.system = None
        self.run = None
        self.obs = {}
        self.outputs = []
        self.lines = []
        self.loop_depth = 0
        self.collect_buffer = None
        self.collectors = {}
        self._metric_cache = {}
        self.env.update(self.overrides)

    # -- console -------------------------------------------------------
    def echo(self, text="", force=False):
        """Inside a sweep only forced lines are shown, or the output drowns."""
        if self.loop_depth and not force:
            return
        self.lines.append(text)
        if not self.quiet:
            print(text)

    def fail(self, msg, node=None, hint=None, cls=RuntimeError_):
        raise cls(msg, line=getattr(node, "line", None), col=getattr(node, "col", None),
                  source=self.source, filename=self.filename, hint=hint)

    def path_for(self, name):
        if os.path.isabs(name):
            return name
        return os.path.join(self.out_dir, name)

    # -- entry point ---------------------------------------------------
    def execute(self, program):
        try:
            for stmt in program.statements:
                self.exec_stmt(stmt)
        finally:
            self.close_collectors()
        return self

    def report_checks(self):
        if self.asserts_passed:
            n = self.asserts_passed
            self.echo("1 check passed" if n == 1 else "all %d checks passed" % n)

    def close_collectors(self):
        """`collect` outside a sweep leaves its file open for more rows; the
        end of the program is where it is finished."""
        for path in list(self.collectors):
            self.collectors.pop(path).close()

    def exec_stmt(self, node):
        handler = {
            A.LetStmt: self.do_let,
            A.SystemDecl: self.do_system,
            A.StarDecl: self.do_star,
            A.PlanetDecl: self.do_planet,
            A.PopulationDecl: self.do_population,
            A.ObserverDecl: self.do_observer,
            A.SimulateStmt: self.do_simulate,
            A.RecordStmt: self.do_record,
            A.PlotStmt: self.do_plot,
            A.AnimateStmt: self.do_animate,
            A.ViewStmt: self.do_view,
            A.ReportStmt: self.do_report,
            A.ObserveStmt: self.do_observe,
            A.PrintStmt: self.do_print,
            A.ForStmt: self.do_for,
            A.FitStmt: self.do_fit,
            A.LikelihoodStmt: self.do_likelihood,
            A.CollectStmt: self.do_collect,
            A.IfStmt: self.do_if,
            A.AssertStmt: self.do_assert,
            A.SeedStmt: self.do_seed,
            A.SystemTemplate: self.do_template,
            A.StopStmt: self.do_stop,
            A.BurnStmt: self.do_burn,
            A.SetBodyStmt: self.do_set_body,
            A.FunctionDef: self.do_function,
            A.IncludeStmt: self.do_include,
        }.get(type(node))
        if handler is None:
            self.fail("cannot execute %s" % type(node).__name__, node)
        self.current = node
        try:
            return handler(self._interpolated(node))
        except OSError as exc:
            where = exc.filename or "a file"
            self.fail("could not %s %s: %s"
                      % ("read" if isinstance(exc, FileNotFoundError) and
                         isinstance(node, A.IncludeStmt) else "write", where,
                         exc.strerror or exc), node,
                      hint="check that the directory exists and you can write to it")
        except RecursionError:
            self.fail("this statement is nested too deeply to evaluate", node)
        except IBScriptError as exc:
            if exc.line is None:
                exc.line, exc.col = getattr(node, "line", None), getattr(node, "col", None)
            if exc.source is None:
                exc.source, exc.filename = self.source, self.filename
            raise

    # -- expressions ---------------------------------------------------
    CONSTANTS = {
        "pi": Quantity(math.pi), "tau": Quantity(2 * math.pi), "e": Quantity(math.e),
        "g_const": Quantity(G, (3, -1, -2, 0, 0)),
        "c_light": Quantity(299792458.0 * YR_S / AU_M, VELOCITY),
        "origin": Quantity((0.0, 0.0, 0.0), LENGTH),
        "true": Quantity(1.0), "false": Quantity(0.0),
    }

    def eval(self, node):
        if node is None:
            return None
        t = type(node)
        if t is A.Literal:
            v = node.value
            if isinstance(v, str) and ("{" in v or "}" in v):
                return self.interpolate(v, node)
            return v
        if t is A.Name:
            key = node.name
            if self.scopes:
                scope = self.scopes[-1]
                if key in scope:
                    return scope[key]
            ns = self.current_ns
            if ns is not None:
                if key in ns.env:
                    return ns.env[key]
                if key.lower() in ns.env:
                    return ns.env[key.lower()]
            if key in self.overrides:
                self.overrides_used.add(key)
            if key in self.env:
                return self.env[key]
            if key.lower() in self.env:
                return self.env[key.lower()]
            if key.lower() in self.CONSTANTS:
                return self.CONSTANTS[key.lower()]
            if is_unit(key):
                factor, dims = lookup_unit(key)
                return Quantity(factor, dims)
            self.fail("unknown name %r" % key, node,
                      hint="define it first with `let %s = ...`" % key)
        if t is A.VectorLit:
            return self.make_vector([self.eval(p) for p in node.parts], node)
        if t is _Const:
            return node.value
        if t is A.ListLit:
            return [self.eval(p) for p in node.items]
        if t is A.Index:
            return self.eval_index(node)
        if t is A.Unary:
            v = self.eval(node.operand)
            if isinstance(v, list):
                return [self._negate(x, node) if node.op == "-" else x for x in v]
            if not isinstance(v, Quantity):
                self.fail("cannot negate %s" % _kind(v), node)
            return -v if node.op == "-" else v
        if t is A.Binary:
            return self.eval_binary(node)
        if t is A.Logical:
            if node.op == "not":
                return Quantity(0.0 if self.truth(self.eval(node.left), node) else 1.0)
            left = self.truth(self.eval(node.left), node)
            if node.op == "and" and not left:
                return Quantity(0.0)
            if node.op == "or" and left:
                return Quantity(1.0)
            return Quantity(1.0 if self.truth(self.eval(node.right), node) else 0.0)
        if t is A.Call:
            return self.eval_call(node)
        if t is A.Attribute:
            ns = self.namespaces.get(node.path[0].lower())
            if ns is not None and len(node.path) == 2:
                key = node.path[1]
                for k in (key, key.lower()):
                    if k in ns.env:
                        return ns.env[k]
                self.fail("%s has no variable %r" % (ns.name, key), node,
                          hint=ns.contents())
            self.fail("%r cannot be used as a value here" % ".".join(node.path), node)
        self.fail("cannot evaluate %s" % t.__name__, node)

    def truth(self, v, node=None):
        """What counts as true: a non-zero number, a non-empty string."""
        if isinstance(v, Quantity):
            if v.is_vector:
                return any(c != 0 for c in v.value)
            return v.value != 0 and v.value == v.value
        if isinstance(v, str):
            return bool(v)
        if isinstance(v, list):
            self.fail("a list is not true or false by itself", node,
                      hint="use any(...) or all(...), or len(...) > 0")
        self.fail("cannot use %r as a condition" % (v,), node)

    def make_vector(self, parts, node):
        if len(parts) != 3:
            self.fail("a vector needs 3 components", node)
        dims = None
        for p in parts:
            if not isinstance(p, Quantity):
                self.fail("vector components must be numbers", node)
            if p.is_vector:
                self.fail("vector components must be scalars", node)
            if not p.dimensionless:
                if dims is not None and p.dims != dims:
                    self.fail("vector components must share units (got %s and %s)"
                              % (p.display(), parts[0].display()), node, cls=UnitError)
                dims = p.dims
        dims = dims or DIMLESS
        vals = []
        for p in parts:
            if p.dimensionless and dims != DIMLESS and p.value != 0:
                self.fail("vector component %s is missing a unit" % p.display(), node,
                          cls=UnitError)
            vals.append(p.value)
        return Quantity(tuple(vals), dims)

    def eval_binary(self, node):
        left = self.eval(node.left)
        right = self.eval(node.right)
        op = node.op
        if op == "+-":
            return self.uncertain_value(left, right, node)
        if isinstance(left, list) or isinstance(right, list):
            return self._broadcast(op, left, right, node)
        return self._binary_values(op, left, right, node)

    # -- fitting -------------------------------------------------------
    FIT_UNITS = {MASS: ("Msun", "Mjup", "Mearth"), LENGTH: ("AU", "Rsun", "km", "m"),
                 TIME: ("Myr", "yr", "day", "hr", "min", "s"), ANGLE: ("deg",),
                 VELOCITY: ("km/s", "m/s")}

    @classmethod
    def _fit_unit(cls, dims, typical):
        """A unit for reporting a fitted value: the first of the usual ones in
        which it comes out at least 0.1."""
        for key, names in cls.FIT_UNITS.items():
            if tuple(key) == tuple(dims):
                for u in names:
                    f, _ = lookup_unit(u)
                    if abs(typical) / f >= 0.1:
                        return u, f
                f, _ = lookup_unit(names[-1])
                return names[-1], f
        q = Quantity(1.0, dims)
        f, sym = q.display_unit()
        return sym, f

    def _fit_priors(self, node):
        out = []
        seen = set()
        for par in node.params:
            if par.name.lower() in seen:
                self.fail("%s is fitted twice" % par.name, par)
            seen.add(par.name.lower())
            if par.prior is not None:
                mean, sigma = self.eval(par.prior.left), self.eval(par.prior.right)
                for v in (mean, sigma):
                    if not isinstance(v, Quantity) or v.is_vector:
                        self.fail("the prior of %s needs two numbers" % par.name, par)
                if mean.dims != sigma.dims:
                    self.fail("the prior of %s mixes units" % par.name, par)
                if not sigma.value > 0:
                    self.fail("the prior width of %s must be positive" % par.name, par)
                out.append({"name": par.name, "dims": mean.dims, "kind": "normal",
                            "mean": mean.value, "sigma": sigma.value})
                self._fit_start(par, out[-1])
                continue
            lo, hi = self.eval(par.low), self.eval(par.high)
            for v in (lo, hi):
                if not isinstance(v, Quantity) or v.is_vector:
                    self.fail("the range of %s needs two numbers" % par.name, par)
            if lo.dims != hi.dims:
                self.fail("the range of %s mixes units: %s to %s"
                          % (par.name, lo.display(), hi.display()), par)
            if not hi.value > lo.value:
                self.fail("the range of %s is empty: %s to %s"
                          % (par.name, lo.display(), hi.display()), par)
            if par.log and not lo.value > 0:
                self.fail("a `log` range must be above zero", par)
            out.append({"name": par.name, "dims": lo.dims,
                        "kind": "log" if par.log else "uniform",
                        "low": lo.value, "high": hi.value})
            self._fit_start(par, out[-1])
        return out

    def _fit_start(self, par, p):
        """`start GUESS`: the walkers begin in a tiny ball around a guess instead
        of across the prior - for likelihoods too narrow or many-peaked for
        draws from the prior to find."""
        if par.start is None:
            return
        v = self.eval(par.start)
        if not isinstance(v, Quantity) or v.is_vector or v.dims != p["dims"]:
            self.fail("the start of %s must be a number in the same units as its prior"
                      % par.name, par)
        if p["kind"] == "log":
            if not v.value > 0:
                self.fail("the start of %s must be above zero" % par.name, par)
            x = math.log(v.value)
        else:
            x = v.value
        if not math.isfinite(self._log_prior(p, x)):
            self.fail("the start of %s, %s, is outside its prior" % (par.name, v.display()),
                      par)
        p["start"] = x

    @staticmethod
    def _draw_start(p, rng):
        """A walker's starting value: from the prior, or near the `start` guess."""
        if "start" not in p:
            return Interpreter._draw_prior(p, rng)
        if p["kind"] == "normal":
            width = p["sigma"]
        elif p["kind"] == "log":
            width = math.log(p["high"]) - math.log(p["low"])
        else:
            width = p["high"] - p["low"]
        for _ in range(100):
            x = rng.gauss(p["start"], 1e-4 * width)
            if math.isfinite(Interpreter._log_prior(p, x)):
                return x
        return p["start"]

    @staticmethod
    def _to_value(p, x):
        return math.exp(x) if p["kind"] == "log" else x

    @staticmethod
    def _log_prior(p, x):
        if p["kind"] == "normal":
            return -0.5 * ((x - p["mean"]) / p["sigma"]) ** 2
        lo, hi = p["low"], p["high"]
        if p["kind"] == "log":
            lo, hi = math.log(lo), math.log(hi)
        return 0.0 if lo <= x <= hi else float("-inf")

    @staticmethod
    def _draw_prior(p, rng):
        if p["kind"] == "normal":
            return rng.gauss(p["mean"], p["sigma"])
        if p["kind"] == "log":
            return rng.uniform(math.log(p["low"]), math.log(p["high"]))
        return rng.uniform(p["low"], p["high"])

    def _fit_log_post(self, theta):
        """The log posterior of a parameter vector: the prior, plus whatever
        the model block's `likelihood` statements add up to. A model that
        fails (an orbit that cannot be built, a run that blows up) has
        posterior zero."""
        priors, body = self._fit_job
        lp = 0.0
        for p, x in zip(priors, theta):
            lp += self._log_prior(p, x)
        if not math.isfinite(lp):
            return float("-inf")
        for p, x in zip(priors, theta):
            self.env[p["name"]] = Quantity(self._to_value(p, x), p["dims"])
        self.fit_loglike = 0.0
        self.run = None
        self.obs = {}
        self._metric_cache = {}
        try:
            for stmt in body:
                self.exec_stmt(stmt)
        except IBScriptError as exc:
            self._fit_last_error = exc.message
            return float("-inf")
        finally:
            ll, self.fit_loglike = self.fit_loglike, None
        self._fit_used = True
        total = lp + ll
        return total if total == total else float("-inf")

    def do_fit(self, node):
        from .physics import mcmc
        if self.fit_loglike is not None or getattr(self, "_fit_job", None):
            self.fail("a `fit` cannot be inside another", node)
        priors = self._fit_priors(node)
        dim = len(priors)
        opts = node.options

        def whole(key, default, least):
            if key not in opts:
                return default
            v = self.q(opts[key], DIMLESS, key, node)
            if v != int(v) or v < least:
                self.fail("`%s` needs a whole number, at least %d" % (key, least), node)
            return int(v)
        walkers = whole("walkers", max(16, 2 * dim + 2), 2 * dim + 2)
        if walkers % 2:
            walkers += 1
        steps = whole("steps", 300, 1)
        burn = whole("burn", steps // 3, 0)
        if burn >= steps:
            self.fail("`burn` (%d) must be less than `steps` (%d)" % (burn, steps), node)
        workers = whole("parallel", 1, 1)
        thin = whole("thin", 1, 1)
        if walkers * steps > 5000000:
            self.fail("%d walkers for %d steps is more than 5,000,000 model runs"
                      % (walkers, steps), node)
        if "seed" in opts:
            import random as _random
            rng = _random.Random("fit:%d" % whole("seed", 0, 0))
        else:
            rng = self.rng()
        names = [p["name"] for p in priors]
        saved = {n: self.env[n] for n in names if n in self.env}
        saved_quiet = self.quiet
        self._fit_job = (priors, node.body)
        self._fit_last_error = None
        self.echo("fit: %d parameter%s (%s), %d walkers, %d steps%s"
                  % (dim, "" if dim == 1 else "s", ", ".join(names), walkers, steps,
                     "" if workers == 1 else " across %d processes" % workers), force=True)
        pool = None
        try:
            self.quiet = True
            evaluate = None
            if workers > 1 and hasattr(os, "fork"):
                import multiprocessing
                global _FIT_JOB
                self._base_seed()
                _FIT_JOB = self
                try:
                    pool = multiprocessing.get_context("fork").Pool(
                        min(workers, (os.cpu_count() or 1) * 2))
                    evaluate = lambda thetas: pool.map(_fit_worker, thetas, chunksize=1)
                except Exception:                          # pragma: no cover
                    pool = None
            evaluate = evaluate or (lambda thetas: [self._fit_log_post(t) for t in thetas])
            # start every walker where the model runs: a draw from the prior, or
            # near the `start` guess
            start = []
            for attempt in range(60):
                thetas = [[self._draw_start(p, rng) for p in priors]
                          for _ in range(walkers - len(start))]
                start += [t for t, lp in zip(thetas, evaluate(thetas)) if math.isfinite(lp)]
                if len(start) >= walkers:
                    break
            else:
                msg = self._fit_last_error
                if msg is None and pool is not None:
                    # the failures happened in the worker processes: rerun one here
                    self._fit_log_post(thetas[0])
                    msg = self._fit_last_error
                what = ("no starting point inside the priors gave a model that ran"
                        if not start else "only %d of %d walkers found a starting point "
                        "inside the priors where the model ran" % (len(start), walkers))
                self.fail(what + (": " + msg if msg else
                                  " (the likelihood was zero everywhere tried)"),
                          node, hint="check the model block runs on its own with "
                                     "values from the priors")
            try:
                chain, lnp, accepted = mcmc.stretch_sample(
                    None, start, steps, rng, evaluate=evaluate)
            except PhysicsError as exc:
                self.fail(exc.message, node, cls=PhysicsError)
        finally:
            if pool is not None:
                pool.terminate()
                _FIT_JOB = None
            self.quiet = saved_quiet
            self._fit_job = None
            for n in names:
                if n in saved:
                    self.env[n] = saved[n]
        run_after = chain[burn:]          # the chain after burn-in, for its autocorrelation
        kept = run_after[::thin]          # and the samples kept
        kept_lnp = lnp[burn:][::thin]
        self.posteriors = {}
        rows = []
        for i, p in enumerate(priors):
            values = [self._to_value(p, w[i]) for s in kept for w in s]
            self.posteriors[p["name"].lower()] = [Quantity(v, p["dims"]) for v in values]
            lo, med, hi = mcmc.quantiles(values)
            unit, f = self._fit_unit(p["dims"], med)
            tau = mcmc.autocorrelation_time(run_after, i)
            rows.append((p, lo, med, hi, unit, f, tau))
            self.env[p["name"]] = Quantity(med, p["dims"])
        self.echo("  acceptance %.2f; posterior from %d samples after %d burn-in steps%s"
                  % (accepted, len(kept) * walkers, burn,
                     "" if thin == 1 else ", every %d steps" % thin), force=True)
        self.echo(_table([[p["name"]] + _fit_columns(med / f, (med - lo) / f, (hi - med) / f)
                          + [unit, ("%.0f" % tau) if math.isfinite(tau) else "-"]
                          for p, lo, med, hi, unit, f, tau in rows],
                         ["parameter", "median", "-1 sigma", "+1 sigma", "unit",
                          "autocorr"]), force=True)
        worst = max((r[6] for r in rows), default=0.0)
        if not math.isfinite(worst) or len(run_after) < 10 * worst:
            self.echo("  warning: the chain after burn-in is too short to measure its "
                      "autocorrelation time (%s steps); the error bars are rough - run "
                      "more `steps`" % len(run_after), force=True)
        elif len(run_after) * walkers / worst < 100:
            self.echo("  warning: only about %.0f independent samples; the error bars are "
                      "rough - run more `steps` or `walkers`"
                      % (len(run_after) * walkers / worst), force=True)
        if node.path:
            header = ["step", "walker"] + ["%s[%s]" % (p["name"], unit)
                                           for p, _, _, _, unit, _, _ in rows] + ["log_posterior"]
            out = []
            for s_i, (s, lps) in enumerate(zip(kept, kept_lnp)):
                for w_i, (w, lp_) in enumerate(zip(s, lps)):
                    out.append([burn + s_i * thin + 1, w_i + 1] +
                               ["%.10g" % (self._to_value(p, w[i]) / f)
                                for i, (p, _, _, _, _, f, _) in enumerate(rows)] +
                               ["%.8g" % lp_])
            self.write_csv(node.path, header, out)
        # leave the model as it is at the medians, for plots and reports
        saved_quiet = self.quiet
        self.quiet = True
        try:
            for stmt in node.body:
                if not isinstance(stmt, A.LikelihoodStmt):
                    self.exec_stmt(stmt)
        except IBScriptError:
            pass
        finally:
            self.quiet = saved_quiet

    def do_likelihood(self, node):
        if self.fit_loglike is None:
            self.fail("`likelihood` belongs inside a `fit` block", node,
                      hint="fit m = 0.1 Mjup to 5 Mjup { ... likelihood rv against "
                           "\"rv.csv\" }")
        if node.kind == "value":
            v = self.eval(node.value)
            if not isinstance(v, Quantity) or v.is_vector or not v.dimensionless:
                self.fail("a likelihood term is a plain number (a log-likelihood), "
                          "not %s" % _show_value(v), node)
            self.fit_loglike += v.value
            return
        data = self._fit_data(node)
        traj = self.need_run(node, "`likelihood`")
        if node.kind == "rv":
            from .physics.survey import Resampled
            body = node.subjects[0] if node.subjects else traj.system.primary().name
            times, values, errors = data
            if times[0] < traj.times[0] - 1e-9 or times[-1] > traj.times[-1] + 1e-9:
                self.fail("the radial velocities run from %s to %s yr, beyond the "
                          "simulation (%s to %s yr)" % (_fmt(times[0], 6), _fmt(times[-1], 6),
                                                        _fmt(traj.times[0], 6),
                                                        _fmt(traj.times[-1], 6)), node)
            seen = Resampled(traj, times)
            _, model = obsmod.radial_velocity(seen, body, self.observer.direction)
            res = [d - obsmod.to_m_per_s(m) for d, m in zip(values, model)]
            w = [1.0 / (e * e) for e in errors]
            gamma = sum(wi * r for wi, r in zip(w, res)) / sum(w)   # systemic velocity
            self.fit_loglike += -0.5 * sum(wi * (r - gamma) ** 2 for wi, r in zip(w, res))
            return
        star = node.around or traj.system.primary().name
        chi2 = 0.0
        model = {}
        for planet, mid, err in data:
            if node.subjects and planet.lower() not in {s.lower() for s in node.subjects}:
                continue
            if planet not in model:
                try:
                    model[planet] = [e["mid"] for e in obsmod.find_transits(
                        traj, planet, star, self.observer.direction,
                        self.observer.u1, self.observer.u2) if not e.get("partial")]
                except PhysicsError as exc:
                    self.fail(exc.message, node, cls=PhysicsError)
            mids = model[planet]
            if not mids:
                self.fail("the model has no transits of %s" % planet, node)
            near = min(mids, key=lambda m: abs(m - mid))
            chi2 += ((mid - near) / err) ** 2
        self.fit_loglike += -0.5 * chi2

    def _fit_data(self, node):
        """The data a `likelihood` compares with, read once: radial velocities
        (time, rv, error) or transit times (planet, mid, error), in the
        columns `observe ... noise` writes."""
        cache = self.__dict__.setdefault("_fit_cache", {})
        key = (node.kind, node.path)
        if key in cache:
            return cache[key]
        path = self.path_for(node.path)
        if not os.path.exists(path) and os.path.exists(node.path):
            path = node.path
        try:
            with open(path, newline="", encoding="utf-8") as fh:
                rows = list(csv.reader(fh))
        except OSError as exc:
            self.fail("cannot read %s: %s" % (node.path, exc.strerror or exc), node)
        if len(rows) < 2:
            self.fail("%s has no data rows" % node.path, node)
        head = [h.strip().lower() for h in rows[0]]

        def col(*prefixes):
            for i, h in enumerate(head):
                if any(h.startswith(p) for p in prefixes):
                    return i
            return None

        def unit_of(i, default):
            h = head[i]
            if "[" in h and h.endswith("]"):
                u = rows[0][i].strip()[rows[0][i].strip().index("[") + 1:-1]
                try:
                    return lookup_unit(u)[0]
                except Exception:
                    self.fail("unknown unit %r in the column %r of %s"
                              % (u, rows[0][i], node.path), node)
            return default
        err = col("error", "mid_error", "sigma")
        if err is None:
            self.fail("%s has no error column: a likelihood needs each "
                      "measurement's uncertainty" % node.path, node,
                      hint="`observe ... noise ...` writes one")
        out = []
        try:
            if node.kind == "rv":
                t, v = col("time"), col("rv")
                if t is None or v is None:
                    self.fail("%s needs time and rv columns" % node.path, node)
                ft, fe, fv = unit_of(t, 1.0), unit_of(err, None), unit_of(v, None)
                ms = lookup_unit("m/s")[0]
                for r in rows[1:]:
                    if not r:
                        continue
                    out.append((float(r[t]) * ft, float(r[v]) * (fv or ms) / ms,
                                float(r[err]) * (fe or ms) / ms))
                out.sort()
                data = ([o[0] for o in out], [o[1] for o in out], [o[2] for o in out])
                if any(e <= 0 for e in data[2]):
                    self.fail("every error in %s must be positive" % node.path, node)
            else:
                pl, m = col("planet"), col("mid", "observed")
                if pl is None or m is None:
                    self.fail("%s needs planet and mid (or observed) columns"
                              % node.path, node)
                fm = unit_of(m, 1.0)
                fe = unit_of(err, lookup_unit("min")[0])
                for r in rows[1:]:
                    if not r:
                        continue
                    out.append((r[pl], float(r[m]) * fm, float(r[err]) * fe))
                if any(o[2] <= 0 for o in out):
                    self.fail("every error in %s must be positive" % node.path, node)
                data = out
        except (ValueError, IndexError):
            self.fail("%s has a row that is not numbers where numbers belong"
                      % node.path, node)
        cache[key] = data
        return data

    def clones_function(self, args, node):
        if len(args) != 1 or not isinstance(args[0], str):
            self.fail("clones() takes one body name: clones(Apophis)", node)
        sysdef = self.run.system if self._finished_run() is not None else self.system
        table = getattr(sysdef, "clones", None) or {}
        names = table.get(args[0].lower())
        if names is None:
            self.fail("%s has no clones" % args[0], node,
                      hint="give the body `clones N` and an uncertain value, "
                           "`x +- sigma`")
        if self._finished_run() is not None:
            alive = {n.lower() for n in self.run.names}
            names = [n for n in names if n.lower() in alive]
        return list(names)

    def q_nonneg(self, node_value, dims, what, node=None):
        """`q` for a value that cannot be negative (a mass, an eccentricity):
        a `+- sigma` in it is drawn from the normal distribution cut off at
        zero, so a wide error bar cannot make an impossible body."""
        saved, self.draw_floor = self.draw_floor, 0.0
        try:
            return self.q(node_value, dims, what, node)
        finally:
            self.draw_floor = saved

    def drawing(self):
        """Whether `x +- sigma` is drawn now: inside a `repeat` trial, or while
        a body's clones are made."""
        return bool(self.repeat_depth or self.clone_depth)

    def uncertain_value(self, mean, sigma, node):
        for v, what in ((mean, "value"), (sigma, "uncertainty")):
            if not isinstance(v, Quantity) or v.is_vector:
                self.fail("`x +- sigma` takes two numbers; the %s is %s"
                          % (what, _kind(v)), node)
        if mean.dims != sigma.dims:
            if sigma.dimensionless and sigma.value == 0.0:
                sigma = Quantity(0.0, mean.dims)
            else:
                self.fail("the uncertainty is in different units from the value: "
                          "%s +- %s" % (mean.display(), sigma.display()), node,
                          hint="write both with units, e.g. `2.77 AU +- 0.01 AU`")
        if not sigma.value >= 0.0 or math.isinf(sigma.value):
            self.fail("an uncertainty must be zero or more, not %s" % sigma.display(), node)
        if not self.drawing() or sigma.value == 0.0:
            return mean
        r = self.rng()
        floor = self.draw_floor
        if floor is None or mean.value < floor:
            return Quantity(r.gauss(mean.value, sigma.value), mean.dims)
        for _ in range(1000):
            x = r.gauss(mean.value, sigma.value)
            if x >= floor:
                return Quantity(x, mean.dims)
        return Quantity(max(mean.value, floor), mean.dims)

    def _broadcast(self, op, left, right, node):
        """Lists combine element by element, with each other or with one value."""
        if isinstance(left, list) and isinstance(right, list):
            if len(left) != len(right):
                self.fail("cannot combine lists of different lengths (%d and %d) with %s"
                          % (len(left), len(right), op), node)
            pairs = zip(left, right)
        elif isinstance(left, list):
            pairs = ((x, right) for x in left)
        else:
            pairs = ((left, y) for y in right)
        return [self._broadcast(op, a, b, node) if isinstance(a, list) or isinstance(b, list)
                else self._binary_values(op, a, b, node) for a, b in pairs]

    def _negate(self, v, node):
        if isinstance(v, list):
            return [self._negate(x, node) for x in v]
        if not isinstance(v, Quantity):
            self.fail("cannot negate %s" % _kind(v), node)
        return -v

    def _binary_values(self, op, left, right, node):
        lt, rt = isinstance(left, str), isinstance(right, str)
        if lt or rt:
            if lt and rt and op == "+":
                return left + right
            if op in ("==", "!="):
                same = lt and rt and left == right
                return Quantity(1.0 if same == (op == "==") else 0.0)
            self.fail("cannot use %s between %s and %s"
                      % (op, _kind(left), _kind(right)), node,
                      hint="text can be joined with + and compared with == or !=")
        if not (isinstance(left, Quantity) and isinstance(right, Quantity)):
            self.fail("cannot use %s between %s and %s"
                      % (op, _kind(left), _kind(right)), node)
        if op in ("<", ">", "<=", ">=") and (left.is_vector or right.is_vector):
            self.fail("cannot order vectors with %s" % op, node,
                      hint="compare their lengths instead: mag(v) %s ..." % op)
        if op == "^" and right.is_vector:
            self.fail("a power must be a plain number, not a vector", node)
        try:
            result = self._binary(op, left, right)
        except UnitError as exc:
            self.fail(exc.message, node, cls=UnitError)
        except ZeroDivisionError:
            self.fail("division by zero", node)
        except (OverflowError, ValueError, TypeError) as exc:
            self.fail("%s %s %s is not defined (%s)"
                      % (left.display(), op, right.display(), _reason(exc)), node)
        self.check_finite(result, node, (left, right))
        return result

    def check_finite(self, result, node, inputs):
        """Numbers that overflow, or a nan made from ordinary inputs, are
        errors at the point they appear, not a silent `inf` in the output."""
        if not isinstance(result, Quantity):
            return
        vals = result.value if result.is_vector else (result.value,)
        if all(math.isfinite(v) for v in vals):
            return
        for q in inputs:
            if isinstance(q, Quantity):
                iv = q.value if q.is_vector else (q.value,)
                if not all(math.isfinite(v) for v in iv):
                    return            # already infinite or nan: let it travel
        bad = next(v for v in vals if not math.isfinite(v))
        self.fail("this calculation %s" % ("overflowed to infinity" if bad == bad
                                            else "has no numeric value (nan)"), node)

    @staticmethod
    def _binary(op, left, right):
        if op == "+":
            return left + right
        if op == "-":
            return left - right
        if op == "*":
            return left * right
        if op == "/":
            return left / right
        if op == "^":
            return left ** right
        cmpmap = {"<": lambda a, b: a < b, ">": lambda a, b: b < a,
                  "<=": lambda a, b: not (b < a), ">=": lambda a, b: not (a < b),
                  "==": lambda a, b: a == b, "!=": lambda a, b: not (a == b)}
        return Quantity(1.0 if cmpmap[op](left, right) else 0.0)

    FUNCS1 = {
        "sqrt": math.sqrt, "exp": math.exp, "log": math.log, "ln": math.log,
        "log10": math.log10, "floor": math.floor, "ceil": math.ceil,
        "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh,
    }

    # functions whose arguments are body names, so `max_e(Inner)` works
    # without quotes as long as Inner is a body and not a variable
    BODY_FUNCS = {"max_e", "min_e", "final_e", "max_a", "min_a", "final_a", "max_i",
                  "final_i", "min_separation", "max_separation", "separation",
                  "distance", "speed", "eccentricity", "ecc", "semimajor", "sma",
                  "inclination", "inc", "bound", "unbound", "escaped",
                  "mass", "altitude", "air_density", "sunlit", "longitude", "latitude",
                  "radius", "luminosity", "node", "merger_time", "clones"}

    def _finished_run(self):
        """The run the state functions read: none while a newer system waits
        to be simulated."""
        if getattr(self, "fresh_system", False) and self.system is not None:
            return None
        return self.run

    def _body_names(self):
        traj = self.live or self._finished_run()
        if traj is not None:
            # keyed on the objects themselves (held here, so their ids cannot
            # be reused by a later run's)
            key = (len(traj.names), len(traj.system.bodies))
            owner = getattr(traj, "_traj", traj)       # a live state's run
            cached = getattr(self, "_names_cache", None)
            if cached and cached[0] is owner and cached[1] is traj.system \
                    and cached[2] == key:
                return cached[3]
            names = {n.lower() for n in traj.names} | \
                {b.name.lower() for b in traj.system.bodies}
            self._names_cache = (owner, traj.system, key, names)
            return names
        if self.system is not None:
            return {b.name.lower() for b in self.system.bodies}
        return set()

    def _arg(self, a, bodies):
        if isinstance(a, A.Name) and a.name.lower() in bodies and not (
                (self.scopes and a.name in self.scopes[-1]) or a.name in self.env):
            return a.name
        return self.eval(a)

    def eval_call(self, node):
        try:
            result = self._eval_call(node)
        except ZeroDivisionError:
            self.fail("%s(): division by zero" % node.func, node)
        except (ValueError, OverflowError) as exc:
            self.fail("%s() is not defined for that input (%s)"
                      % (node.func, _reason(exc)), node)
        except (TypeError, AttributeError):
            args = getattr(self, "_call_args", None) or []
            if any(isinstance(a, str) for a in args):
                self.fail("%s() expects a number here, not text" % node.func, node,
                          hint="only the measurement functions take body names")
            self.fail("%s() was given the wrong kind of value" % node.func, node,
                      hint="check the number of arguments and that each is a number, "
                           "a vector or a body name as the function expects")
        if node.func in self.FUNCS1 or node.func in self.MATH_FUNCS:
            self.check_finite(result, node, [])
        return result

    ELEMENTWISE = {"sqrt", "exp", "log", "ln", "log10", "floor", "ceil", "sinh", "cosh",
                   "tanh", "sin", "cos", "tan", "asin", "acos", "atan", "deg", "degrees",
                   "rad", "radians", "abs", "mag", "norm", "length", "round"}

    MATH_FUNCS = {"vec", "vector", "mag", "norm", "length", "abs", "dot", "cross",
                  "sin", "cos", "tan", "asin", "acos", "atan", "atan2", "deg",
                  "degrees", "rad", "radians", "round"}

    def _eval_call(self, node):
        name = node.func
        if name in ("if", "choose", "ifelse"):
            # lazy, so a recursive function can stop
            if len(node.args) != 3:
                self.fail("%s() takes a condition and two values: "
                          "%s(cond, if_true, if_false)" % (name, name), node)
            chosen = node.args[1] if self.truth(self.eval(node.args[0]), node) \
                else node.args[2]
            return self.eval(chosen)
        if name in ("series", "times"):
            if name == "times":
                if node.args:
                    vals, ts = self.series_values(A.Call(func="series", args=[
                        A.Literal(value=Quantity(0.0))] + node.args))
                    return [Quantity(t, TIME) for t in ts]
                base = self.live._traj if isinstance(
                    self.live, (SnapshotView, nbody.LiveState)) else self.run
                if base is None:
                    self.fail("`times()` needs a simulation first", node)
                return [Quantity(t, TIME) for t in base.times]
            return self.series_values(node)[0]
        fn = self.find_function(name, node)
        if fn is not None:
            return self.call_function(name, node, fn)
        if name in self.BODY_FUNCS:
            bodies = self._body_names()
            args = [self._arg(a, bodies) for a in node.args]
        else:
            args = [self.eval(a) for a in node.args]
        self._call_args = args
        if name == "clones" and not self.find_function(name, node):
            return self.clones_function(args, node)
        if name == "posterior" and not self.find_function(name, node):
            if len(args) != 1 or not isinstance(args[0], str):
                self.fail('posterior() takes a parameter name: posterior("m")', node)
            got = self.posteriors.get(args[0].lower())
            if got is None:
                self.fail("no fitted parameter called %r" % args[0], node,
                          hint="posterior() is for the parameters of a `fit` that ran")
            return list(got)
        if name in self.LIST_FUNCS:
            return self.list_function(name, args, node)
        if name in self.RANDOM_FUNCS:
            return self.random_function(name, args, node)
        if name in ("min", "max") and len(args) == 1 and isinstance(args[0], list):
            if not args[0]:
                self.fail("%s() of an empty list" % name, node)
            args = list(args[0])
        if len(args) == 1 and isinstance(args[0], list) and name in self.ELEMENTWISE:
            # sqrt([1, 4, 9]) is [1, 2, 3]
            return [self._eval_call(A.Call(line=node.line, col=node.col, func=name,
                                           args=[_Const(x)])) for x in args[0]]

        def need(k):
            if len(args) != k:
                self.fail("%s() takes %d argument%s" % (name, k, "" if k == 1 else "s"), node)

        if name in ("vec", "vector"):
            need(3)
            return self.make_vector(args, node)
        if name in ("mag", "norm", "length", "abs"):
            need(1)
            return args[0].magnitude()
        if name == "dot":
            need(2)
            return dot(args[0], args[1])
        if name == "cross":
            need(2)
            return cross(args[0], args[1])
        if name in ("sin", "cos", "tan"):
            need(1)
            v = args[0]
            x = v.value if v.dimensionless else v.check(ANGLE, "argument of %s()" % name)
            return Quantity(getattr(math, name)(x))
        if name in ("asin", "acos", "atan"):
            need(1)
            return Quantity(getattr(math, name)(args[0].scalar()), ANGLE)
        if name == "atan2":
            need(2)
            return Quantity(math.atan2(args[0].scalar(), args[1].scalar()), ANGLE)
        if name in ("deg", "degrees"):
            need(1)
            return Quantity(args[0].check(ANGLE, "argument of deg()") / DEG)
        if name in ("rad", "radians"):
            need(1)
            return Quantity(args[0].scalar() * DEG, ANGLE)
        if name in ("min", "max"):
            if not args:
                self.fail("%s() needs at least one argument" % name, node)
            best = args[0]
            for a in args[1:]:
                if (a < best) == (name == "min"):
                    best = a
            return best
        if name == "round":
            need(1)
            return Quantity(round(args[0].value), args[0].dims)
        if name in self.FUNCS1:
            need(1)
            a = args[0]
            if not a.dimensionless and name in ("exp", "log", "ln", "log10"):
                self.fail("%s() needs a plain number, got %s" % (name, a.display()), node,
                          cls=UnitError)
            if name == "sqrt":
                return Quantity(math.sqrt(a.scalar()),
                                tuple(d / 2.0 for d in a.dims))
            return Quantity(self.FUNCS1[name](a.scalar()), a.dims)
        if name in ("drift", "energy_drift"):
            need(0)
            if self.run is None:
                self.fail("`drift()` needs a simulation first", node)
            return Quantity(self.run.energy_drift())
        if name == "survived":
            need(0)
            if self.run is None and self.trial_failed:
                return Quantity(0.0)     # a trial that blew up did not survive
            return Quantity(self.survived())
        if name in ("steps", "evaluations", "wall"):
            need(0)
            if self.run is None:
                self.fail("`%s()` needs a simulation first" % name, node)
            return Quantity({"steps": self.run.steps,
                             "evaluations": self.run.evaluations,
                             "wall": self.run.wall_seconds}[name])
        if name == "megno":
            need(0)
            res = self.obs.get("megno")
            if res is None:
                self.fail("`megno()` needs a `report chaos` statement first", node)
            return Quantity(res["final"])
        if name == "lyapunov_time":
            need(0)
            res = self.obs.get("megno")
            if res is None:
                self.fail("`lyapunov_time()` needs a `report chaos` first", node)
            return Quantity(res["lyapunov_time"], TIME)
        if name in ("max_e", "min_e", "final_e", "max_a", "min_a", "final_a",
                    "max_i", "final_i"):
            need(1)
            who = args[0] if isinstance(args[0], str) else None
            if who is None:
                self.fail("%s() takes a body name in quotes" % name, node)
            key = {"e": "e", "a": "a", "i": "i"}[name[-1]]
            try:
                series = self.metric_series(who, key)
            except (PhysicsError, RuntimeError_) as exc:
                self.fail(str(exc), node)
            value = (max(series) if name.startswith("max") else
                     min(series) if name.startswith("min") else series[-1])
            dims = {"a": LENGTH, "e": DIMLESS, "i": ANGLE}[key]
            return Quantity(value, dims)
        if name in ("min_separation", "max_separation"):
            need(2)
            traj = self.run
            if traj is None:
                self.fail("`%s()` needs a simulation first" % name, node)
            ka, kb = traj.body_index(args[0]), traj.body_index(args[1])
            return Quantity(_extreme_separation(traj, ka, kb, name.startswith("min")),
                            LENGTH)
        if name in self.LIVE_FUNCS:
            return self.live_function(name, args, node)
        if name in ("angular", "angular_size", "subtends"):
            need(1)
            dist = self.need_distance(node, "`%s()`" % name)
            return Quantity(args[0].check(LENGTH, "argument of %s()" % name) / dist, ANGLE)
        if name in ("stopped", "stop_time"):
            need(0)
            if self.run is None:
                self.fail("`%s()` needs a simulation first" % name, node)
            if name == "stopped":
                return Quantity(1.0 if self.run.stopped_at is not None else 0.0)
            return Quantity(self.run.duration, TIME)
        if name in self.PLANET_FUNCS:
            return self.planet_function(name, args, node)
        if name in ("luminosity_of", "ms_luminosity"):
            need(1)
            return Quantity(stellar.ms_luminosity(args[0].check(MASS, "mass")) * LSUN, LUMINOSITY)
        if name in ("lifetime_of", "ms_lifetime"):
            need(1)
            return Quantity(stellar.ms_lifetime(args[0].check(MASS, "mass")), TIME)
        if name == "period_of":
            need(2)
            mu = G * args[0].check(MASS, "mass")
            return Quantity(kepler.orbital_period(mu, args[1].check(LENGTH, "semi-major axis")),
                            TIME)
        self.fail("unknown function %s()" % name, node,
                  hint="maths: sqrt, abs, mag, dot, cross, sin, cos, tan, asin, "
                       "acos, atan, atan2, deg, rad, exp, log, log10, min, max, "
                       "round, vec, period_of, ms_luminosity, ms_lifetime; "
                       "measurements of the last run: drift, survived, megno, "
                       "lyapunov_time, steps, evaluations, wall, max_e, min_e, "
                       "final_e, max_a, min_a, final_a, max_i, final_i, "
                       "min_separation, max_separation, stopped, stop_time; "
                       "the current state: time, separation, distance, speed, "
                       "eccentricity, semimajor, inclination, bound, unbound, "
                       "energy_error, collisions, fragments; if(c, a, b); planets: radius_of, "
                       "gravity_of, density_of, surface_temperature_of, j2_of, k2_of, "
                       "inertia_of, core_radius_of, central_pressure_of, ...")

    def eval_index(self, node):
        base = self.eval(node.base)
        idx = self.eval(node.index)
        if not isinstance(idx, Quantity) or not idx.dimensionless or idx.is_vector \
                or idx.value != int(idx.value):
            self.fail("an index must be a whole number, got %s" % _show_value(idx), node)
        k = int(idx.value)
        if isinstance(base, Quantity) and base.is_vector:
            items = [Quantity(c, base.dims) for c in base.value]
        elif isinstance(base, (list, str)):
            items = base
        else:
            self.fail("only a list, a vector or text can be indexed, not %s" % _kind(base),
                      node)
        if not -len(items) <= k < len(items):
            self.fail("index %d is outside a %s of length %d"
                      % (k, "list" if isinstance(base, list) else "value", len(items)), node,
                      hint="indices count from 0; -1 is the last")
        return items[k]

    # -- randomness -----------------------------------------------------
    RANDOM_FUNCS = {"random", "uniform", "normal", "gaussian", "loguniform", "choice",
                    "randint", "shuffle", "lognormal"}

    def do_seed(self, node):
        v = self.eval(node.value)
        if not isinstance(v, Quantity) or v.is_vector or not v.dimensionless \
                or v.value != int(v.value) or v.value < 0:
            self.fail("seed needs a whole number >= 0, e.g. seed 42", node)
        self.seed = int(v.value)
        self.seed_announced = True
        self._rng = None

    def _base_seed(self):
        if self.seed is None:
            import os as _os
            self.seed = int.from_bytes(_os.urandom(4), "big")
        return self.seed

    def _announce_seed(self):
        if not self.seed_announced:
            self.seed_announced = True
            self.echo("random seed %d (add `seed %d` to repeat this run exactly)"
                      % (self.seed, self.seed), force=True)

    def rng(self):
        """The random stream: one for the script, and one per sweep trial worked
        out from (seed, trial), so a sweep gives the same numbers whether it runs
        in one process or many, and whatever order the trials finish in."""
        import random as _random
        if getattr(self, "probing", 0):
            return _random.Random(0)          # trying a fn body: leave the stream alone
        if self._rng is None:
            base = self._base_seed()
            key = "ibscript:%d" % base if self.trial_key is None \
                else "ibscript:%d:trial:%d" % (base, self.trial_key)
            self._rng = _random.Random(key)
        if not self.random_used:
            self.random_used = True
            if self.trial_key is None or not self.quiet:
                self._announce_seed()
        return self._rng

    def random_function(self, name, args, node):
        def num(v, what):
            if not isinstance(v, Quantity) or v.is_vector:
                self.fail("%s() needs numbers for %s, got %s" % (name, what, _describe(v)),
                          node)
            return v

        def pair(lo_name, hi_name, same=True):
            if len(args) not in (2, 3):
                self.fail("%s() takes %s and %s, and optionally how many: "
                          "%s(%s, %s [, n])" % (name, lo_name, hi_name, name, lo_name,
                                                hi_name), node)
            a, b = num(args[0], lo_name), num(args[1], hi_name)
            if same and not a.same_dims(b):
                self.fail("%s() needs %s and %s in the same units, got %s and %s"
                          % (name, lo_name, hi_name, a.display(), b.display()), node,
                          cls=UnitError)
            return a, b

        def many(draw, dims):
            n = None
            if name in ("random",) and args:
                n = args[0]
            elif name not in ("random", "choice", "shuffle") and len(args) == 3:
                n = args[2]
            if n is None:
                return Quantity(draw(), dims)
            n = num(n, "the count")
            if not n.dimensionless or n.value != int(n.value) or n.value < 0:
                self.fail("the count in %s() must be a whole number" % name, node)
            if n.value > MAX_LIST:
                self.fail("a list of %d values is too long; the limit is %d"
                          % (n.value, MAX_LIST), node)
            return [Quantity(draw(), dims) for _ in range(int(n.value))]

        r = self.rng()
        if name == "random":
            if len(args) > 1:
                self.fail("random() takes nothing, or how many: random(10)", node)
            return many(r.random, DIMLESS)
        if name == "uniform":
            a, b = pair("low", "high")
            if b.value < a.value:
                self.fail("uniform(low, high) needs low <= high", node)
            return many(lambda: r.uniform(a.value, b.value), a.dims)
        if name in ("normal", "gaussian"):
            m, s = pair("mean", "sigma")
            if s.value < 0:
                self.fail("%s() needs sigma >= 0, got %s" % (name, s.display()), node)
            return many(lambda: r.gauss(m.value, s.value), m.dims)
        if name == "lognormal":
            m, s = pair("median", "sigma", same=False)
            if m.value <= 0:
                self.fail("lognormal(median, sigma) needs a positive median", node)
            if not s.dimensionless or s.value < 0:
                self.fail("lognormal(median, sigma): sigma is a plain number >= 0 "
                          "(the scatter in ln)", node)
            mu = math.log(m.value)
            return many(lambda: math.exp(r.gauss(mu, s.value)), m.dims)
        if name == "loguniform":
            a, b = pair("low", "high")
            if a.value <= 0 or b.value < a.value:
                self.fail("loguniform(low, high) needs 0 < low <= high", node)
            la, lb = math.log(a.value), math.log(b.value)
            return many(lambda: math.exp(r.uniform(la, lb)), a.dims)
        if name == "randint":
            a, b = pair("low", "high")
            if not a.dimensionless or a.value != int(a.value) or b.value != int(b.value) \
                    or b.value < a.value:
                self.fail("randint(low, high) needs whole numbers with low <= high", node)
            return many(lambda: float(r.randint(int(a.value), int(b.value))), DIMLESS)
        if name in ("choice", "shuffle"):
            if len(args) != 1 or not isinstance(args[0], list):
                self.fail("%s() takes one list: %s([1 AU, 2 AU, 5 AU])" % (name, name), node)
            if name == "shuffle":
                out = list(args[0])
                r.shuffle(out)
                return out
            if not args[0]:
                self.fail("choice() of an empty list", node)
            return args[0][r.randrange(len(args[0]))]
        self.fail("unknown function %s()" % name, node)          # pragma: no cover

    LIST_FUNCS = {"len", "sum", "mean", "median", "std", "sort", "reverse", "any", "all",
                  "linspace", "logspace", "range", "append", "concat", "list"}

    def list_function(self, name, args, node):
        def need_list(k=0):
            if len(args) <= k or not isinstance(args[k], list):
                self.fail("%s() needs a list" % name, node,
                          hint="write one as [1, 2, 3] or build it with linspace(a, b, n)")
            return args[k]

        def count(v, what):
            if not isinstance(v, Quantity) or not v.dimensionless or v.is_vector or \
                    not math.isfinite(v.value) or v.value != int(v.value) or v.value < 0:
                self.fail("%s must be a whole number" % what, node)
            if v.value > MAX_LIST:
                self.fail("%s is %g; a list may hold at most %d values"
                          % (what, v.value, MAX_LIST), node)
            return int(v.value)

        if name == "len":
            if len(args) != 1 or not isinstance(args[0], (list, str)):
                self.fail("len() takes one list or text", node)
            return Quantity(float(len(args[0])))
        if name == "list":
            return list(args)
        if name in ("append", "concat"):
            xs = need_list()
            if name == "append":
                out = xs + list(args[1:])
            else:
                out = list(xs)
                for k in range(1, len(args)):
                    out += need_list(k)
            if len(out) > MAX_LIST:
                self.fail("a list may hold at most %d values" % MAX_LIST, node)
            return out
        if name in ("linspace", "logspace"):
            if len(args) != 3:
                self.fail("%s(start, stop, count)" % name, node)
            a, b, n = args
            n = count(n, "the count")
            if not (isinstance(a, Quantity) and isinstance(b, Quantity)) or not a.same_dims(b):
                self.fail("%s() needs two ends with the same units" % name, node,
                          cls=UnitError)
            if n < 2:
                return [a][:n]
            if name == "linspace":
                return [Quantity(a.value + (b.value - a.value) * k / (n - 1), a.dims)
                        for k in range(n)]
            if a.value <= 0 or b.value <= 0:
                self.fail("logspace() needs two positive ends", node)
            r = (b.value / a.value) ** (1.0 / (n - 1))
            return [Quantity(a.value * r ** k, a.dims) for k in range(n)]
        if name == "range":
            if not 1 <= len(args) <= 3:
                self.fail("range(n), range(start, stop) or range(start, stop, step)", node)
            if len(args) == 1:
                return [Quantity(float(k)) for k in range(count(args[0], "range()'s count"))]
            a, b = args[0], args[1]
            step = args[2] if len(args) == 3 else Quantity(1.0, a.dims if isinstance(
                a, Quantity) else DIMLESS)
            if not all(isinstance(q, Quantity) and q.same_dims(a) for q in (b, step)):
                self.fail("range() needs start, stop and step in the same units", node,
                          cls=UnitError)
            if step.value == 0:
                self.fail("range() step cannot be zero", node)
            out, v = [], a.value
            while (v < b.value - 1e-12 * abs(step.value)) if step.value > 0 \
                    else (v > b.value + 1e-12 * abs(step.value)):
                out.append(Quantity(v, a.dims))
                v += step.value
                if len(out) > MAX_LIST:
                    self.fail("range() would make more than %d values" % MAX_LIST, node)
            return out
        xs = need_list()
        if len(args) != 1:
            self.fail("%s() takes one list" % name, node)
        if name in ("any", "all"):
            return Quantity(1.0 if (any if name == "any" else all)(
                self.truth(x, node) for x in xs) else 0.0)
        if name == "reverse":
            return list(reversed(xs))
        nums = [x for x in xs if isinstance(x, Quantity) and not x.is_vector]
        if name == "sort":
            if len(nums) != len(xs) and not all(isinstance(x, str) for x in xs):
                self.fail("sort() needs a list of numbers or of text", node)
            try:
                return sorted(xs, key=lambda q: q if isinstance(q, str) else _SortKey(q))
            except UnitError as exc:
                self.fail("sort() needs values with the same units: " + exc.message, node,
                          cls=UnitError)
        if len(nums) != len(xs):
            self.fail("%s() needs a list of numbers" % name, node)
        if name == "sum":
            total = Quantity(0.0, nums[0].dims) if nums else Quantity(0.0)
            for q in nums:
                total = self._binary_values("+", total, q, node)
            return total
        if not nums:
            self.fail("%s() of an empty list" % name, node)
        dims = nums[0].dims
        if any(not q.same_dims(nums[0]) for q in nums):
            self.fail("%s() needs values with the same units" % name, node, cls=UnitError)
        vals = [q.value for q in nums]
        if name == "mean":
            return Quantity(sum(vals) / len(vals), dims)
        if name == "median":
            s = sorted(vals)
            m = len(s) // 2
            return Quantity(s[m] if len(s) % 2 else (s[m - 1] + s[m]) / 2, dims)
        if name == "std":
            mu = sum(vals) / len(vals)
            return Quantity(math.sqrt(sum((v - mu) ** 2 for v in vals) / len(vals)), dims)
        self.fail("unknown list function %s()" % name, node)

    # -- user functions ------------------------------------------------
    def do_function(self, node):
        builtin = node.name in self.BODY_FUNCS or node.name in self.LIVE_FUNCS \
            or node.name in self.FUNCS1 or node.name in self.PLANET_FUNCS
        if builtin and not self.loop_depth:
            self.echo("note: fn %s() replaces the built-in function of that name"
                      % node.name)
        self.functions[node.name] = node
        self._probe_function(node)

    def _probe_function(self, fn):
        """With every parameter typed by its dimensions, try the body once on
        stand-in values so a unit mistake shows at the definition, not at the
        first call deep inside a sweep. Only unit errors count: anything else
        (a domain error at the stand-in value, a run not done yet) waits for a
        real call."""
        if not fn.params or not all(t is not None and t.kind == "dims" for t in fn.types):
            return
        args = [Quantity(1.0, t.dims) for t in fn.types]
        saved_live, saved_depth = self.live, self.call_depth
        self.scopes.append(dict(zip(fn.params, args)))
        self.probing = getattr(self, "probing", 0) + 1
        self.probe_calls = 0
        try:
            result = self.eval(fn.body)
        except UnitError as exc:
            if exc.line is None:
                exc.line, exc.col = fn.line, fn.col
            exc.message = "in fn %s(): %s" % (fn.name, exc.message)
            raise
        except (IBScriptError, ArithmeticError, ValueError, TypeError, RecursionError,
                _ProbeTooLong):
            return
        finally:
            self.probing -= 1
            self.scopes.pop()
            self.live, self.call_depth = saved_live, saved_depth
        if fn.returns is not None:
            self._check_type(fn.returns, result, "%s() should return" % fn.name, fn)

    def _check_type(self, spec, value, what, node):
        """Raise unless VALUE is the kind SPEC asks for."""
        if spec is None or spec.kind == "any":
            return
        if spec.kind == "list":
            if not isinstance(value, list):
                self.fail("%s a list, got %s" % (what, _describe(value)), node)
            return
        if spec.kind in ("text", "body"):
            if not isinstance(value, str):
                self.fail("%s %s, got %s" % (what, "text" if spec.kind == "text"
                                              else "a body name", _describe(value)), node)
            names = self._body_names() if spec.kind == "body" else None
            if names and value.lower() not in names:
                self.fail("%s a body name, got %r, which is not a body here"
                          % (what, value), node)
            return
        items = value if isinstance(value, list) else [value]
        for v in items:
            if not isinstance(v, Quantity):
                self.fail("%s %s %s, got %s" % (what, _a(spec.label), spec.label,
                                                _describe(v)), node)
            if tuple(float(d) for d in v.dims) != \
                    tuple(float(d) for d in spec.dims):
                want = spec.label if spec.label in self.UNIT_WORDS \
                    else "%s (like %s)" % (dims_label(spec.dims), spec.label)
                raise UnitError("%s %s %s, got %s" % (what, _a(want), want, _describe(v)),
                                line=node.line, col=node.col)

    def _name_defined(self, name):
        ns = self.current_ns
        if ns is not None and (name in ns.env or name.lower() in ns.env):
            return True
        return (self.scopes and name in self.scopes[-1]) or name in self.env \
            or name.lower() in self.env or name.lower() in self.CONSTANTS

    UNIT_WORDS = {"length", "distance", "mass", "time", "duration", "angle", "temperature",
                  "velocity", "speed", "acceleration", "luminosity", "power", "pressure",
                  "density", "flux", "irradiance", "energy", "momentum", "frequency",
                  "number", "dimensionless", "ratio", "count"}

    def find_function(self, name, node=None):
        """A user function: `lib.f` from a named include; a bare name from the
        namespace of the function now running, then the script's own."""
        if "." in name:
            prefix, _, rest = name.partition(".")
            ns = self.namespaces.get(prefix)
            if ns is None:
                self.fail("no library named %r: include one with "
                          "`include \"file.ibs\" as %s`" % (prefix, prefix), node)
            if rest not in ns.functions:
                self.fail("%s has no function %s()" % (ns.name, rest), node,
                          hint=ns.contents())
            return ns.functions[rest]
        if self.current_ns is not None and name in self.current_ns.functions:
            return self.current_ns.functions[name]
        return self.functions.get(name)

    def call_function(self, name, node, fn=None):
        fn = fn or self.functions[name]
        if len(node.args) != len(fn.params):
            self.fail("%s() takes %d argument%s, got %d"
                      % (name, len(fn.params), "" if len(fn.params) == 1 else "s",
                         len(node.args)), node)
        if self.call_depth >= 100:
            self.fail("%s() called itself more than 100 deep - is a base case "
                      "missing?" % name, node,
                      hint="stop the recursion with if(cond, value, recursive call)")
        if getattr(self, "probing", 0):
            self.probe_calls += 1
            if self.probe_calls > 1000:
                raise _ProbeTooLong()
        args = []
        for a, spec in zip(node.args, fn.types or [None] * len(node.args)):
            if spec is not None and spec.kind == "body" and type(a) is A.Name \
                    and not self._name_defined(a.name) \
                    and a.name.lower() in self._body_names():
                args.append(a.name)
            else:
                args.append(self.eval(a))
        for pname, spec, value, a in zip(fn.params, fn.types, args, node.args):
            if spec is not None:
                self._check_type(spec, value, "%s() expects %s to be" % (name, pname), a)
        self.scopes.append(dict(zip(fn.params, args)))
        self.call_depth += 1
        saved_ns = self.current_ns
        self.current_ns = getattr(fn, "ns", None)
        try:
            if fn.returns is not None:
                result = self.eval(fn.body)
                self._check_type(fn.returns, result, "%s() should return" % name, node)
                return result
            return self.eval(fn.body)
        except IBScriptError as exc:
            if exc.line is None:
                exc.line, exc.col = node.line, node.col
            raise
        finally:
            self.current_ns = saved_ns
            self.call_depth -= 1
            self.scopes.pop()

    # -- the current state: what a stop condition can ask about ----------
    LIVE_FUNCS = {"time", "separation", "distance", "speed", "eccentricity", "ecc",
                  "semimajor", "sma", "inclination", "inc", "bound", "unbound",
                  "escaped", "energy_error", "collisions", "mass", "altitude",
                  "air_density", "sunlit", "longitude", "latitude", "date", "jd",
                  "fragments", "radius", "luminosity", "node", "merger_time"}

    def live_function(self, name, args, node):
        """Read the latest snapshot: the one a running `until` is checking, or
        the end of the last run."""
        traj = self.live or self._finished_run()
        if traj is None and self.system is not None and name not in (
                "energy_error", "collisions", "fragments"):
            traj = _DeclaredState(self.system)
        if traj is None:
            self.fail("`%s()` needs a simulation first" % name, node,
                      hint="use it after `simulate`, or inside its `until` condition")
        nargs = {"time": (0, 0), "energy_error": (0, 0), "collisions": (0, 0),
                 "fragments": (0, 0),
                 "date": (0, 0), "jd": (0, 0), "longitude": (1, 2), "latitude": (1, 2),
                 "separation": (2, 2), "distance": (1, 2), "speed": (1, 2),
                 "altitude": (1, 2), "eccentricity": (1, 2), "ecc": (1, 2),
                 "semimajor": (1, 2), "sma": (1, 2), "inclination": (1, 2),
                 "inc": (1, 2), "bound": (1, 2), "unbound": (1, 2),
                 "escaped": (1, 2), "node": (1, 2),
                 "merger_time": (1, 2)}.get(name, (1, 1))
        if not nargs[0] <= len(args) <= nargs[1]:
            self.fail("%s() takes %s" % (name, {
                (0, 0): "no arguments", (1, 1): "one body name",
                (2, 2): "two body names", (1, 2): "one or two body names"}[nargs]), node)
        for a in args:
            if not isinstance(a, str):
                self.fail("%s() takes body names, e.g. %s(\"Earth\")" % (name, name), node)
        if name == "time":
            return Quantity(traj.times[-1], TIME)
        if name in ("date", "jd"):
            jd = getattr(traj.system, "epoch_jd", 2451545.0) + traj.times[-1] * 365.25
            if name == "jd":
                return Quantity(jd)
            return timescales.format_utc(jd)
        if name == "collisions":
            return Quantity(float(len(traj.collisions)))
        if name == "fragments":
            return Quantity(float(len(getattr(traj, "born", ()))))
        if name == "energy_error":
            e0 = traj.energy[0]
            if traj.collisions:
                k = traj.collisions[-1].get("snapshot") or 0
                e0 = traj.energy[min(k, len(traj.energy) - 1)]
            e1 = traj.current_energy() if hasattr(traj, "current_energy") \
                else traj.energy[-1]
            return Quantity(abs(e1 - e0) / (abs(e0) or 1.0))
        pos, vel = traj.pos[-1], traj.vel[-1]
        if len(pos) != len(traj.names):
            self.fail("the state changed shape after a collision", node)

        def index(who):
            try:
                return traj.body_index(who)
            except PhysicsError as exc:
                self.fail(exc.message, node)

        k = index(args[0])
        if name in ("mass", "altitude", "air_density", "sunlit", "longitude", "latitude",
                    "radius", "luminosity"):
            return self._craft_function(name, traj, k, args, index, node)
        if len(args) == 2:
            refs = [index(args[1])]
        else:
            try:
                refs = self.host(traj, traj.names[k])[1]
            except Exception:
                self.fail("%s() needs a second body to measure from" % name, node)
        ref_mass = sum(traj.masses[h] for h in refs)
        w = [(traj.masses[h] / ref_mass) if len(refs) > 1 else 1.0 for h in refs]
        r = tuple(pos[k][j] - sum(wi * pos[h][j] for wi, h in zip(w, refs)) for j in range(3))
        v = tuple(vel[k][j] - sum(wi * vel[h][j] for wi, h in zip(w, refs)) for j in range(3))
        if name in ("separation", "distance"):
            return Quantity(math.sqrt(sum(c * c for c in r)), LENGTH)
        if name == "speed":
            return Quantity(math.sqrt(sum(c * c for c in v)), VELOCITY)
        mu = G * (traj.masses[k] + ref_mass)
        try:
            el = kepler.state_to_elements(mu, r, v)
        except PhysicsError as exc:
            self.fail(exc.message, node)
        is_bound = el["e"] < 1.0 and 0 < el["a"] < float("inf")
        if name == "bound":
            return Quantity(1.0 if is_bound else 0.0)
        if name in ("unbound", "escaped"):
            return Quantity(0.0 if is_bound else 1.0)
        if name in ("eccentricity", "ecc"):
            return Quantity(el["e"])
        if name in ("semimajor", "sma"):
            return Quantity(el["a"], LENGTH)
        if name == "node":
            return Quantity(el["node"], ANGLE)
        if name == "merger_time":
            from .physics.pn import merger_time
            if not is_bound:
                return Quantity(float("inf"), TIME)
            return Quantity(merger_time(traj.masses[k], ref_mass, el["a"],
                                        el["e"]), TIME)
        return Quantity(el["i"], ANGLE)

    def _craft_function(self, name, traj, k, args, index, node):
        """mass, altitude, air_density and sunlit, for the body at full index k."""
        from .physics import spacecraft as craft
        pos = traj.pos[-1]
        t = traj.times[-1]
        force = getattr(traj, "force", None)
        label = traj.names[k].lower()
        if name == "mass":
            for e in (force.extras if force is not None else ()):
                if isinstance(e, craft.Thrust) and e.label.lower() == label:
                    return Quantity(e.mass(t), MASS)
            return Quantity(traj.masses[k], MASS)
        if name == "radius":
            return Quantity(traj.radii[k] or 0.0, LENGTH)
        bodies = {b.name.lower(): b for b in traj.system.bodies}
        if name == "luminosity":
            b = bodies.get(label)
            return Quantity((getattr(b, "luminosity", None) or 0.0) if b else 0.0,
                            LUMINOSITY)
        gone = getattr(traj, "gone", {})
        live = [j for j in range(len(traj.names)) if j not in gone and j != k]
        if name in ("altitude", "longitude", "latitude"):
            if len(args) == 2:
                ref = index(args[1])
                if not traj.radii[ref]:
                    self.fail("%s has no radius, so there is no %s above it"
                              % (traj.names[ref], name), node)
            else:
                solid = [j for j in live if traj.radii[j]]
                if not solid:
                    self.fail("%s() needs a body with a radius to measure from" % name,
                              node)
                ref = min(solid, key=lambda j: math.dist(pos[k], pos[j]) - traj.radii[j])
            lat, lon, h = self.surface_coordinates(bodies.get(traj.names[ref].lower()),
                                                   traj.radii[ref], pos[k], pos[ref], t,
                                                   name != "altitude", node)
            if name == "altitude":
                return Quantity(h, LENGTH)
            return Quantity(lat if name == "latitude" else lon, ANGLE)
        if name == "air_density":
            airs = []
            for j in live:
                b = bodies.get(traj.names[j].lower())
                if b is not None and getattr(b, "air", None) and traj.radii[j]:
                    airs.append((j, craft.flattened(b.air, b.flattening), traj.radii[j],
                                 getattr(b, "pole", None)))
            return Quantity(craft.air_density(pos, airs, k) * KG_M3, DENSITY)
        # sunlit: the fraction of the brightest body's disc in view
        lum = [(getattr(bodies.get(traj.names[j].lower()), "luminosity", None) or 0.0, j)
               for j in live]
        if not lum:
            return Quantity(1.0)
        best = max(lum)
        src = best[1] if best[0] > 0 else max(live, key=lambda j: traj.masses[j])
        occ = [(j, traj.radii[j]) for j in live if j != src and traj.radii[j]]
        return Quantity(craft.shadow_factor(pos[k], pos[src], traj.radii[src] or 0.0,
                                            occ, pos, (k, src)))

    def surface_coordinates(self, body, radius, p, centre, t, need_frame, node):
        """(latitude, east longitude, height) of point p over `body` at time t.
        Latitude is geodetic over the body's ellipsoid (WGS84 for the Earth);
        longitude is measured from its prime meridian, which turns with it."""
        f = getattr(body, "flattening", 0.0) or 0.0
        d = [p[c] - centre[c] for c in range(3)]
        pole = getattr(body, "pole", None) or (0.0, 0.0, 1.0)
        n = math.sqrt(sum(c * c for c in pole)) or 1.0
        pole = tuple(c / n for c in pole)
        xaxis = getattr(body, "xaxis", None)
        if xaxis is None:
            if need_frame and not getattr(body, "rotation", 0.0):
                self.fail("%s has no prime meridian to measure longitude from: give it "
                          "a `rotation` (a catalogue body has one already)"
                          % (body.name if body else "that body"), node)
            helper = (1.0, 0.0, 0.0) if abs(pole[0]) < 0.9 else (0.0, 1.0, 0.0)
            dt_ = sum(helper[c] * pole[c] for c in range(3))
            xaxis = [helper[c] - dt_ * pole[c] for c in range(3)]
            m = math.sqrt(sum(c * c for c in xaxis))
            xaxis = tuple(c / m for c in xaxis)
        third = (pole[1] * xaxis[2] - pole[2] * xaxis[1],
                 pole[2] * xaxis[0] - pole[0] * xaxis[2],
                 pole[0] * xaxis[1] - pole[1] * xaxis[0])
        rot = getattr(body, "rotation", 0.0) or 0.0
        w = (getattr(body, "phase0", 0.0) or 0.0) + (2 * math.pi * t / rot if rot else 0.0)
        cw, sw = math.cos(w), math.sin(w)
        e1 = tuple(cw * xaxis[c] + sw * third[c] for c in range(3))
        e2 = tuple(-sw * xaxis[c] + cw * third[c] for c in range(3))
        x = sum(d[c] * e1[c] for c in range(3))
        y = sum(d[c] * e2[c] for c in range(3))
        z = sum(d[c] * pole[c] for c in range(3))
        a = radius / (1.0 - f / 3.0) if f else radius     # equatorial, from the mean
        return timescales.geodetic(x, y, z, a, f)

    # -- quantity extraction -------------------------------------------
    def q(self, node_value, dims, what, node=None):
        if isinstance(node_value, (int, float)):
            return float(node_value)          # already in base units (preset data)
        v = self.eval(node_value)
        if not isinstance(v, Quantity):
            self.fail("%s must be a number" % what, node)
        if dims is not None and v.dimensionless and not v.is_vector and v.value == 0.0:
            return 0.0                        # zero is zero in any unit
        try:
            return v.scalar(dims, what) if dims is not None else v.scalar()
        except UnitError as exc:
            self.fail(exc.message, node or node_value, cls=UnitError)

    def qv(self, node_value, dims, what, node=None):
        if isinstance(node_value, (tuple, list)):
            return tuple(float(c) for c in node_value)
        v = self.eval(node_value)
        if dims is not None and v.is_vector and v.dimensionless and \
                all(c == 0.0 for c in v.value):
            return (0.0, 0.0, 0.0)            # zero is zero in any unit
        try:
            return v.vector(dims, what)
        except UnitError as exc:
            self.fail(exc.message, node or node_value, cls=UnitError)

    def angle(self, node_value, what, node=None):
        if isinstance(node_value, (int, float)):
            return float(node_value)          # already radians (preset data)
        v = self.eval(node_value)
        if v.dimensionless:
            return v.value * DEG        # bare numbers in an orbit block mean degrees
        return self.q(node_value, ANGLE, what, node)

    # -- statements ----------------------------------------------------
    def do_let(self, node):
        if node.name in self.overrides and not self.scopes and not self.loop_depth:
            self.overrides_used.add(node.name)
            if not self.including:
                self.echo("%s = %s  (set on the command line)"
                          % (node.name, self.overrides[node.name].display()
                             if isinstance(self.overrides[node.name], Quantity)
                             else self.overrides[node.name]))
            self.env[node.name] = self.overrides[node.name]
            return
        self.env[node.name] = self.eval(node.value)

    def do_assert(self, node):
        cond = node.condition
        if self.truth(self.eval(cond), cond):
            self.asserts_passed += 1
            return
        detail = ""
        if isinstance(cond, A.Binary) and cond.op in ("<", ">", "<=", ">=", "==", "!="):
            left, right = self.eval(cond.left), self.eval(cond.right)
            parts = ["%s is %s" % (_expr_text(side), _show_value(val))
                     for side, val in ((cond.left, left), (cond.right, right))
                     if not isinstance(side, A.Literal)]
            detail = " (%s)" % ", ".join(parts) if parts else ""
        msg = ""
        if node.message is not None:
            m = self.eval(node.message)
            msg = ": " + (m if isinstance(m, str) else _show_value(m))
        self.fail("%s%s%s" % (_expr_text(cond), detail, msg), node, cls=AssertionFailed)

    # -- "{expr in unit:format}" inside strings --------------------------
    def interpolate(self, text, node=None):
        if "{" not in text and "}" not in text:
            return text
        out, i, n = [], 0, len(text)
        while i < n:
            c = text[i]
            if c == "{" and text.startswith("{{", i):
                out.append("{")
                i += 2
                continue
            if c == "}" and text.startswith("}}", i):
                out.append("}")
                i += 2
                continue
            if c == "}":
                self.fail("a '}' in a string needs to be written '}}'", node)
            if c != "{":
                out.append(c)
                i += 1
                continue
            j = text.find("}", i)
            if j < 0:
                self.fail("a '{' in a string starts a value to fill in, and needs a "
                          "closing '}' (write '{{' for a literal brace)", node)
            out.append(self._fill(text[i + 1:j], node))
            i = j + 1
        return "".join(out)

    def _fill(self, inner, node):
        spec = ""
        body = inner
        k = inner.rfind(":")
        if k >= 0:
            body, spec = inner[:k], inner[k + 1:].strip()
        if not body.strip():
            self.fail("empty {} in a string", node)
        part = self._interp_cache.get(body)
        if part is None:
            from .parser import Parser
            try:
                p = Parser(body, self.filename)
                part = p.print_part()
                if p.peek().kind not in ("NEWLINE", "EOF"):
                    raise ParseError("unexpected %r" % p.peek().text)
            except IBScriptError as exc:
                self.fail("cannot read {%s} in a string: %s" % (inner, exc.message), node)
            self._interp_cache[body] = part
        if isinstance(part, A.InUnits):
            v = self.eval(part.expr)
            if not isinstance(v, Quantity) or (tuple(v.dims) != tuple(part.dims) and
                                               not (v.dimensionless and v.value == 0)):
                self.fail("cannot show %s in %s" % (_show_value(v), part.label), node,
                          cls=UnitError)
            factor, sym = part.factor, part.label
        else:
            v = self.eval(part)
            if not isinstance(v, Quantity):
                return _show_value(v) if not spec else self._fmt_spec(v, spec, node)
            if not spec:
                return v.display()
            factor, sym = v.display_unit()
        vals = v.value if v.is_vector else (v.value,)
        nums = [self._fmt_spec(x / factor, spec, node) if spec else _fmt(x / factor)
                for x in vals]
        body_text = "(" + ", ".join(nums) + ")" if v.is_vector else nums[0]
        return (body_text + " " + sym).strip()

    def _fmt_spec(self, x, spec, node):
        if spec and spec[-1] in "dxXob" and isinstance(x, float) and x == int(x):
            x = int(x)               # numbers are floats; `:d` means "as a whole number"
        try:
            return format(x, spec)
        except (ValueError, TypeError):
            self.fail("bad format %r in a string (examples: .3f, .2e, 8.1f, d)" % spec,
                      node)

    def _interpolated(self, node):
        """Statements are reused by sweeps, so fill in a copy, never the original."""
        path = getattr(node, "path", None)
        opts = getattr(node, "options", None)
        needs = isinstance(path, str) and "{" in path
        if isinstance(opts, dict):
            needs = needs or any(isinstance(v, str) and "{" in v for v in opts.values())
        if not needs or isinstance(node, A.IncludeStmt):
            return node
        import copy
        twin = copy.copy(node)
        if isinstance(path, str):
            twin.path = self.interpolate(path, node)
        if isinstance(opts, dict):
            twin.options = {k: self.interpolate(v, node) if isinstance(v, str) else v
                            for k, v in opts.items()}
        return twin

    def do_if(self, node):
        for cond, body in node.branches:
            if self.truth(self.eval(cond), cond):
                for stmt in body:
                    self.exec_stmt(stmt)
                return
        if node.otherwise:
            for stmt in node.otherwise:
                self.exec_stmt(stmt)

    def do_include(self, node):
        base = os.path.dirname(os.path.abspath(self.filename)) if self.filename \
            else os.getcwd()
        path = node.path if os.path.isabs(node.path) else os.path.join(base, node.path)
        path = os.path.normpath(path)
        if not os.path.exists(path) and not path.endswith(".ibs") \
                and os.path.exists(path + ".ibs"):
            path += ".ibs"
        if not os.path.exists(path):
            self.fail("cannot include %r: no such file" % node.path, node,
                      hint="paths are relative to the file that includes them (%s)" % base)
        if path in self.including or (self.filename and
                                      os.path.abspath(self.filename) == path):
            self.fail("%r includes itself (through %s)"
                      % (node.path, " -> ".join(os.path.basename(p)
                                               for p in self.including + [path])), node)
        with open(path, "r", encoding="utf-8") as fh:
            text = fh.read()
        program = parse(text, path)
        saved = self.source, self.filename
        before = None
        if node.alias:
            if node.alias.lower() in self.BODY_FUNCS or node.alias.lower() in self.CONSTANTS:
                self.fail("%r is a built-in name; choose another for the library"
                          % node.alias, node)
            before = (dict(self.env), dict(self.functions), dict(self.templates))
        self.source, self.filename = text, path
        self.including.append(path)
        try:
            for stmt in program.statements:
                self.exec_stmt(stmt)
        finally:
            self.including.pop()
            self.source, self.filename = saved
            if before is not None:
                self._make_namespace(node, path, before)

    def _make_namespace(self, node, path, before):
        """Move everything the library defined into its own namespace and put
        back any of the script's names it overwrote."""
        env0, fns0, tpls0 = before
        ns = Namespace(node.alias, os.path.basename(path))
        for store, old, dest in ((self.env, env0, ns.env),
                                 (self.functions, fns0, ns.functions),
                                 (self.templates, tpls0, ns.templates)):
            for k in list(store):
                if k not in old or store[k] is not old[k]:
                    dest[k] = store.pop(k)
            store.update({k: v for k, v in old.items() if k not in store})
        for item in list(ns.functions.values()) + list(ns.templates.values()):
            item.ns = ns
        self.namespaces[node.alias.lower()] = ns

    def do_print(self, node):
        parts = []
        for p in node.parts:
            if isinstance(p, A.InUnits):
                v = self.eval(p.expr)
                if isinstance(v, list):
                    parts.append("[" + ", ".join(
                        "%s" % _fmt(x.value / p.factor, 6) if isinstance(x, Quantity)
                        and tuple(x.dims) == tuple(p.dims) else self.fail(
                            "cannot show %s in %s" % (_show_value(x), p.label), p,
                            cls=UnitError) for x in v) + "] " + p.label)
                    continue
                if not isinstance(v, Quantity):
                    self.fail("only a quantity can be shown in %s" % p.label, p)
                if tuple(v.dims) != tuple(p.dims) and not (v.dimensionless and v.value == 0):
                    self.fail("cannot show %s in %s: the dimensions differ"
                              % (v.display(), p.label), p, cls=UnitError)
                if v.is_vector:
                    parts.append("(" + ", ".join(_fmt(c / p.factor, 6) for c in v.value)
                                 + ") " + p.label)
                else:
                    parts.append("%s %s" % (_fmt(v.value / p.factor, 6), p.label))
                continue
            v = self.eval(p)
            parts.append(_show_value(v))
        self.echo(" ".join(parts), force=True)

    def _range_values(self, node):
        if node.values:
            out = []
            for expr in node.values:
                v = self.eval(expr)
                out.extend(v if isinstance(v, list) else [v])
            return out
        start = self.eval(node.start)
        stop = self.eval(node.stop)
        if not isinstance(start, Quantity) or not isinstance(stop, Quantity):
            self.fail("a for range needs numbers", node)
        if not start.same_dims(stop):
            self.fail("the ends of the range have different units: %s and %s"
                      % (start.display(), stop.display()), node, cls=UnitError)
        if node.count is not None:
            n = int(self.q(node.count, DIMLESS, "number of steps", node))
            if n < 1:
                self.fail("a sweep needs at least one step", node)
            span = stop.value - start.value
            return [Quantity(start.value + span * k / (n - 1 if n > 1 else 1),
                             start.dims) for k in range(n)]
        step = self.eval(node.step)
        if step.value == 0:
            self.fail("the sweep step cannot be zero", node)
        values, v = [], start.value
        sign = 1.0 if step.value > 0 else -1.0
        guard = 0
        while sign * (v - stop.value) <= 1e-9 * max(abs(stop.value), 1.0):
            values.append(Quantity(v, start.dims))
            v += step.value
            guard += 1
            if guard > 200000:
                self.fail("that sweep would run more than 200000 times", node)
        return values

    @staticmethod
    def _loop_names(node):
        return [node.name] + [m.name for m in node.more]

    def _assign(self, node, value):
        """Bind one trial's value(s): a Quantity, or a tuple for a grid."""
        names = self._loop_names(node)
        vals = value if len(names) > 1 else (value,)
        for nm, v in zip(names, vals):
            self.env[nm] = v

    @staticmethod
    def _show(node, value):
        names = Interpreter._loop_names(node)
        vals = value if len(names) > 1 else (value,)
        return ", ".join("%s = %s" % (nm, v.display() if isinstance(v, Quantity) else v)
                         for nm, v in zip(names, vals))

    def do_for(self, node):
        if node.repeat:
            self.repeat_depth += 1
            try:
                return self._do_for(node)
            finally:
                self.repeat_depth -= 1
        return self._do_for(node)

    def _do_for(self, node):
        if node.repeat:
            n = self.eval(node.stop)
            if not isinstance(n, Quantity) or n.is_vector or not n.dimensionless \
                    or n.value != int(n.value) or n.value < 1:
                self.fail("repeat needs a whole number of trials, at least 1, got %s"
                          % _show_value(n), node)
            if n.value > 200000:
                self.fail("repeat %d is more than the limit of 200000 trials"
                          % n.value, node)
        axes = [self._range_values(node)] + [self._range_values(m) for m in node.more]
        for spec, vals in zip([node] + node.more, axes):
            if not vals:
                self.fail("the sweep range of %s is empty" % spec.name, spec)
        if len(axes) == 1:
            values = axes[0]
        else:
            import itertools
            values = list(itertools.product(*axes))
            if len(values) > 200000:
                self.fail("that grid would run %d times; the limit is 200000"
                          % len(values), node)
        names = self._loop_names(node)
        if len(set(n.lower() for n in names)) != len(names):
            self.fail("a grid sweep uses the same variable twice", node)
        workers = 1
        if node.parallel is not None:
            workers = int(self.q(node.parallel, DIMLESS, "worker count", node))
        saved = {n: self.env[n] for n in names if n in self.env}
        had = None
        if not self.loop_depth:
            if node.repeat:
                self.echo("repeat: %d trials" % len(values), force=True)
            elif len(axes) == 1:
                def shown(v):
                    return v.display() if isinstance(v, Quantity) else repr(v)
                self.echo("sweep %s: %d runs from %s to %s"
                          % (node.name, len(values), shown(values[0]),
                             shown(values[-1])), force=True)
            else:
                self.echo("sweep %s: a %s grid, %d runs"
                          % (" x ".join(names), " x ".join(str(len(a)) for a in axes),
                             len(values)), force=True)
        if workers > 1 and not self.loop_depth:
            try:
                return self._sweep_parallel(node, values, workers, saved, had)
            except NotImplementedError as exc:
                self.echo("  %s; running in one process" % exc, force=True)
        self.loop_depth += 1
        failures = 0
        top = self.loop_depth == 1
        saved_rng = self._rng
        try:
            for k, value in enumerate(values):
                self._assign(node, value)
                self._metric_cache = {}
                if top:
                    self.trial_key, self._rng = k, None
                try:
                    for stmt in node.body:
                        self.exec_stmt(stmt)
                except IBScriptError as exc:
                    failures += 1
                    if failures <= 3:
                        self.echo("  %s failed: %s" % (self._show(node, value), exc.message),
                                  force=True)
                    # A run that blew up is still a data point: record it as
                    # "did not survive" rather than leaving a hole in the map.
                    # Drop the trajectory first so no measurement can leak in
                    # from the previous iteration.
                    self.run = None
                    self._metric_cache = {}
                    self._collect_failure(node.body)
        finally:
            self.loop_depth -= 1
            self._restore(names, saved)
            if top:
                self.trial_key, self._rng = None, saved_rng
        if self.loop_depth:
            return                       # an inner loop of a nested sweep
        done = len(values) - failures
        self.echo("  %d of %d runs completed%s"
                  % (done, len(values),
                     "" if not failures else " (%d failed)" % failures), force=True)
        for path in list(self.collectors):
            fh = self.collectors.pop(path)
            fh.close()
            self.echo("  wrote %s" % os.path.basename(path), force=True)

    def _sweep_parallel(self, node, values, workers, saved, had):
        """Run the trials in separate processes. Sweeps are independent, so
        this is close to linear in the number of cores."""
        import multiprocessing
        if not hasattr(os, "fork"):
            raise NotImplementedError("parallel sweeps need fork, which this "
                                      "platform does not have")
        global _SWEEP_JOB
        self._base_seed()            # chosen once, here, so every worker agrees
        _SWEEP_JOB = (self, node)
        workers = max(1, min(workers, len(values), (os.cpu_count() or 1) * 2))
        self.echo("  running %d trials across %d processes" % (len(values), workers),
                  force=True)
        ctx = multiprocessing.get_context("fork")
        try:
            with ctx.Pool(workers) as pool:
                results = pool.map(_sweep_worker, list(enumerate(values)), chunksize=1)
        except Exception as exc:                       # pragma: no cover
            raise NotImplementedError("could not start worker processes (%s)" % exc)
        finally:
            _SWEEP_JOB = None
        self._restore(self._loop_names(node), saved)
        failures = 0
        if any(r[4] for r in results):
            self.random_used = True
            self._announce_seed()
        for _index, rows, lines, error, _used in results:
            if error:
                failures += 1
                if failures <= 3:
                    self.echo("  a trial failed: " + error, force=True)
            for line in lines:
                self.echo(line, force=True)
            for path, labels, values_ in rows:
                self._write_row(_FakeNode(path), labels, values_)
        done = len(values) - failures
        self.echo("  %d of %d runs completed%s"
                  % (done, len(values),
                     "" if not failures else " (%d failed)" % failures), force=True)
        for path in list(self.collectors):
            fh = self.collectors.pop(path)
            fh.close()
            self.echo("  wrote %s" % os.path.basename(path), force=True)

    def _restore(self, names, saved):
        for nm in names:
            if nm in saved:
                self.env[nm] = saved[nm]
            else:
                self.env.pop(nm, None)

    def _collect_failure(self, body):
        """Write the rows a failed trial would have written. `survived()` is 0;
        a condition that needs the lost run counts as false."""
        self.trial_failed = True
        try:
            self._failure_rows(body)
        finally:
            self.trial_failed = False

    def _failure_rows(self, body):
        for stmt in body:
            if isinstance(stmt, A.IfStmt):
                chosen = stmt.otherwise
                for cond, branch in stmt.branches:
                    try:
                        hit = self.truth(self.eval(cond), cond)
                    except IBScriptError:
                        hit = False
                    if hit:
                        chosen = branch
                        break
                if chosen:
                    self._failure_rows(chosen)
                continue
            if not isinstance(stmt, A.CollectStmt):
                continue
            labels, values = [], []
            for label, expr in stmt.columns:
                labels.append(label or _expr_label(expr))
                try:
                    v = self.eval(expr)
                    values.append("%.10g" % v.value if isinstance(v, Quantity)
                                  and not v.is_vector else str(v))
                except IBScriptError:
                    fn = getattr(expr, "func", "")
                    values.append("0" if fn == "survived" else "nan")
            self._write_row(stmt, labels, values)

    def _write_row(self, node, labels, values):
        self.last_collect = node.path
        if self.collect_buffer is not None:
            self.collect_buffer.append((node.path, labels, values))
            return
        path = self.path_for(node.path)
        fh = self.collectors.get(path)
        if fh is None:
            _ensure_dir(path)
            fh = open(path, "w", newline="", encoding="utf-8")
            self.collectors[path] = fh
            csv.writer(fh).writerow(labels)
            if path not in self.outputs:
                self.outputs.append(path)
        csv.writer(fh).writerow(values)
        fh.flush()

    def do_collect(self, node):
        labels, values = [], []
        for label, expr in node.columns:
            v = self.eval(expr)
            labels.append(label or _expr_label(expr))
            values.append(_csv_cell(v))
        self._write_row(node, labels, values)

    # -- metrics, for sweeps -------------------------------------------
    def metric_series(self, name, key):
        traj = self.run
        if traj is None:
            raise RuntimeError_("that measurement needs a simulation first")
        cache_key = (name.lower(), key)
        if cache_key not in self._metric_cache:
            self._metric_cache[cache_key] = self.element_series(traj, name, key)[0]
        return self._metric_cache[cache_key]

    def survived(self):
        """No mergers, and every orbit stayed bound and near where it started."""
        traj = self.run
        if traj is None:
            raise RuntimeError_("`survived()` needs a simulation first")
        if traj.collisions:
            return 0.0
        if len(traj.names) != len(traj.system.bodies):
            return 0.0
        primary = traj.system.primary()
        for name in traj.names:
            if name == primary.name:
                continue
            try:
                a = self.metric_series(name, "a")
                e = self.metric_series(name, "e")
            except PhysicsError:
                return 0.0
            a0 = a[0]
            if a0 <= 0:
                return 0.0
            for value, ecc in zip(a, e):
                if value <= 0 or ecc >= 1.0 or not (a0 / 3.0 < value < a0 * 3.0):
                    return 0.0
        return 1.0

    # -- systems -------------------------------------------------------
    def do_template(self, node):
        self.templates[node.name.lower()] = node

    def instantiate(self, node):
        """`system Pair(1 AU, 0.1) { extra bodies }`: build the template's
        system with its parameters set, plus whatever the block adds. A body
        in the block with the same name as one in the template replaces it."""
        tname = node.template.lower()
        if "." in tname:
            prefix, _, rest = tname.partition(".")
            ns = self.namespaces.get(prefix)
            if ns is None:
                self.fail("no library named %r" % prefix, node)
            tpl = ns.templates.get(rest)
            if tpl is None:
                self.fail("%s has no system template %r" % (ns.name, rest), node,
                          hint=ns.contents())
        elif self.current_ns is not None and tname in self.current_ns.templates:
            tpl = self.current_ns.templates[tname]
        else:
            tpl = self.templates.get(tname)
        if tpl is None:
            known = ", ".join(sorted(t.name for t in self.templates.values()))
            self.fail("unknown system template %r" % node.template, node,
                      hint=("templates defined so far: " + known) if known else
                      "define one first: system template %s(a, e) { ... }"
                      % node.template)
        if len(node.args) != len(tpl.params):
            self.fail("template %s takes %d argument%s, got %d"
                      % (tpl.name, len(tpl.params), "" if len(tpl.params) == 1 else "s",
                         len(node.args)), node)
        args = [self.eval(a) for a in node.args]
        for pname, spec, value, a in zip(tpl.params, tpl.types, args, node.args):
            if spec is not None:
                self._check_type(spec, value, "template %s expects %s to be"
                                 % (tpl.name, pname), a)
        base = tpl.decl
        extra = {b.name.lower(): b for b in node.bodies}
        bodies = [extra.pop(b.name.lower(), b) for b in base.bodies]
        bodies += [b for b in node.bodies if b.name.lower() in extra]
        units = dict(base.units)
        units.update(node.units)
        merged = A.SystemDecl(line=node.line, col=node.col, name=tpl.name, units=units,
                              bodies=bodies, options=list(base.options) + list(node.options))
        self.scopes.append(dict(zip(tpl.params, args)))
        saved_ns = self.current_ns
        self.current_ns = getattr(tpl, "ns", None)
        try:
            return self.do_system(merged)
        except IBScriptError as exc:
            if exc.hint is None and exc.line != node.line:
                exc.hint = "while building %s(...) for line %d" % (tpl.name, node.line)
            raise
        finally:
            self.current_ns = saved_ns
            self.scopes.pop()

    def do_system(self, node):
        if node.template:
            return self.instantiate(node)
        sysdef = SystemDef(node.name)
        for k, v in node.units.items():
            sysdef.units[k] = v
        for opt in node.options:
            if opt.key == "from_population":
                self.expand_population(sysdef, opt)
            elif opt.key == "from_archive":
                self.expand_archive(sysdef, opt)
            elif opt.key in ("frame", "center"):
                sysdef.frame = opt.extra.get("name", "barycentre")
                sysdef.frame_explicit = True
            elif opt.key == "relativity":
                sysdef.relativity = True
            elif opt.key == "gravitational_waves":
                sysdef.gravitational_waves = True
            elif opt.key == "frame_dragging":
                sysdef.frame_dragging = True
            elif opt.key == "potential":
                sysdef.potentials.append(self.build_potential(opt))
            elif opt.key == "gas_disc":
                if sysdef.gas_disc is not None:
                    self.fail("a system has one gas disc", opt)
                sysdef.gas_disc = self.build_gas_disc(opt)
            elif opt.key == "galactic_tide":
                if sysdef.galactic_tide is not None:
                    self.fail("the galactic tide is given twice", opt)
                sysdef.galactic_tide = self.build_tide(opt)
            elif opt.key == "passing_stars":
                if sysdef.passing_stars is not None:
                    self.fail("`passing_stars` is given twice", opt)
                sysdef.passing_stars = self.build_passing(opt)
            elif opt.key == "flyby":
                sysdef.flybys.append(self.build_flyby(opt))
            elif opt.key == "epoch":
                if sysdef.epoch_explicit:
                    self.fail("the system's date is given twice", opt)
                sysdef.epoch_jd = self.date_value(opt.extra["date"], opt)
                sysdef.epoch_explicit = True
                sysdef.epoch_label = timescales.format_utc(sysdef.epoch_jd)
            elif opt.key == "ephemeris":
                src = opt.extra.get("source")
                if src not in ("horizons", "jpl"):
                    self.fail("unknown ephemeris source %r" % src, opt,
                              hint="the only source is `horizons` (JPL Horizons)")
                epoch = opt.extra.get("epoch", "now")
                if epoch in ("now", "today"):
                    import datetime
                    epoch = datetime.date.today().isoformat()
                sysdef.ephemeris = ("horizons", epoch)
            else:
                self.fail("unknown system setting %r" % opt.key, opt,
                          hint="system settings are: units { }, frame, relativity, "
                               "gravitational_waves, frame_dragging, "
                               "potential NAME { }, tides via a body's k2, "
                               "ephemeris horizons at \"YYYY-MM-DD\", "
                               "epoch \"YYYY-MM-DD hh:mm UTC\", gas_disc { }, "
                               "galactic_tide, passing_stars { }, flyby { }, "
                               "from population NAME, from archive \"HOST\"")
        if sysdef.ephemeris and sysdef.epoch_explicit:
            self.fail("give the date once: `ephemeris horizons at DATE` sets the epoch "
                      "itself", node)
        if not sysdef.epoch_explicit and not sysdef.ephemeris:
            # a satellite's element set dates the whole system
            for decl in node.bodies:
                tle_prop = next((p for p in decl.props if p.key == "tle"), None)
                if tle_prop is not None:
                    tle = self.load_tle(tle_prop, decl.name)
                    sysdef.epoch_jd = timescales.to_tdb(tle.epoch_jd, "UTC")
                    sysdef.epoch_explicit = True
                    sysdef.epoch_label = timescales.format_utc(sysdef.epoch_jd, 3)
                    break
        for decl in node.bodies:
            body = self.build_body(decl, sysdef)
            sysdef.bodies.append(body)
            prop = next((p for p in decl.props if p.key in ("clones", "clone")), None)
            if prop is not None:
                sysdef.bodies.extend(self.make_clones(decl, sysdef, body, prop))
        for parent, names in (getattr(sysdef, "clones", None) or {}).items():
            cloned = {n.lower() for n in names}
            for decl in node.bodies:
                if decl.name.lower() in cloned:
                    self.fail("a clone of %s is called %s, which is taken by another "
                              "body" % (parent, decl.name), decl,
                              hint="clones are named NAME_1, NAME_2, ...: rename the body")
        if sysdef.epoch_explicit:
            self.orient_at_epoch(sysdef)
        if not sysdef.bodies:
            self.fail("system %r has no bodies" % sysdef.name, node)
        for i, b in enumerate(sysdef.bodies):
            if b.color is None:
                b.color = PALETTE[i % len(PALETTE)]
        if sysdef.potentials and not sysdef.frame_explicit:
            # an external potential fixes the origin, so do not slide the
            # system to its own centre of mass
            sysdef.frame = "origin"
        if sysdef.ephemeris:
            self.apply_ephemeris(sysdef, node)
        if any(b.fixed for b in sysdef.bodies):
            sysdef.frame = "origin"
            for b in sysdef.bodies:
                if b.fixed:
                    b.velocity = (0.0, 0.0, 0.0)
        if sysdef.frame in ("barycentre", "barycenter", "com", "default"):
            self.recentre(sysdef)
        self.systems[sysdef.name.lower()] = sysdef
        self.system = sysdef
        # until it is simulated, the state functions read this system as
        # declared rather than the end of an earlier run of another
        self.fresh_system = True
        return sysdef

    def date_value(self, text, node):
        """TDB Julian date of a written date, or of `now`."""
        if text in ("now", "today"):
            import time
            jd = 2440587.5 + time.time() / 86400.0
            if text == "today":
                jd = math.floor(jd - 0.5) + 0.5
            return timescales.to_tdb(jd, "UTC")
        try:
            return timescales.parse(text)
        except timescales.DateError as exc:
            self.fail(str(exc), node)

    def orient_at_epoch(self, sysdef):
        """Turn every catalogue body to its orientation at the epoch: the Earth
        precisely (true pole of date, Greenwich sidereal time), the rest by
        their IAU rotation rates from J2000."""
        days = sysdef.epoch_jd - 2451545.0
        for b in sysdef.bodies:
            if not (b.xaxis and b.rotation):
                continue
            if b.preset_name == "earth":
                pole, xaxis, w0 = timescales.earth_orientation(sysdef.epoch_jd)
                b.pole = catalog._equ_to_ecl(pole)
                b.xaxis = catalog._equ_to_ecl(xaxis)
                b.phase0 = w0
                b.rotation = 2 * math.pi / timescales.EARTH_RATE / 365.25
            else:
                b.phase0 = (b.phase0 + 2 * math.pi * (days / 365.25) / b.rotation) \
                    % (2 * math.pi)

    def load_tle(self, prop, body_name):
        """The element set a `tle` property names, parsed and checked."""
        from .physics import sgp4
        cache = self.__dict__.setdefault("_tle_cache", {})
        if id(prop) in cache:
            return cache[id(prop)]
        try:
            if "lines" in prop.extra:
                tle = sgp4.parse(*prop.extra["lines"], name=body_name)
            else:
                base = os.path.dirname(os.path.abspath(self.filename)) if self.filename \
                    else os.getcwd()
                path = prop.extra["file"]
                path = path if os.path.isabs(path) else os.path.join(base, path)
                try:
                    with open(path, encoding="utf-8", errors="replace") as fh:
                        sets = sgp4.read_file(fh.read())
                except OSError as exc:
                    self.fail("cannot read the TLE file %r: %s"
                              % (prop.extra["file"], exc.strerror or exc), prop)
                tle = self._pick_tle(sets, prop.extra.get("entry"), body_name, prop)
        except sgp4.SGP4Error as exc:
            self.fail("%s: %s" % (body_name, exc), prop, cls=PhysicsError)
        cache[id(prop)] = tle
        return tle

    def _pick_tle(self, sets, entry, body_name, prop):
        if not sets:
            self.fail("the TLE file %r holds no element sets" % prop.extra["file"], prop)

        def key(text):
            return "".join(c for c in str(text).lower() if c.isalnum())
        if entry is not None and str(entry).strip().isdigit():
            want = str(int(str(entry).strip()))
            hits = [t for t in sets if t.satnum.strip().lstrip("0") == want.lstrip("0")
                    or t.satnum.strip() == str(entry).strip()]
            what = "catalogue number %s" % entry
        else:
            if entry is None and len(sets) == 1:
                return sets[0]
            want = key(entry if entry is not None else body_name)
            hits = [t for t in sets if key(t.name) == want]
            if not hits:
                hits = [t for t in sets if want and key(t.name).startswith(want)]
            what = "a satellite named %r" % (entry if entry is not None else body_name)
        if not hits:
            names = ", ".join(repr(t.name or t.satnum) for t in sets[:6])
            more = " and %d more" % (len(sets) - 6) if len(sets) > 6 else ""
            self.fail("the TLE file %r has no %s" % (prop.extra["file"], what), prop,
                      hint="it holds %s%s; pick one with `entry \"NAME\"` or "
                           "`entry NUMBER`" % (names, more))
        if len(hits) > 1:
            self.fail("%s matches %d element sets in %r" % (what, len(hits),
                      prop.extra["file"]), prop,
                      hint="name it exactly with `entry \"NAME\"`, or by number")
        return hits[0]

    def place_from_tle(self, body, tle, sysdef, prop, mass_given):
        """Position and velocity of a satellite from its element set, propagated
        by SGP4 to the system's epoch and turned from TEME into ecliptic J2000
        about the Earth."""
        from .physics import sgp4
        earth = next((b for b in sysdef.bodies if b.preset_name == "earth"), None) \
            or sysdef.by_name("Earth")
        if earth is None:
            self.fail("%s has a TLE, which places it around the Earth: declare "
                      "`body Earth { preset earth }` above it" % body.name, prop)
        minutes = (timescales.tdb_to_utc(sysdef.epoch_jd) - tle.epoch_jd) * 1440.0
        try:
            r, v = tle.state(minutes)
        except sgp4.SGP4Error as exc:
            self.fail("%s: %s, %.1f days from the element set's epoch"
                      % (body.name, exc, minutes / 1440.0), prop, cls=PhysicsError)
        m = timescales.teme_to_j2000(sysdef.epoch_jd)
        r = catalog._equ_to_ecl(timescales.apply(m, r))
        v = catalog._equ_to_ecl(timescales.apply(m, v))
        km = 1e3 / AU_M
        body.position = tuple(r[k] * km + earth.position[k] for k in range(3))
        body.velocity = tuple(v[k] * km * YR_S + earth.velocity[k] for k in range(3))
        if not mass_given:
            body.mass = 1000.0 / MSUN_KG
        note = ""
        if not body.area and tle.bstar > 0:
            # B* = rho0 Cd A / (2 m), with rho0 = 0.15696615 kg/m^2 per Earth radius
            cd = body.drag_coefficient or 2.2
            cda_m = 2.0 * tle.bstar / 0.15696615          # m^2/kg
            body.area = cda_m * body.mass * MSUN_KG / cd / AU_M ** 2
            note = "; drag from its B*: Cd A/m = %.3g m^2/kg" % cda_m
        days = minutes / 1440.0
        self.echo("tle: %s (%s), elements of %s%s%s" % (
            body.name, tle.satnum.strip(), timescales.format_utc(
                timescales.to_tdb(tle.epoch_jd, "UTC")),
            "" if abs(days) < 1e-9 else ", propagated %+.2f days by SGP4" % days, note))

    def apply_ephemeris(self, sysdef, node):
        """Replace mean-element state vectors with real ones from JPL Horizons."""
        source, epoch = sysdef.ephemeris
        done, missed, failed = [], [], None
        for b in sysdef.bodies:
            command = b.horizons or _horizons.id_for(b.name)
            if command is None:
                missed.append(b.name)
                continue
            try:
                pos, vel, label, jd, cached = _horizons.fetch(command, epoch)
            except IBScriptError as exc:
                failed = exc
                break
            b.position, b.velocity = pos, vel
            sysdef.epoch_label = label
            if jd:
                sysdef.epoch_jd = jd
            done.append(b.name)
        if failed is not None:
            self.echo("warning: %s" % failed.message)
            self.echo("  falling back to J2000 mean elements for %s"
                      % sysdef.name)
            sysdef.ephemeris = None
            sysdef.epoch_label = None
            return
        sysdef.epoch_explicit = True
        self.orient_at_epoch(sysdef)
        self.echo("ephemeris: JPL Horizons at %s, heliocentric ecliptic J2000 - "
                  "%d bodies (%s)" % (epoch, len(done), ", ".join(done)))
        if missed:
            self.echo("  note: no Horizons id for %s; still using its declared orbit "
                      "(add `horizons \"499\"` to set one)" % ", ".join(missed))

    POTENTIAL_FIELDS = {
        "point": (("mass", MASS),),
        "kepler": (("mass", MASS),),
        "plummer": (("mass", MASS), ("scale", LENGTH)),
        "hernquist": (("mass", MASS), ("scale", LENGTH)),
        "nfw": (("mass", MASS), ("scale", LENGTH)),
        "disc": (("mass", MASS), ("scale", LENGTH), ("height", LENGTH)),
        "logarithmic": (("speed", VELOCITY), ("scale", LENGTH),
                        ("flattening", DIMLESS)),
        "isothermal": (("speed", VELOCITY), ("core", LENGTH)),
    }
    POTENTIAL_ALIAS = {"disk": "disc", "miyamoto_nagai": "disc", "log": "logarithmic",
                       "point_mass": "point", "halo": "nfw", "field": "point"}

    DISC_FIELDS = {
        "surface_density": ("sigma0", (-2.0, 1.0, 0.0, 0.0, 0.0)),
        "sigma": ("sigma0", (-2.0, 1.0, 0.0, 0.0, 0.0)),
        "density": ("sigma0", (-2.0, 1.0, 0.0, 0.0, 0.0)),
        "at": ("r0", LENGTH), "reference_radius": ("r0", LENGTH), "r0": ("r0", LENGTH),
        "slope": ("p", DIMLESS), "power": ("p", DIMLESS),
        "aspect_ratio": ("h0", DIMLESS), "h": ("h0", DIMLESS),
        "flaring": ("f", DIMLESS), "flaring_index": ("f", DIMLESS),
        "alpha": ("alpha", DIMLESS), "viscosity": ("alpha", DIMLESS),
        "lifetime": ("tau", TIME), "dissipates": ("tau", TIME),
        "dispersal": ("tau", TIME),
        "inner_edge": ("r_in", LENGTH), "inner": ("r_in", LENGTH),
        "outer_edge": ("r_out", LENGTH), "outer": ("r_out", LENGTH),
        "migration": ("migration", DIMLESS), "damping": ("damping", DIMLESS),
    }

    def build_gas_disc(self, opt):
        """The settings of a `gas_disc { }` block, in base units. Left out, the
        disc is Hayashi's (1981) minimum-mass solar nebula."""
        spec = {"sigma0": 1700.0 * lookup_unit("g/cm^2")[0], "r0": 1.0, "p": 1.5,
                "h0": 0.05, "f": 0.25, "alpha": 1e-3, "tau": float("inf"),
                "r_in": 0.0, "r_out": float("inf"), "migration": 1.0, "damping": 1.0,
                "drag": True, "pole": (0.0, 0.0, 1.0), "star": None}
        given = set()
        for p in opt.extra["props"]:
            key = p.key
            if key == "around":
                spec["star"] = p.extra["name"]
                continue
            if key == "pole":
                v = self.qv(p.value, None, "the disc's pole", p)
                if not any(v):
                    self.fail("the disc's pole cannot be the zero vector", p)
                spec["pole"] = tuple(v)
                continue
            if key in ("drag", "gas_drag"):
                if "flag" not in p.extra:
                    self.fail("`drag on` or `drag off`", p)
                spec["drag"] = p.extra["flag"]
                continue
            field = self.DISC_FIELDS.get(key)
            if field is None:
                self.fail("a gas disc has no setting %r" % key, p,
                          hint="gas_disc settings: surface_density, at, slope, "
                               "aspect_ratio, flaring, alpha, lifetime, inner_edge, "
                               "outer_edge, around, pole, migration, damping, drag")
            name, dims = field
            if "flag" in p.extra:
                if name not in ("migration", "damping"):
                    self.fail("%s takes a value, not on/off" % key, p)
                spec[name] = 1.0 if p.extra["flag"] else 0.0
            else:
                spec[name] = self.q(p.value, dims, "the disc's %s" % key, p)
            given.add(name)
        if "sigma0" in given and "p" not in given:
            spec["p"] = 1.0
        for name, low, what in (("sigma0", 0.0, "surface density"),
                                ("h0", 0.0, "aspect ratio"), ("tau", 0.0, "lifetime"),
                                ("r0", 0.0, "reference radius")):
            if not spec[name] > low:
                self.fail("the disc's %s must be positive" % what, opt)
        if spec["h0"] >= 1.0:
            self.fail("an aspect ratio H/r of 1 or more is not a thin disc", opt)
        if spec["alpha"] < 0 or spec["migration"] < 0 or spec["damping"] < 0:
            self.fail("alpha, migration and damping cannot be negative", opt)
        if spec["r_in"] >= spec["r_out"]:
            self.fail("the disc's inner edge must lie inside its outer edge", opt)
        return spec

    def _block_values(self, opt, fields, what):
        """`key value` lines of a block, checked against `fields`: key ->
        (name, dims); `around NAME` is kept as "star"."""
        out = {}
        for p in opt.extra["props"]:
            if p.key == "around":
                out["star"] = p.extra["name"]
                continue
            field = fields.get(p.key)
            if field is None or "flag" in p.extra:
                self.fail("%s has no setting %r" % (what, p.key), p,
                          hint="settings: " + ", ".join(sorted(fields)) + ", around")
            name, dims = field
            if dims is None:
                out[name] = self.qv(p.value, None, "the %s of %s" % (p.key, what), p)
            else:
                out[name] = self.q(p.value, dims, "the %s of %s" % (p.key, what), p)
        return out

    def build_tide(self, opt):
        from .physics import galactic as gal
        per_time = (0.0, 0.0, -1.0, 0.0, 0.0)
        got = self._block_values(opt, {
            "density": ("rho0", DENSITY), "rho0": ("rho0", DENSITY),
            "local_density": ("rho0", DENSITY),
            "a": ("A", per_time), "oort_a": ("A", per_time),
            "b": ("B", per_time), "oort_b": ("B", per_time)}, "the galactic tide")
        spec = {"rho0": gal.RHO0_DEFAULT, "A": gal.A_DEFAULT, "B": gal.B_DEFAULT,
                "star": None}
        spec.update(got)
        if spec["rho0"] < 0:
            self.fail("the local density cannot be negative", opt)
        return spec

    def build_passing(self, opt):
        from .physics import galactic as gal
        got = self._block_values(opt, {
            "within": ("reach", LENGTH), "reach": ("reach", LENGTH),
            "radius": ("reach", LENGTH),
            "density": ("density", (-3.0, 0.0, 0.0, 0.0, 0.0)),
            "star_density": ("density", (-3.0, 0.0, 0.0, 0.0, 0.0)),
            "dispersion": ("sigma", VELOCITY), "sigma": ("sigma", VELOCITY),
            "seed": ("seed", DIMLESS)}, "passing_stars")
        spec = {"reach": gal.PC, "density": gal.STAR_DENSITY, "sigma": gal.SIGMA_V,
                "seed": None, "star": None}
        spec.update(got)
        if not spec["reach"] > 0 or spec["density"] < 0 or not spec["sigma"] > 0:
            self.fail("passing stars need a positive `within`, `dispersion` and a "
                      "density that is not negative", opt)
        if spec["seed"] is None:
            spec["seed"] = self.rng().randrange(2 ** 31)
        spec["seed"] = int(spec["seed"])
        return spec

    def build_flyby(self, opt):
        from .physics import galactic as gal
        got = self._block_values(opt, {
            "mass": ("mass", MASS), "closest": ("closest", LENGTH),
            "distance": ("closest", LENGTH), "periapsis": ("closest", LENGTH),
            "speed": ("speed", VELOCITY), "velocity": ("speed", VELOCITY),
            "at": ("t0", TIME), "time": ("t0", TIME),
            "from": ("incoming", None), "direction": ("incoming", None),
            "side": ("offset", None), "toward": ("offset", None)}, "a flyby")
        for need in ("mass", "closest", "speed", "t0"):
            if need not in got:
                self.fail("a flyby needs mass, closest, speed and at (the time of "
                          "closest approach)", opt)
        if not (got["mass"] > 0 and got["closest"] > 0 and got["speed"] > 0):
            self.fail("a flyby's mass, closest approach and speed must be positive", opt)
        for key in ("incoming", "offset"):
            if key in got and not any(got[key]):
                self.fail("a flyby's direction cannot be the zero vector", opt)
        star = gal.flyby(got["mass"], got["closest"], got["speed"], got["t0"],
                         got.get("incoming"), got.get("offset"))
        return {"star": got.get("star"), "flyby": star}

    def build_potential(self, opt):
        name = self.POTENTIAL_ALIAS.get(opt.extra["name"], opt.extra["name"])
        props = {p.key: p for p in opt.extra.get("props", [])}
        if name in ("milkyway", "milky_way", "galaxy"):
            if props:
                self.fail("the `milkyway` potential takes no settings", opt)
            return pots.milky_way()
        spec = self.POTENTIAL_FIELDS.get(name)
        if spec is None:
            self.fail("unknown potential %r" % opt.extra["name"], opt,
                      hint="potentials: milkyway, point, plummer, hernquist, nfw, "
                           "disc, logarithmic, isothermal")
        values = {}
        for field, dims in spec:
            if field in props:
                values[field] = self.q(props[field].value, dims,
                                       "%s of the %s potential" % (field, name),
                                       props.pop(field))
        for extra in props:
            if extra not in dict(spec):
                self.fail("the %s potential has no setting %r" % (name, extra),
                          opt, hint="it takes: " + ", ".join(f for f, _ in spec))
        need = [f for f, _ in spec][:2]
        for field in need:
            if field not in values and name not in ("point", "kepler"):
                self.fail("the %s potential needs `%s`" % (name, field), opt)
        try:
            if name in ("point", "kepler"):
                return pots.PointMass(values["mass"])
            if name == "plummer":
                return pots.Plummer(values["mass"], values["scale"])
            if name == "hernquist":
                return pots.Hernquist(values["mass"], values["scale"])
            if name == "nfw":
                return pots.NFW(values["mass"], values["scale"])
            if name == "disc":
                return pots.MiyamotoNagai(values["mass"], values["scale"],
                                          values.get("height", 0.1 * values["scale"]))
            if name == "logarithmic":
                return pots.LogarithmicHalo(values["speed"], values["scale"],
                                            values.get("flattening", 1.0))
            if name == "isothermal":
                return pots.Isothermal(values["speed"], values.get("core", 0.0))
        except KeyError as exc:
            self.fail("the %s potential needs %s" % (name, exc), opt)
        except PhysicsError as exc:
            self.fail(exc.message, opt, cls=PhysicsError)

    def recentre(self, sysdef):
        mtot = sysdef.total_mass
        if mtot <= 0:
            return
        cx = [sum(b.mass * b.position[k] for b in sysdef.bodies) / mtot for k in range(3)]
        cv = [sum(b.mass * b.velocity[k] for b in sysdef.bodies) / mtot for k in range(3)]
        for b in sysdef.bodies:
            b.position = tuple(b.position[k] - cx[k] for k in range(3))
            b.velocity = tuple(b.velocity[k] - cv[k] for k in range(3))

    def make_clones(self, decl, sysdef, body, prop):
        """`clones N`: N massless copies of a body, each with its `+- sigma`
        values drawn afresh, named Body_1 ... Body_N."""
        n = self.q(prop.value, DIMLESS, "number of clones of %s" % body.name, prop)
        if n != int(n) or n < 1:
            self.fail("`clones` needs a whole number, at least 1, not %g" % n, prop)
        if n > 10000:
            self.fail("%d clones is more than the limit of 10000" % n, prop)
        if not self._has_uncertain(decl):
            self.fail("%s has `clones` but no uncertain value: every clone would be "
                      "the same" % body.name, prop,
                      hint="give the values you are unsure of as `x +- sigma`, "
                           "e.g. `a 1.1264 AU +- 2e-8 AU`")
        taken = {b.name.lower() for b in sysdef.bodies}
        out = []
        self.clone_depth += 1
        try:
            for k in range(1, int(n) + 1):
                c = self.build_body(decl, sysdef)
                c.name = "%s_%d" % (body.name, k)
                if c.name.lower() in taken:
                    self.fail("a clone of %s would be called %s, which is taken"
                              % (body.name, c.name), prop)
                c.mass = 0.0
                c.initial_mass = None
                c.color = body.color
                out.append(c)
        finally:
            self.clone_depth -= 1
        sysdef.clones = getattr(sysdef, "clones", {})
        sysdef.clones[body.name.lower()] = [c.name for c in out]
        return out

    @staticmethod
    def _has_uncertain(node):
        """Whether an AST subtree has a `+-` in it."""
        seen = set()

        def walk(x):
            if id(x) in seen:
                return False
            seen.add(id(x))
            if isinstance(x, A.Binary) and x.op == "+-":
                return True
            if isinstance(x, list):
                return any(walk(y) for y in x)
            if isinstance(x, dict):
                return any(walk(y) for y in x.values())
            if isinstance(x, A.Node):
                return any(walk(v) for v in vars(x).values())
            return False
        return walk(node)

    def build_body(self, decl, sysdef):
        body = Body(decl.name)
        orbit_spec = None
        circular_around = None
        has_pos = has_vel = False

        preset = None
        preset_name = None
        for p in decl.props:
            if p.key == "preset":
                preset_name = p.extra["name"]
                preset = catalog.get_body(p.extra["name"])
                if preset is None:
                    self.fail("no preset named %r" % p.extra["name"], p,
                              hint="presets: " + ", ".join(sorted(catalog.BODIES)))
        if preset is None:
            preset = catalog.get_body(decl.name)
            if preset is not None:
                preset_name = decl.name
        body.preset_name = (preset_name or "").lower().replace(" ", "_") or None
        if preset and preset.get("tilt"):
            body.pole = (math.sin(preset["tilt"]), 0.0, math.cos(preset["tilt"]))
        frame = catalog.rotation_frame(body.preset_name) if body.preset_name else None
        if frame:
            body.pole, body.xaxis, body.rotation, w0 = frame
            body.phase0 = w0
        if body.preset_name and render_has_texture(body.preset_name):
            body.map = body.preset_name
            body.cloudy = body.preset_name == "earth"
        if preset:
            body.mass = preset.get("mass", 0.0)
            body.radius = preset.get("radius")
            body.color = preset.get("color")
            body.look = preset.get("look")
            body.surf1 = preset.get("surf1")
            body.surf2 = preset.get("surf2")
            body.atmosphere = preset.get("atmosphere") or 0.0
            body.rings = preset.get("rings")
            body.rotation = preset.get("rotation") or 0.0
            body.tilt = preset.get("tilt") or 0.0
            if "luminosity" in preset:
                body.luminosity = preset["luminosity"]
            if "temperature" in preset:
                body.temperature = preset["temperature"]
            body.air = AirModel.named(body.preset_name or "")
            body.flattening = catalog.FLATTENING.get(body.preset_name or "", 0.0)
            explicit = {pr.key for pr in decl.props}
            parent = sysdef.by_name(preset.get("parent", ""))
            if ("orbit" in preset and parent
                    and not (explicit & {"at", "velocity", "orbit", "tle"})):
                orbit = dict(preset["orbit"])
                if sysdef.epoch_explicit:
                    # where it really is on that date, not where it was at J2000
                    if body.preset_name == "moon":
                        orbit = {"_state": catalog.moon_state(sysdef.epoch_jd)}
                    else:
                        orbit = catalog.elements_at(
                            body.preset_name, sysdef.epoch_jd,
                            G * (parent.mass + preset.get("mass", 0.0))) or orbit
                orbit_spec = (preset["parent"], orbit, None)

        world_blocks, world_model = [], None
        tle_prop = None
        for p in decl.props:
            key = p.key
            if key == "preset":
                continue
            elif key == "planet_block":
                world_blocks.append((p.extra["kind"], p.extra["items"]))
            elif key == "tle":
                tle_prop = p
            elif key in ("flattening", "oblateness_shape"):
                f = self.q(p.value, DIMLESS, "flattening of %s" % body.name, p)
                if not 0.0 <= f < 1.0:
                    self.fail("a flattening is between 0 (a sphere) and 1", p)
                body.flattening = f
            elif key == "model":
                world_model = p.extra["name"]
            elif key == "mass":
                body.mass = self.q_nonneg(p.value, MASS, "mass of %s" % body.name, p)
            elif key == "radius":
                body.radius = self.q_nonneg(p.value, LENGTH, "radius of %s" % body.name, p)
            elif key == "at":
                body.position = self.qv(p.value, LENGTH, "position of %s" % body.name, p)
                has_pos = True
            elif key == "velocity":
                if "circular" in p.extra:
                    circular_around = (p.extra["circular"], p)
                else:
                    body.velocity = self.qv(p.value, VELOCITY,
                                            "velocity of %s" % body.name, p)
                has_vel = True
            elif key == "orbit":
                orbit_spec = (p.extra["parent"], p.extra["elements"], p)
            elif key == "color":
                body.color = self.color_of(p.extra["name"])
            elif key == "fixed":
                body.fixed = True
            elif key == "luminosity":
                body.luminosity = self.q(p.value, LUMINOSITY,
                                         "luminosity of %s" % body.name, p) / LSUN
            elif key == "temperature":
                body.temperature = self.q(p.value, TEMPERATURE,
                                          "temperature of %s" % body.name, p)
            elif key in ("k2", "love", "love_number"):
                body.k2 = self.q(p.value, DIMLESS, "Love number of %s" % body.name, p)
            elif key in ("q", "tidal_q", "quality"):
                body.tidal_q = self.q(p.value, DIMLESS,
                                      "tidal quality factor of %s" % body.name, p)
            elif key in ("tidal_lag", "lag", "time_lag"):
                body.tidal_lag = self.q(p.value, TIME,
                                        "tidal lag of %s" % body.name, p)
            elif key in ("kerr", "chi", "spin_parameter", "kerr_spin"):
                chi = self.q(p.value, DIMLESS, "spin parameter of %s" % body.name, p)
                if not 0.0 <= chi <= 1.0:
                    self.fail("%s's spin parameter must be between 0 and 1, not %g"
                              % (body.name, chi), p,
                              hint="`kerr` is a black hole's J c / (G M^2); "
                                   "1 is the fastest a black hole can spin")
                body.kerr = chi
            elif key in ("clones", "clone"):
                pass                      # made by do_system, after the body
            elif key in ("inertia", "moment", "inertia_factor"):
                body.inertia_factor = self.q(p.value, DIMLESS,
                                             "moment factor of %s" % body.name, p)
            elif key in ("beta", "radiation"):
                body.beta = self.q(p.value, DIMLESS,
                                   "radiation parameter of %s" % body.name, p)
            elif key in ("j2", "oblateness"):
                body.j2 = self.q(p.value, DIMLESS, "J2 of %s" % body.name, p)
            elif key in ("j3", "j4", "j5", "j6"):
                body.zonal[int(key[1])] = self.q(p.value, DIMLESS,
                                                 "%s of %s" % (key.upper(), body.name), p)
            elif key in ("c22", "s22"):
                setattr(body, key, self.q(p.value, DIMLESS,
                                          "%s of %s" % (key.upper(), body.name), p))
            elif key in ("gravity", "gravity_field", "field_model"):
                name = (p.extra or {}).get("name")
                if name is None and isinstance(p.value, A.Name):
                    name = p.value.name
                elif name is None and isinstance(p.value, A.Literal) and \
                        isinstance(p.value.value, str):
                    name = p.value.value
                if not name:
                    self.fail("give the name of a gravity field: gravity earth", p)
                if not body.radius:
                    self.fail("%s needs a radius before its gravity field: the "
                              "coefficients are referred to it" % body.name, p)
                from .physics.harmonics import FIELDS, field_for
                got = field_for(name, body.radius)
                if got is None:
                    self.fail("no gravity field called %r" % name, p,
                              hint="fields: " + ", ".join(sorted(FIELDS)))
                body.j2, body.zonal, body.c22, body.s22 = got[0], dict(got[1]), \
                    got[2], got[3]
            elif key in ("age", "stellar_age"):
                body.age = self.q(p.value, TIME, "age of %s" % body.name, p)
                if body.age < 0:
                    self.fail("the age of %s cannot be negative" % body.name, p)
            elif key in ("a1", "a2", "a3"):
                val = self.q(p.value, ACCELERATION, "%s of %s" % (key.upper(), body.name), p)
                ng = list(body.nongrav or (0.0, 0.0, 0.0))
                ng[int(key[1]) - 1] = val
                body.nongrav = tuple(ng)
            elif key in ("yarkovsky", "yarkovsky_drift"):
                v = self.eval(p.value)
                if not isinstance(v, Quantity):
                    self.fail("yarkovsky takes a drift in semi-major axis, such as "
                              "-284 m/yr, or an A2 acceleration", p)
                if v.dims == VELOCITY:
                    body.yarkovsky = ("drift", v.value)
                elif v.dims == ACCELERATION:
                    body.yarkovsky = ("A2", v.value)
                else:
                    self.fail("yarkovsky takes a drift in semi-major axis (a speed, "
                              "e.g. -284 m/yr) or an A2 (an acceleration, e.g. "
                              "-4.6e-14 AU/day^2), not %s" % dims_label(v.dims), p)
            elif key in ("area", "cross_section", "cross_section_area"):
                body.area = self.q(p.value, AREA, "area of %s" % body.name, p)
                if not body.area > 0:
                    self.fail("the area of %s must be positive" % body.name, p)
            elif key in ("drag_coefficient", "cd", "drag"):
                body.drag_coefficient = self.q(p.value, DIMLESS,
                                               "drag coefficient of %s" % body.name, p)
                if not body.drag_coefficient > 0:
                    self.fail("the drag coefficient of %s must be positive (2.2 is "
                              "usual for a satellite)" % body.name, p)
            elif key in ("reflectivity", "cr", "srp"):
                body.reflectivity = self.q(p.value, DIMLESS,
                                           "reflectivity of %s" % body.name, p)
                if not 0 < body.reflectivity <= 2:
                    self.fail("the reflectivity Cr of %s must be between 0 and 2 (1 "
                              "absorbs everything, 2 is a perfect mirror)" % body.name, p)
            elif key in ("dry_mass", "dry"):
                body.dry_mass = self.q(p.value, MASS, "dry mass of %s" % body.name, p)
            elif key == "air":
                if p.value is None:
                    name = p.extra["name"]
                    if name.lower() in ("none", "off", "no", "vacuum"):
                        body.air = None
                    else:
                        body.air = AirModel.named(name)
                        if body.air is None:
                            self.fail("no atmosphere model called %r" % name, p,
                                      hint="models: earth, mars, venus, titan, none, "
                                           "or `air_density RHO scale H`")
                else:
                    rho = self.q(p.value, DENSITY, "air density of %s" % body.name, p)
                    scale = self.q(p.extra["scale"], LENGTH, "scale height", p)
                    try:
                        body.air = AirModel.exponential(rho / KG_M3, scale * AU_M / 1e3)
                    except PhysicsError as exc:
                        self.fail(exc.message, p)
            elif key == "horizons":
                body.horizons = p.extra["name"]
            elif key == "appearance":
                look = p.extra["name"].lower()
                if look not in ("star", "rocky", "gas", "ice", "moon"):
                    self.fail("unknown appearance %r" % look, p,
                              hint="appearance: star, rocky, gas, ice, moon")
                body.look = look
            elif key == "surface":
                body.surf1 = self.color_of(p.extra["name"])
            elif key == "surface2":
                body.surf2 = self.color_of(p.extra["name"])
            elif key == "atmosphere":
                body.atmosphere = self.q(p.value, DIMLESS,
                                         "atmosphere of %s" % body.name, p)
            elif key == "rings":
                if p.value is None:
                    body.rings = tuple(self.q(e, DIMLESS, "ring radius", p)
                                       for e in p.extra["edges"])
                    if body.rings[0] <= 0:
                        self.fail("ring radii are in body radii and must be positive", p)
                    if body.rings[1] <= body.rings[0]:
                        self.fail("ring outer radius must exceed the inner one "
                                  "(both in body radii)", p)
                    continue
                v = self.eval(p.value)
                if v.is_vector:
                    body.rings = (v.value[0], v.value[1])
                else:
                    body.rings = (1.25, self.q(p.value, DIMLESS, "ring radius", p))
                if body.rings[1] <= body.rings[0]:
                    self.fail("ring outer radius must exceed the inner one "
                              "(both in body radii)", p)
            elif key == "rotation":
                body.rotation = self.q(p.value, TIME, "rotation period of %s" % body.name, p)
                body.phase0 = 0.0
            elif key == "tilt":
                body.tilt = self.angle(p.value, "axial tilt of %s" % body.name, p)
                body.pole = (math.sin(body.tilt), 0.0, math.cos(body.tilt))
                body.xaxis = None
                body.phase0 = 0.0
            elif key in ("map", "texture"):
                name = p.extra["name"].lower()
                if name in ("none", "off", "no"):
                    body.map = None
                elif not render_has_texture(name):
                    self.fail("no bundled map called %r" % name, p,
                              hint="bundled maps: " + ", ".join(
                                  sorted(k for k in __import__(
                                      "ibscript.render3d", fromlist=["x"]
                                  ).texture_manifest() if k != "saturn_rings")))
                else:
                    body.map = name
            elif key in ("pole", "spin_axis", "axis"):
                v = self.qv(p.value, None, "spin pole of %s" % body.name, p)
                n = math.sqrt(sum(c * c for c in v))
                if n == 0:
                    self.fail("the spin pole of %s cannot be the zero vector"
                              % body.name, p)
                body.pole = tuple(c / n for c in v)
            else:
                self.fail("unknown body property %r" % key, p,
                          hint="body properties: mass, radius, at, velocity, orbit, "
                               "preset, color, fixed, luminosity, temperature, j2, pole, "
                               "appearance, surface, surface2, atmosphere, rings, "
                               "rotation, tilt, horizons, map, beta, k2, q, "
                               "tidal_lag, inertia, area, drag_coefficient, "
                               "reflectivity, dry_mass, air_density, j3..j6, c22, kerr, "
                               "s22, gravity, flattening, tle, model, interior {}, "
                               "atmosphere {}, surface {}")

        if body.age is not None:
            # a star that lives through the run: `mass` is its birth mass, and
            # its mass, radius and luminosity now are those of its track
            if not body.mass > 0:
                self.fail("%s has an `age` but no mass: give the mass it was born "
                          "with" % body.name, decl)
            body.initial_mass = body.mass
            m, r, lum = stellar.evolve_at(body.mass, body.age)
            body.mass, body.radius, body.luminosity = m, r * RSUN, lum * LSUN
        if orbit_spec and (has_pos or circular_around):
            self.fail("%s has both an `orbit` block and an explicit position/velocity"
                      % body.name, decl)
        if tle_prop is not None:
            if orbit_spec or has_pos or has_vel:
                self.fail("%s has a TLE, which already gives its orbit: leave out "
                          "`orbit`, `at` and `velocity`" % body.name, tle_prop)
            self.place_from_tle(body, self.load_tle(tle_prop, body.name), sysdef,
                                tle_prop, any(q.key == "mass" for q in decl.props))

        if orbit_spec:
            parent_name, elements, pnode = orbit_spec
            parent = self.orbit_parent(sysdef, body, parent_name, pnode or decl)
            if "_state" in elements:
                r, v = elements["_state"]
                body.position = tuple(r[k] + parent.position[k] for k in range(3))
                body.velocity = tuple(v[k] + parent.velocity[k] for k in range(3))
            else:
                self.apply_orbit(body, parent, elements, pnode or decl)
        elif circular_around:
            parent_name, pnode = circular_around
            parent = self.orbit_parent(sysdef, body, parent_name, pnode)
            if not has_pos:
                self.fail("`velocity circular around %s` needs a position: add `at (r, 0, 0)`"
                          % parent.name, pnode)
            rel = tuple(body.position[k] - parent.position[k] for k in range(3))
            mu = G * (parent.mass + body.mass)
            v = kepler.circular_velocity(mu, rel)
            body.velocity = tuple(v[k] + parent.velocity[k] for k in range(3))
        if world_blocks or world_model:
            self.body_world(body, decl, sysdef, world_model, world_blocks, decl)
        return body

    def orbit_parent(self, sysdef, body, names, node):
        """The body, or the centre of mass of the bodies, that `body` is set to
        orbit; remembered so reports measure its orbit from the same place."""
        names = (names,) if isinstance(names, str) else tuple(names)
        found = []
        for n in names:
            b = sysdef.by_name(n)
            if b is None:
                self.fail("%s orbits %r, which is not defined above it" % (body.name, n),
                          node, hint="declare the central body before the ones that orbit it")
            if b is body or any(b is f for f in found):
                self.fail("%s cannot orbit %s: each body may appear once, and not "
                          "itself" % (body.name, " + ".join(names)), node)
            found.append(b)
        body.parent = tuple(b.name for b in found)
        if len(found) == 1:
            return found[0]
        m = sum(b.mass for b in found)
        if m <= 0:
            self.fail("%s orbits %s, which have no mass between them"
                      % (body.name, " + ".join(body.parent)), node)
        bary = Body(" + ".join(body.parent))
        bary.mass = m
        bary.position = tuple(sum(b.mass * b.position[k] for b in found) / m
                              for k in range(3))
        bary.velocity = tuple(sum(b.mass * b.velocity[k] for b in found) / m
                              for k in range(3))
        return bary

    def host(self, traj, name):
        """(label, [indices]) of what `name` orbits: the parent it was declared
        with (one body or a group's centre of mass), otherwise the heaviest
        other body."""
        body = traj.system.by_name(name)
        parent = getattr(body, "parent", None) if body is not None else None
        if parent:
            try:
                idx = [traj.body_index(n) for n in parent]
            except PhysicsError:
                idx = None
            alive = getattr(traj, "alive_until", None)
            if idx and (alive is None or all(alive(i) >= alive(traj.body_index(name))
                                             for i in idx)):
                return " + ".join(parent), idx
        primary = traj.system.primary(exclude=name)
        return primary.name, [traj.body_index(primary.name)]

    def relative_state(self, traj, k, host_idx, i):
        """(mu, r, v) of body k about its host's centre of mass at snapshot i."""
        masses = traj.masses_at(i)
        if len(host_idx) == 1:
            h = host_idx[0]
            hp, hv, hm = traj.pos[i][h], traj.vel[i][h], masses[h]
        else:
            hm = sum(masses[h] for h in host_idx) or 1.0
            hp = [sum(masses[h] * traj.pos[i][h][j] for h in host_idx) / hm for j in range(3)]
            hv = [sum(masses[h] * traj.vel[i][h][j] for h in host_idx) / hm for j in range(3)]
        r = tuple(traj.pos[i][k][j] - hp[j] for j in range(3))
        v = tuple(traj.vel[i][k][j] - hv[j] for j in range(3))
        return G * (hm + masses[k]), r, v

    def apply_orbit(self, body, parent, elements, node):
        kw = {}
        for key, expr in elements.items():
            if key in ("i", "node", "peri", "anomaly", "true_anomaly"):
                kw[key] = self.angle(expr, "orbital element %r" % key, node)
            elif key in ("a", "q", "apo"):
                kw[key] = self.q_nonneg(expr, LENGTH, "orbital element %r" % key, node)
            elif key == "period":
                kw["period"] = self.q_nonneg(expr, TIME, "orbital period", node)
            elif key == "since_periapsis":
                kw["since_periapsis"] = self.q(expr, TIME, "time since periapsis", node)
            elif key == "e":
                kw["e"] = self.q_nonneg(expr, DIMLESS, "eccentricity", node)
            elif key == "phase":
                kw["_phase"] = self.q(expr, DIMLESS, "orbital phase", node)
            elif key == "epoch":
                kw["_epoch"] = self.q(expr, TIME, "epoch", node)
            else:
                self.fail("unknown orbital element %r" % key, node)
        phase = kw.pop("_phase", None)
        kw.pop("_epoch", None)
        if phase is not None:
            kw["anomaly"] = kw.get("anomaly", 0.0) + 2 * math.pi * phase
        mu = G * (parent.mass + body.mass)
        try:
            r, v = kepler.elements_to_state(mu, **kw)
        except PhysicsError as exc:
            self.fail(exc.message, node, hint=exc.hint, cls=PhysicsError)
        except TypeError as exc:
            self.fail(str(exc), node)
        body.position = tuple(r[k] + parent.position[k] for k in range(3))
        body.velocity = tuple(v[k] + parent.velocity[k] for k in range(3))

    def color_of(self, name):
        named = {"red": "#e03131", "blue": "#2a7ec4", "green": "#2f9e44",
                 "orange": "#f08c00", "yellow": "#f5b301", "purple": "#7048e8",
                 "grey": "#868e96", "gray": "#868e96", "white": "#dee2e6",
                 "black": "#212529", "cyan": "#1098ad", "pink": "#d6336c"}
        if name.startswith("#"):
            return name
        return named.get(name.lower(), name)

    def expand_population(self, sysdef, opt):
        pop = self.populations.get(opt.extra["name"].lower())
        if pop is None:
            self.fail("no population named %r" % opt.extra["name"], opt)
        width = len(str(len(pop.masses)))
        for i, m in enumerate(pop.masses):
            b = Body("%s_%0*d" % (pop.name, width, i + 1))
            b.mass = m
            b.position = pop.positions[i]
            b.velocity = pop.velocities[i]
            teff = stellar.ms_teff(m)
            b.temperature = teff
            b.luminosity = stellar.ms_luminosity(m)
            b.color = _teff_color(teff)
            sysdef.bodies.append(b)

    def expand_archive(self, sysdef, opt):
        """Build a real exoplanet system from the NASA Exoplanet Archive."""
        host = opt.extra["name"]
        try:
            rows, cached = _archive.fetch(host)
            draw = opt.extra.get("uncertain") and self.drawing()
            star_row, planets, notes = _archive.build(host, rows,
                                                      self.rng() if draw else None)
        except IBScriptError as exc:
            self.fail(exc.message, opt, hint=exc.hint)

        star = Body(star_row["name"])
        star.mass = star_row["mass"]
        star.radius = star_row["radius"]
        star.look = "star"
        star.map = "sun"
        star.luminosity = star_row["luminosity"]
        star.temperature = star_row["teff"]
        star.color = _teff_color(star_row["teff"] or 5000.0)
        star.surf1 = star.color
        sysdef.bodies.append(star)

        for k, p in enumerate(planets):
            b = Body(p["name"])
            b.mass = p["mass"]
            b.radius = p["radius"]
            b.color = PALETTE[k % len(PALETTE)]
            mu = G * (star.mass + b.mass)
            try:
                r, v = kepler.elements_to_state(mu, a=p["a"], e=p["e"], i=p["i"],
                                                peri=p["peri"], anomaly=p["anomaly"])
            except PhysicsError as exc:
                self.fail("%s: %s" % (p["name"], exc.message), opt, cls=PhysicsError)
            b.position = tuple(r[j] + star.position[j] for j in range(3))
            b.velocity = tuple(v[j] + star.velocity[j] for j in range(3))
            earths = b.mass / 3.00348959632e-6
            b.look = ("gas" if earths > 30 else "ice" if earths > 8 else "rocky")
            sysdef.bodies.append(b)

        sysdef.archive = {"host": host, "planets": len(planets), "notes": notes,
                          "distance": star_row.get("distance"), "cached": cached}
        self.echo("archive: %s from the NASA Exoplanet Archive%s - host %s Msun, "
                  "%d planet%s (%s)"
                  % (host, "" if not cached else " (cached)",
                     _fmt(star.mass, 4), len(planets),
                     "" if len(planets) == 1 else "s",
                     ", ".join(p["name"] for p in planets)))
        if star_row.get("distance"):
            self.echo("  distance %s pc" % _fmt(star_row["distance"], 5))
        for note in notes[:6]:
            self.echo("  filled in: " + note)
        if len(notes) > 6:
            self.echo("  ... and %d more values filled in" % (len(notes) - 6))

    # -- stars & populations -------------------------------------------
    def do_star(self, node):
        props = {}
        for p in node.props:
            props[p.key] = p
        mass = None
        age = 0.0
        if "preset" in props:
            preset = catalog.get_star(props["preset"].extra.get("name", ""))
            if preset is None:
                self.fail("no star preset named %r" % props["preset"].extra.get("name"),
                          props["preset"],
                          hint="presets: " + ", ".join(sorted(catalog.STARS)))
            mass = preset["mass"]
            age = preset.get("age", 0.0)
        preset = catalog.get_star(node.name)
        if mass is None and preset:
            mass, age = preset["mass"], preset.get("age", 0.0)
        for key, p in props.items():
            if key == "preset":
                continue
            if key == "mass":
                mass = self.q(p.value, MASS, "stellar mass", p)
            elif key == "age":
                age = self.q(p.value, TIME, "stellar age", p)
            elif key in ("metallicity", "z"):
                pass
            else:
                self.fail("unknown star property %r" % key, p,
                          hint="star properties: mass, age, preset")
        if mass is None:
            self.fail("star %s needs a `mass`" % node.name, node)
        self.stars[node.name.lower()] = StarDef(node.name, mass, age)

    def do_population(self, node):
        pop = PopulationDef(node.name)
        count = 100
        lo, hi = 0.08, 100.0
        slope = 2.35
        radius = None
        for p in node.props:
            if p.key == "imf":
                pop.imf = p.extra["name"]
                if "min" in p.extra:
                    lo = self.q(p.extra["min"], MASS, "IMF lower limit", p)
                    hi = self.q(p.extra["max"], MASS, "IMF upper limit", p)
                if "slope" in p.extra:
                    slope = self.q(p.extra["slope"], DIMLESS, "IMF slope", p)
            elif p.key in ("profile", "shape"):
                pop.profile = p.extra["name"]
                if "radius" in p.extra:
                    radius = self.q(p.extra["radius"], LENGTH, "profile radius", p)
            elif p.key in ("count", "n", "stars", "number"):
                count = int(self.q(p.value, DIMLESS, "star count", p))
            elif p.key == "age":
                pop.age = self.q(p.value, TIME, "population age", p)
            elif p.key in ("radius", "scale"):
                radius = self.q(p.value, LENGTH, "cluster radius", p)
            elif p.key == "seed":
                pop.seed = int(self.q(p.value, DIMLESS, "seed", p))
            elif p.key in ("at", "position", "centre", "center"):
                pop.offset = self.qv(p.value, LENGTH,
                                     "position of %s" % node.name, p)
            elif p.key in ("velocity", "moving"):
                pop.bulk_velocity = self.qv(p.value, VELOCITY,
                                            "velocity of %s" % node.name, p)
            else:
                self.fail("unknown population property %r" % p.key, p,
                          hint="population properties: count, imf, profile, "
                               "radius, age, seed, at, velocity")
        if count < 1:
            self.fail("population %s needs count >= 1" % node.name, node)
        if pop.seed is None and (self.seed is not None or self.trial_key is not None):
            pop.seed = self.rng().randrange(2 ** 31)
        pop.masses = stellar.sample_imf(pop.imf, count, lo, hi, slope, pop.seed)
        pop.radius = radius
        if radius:
            if pop.profile in ("plummer", "default"):
                pop.positions, pop.velocities = stellar.plummer_sphere(
                    pop.masses, radius, pop.seed)
            elif pop.profile in ("uniform", "sphere", "ball"):
                pop.positions, pop.velocities = stellar.uniform_sphere(
                    pop.masses, radius, pop.seed)
            else:
                self.fail("unknown profile %r" % pop.profile, node,
                          hint="profiles: plummer, uniform")
        else:
            pop.positions = [(0.0, 0.0, 0.0)] * count
            pop.velocities = [(0.0, 0.0, 0.0)] * count
        if any(pop.offset) or any(pop.bulk_velocity):
            pop.positions = [tuple(p[k] + pop.offset[k] for k in range(3))
                             for p in pop.positions]
            pop.velocities = [tuple(v[k] + pop.bulk_velocity[k] for k in range(3))
                              for v in pop.velocities]
        self.populations[pop.name.lower()] = pop

    def do_observer(self, node):
        for p in node.props:
            key = p.key
            if key in ("toward", "towards", "direction", "line_of_sight", "los"):
                self.observer.direction = self.qv(p.value, None, "observer direction", p)
            elif key == "distance":
                self.observer.distance = self.q(p.value, LENGTH, "observer distance", p)
            elif key in ("u1", "limb1"):
                self.observer.u1 = self.q(p.value, DIMLESS, "limb-darkening u1", p)
            elif key in ("u2", "limb2"):
                self.observer.u2 = self.q(p.value, DIMLESS, "limb-darkening u2", p)
            elif key in ("limb", "limb_darkening"):
                v = self.qv(p.value, None, "limb darkening", p)
                self.observer.u1, self.observer.u2 = v[0], v[1]
            elif key == "inclination":
                inc = self.angle(p.value, "observer inclination", p)
                self.observer.direction = (0.0, math.sin(inc), math.cos(inc))
            else:
                self.fail("unknown observer property %r" % key, p,
                          hint="observer properties: toward, inclination, distance, u1, u2")

    # -- simulate ------------------------------------------------------
    def do_simulate(self, node):
        cont = None
        opts = node.options
        if opts.get("continue_run"):
            cont = self.run
            if cont is None:
                self.fail("`continue` carries on the last run, and there is none yet",
                          node, hint="run one first with `simulate`")
            if getattr(self, "in_event", 0):
                self.fail("continue cannot be used inside an `on` block", node)
            sysdef = self._state_system(cont, node)
        elif node.system:
            sysdef = self.systems.get(node.system.lower())
            if sysdef is None:
                self.fail("no system named %r" % node.system, node)
        else:
            sysdef = self.system
        if sysdef is None:
            self.fail("there is no system to simulate", node,
                      hint="declare one first:  system \"name\" { body Sun { mass 1 Msun } }")
        before = cont.run_options if cont is not None else {}
        integ = node.integrator or before.get("integrator", "leapfrog")
        duration = self.q(node.duration, TIME, "simulation duration", node)
        start = cont.times[-1] if cont is not None else 0.0
        adaptive = integ in ("bs", "bulirsch", "dp54", "rk45", "ias15")
        if node.step is not None:
            dt = self.q(node.step, TIME, "time step", node)
        elif adaptive:
            dt = None
        elif before.get("dt") and before["dt"] <= duration:
            dt = before["dt"]
        else:
            dt = duration / 20000.0
            self.echo("note: no `step` given, using %s yr (duration/20000)" % _fmt(dt))
        sample = self.q(node.sample, TIME, "sample interval", node) if node.sample \
            else before.get("sample")
        soft = self.q(node.softening, LENGTH, "softening length", node) if node.softening \
            else before.get("softening", 0.0)
        tol = self.q(opts["tolerance"], DIMLESS, "tolerance", node) \
            if "tolerance" in opts else before.get("tolerance")
        theta = self.q(opts["theta"], DIMLESS, "opening angle", node) \
            if "theta" in opts else before.get("theta", 0.5)
        relativity = sysdef.relativity or bool(opts.get("relativity")) \
            or before.get("relativity", False)
        collide = bool(opts.get("collisions")) or before.get("collisions", False)
        if collide:
            prev = before.get("collisions") if isinstance(before.get("collisions"),
                                                          dict) else {}
            collide = {"mode": opts.get("collision_mode") or prev.get("mode", "merge"),
                       "restitution": (self.q(opts["restitution"], DIMLESS,
                                              "coefficient of restitution", node)
                                       if "restitution" in opts
                                       else prev.get("restitution", 1.0)),
                       "min_fragment": (self.q(opts["min_fragment"], MASS,
                                               "smallest fragment mass", node)
                                        if "min_fragment" in opts
                                        else prev.get("min_fragment"))}
            if not 0.0 <= collide["restitution"] <= 1.0:
                self.fail("the coefficient of restitution must be between 0 and 1",
                          node, hint="1 is a perfectly elastic bounce, 0 a dead stop "
                                     "along the line of centres")
            if collide["min_fragment"] is not None and collide["min_fragment"] <= 0:
                self.fail("the smallest fragment must have a positive mass", node)
        elif "restitution" in opts or "min_fragment" in opts:
            self.fail("`restitution` and `min_fragment` describe collisions", node,
                      hint="add `collisions bounce` or `collisions fragment`")
        tree = bool(opts.get("tree")) or before.get("tree", False)
        stop = None
        stopped_by = []
        if node.events:
            self._check_event_bodies(node.events)
        if node.until is not None or node.events:
            was_true = [False] * len(node.events)
            spent = [False] * len(node.events)

            def stop_when(t):
                self.live = t
                self._metric_cache = {}
                try:
                    for k, ev in enumerate(node.events):
                        if spent[k]:
                            continue
                        now = self.truth(self.eval(ev.condition), ev.condition)
                        if now and not was_true[k]:
                            spent[k] = ev.once
                            if self._fire(ev, t):
                                stopped_by.append(ev)
                                return True
                            self._metric_cache = {}
                        was_true[k] = now
                    return node.until is not None and \
                        self.truth(self.eval(node.until), node.until)
                finally:
                    self.live = None
            stop = stop_when
        thrusters = self._thrusters(opts.get("thrust") or [], sysdef, node)
        try:
            traj = nbody.simulate(
                sysdef, start + duration, dt, integ, sample, soft,
                tolerance=tol, relativity=relativity,
                potentials=sysdef.potentials,
                collisions=collide,
                use_tree=tree, theta=theta, start_time=start,
                initial_spins=(cont.force.spins if cont is not None and cont.force
                               else None),
                checkpoint=(self.path_for(opts["checkpoint"])
                            if "checkpoint" in opts else None),
                checkpoint_every=(self.q(opts["checkpoint_every"], TIME,
                                         "checkpoint interval", node)
                                  if "checkpoint_every" in opts else None),
                resume=bool(opts.get("resume")), stop=stop,
                check_every=(self.q(opts["check_every"], TIME, "check interval", node)
                             if "check_every" in opts else None),
                thrusters=thrusters)
        except PhysicsError as exc:
            self.fail(exc.message, node, hint=exc.hint, cls=PhysicsError)
        traj.run_options = {"integrator": integ, "dt": dt, "sample": sample,
                            "softening": soft, "tolerance": tol, "theta": theta,
                            "relativity": relativity, "collisions": collide, "tree": tree}
        traj.source_system = cont.source_system if cont is not None else sysdef
        self.obs = {}
        self._metric_cache = {}
        tu = sysdef.units.get("time", "yr")
        extra = ""
        if traj.tolerance:
            extra = ", tol %.0e, %d rejected" % (traj.tolerance, traj.rejected)
        if getattr(traj, "compiled", False):
            extra += ", compiled"
        if cont is not None:
            self.echo("continued %s: t = %s to %s %s in %d steps (%s%s), %d more "
                      "snapshots, %.2fs"
                      % (sysdef.name, _fmt(Quantity(start, TIME).to(tu)),
                         _fmt(Quantity(traj.times[-1], TIME).to(tu)), tu, traj.steps,
                         integ, extra, len(traj) - 1, traj.wall_seconds))
        else:
            self.echo("simulated %s: %d bodies, %s %s in %d steps (%s%s), %d snapshots, "
                      "%.2fs" % (sysdef.name, len(sysdef.bodies),
                                 _fmt(Quantity(duration, TIME).to(tu)), tu, traj.steps,
                                 integ, extra, len(traj), traj.wall_seconds))
        desc = traj.force.describe() if traj.force else ""
        if desc and desc != "Newtonian point masses":
            self.echo("  forces: " + desc)
        if traj.stopped_at is not None:
            self.echo("  stopped at t = %s %s: %s"
                      % (_fmt(Quantity(traj.stopped_at, TIME).to(tu)), tu,
                         "`stop` in the `on` block of line %d" % stopped_by[0].line
                         if stopped_by else "the `until` condition became true"))
        if traj.resumed_from:
            self.echo("  resumed from a checkpoint at t = %s yr"
                      % _fmt(traj.resumed_from))
        if traj.checkpoints:
            self.echo("  wrote %d checkpoint%s to %s"
                      % (traj.checkpoints, "" if traj.checkpoints == 1 else "s",
                         opts.get("checkpoint")))
        for note in traj.notes:
            self.echo("  note: " + note)
        for th in thrusters:
            self._report_thrust(th, sysdef, traj, start)
        bounces = {}
        events = []
        for c in traj.collisions:
            if c.get("type") == "bounce":
                pair = (c["kept"], c["absorbed"])
                if pair not in bounces:
                    bounces[pair] = [c, 0]
                    events.append(pair)
                bounces[pair][1] += 1
            else:
                events.append(c)
        for c in events[:20]:
            if isinstance(c, tuple):
                first, count = bounces[c]
                self.echo("  " + _describe_collision(first, count))
            else:
                self.echo("  " + _describe_collision(c))
        if len(events) > 20:
            self.echo("  ... and %d more collisions" % (len(events) - 20))
        drift = traj.energy_drift()
        from .physics.spacecraft import Drag, Thrust
        from .physics.disc import GasDisc
        from .physics.nongrav import NonGrav
        from .physics.galactic import GalacticTide, PassingStars
        from .physics.pn import RadiationReaction
        doers = [e for e in (traj.force.extras if traj.force else ())
                 if isinstance(e, (Drag, Thrust, GasDisc, NonGrav, GalacticTide,
                                   PassingStars, RadiationReaction))]
        if doers or getattr(traj, "evolving", None) \
                or getattr(traj.system, "gravitational_waves", False):
            pass        # an engine or the air changes the energy on purpose
        elif drift > 1e-3:
            self.echo("  warning: energy drifted by %.3g - try a smaller `step` or "
                      "`using yoshida`" % drift)
        if cont is not None:
            traj = _append_run(cont, traj)
        self.run = traj
        self.fresh_system = False
        return traj

    def _thrusters(self, specs, sysdef, node):
        """Resolve `thrust` clauses against the system about to run."""
        names = [b.name for b in sysdef.bodies]
        out = []
        for spec in specs:
            where = A.Name(line=spec["line"], col=spec["col"], name=spec["body"])
            k = self._body_index(names, spec["body"], where)
            force = self.eval(spec["force"])
            if not isinstance(force, Quantity) or force.is_vector or \
                    tuple(force.dims) != tuple(FORCE):
                self.fail("thrust needs a force, such as 0.5 N or 90 mN, got %s"
                          % _describe(force), where, cls=UnitError)
            if not force.value > 0:
                self.fail("the thrust of %s must be positive; steer it with a "
                          "direction such as retrograde" % names[k], where)
            if spec["ref"] is not None:
                ref = self._body_index(names, spec["ref"], where)
            else:
                others = [j for j in range(len(names)) if j != k]
                if not others:
                    self.fail("%s has nothing to steer relative to" % names[k], where)
                ref = max(others, key=lambda j: sysdef.bodies[j].mass)
            if ref == k:
                self.fail("%s cannot steer relative to itself" % names[k], where)
            isp = None
            if spec["isp"] is not None:
                isp = self.q(spec["isp"], TIME, "specific impulse", where)
                if not isp > 0:
                    self.fail("the specific impulse must be positive", where)
            dry = sysdef.bodies[k].dry_mass or 0.0
            if dry and dry >= sysdef.bodies[k].mass:
                self.fail("%s has no fuel left: its mass is down to its dry mass"
                          % names[k], where)
            out.append({"body": k, "force": force.value, "direction": spec["direction"],
                        "ref": ref, "isp": isp, "dry": dry, "name": names[k],
                        "ref_name": names[ref]})
        return out

    def _report_thrust(self, th, sysdef, traj, start):
        """One line on what an engine did over the run just finished."""
        m0 = sysdef.bodies[th["body"]].mass
        k = traj.index[th["name"].lower()]
        m1 = traj.masses[k]
        end = traj.times[-1]
        out = getattr(next((e for e in traj.force.extras
                            if getattr(e, "label", None) == th["name"]), None),
                      "t_out", float("inf"))
        fired = min(end, out) - start
        if th["isp"]:
            ve = th["isp"] * units_G0()
            dv = ve * math.log(m0 / m1) if m1 > 0 else float("inf")
        else:
            dv = th["force"] / m0 * fired
        used = (m0 - m1) * MSUN_KG
        secs = fired * YR_S
        span = next(("%s %s" % (_fmt(secs / size, 4), unit)
                     for size, unit in ((86400.0 * 365.25, "yr"), (86400.0, "day"),
                                        (3600.0, "hour"), (60.0, "min"))
                     if secs >= 2 * size), "%s s" % _fmt(secs, 4))
        self.echo("  thrust: %s %s N %s of %s for %s: %s, delta-v %s km/s"
                  % (th["name"], _fmt(th["force"] / _NEWTON, 4), th["direction"],
                     th["ref_name"], span,
                     ("burned %s kg" % _fmt(used, 4)) if th["isp"] else "no fuel used "
                     "(give an `isp` to burn fuel)", _fmt(dv / _KMS, 4)))

    def _state_system(self, traj, node):
        """A copy of the run's system with every body where the run left it."""
        import copy
        if len(traj.system.bodies) != len(traj.active):
            self.fail("cannot continue: the run's bodies and its last snapshot "
                      "disagree", node)
        sysdef = copy.copy(traj.system)
        sysdef.bodies = []
        for b, p, v in zip(traj.system.bodies, traj.active_rows(traj.pos[-1]),
                           traj.active_rows(traj.vel[-1])):
            nb = copy.copy(b)
            nb.position, nb.velocity = tuple(p), tuple(v)
            sysdef.bodies.append(nb)
        return sysdef

    EVENT_STATEMENTS = (A.LetStmt, A.PrintStmt, A.AssertStmt, A.IfStmt, A.CollectStmt,
                        A.StopStmt)

    def _check_event_bodies(self, events):
        def walk(stmts):
            for s in stmts:
                if not isinstance(s, self.EVENT_STATEMENTS) and \
                        type(s).__name__ not in ("BurnStmt", "SetBodyStmt"):
                    self.fail("%s cannot be used inside an `on` block, which runs in "
                              "the middle of a simulation"
                              % _statement_name(s), s,
                              hint="an `on` block may use let, print, assert, if, "
                                   "collect, burn and stop")
                if isinstance(s, A.IfStmt):
                    for _cond, body in s.branches:
                        walk(body)
                    walk(s.otherwise or [])
        for ev in events:
            walk(ev.body)

    def _fire(self, ev, live):
        """Run an `on` block at the step its condition became true. Returns
        true if it asked the run to stop."""
        self.event_stop = False
        self.in_event = getattr(self, "in_event", 0) + 1
        try:
            for stmt in ev.body:
                self.exec_stmt(stmt)
                if self.event_stop:
                    break
        finally:
            self.in_event -= 1
            self.live = live          # a statement may have read another state
        return self.event_stop

    # -- changing a body's state: burn and set Body.velocity ---------------
    def _body_state(self, node):
        """Where a burn applies: the step being checked inside an `on` block,
        else the end of the last run of the current system, else the system
        as declared (before any run)."""
        live = self.live if isinstance(self.live, nbody.LiveState) else None
        if live is not None:
            return "live", live, list(live.names), live.pos[0], live.vel[0], live.masses
        run = self.run
        if run is not None and getattr(run, "source_system", None) is self.system:
            return "run", run, list(run.names), run.pos[-1], run.vel[-1], run.masses
        if self.system is None:
            self.fail("there is no system to change", node,
                      hint="declare one first with `system`")
        bodies = self.system.bodies
        return ("system", self.system, [b.name for b in bodies],
                [b.position for b in bodies], [b.velocity for b in bodies],
                [b.mass for b in bodies])

    def _body_index(self, names, who, node):
        low = [n.lower() for n in names]
        if who.lower() not in low:
            self.fail("no body named %r (have: %s)" % (who, ", ".join(names)), node)
        return low.index(who.lower())

    def _apply_state(self, mode, holder, k, node, position=None, velocity=None):
        if mode == "live":
            holder.set_body(k, position, velocity)
        elif mode == "run":
            traj = holder
            pos = [list(r) for r in traj.pos[-1]]
            vel = [list(r) for r in traj.vel[-1]]
            if position is not None:
                pos[k] = list(position)
            if velocity is not None:
                vel[k] = list(velocity)
            if position is not None:
                for j in range(len(pos)):
                    if j != k and pos[j] == pos[k]:
                        self.fail("that puts %s on top of %s" % (traj.names[k],
                                                                 traj.names[j]), node)
            if k in traj.gone:
                self.fail("%s merged into %s and no longer exists"
                          % (traj.names[k], traj.names[traj.gone[k]["into"]]), node)
            traj.pos[-1] = tuple(tuple(r) for r in pos)
            traj.vel[-1] = tuple(tuple(r) for r in vel)
            energy = traj.force.energy(traj.active_rows(traj.pos[-1]),
                                       traj.active_rows(traj.vel[-1])) if traj.force \
                else traj.energy[-1]
            if not math.isfinite(energy):
                self.fail("that leaves the system with an undefined energy", node)
            traj.energy[-1] = energy
            traj.energy_breaks.append(len(traj.energy) - 1)
        else:
            body = holder.bodies[k]
            if position is not None:
                body.position = tuple(position)
            if velocity is not None:
                body.velocity = tuple(velocity)
        self._metric_cache = {}
        self.obs = {}

    def do_burn(self, node):
        mode, holder, names, pos, vel, masses = self._body_state(node)
        k = self._body_index(names, node.body, node)
        dv = self.eval(node.dv)
        if not isinstance(dv, Quantity) or tuple(dv.dims) != tuple(VELOCITY):
            self.fail("burn needs a change of velocity, such as 1 km/s, got %s"
                      % _describe(dv), node, cls=UnitError)
        if dv.is_vector:
            if node.direction:
                self.fail("give either a velocity vector or a size and a direction, "
                          "not both", node)
            change = tuple(dv.value)
            label = "(%s) km/s" % ", ".join(_fmt(c / _KMS) for c in change)
        else:
            if node.ref is not None:
                ref = self._body_index(names, node.ref, node)
            else:
                others = [j for j in range(len(names)) if j != k]
                if not others:
                    self.fail("%s has nothing to burn relative to" % names[k], node)
                ref = max(others, key=lambda j: masses[j])
            r = [pos[k][j] - pos[ref][j] for j in range(3)]
            v = [vel[k][j] - vel[ref][j] for j in range(3)]
            direction = node.direction or "prograde"
            if direction in ("prograde", "retrograde"):
                u = v
            elif direction in ("radial", "inward"):
                u = r
            else:
                u = [r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2],
                     r[0] * v[1] - r[1] * v[0]]
            size = math.sqrt(sum(c * c for c in u))
            if size == 0:
                self.fail("%s has no %s direction relative to %s (its relative %s is "
                          "zero)" % (names[k], direction, names[ref],
                                     "position" if direction in ("radial", "inward")
                                     else "velocity"), node)
            sign = -1.0 if direction in ("retrograde", "inward", "antinormal") else 1.0
            change = tuple(sign * dv.value * c / size for c in u)
            label = "%s km/s %s" % (_fmt(dv.value / _KMS), direction)
        newv = tuple(vel[k][j] + change[j] for j in range(3))
        self._apply_state(mode, holder, k, node, velocity=newv)
        if mode != "live":
            when = ""
            if mode == "run":
                tu = holder.system.units.get("time", "yr")
                when = " at t = %s %s" % (_fmt(Quantity(holder.times[-1], TIME).to(tu)), tu)
            self.echo("burn: %s by %s%s" % (names[k], label, when))

    def do_set_body(self, node):
        mode, holder, names, pos, vel, masses = self._body_state(node)
        k = self._body_index(names, node.body, node)
        value = self.eval(node.value)
        dims = LENGTH if node.field == "position" else VELOCITY
        zero = isinstance(value, Quantity) and value.is_vector and value.dimensionless \
            and not any(value.value)
        if not zero and (not isinstance(value, Quantity) or not value.is_vector
                         or tuple(value.dims) != tuple(dims)):
            self.fail("%s.%s must be a vector %s, such as %s, got %s"
                      % (names[k], node.field, dims_label(dims),
                         "(1 AU, 0, 0)" if node.field == "position" else "(0, 30 km/s, 0)",
                         _describe(value)), node, cls=UnitError)
        if not all(math.isfinite(c) for c in value.value):
            self.fail("%s.%s must be finite" % (names[k], node.field), node)
        self._apply_state(mode, holder, k, node, **{node.field: tuple(value.value)})

    def do_stop(self, node):
        if not getattr(self, "in_event", 0):
            self.fail("`stop` only means something inside an `on` block of a "
                      "simulate statement", node,
                      hint="to end a whole run early, use `simulate ... until COND`")
        self.event_stop = True

    def need_run(self, node, what):
        if self.run is None:
            self.fail("%s needs a simulation first" % what, node,
                      hint="add a `simulate <duration> step <dt>` statement above")
        return self.run

    # -- record --------------------------------------------------------
    def do_record(self, node):
        traj = self.need_run(node, "`record`")
        every = self.q(node.every, TIME, "record interval", node) if node.every else None
        if every and every < traj.sample_dt * 0.999:
            self.echo("note: `every %s yr` is finer than the stored snapshot spacing "
                      "(%s yr); add `sample %s yr` to the simulate statement for more detail"
                      % (_fmt(every), _fmt(traj.sample_dt), _fmt(every)))
        idx = traj.sample_indices(every)
        columns = [("time[%s]" % traj.system.units.get("time", "yr"),
                    lambda i: traj.times[i] / lookup_unit(traj.system.units.get("time", "yr"))[0])]
        for target in node.targets:
            if isinstance(target, A.RecordExpr):
                columns.extend(self.expression_columns(target, traj, idx))
            else:
                columns.extend(self.columns_for(target, traj))
        path = self.path_for(node.path)
        _ensure_dir(path)
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow([c[0] for c in columns])
            for i in idx:
                w.writerow([_cell(c[1](i)) for c in columns])
        self.outputs.append(path)
        self.echo("wrote %s  (%d rows x %d columns)" % (node.path, len(idx), len(columns)))

    def at_snapshot(self, traj, i, expr):
        """Evaluate an expression as the system stood at stored snapshot i."""
        saved = self.live
        self.live = SnapshotView(traj, i)
        try:
            return self.eval(expr)
        finally:
            self.live = saved

    def expression_columns(self, target, traj, idx):
        part = target.expr
        expr = part.expr if isinstance(part, A.InUnits) else part
        values = [self.at_snapshot(traj, i, expr) for i in idx]
        first = next((v for v in values if isinstance(v, Quantity)), None)
        if first is None:
            label = target.label or _expr_text(expr)
            return [(label, (lambda vals: lambda i: vals[i])(
                dict(zip(idx, (_csv_cell(v) for v in values)))))]
        if isinstance(part, A.InUnits):
            factor, sym = part.factor, part.label
            want = tuple(part.dims)
        else:
            factor, sym = first.display_unit()
            want = tuple(first.dims)
        for v in values:
            if not isinstance(v, Quantity) or tuple(v.dims) != want or \
                    v.is_vector != first.is_vector:
                self.fail("a recorded expression must give the same kind of value at "
                          "every snapshot: got %s and %s"
                          % (_show_value(first), _show_value(v)), target, cls=UnitError)
        label = target.label or _expr_text(expr)
        unit = "[%s]" % sym if sym else ""
        table = dict(zip(idx, values))
        if first.is_vector:
            return [("%s.%s%s" % (label, ax, unit),
                     (lambda j: lambda i: table[i].value[j] / factor)(j))
                    for j, ax in enumerate("xyz")]
        return [(label + unit, lambda i: table[i].value / factor)]

    def series_values(self, node):
        """series(expr [, from [, to]]): expr at every stored snapshot, as a list."""
        if not 1 <= len(node.args) <= 3:
            self.fail("series(expression [, from [, to]])", node)
        base = self.live._traj if isinstance(self.live, (SnapshotView, nbody.LiveState)) \
            else self.run
        if base is None:
            self.fail("`series()` needs a simulation first", node)
        t_end = base.times[-1]
        bounds = []
        for k, arg in enumerate(node.args[1:]):
            v = self.eval(arg)
            if not isinstance(v, Quantity) or not (v.same_dims(Quantity(0.0, TIME)) or
                                                   (v.dimensionless and v.value == 0)):
                self.fail("series() limits are times, got %s" % _show_value(v), node,
                          cls=UnitError)
            bounds.append(v.value if v.value >= 0 else t_end + v.value)
        t0 = bounds[0] if bounds else base.times[0]
        t1 = bounds[1] if len(bounds) > 1 else t_end
        eps = 1e-12 * max(abs(t_end), 1.0)
        idx = [i for i, t in enumerate(base.times) if t0 - eps <= t <= t1 + eps]
        if len(idx) > MAX_LIST:
            self.fail("that series would hold %d values" % len(idx), node)
        return [self.at_snapshot(base, i, node.args[0]) for i in idx], \
            [base.times[i] for i in idx]

    def columns_for(self, target, traj):
        path = [p.lower() for p in target.path]
        units = traj.system.units
        lu = units.get("length", "AU")
        lf = lookup_unit(lu)[0]
        tu = units.get("time", "yr")
        vu = units.get("velocity") or ("%s/%s" % (lu, tu))
        vf = lookup_unit(vu)[0]
        head = path[0]

        if head in ("energy", "e_total"):
            return [("energy[Msun*AU^2/yr^2]", lambda i: traj.energy[i])]
        if head == "momentum":
            def comp(k):
                return lambda i: nbody.linear_momentum(traj.vel[i], traj.masses_at(i))[k]
            return [("p%s" % ax, comp(k)) for k, ax in enumerate("xyz")]
        if head in ("angular_momentum", "angular"):
            def comp(k):
                return lambda i: nbody.angular_momentum(traj.pos[i], traj.vel[i],
                                                        traj.masses_at(i))[k]
            return [("L%s" % ax, comp(k)) for k, ax in enumerate("xyz")]

        field = path[1] if len(path) > 1 else "position"
        field = {"positions": "position", "velocities": "velocity", "pos": "position",
                 "vel": "velocity", "r": "distance", "elements": "elements"}.get(field, field)

        if head == "all":
            cols = []
            for name in traj.names:
                cols.extend(self.columns_for(A.Attribute(path=[name, field]), traj))
            return cols

        k = traj.body_index(target.path[0])
        cols = self._body_columns(target, traj, k, field, lu, lf, vu, vf)
        end = traj.alive_until(k)
        if end >= len(traj.times):
            return cols
        # after a merger the body no longer exists: leave its cells empty
        return [(label, (lambda f: lambda i: f(i) if i < end else "")(f))
                for label, f in cols]

    def _body_columns(self, target, traj, k, field, lu, lf, vu, vf):
        if field == "position":
            return [("%s.%s[%s]" % (target.path[0], ax, lu),
                     (lambda j: lambda i: traj.pos[i][k][j] / lf)(j)) for j, ax in enumerate("xyz")]
        if field == "velocity":
            return [("%s.v%s[%s]" % (target.path[0], ax, vu),
                     (lambda j: lambda i: traj.vel[i][k][j] / vf)(j)) for j, ax in enumerate("xyz")]
        if field in ("x", "y", "z"):
            j = "xyz".index(field)
            return [("%s.%s[%s]" % (target.path[0], field, lu),
                     lambda i: traj.pos[i][k][j] / lf)]
        if field == "speed":
            return [("%s.speed[%s]" % (target.path[0], vu),
                     lambda i: math.sqrt(sum(c * c for c in traj.vel[i][k])) / vf)]
        if field == "distance":
            return [("%s.distance[%s]" % (target.path[0], lu),
                     lambda i: math.sqrt(sum(c * c for c in traj.pos[i][k])) / lf)]
        if field == "elements":
            host_idx = self.host(traj, target.path[0])[1]

            def elem(name, scale=1.0):
                def f(i):
                    mu, r, v = self.relative_state(traj, k, host_idx, i)
                    return kepler.state_to_elements(mu, r, v)[name] * scale
                return f
            n = target.path[0]
            return [("%s.a[%s]" % (n, lu), elem("a", 1.0 / lf)),
                    ("%s.e" % n, elem("e")),
                    ("%s.i[deg]" % n, elem("i", 1.0 / DEG)),
                    ("%s.node[deg]" % n, elem("node", 1.0 / DEG)),
                    ("%s.peri[deg]" % n, elem("peri", 1.0 / DEG)),
                    ("%s.anomaly[deg]" % n, elem("anomaly", 1.0 / DEG))]
        raise RuntimeError_(
            "don't know how to record %r" % ".".join(target.path),
            hint="fields: position, velocity, speed, distance, x, y, z, elements; "
                 "or just `energy`, `momentum`, `angular momentum`")

    # -- observe -------------------------------------------------------
    SURVEY_NOISE = {"rv": (VELOCITY, "m/s"), "lightcurve": (DIMLESS, "ppm"),
                    "astrometry": (ANGLE, "mas"), "transits": (TIME, "min"),
                    "ttv": (TIME, "min")}

    def _survey(self, node, traj):
        """The observing plan of an `observe`: when it can look, how noisy it
        is, and whether light travel time is counted. Returns (spec, traj)
        with traj resampled to the observing times if a cadence was given."""
        from .physics import survey
        opts = node.options
        kind = node.kind
        if kind == "separation" and not node.around:
            kind = "imaging"
        spec = {"noise": 0.0, "light": False, "nights": bool(opts.get("nights")),
                "season": None, "rng": None}
        word = opts.get("with")
        if word is not None:
            if word.lower() not in ("light_time", "light_travel_time", "roemer",
                                    "light_delay"):
                self.fail("unknown `with %s` for observe" % word, node,
                          hint="`with light_time` counts the light travel time "
                               "across the system")
            if kind in ("sky", "separation", "periodogram"):
                self.fail("`with light_time` is for what a distant observer sees: "
                          "transits, light curves, radial velocities, astrometry "
                          "and images", node)
            spec["light"] = True
        planned = any(k in opts for k in ("noise", "every", "epochs", "season", "nights"))
        if not planned and not spec["light"]:
            return spec, traj
        if kind == "periodogram":
            self.fail("put the noise and cadence on `observe radial velocity`; "
                      "the periodogram uses what it measured", node)
        if "seed" in opts:
            import random as _random
            spec["rng"] = _random.Random(
                "observe:%d" % int(self.q(opts["seed"], DIMLESS, "seed", node)))
        else:
            spec["rng"] = self.rng()
        if "noise" in opts:
            unit = self.SURVEY_NOISE.get(kind if kind != "imaging" else "astrometry")
            if unit is None:
                self.fail("`noise` is for radial velocities, light curves, astrometry, "
                          "images and transit times, not %s" % node.kind, node)
            spec["noise"] = self.q(opts["noise"], unit[0], "the noise", node)
            if not spec["noise"] >= 0.0 or math.isinf(spec["noise"]):
                self.fail("the noise must be zero or more", node)
        if "season" in opts:
            spec["season"] = self.q(opts["season"], TIME, "the observing season", node)
            if not 0.0 < spec["season"] <= 1.0:
                self.fail("the observing season is the part of each year the target "
                          "can be seen: more than 0 and at most 1 yr", node)
        if "every" in opts and "epochs" in opts:
            self.fail("give `every` or `epochs`, not both", node)
        every = self.q(opts["every"], TIME, "the cadence", node) if "every" in opts else None
        epochs = self.q(opts["epochs"], DIMLESS, "the number of epochs", node) \
            if "epochs" in opts else None
        if kind in ("transits", "ttv"):
            if every is not None or epochs is not None:
                self.fail("transits are found wherever they happen; `every` and "
                          "`epochs` are for series (radial velocity, light curve, "
                          "astrometry)", node, hint="`nights` and `season` do "
                          "apply: transits outside the windows are missed")
            return spec, traj
        try:
            times = survey.observing_times(traj.times[0], traj.times[-1], every,
                                           epochs, spec["rng"], spec["nights"],
                                           spec["season"])
        except PhysicsError as exc:
            self.fail(exc.message, node, cls=PhysicsError)
        if times is None:
            times = list(traj.times)
        t0 = traj.times[0]
        times = [t for t in times if survey.visible(t - t0, spec["nights"], spec["season"])]
        if not times:
            self.fail("no observation falls inside the observing windows", node)
        if every is not None or epochs is not None:
            traj = survey.Resampled(traj, times)
        else:
            keep = set(times)
            traj = survey.Resampled(traj, [t for t in traj.times if t in keep])
        return spec, traj

    def _seen_events(self, events, spec, traj, direction):
        """Transits as a survey records them: missed outside its windows,
        shifted by the light travel time, timed with noise."""
        from .physics import survey
        import bisect as _bisect
        out = []
        t0 = traj.times[0]
        for ev in events:
            if not survey.visible(ev["mid"] - t0, spec["nights"], spec["season"]):
                continue
            ev = dict(ev)
            if spec["light"]:
                i = min(max(_bisect.bisect_left(traj.times, ev["mid"]), 0),
                        len(traj.times) - 1)
                shift = survey.light_delay(traj, traj.body_index(ev["planet"]), i, direction)
                for key in ("start", "mid", "end"):
                    ev[key] += shift
            if spec["noise"]:
                ev["mid"] += spec["rng"].gauss(0.0, spec["noise"])
                ev["mid_error"] = spec["noise"]
            out.append(ev)
        return out

    def _seen_times(self, traj, k, spec, direction):
        from .physics import survey
        if not spec["light"]:
            return list(traj.times)
        return [t + survey.light_delay(traj, k, i, direction)
                for i, t in enumerate(traj.times)]

    def do_observe(self, node):
        traj = self.need_run(node, "`observe`")
        direction = self.observer.direction
        kind = node.kind
        spec, traj = self._survey(node, traj)
        rng = spec["rng"]
        sigma = spec["noise"]
        from .physics.survey import add_noise
        if kind == "transits":
            planets = node.subjects or [b for b in traj.names
                                        if b != traj.system.primary().name]
            star = node.around or traj.system.primary().name
            events = []
            for p in planets:
                for ev in obsmod.find_transits(traj, p, star, direction,
                                               self.observer.u1, self.observer.u2):
                    ev["planet"] = p
                    ev["star"] = star
                    events.append(ev)
            events = self._seen_events(events, spec, traj, direction)
            events.sort(key=lambda e: e["mid"])
            self.obs["transits"] = events
            cut = sum(1 for e in events if e.get("partial"))
            self.echo("observed %d transit%s of %s across %s%s"
                      % (len(events), "" if len(events) == 1 else "s",
                         ", ".join(planets), star,
                         " (%d cut off by the start or end of the run: no duration)" % cut
                         if cut else ""))
            if node.path:
                err = ["mid_error[min]"] if sigma else []
                self.write_csv(node.path,
                               ["planet", "star", "mid[yr]"] + err +
                               ["duration[day]", "depth", "depth[ppm]", "impact_parameter"],
                               [[e["planet"], e["star"], "%.10g" % e["mid"]] +
                                (["%.4g" % (sigma * 525960.0)] if sigma else []) +
                                ["%.6g" % (e["duration"] * 365.25), "%.6g" % e["depth"],
                                 "%.1f" % (e["depth"] * 1e6), "%.4f" % e["impact_parameter"]]
                                for e in events])
        elif kind == "lightcurve":
            star = node.around or traj.system.primary().name
            planets = node.subjects or [n for n in traj.names if n != star]
            planets = [p for p in planets if traj.radii[traj.body_index(p)]]
            if not planets:
                self.fail("a light curve needs at least one body with a `radius`", node)
            times, flux = obsmod.light_curve(traj, star, planets, direction,
                                             self.observer.u1, self.observer.u2)
            depth = 1.0 - min(flux)
            times = self._seen_times(traj, traj.body_index(star), spec, direction)
            flux = add_noise(flux, sigma, rng)
            self.obs["lightcurve"] = (times, flux, star, planets)
            self.echo("light curve of %s with %s: deepest dip %.1f ppm%s"
                      % (star, ", ".join(planets), depth * 1e6,
                         self._plan_text(spec, len(times), sigma * 1e6, "ppm")))
            if node.path:
                self.write_csv(node.path, ["time[yr]", "flux"] + (["error"] if sigma else []),
                               [["%.10g" % t, "%.10g" % f] + (["%.4g" % sigma] if sigma else [])
                                for t, f in zip(times, flux)])
        elif kind == "rv":
            body = node.subjects[0] if node.subjects else traj.system.primary().name
            times, rv = obsmod.radial_velocity(traj, body, direction)
            amp = (max(rv) - min(rv)) / 2
            times = self._seen_times(traj, traj.body_index(body), spec, direction)
            rv = add_noise(rv, sigma, rng)
            self.obs["rv"] = (times, rv, body)
            self.echo("radial velocity of %s: semi-amplitude %.4g m/s%s"
                      % (body, obsmod.to_m_per_s(amp),
                         self._plan_text(spec, len(times), obsmod.to_m_per_s(sigma), "m/s")))
            if node.path:
                err = "%.4g" % obsmod.to_m_per_s(sigma)
                self.write_csv(node.path,
                               ["time[yr]", "rv[m/s]"] + (["error[m/s]"] if sigma else []),
                               [["%.10g" % t, "%.8g" % obsmod.to_m_per_s(v)]
                                + ([err] if sigma else []) for t, v in zip(times, rv)])
        elif kind == "ttv":
            star = node.around or traj.system.primary().name
            planets = node.subjects or [n for n in traj.names
                                        if n != star and traj.radii[traj.body_index(n)]]
            if not planets:
                self.fail("transit timing needs a body with a `radius`", node)
            results, rows = {}, []
            for p in planets:
                events = [e for e in obsmod.find_transits(traj, p, star, direction,
                                                          self.observer.u1, self.observer.u2)
                          if not e.get("partial")]
                for ev in events:
                    ev["planet"] = p
                events = self._seen_events(events, spec, traj, direction)
                if len(events) < 3:
                    self.echo("  %s: only %d transit%s in this run - need at least "
                              "three to fit an ephemeris"
                              % (p, len(events), "" if len(events) == 1 else "s"))
                    continue
                try:
                    summary = anal.ttv_summary([e["mid"] for e in events])
                except PhysicsError as exc:
                    self.fail(exc.message, node, cls=PhysicsError)
                results[p] = summary
                for k, ep in enumerate(summary["epochs"]):
                    rows.append([p, ep, "%.10g" % events[k]["mid"],
                                 "%.10g" % (summary["t0"] + summary["period"] * ep),
                                 "%.6f" % summary["minutes"][k],
                                 "%.6g" % (events[k]["depth"] * 1e6)]
                                + (["%.6g" % (spec["noise"] * 525960.0)]
                                   if spec["noise"] else []))
            if not results:
                self.fail("no planet transited often enough to fit an ephemeris",
                          node, hint="integrate for longer")
            self.obs["ttv"] = results
            self.echo("transit timing about %s" % star)
            self.echo(_table(
                [[p, str(s["transits"]), _fmt(s["period"] * 365.25, 9),
                  "%.2f" % s["rms_minutes"], "%.2f" % s["amplitude_minutes"]]
                 for p, s in results.items()],
                ["planet", "transits", "period [day]", "TTV rms [min]",
                 "amplitude [min]"]))
            if node.path:
                self.write_csv(node.path,
                               ["planet", "epoch", "observed[yr]", "linear[yr]",
                                "O-C[min]", "depth[ppm]"]
                               + (["error[min]"] if spec["noise"] else []), rows)
        elif kind in ("periodogram", "power"):
            if "rv" not in self.obs:
                body = node.subjects[0] if node.subjects else traj.system.primary().name
                times, rv = obsmod.radial_velocity(traj, body, direction)
                self.obs["rv"] = (times, rv, body)
            times, rv, body = self.obs["rv"]
            values = [obsmod.to_m_per_s(v) for v in rv]
            lo = self.q(node.options["at"], TIME, "shortest period", node) \
                if "at" in node.options else None
            hi = self.q(node.options["until"], TIME, "longest period", node) \
                if "until" in node.options else None
            try:
                best, power, fap, periods, curve = anal.best_period(
                    times, values, min_period=lo, max_period=hi)
            except PhysicsError as exc:
                self.fail(exc.message, node, cls=PhysicsError)
            self.obs["periodogram"] = (periods, curve, best, power, fap, body)
            self.echo("periodogram of %s: strongest period %s d "
                      "(power %.3f, false-alarm %.2e)"
                      % (body, _fmt(best * 365.25, 6), power, fap))
            if node.path:
                self.write_csv(node.path, ["period[day]", "power"],
                               [["%.10g" % (p * 365.25), "%.8g" % w]
                                for p, w in zip(periods, curve)])
        elif kind == "sky":
            if not node.subjects:
                self.fail("`observe sky track` needs a target: "
                          "observe sky track of Mars from Earth into \"sky.csv\"", node)
            target = node.subjects[0]
            times, lon, lat, dist = obsmod.sky_track(traj, target, node.around)
            self.obs["sky"] = (times, lon, lat, dist, target, node.around)
            self.echo("sky track of %s%s: %d samples"
                      % (target, " from " + node.around if node.around else "", len(times)))
            if node.path:
                self.write_csv(node.path,
                               ["time[yr]", "longitude[deg]", "latitude[deg]", "distance[AU]"],
                               [["%.10g" % t, "%.6f" % (a / DEG), "%.6f" % (b / DEG),
                                 "%.8g" % d] for t, a, b, d in zip(times, lon, lat, dist)])
        elif kind == "separation" and not node.around:
            # seen from far away: the projected separation, as a direct image shows it
            dist = self.need_distance(node, "`observe separation` without `from`")
            if not node.subjects:
                self.fail("`observe separation` needs a target: observe separation of "
                          "Planet_b  (from the star), or of A, B from C", node)
            a = node.subjects[0]
            b = node.subjects[1] if len(node.subjects) > 1 else \
                traj.system.primary(exclude=a).name
            ia, ib = traj.body_index(a), traj.body_index(b)
            basis = _sky_basis(direction)
            times, sep, pa = list(traj.times), [], []
            for snap in traj.pos:
                d = tuple(snap[ia][k] - snap[ib][k] for k in range(3))
                x, y, _ = _project(d, basis)
                sep.append(math.hypot(x, y) / dist)
                pa.append(math.degrees(math.atan2(x, y)) % 360.0)
            times = self._seen_times(traj, ia, spec, direction)
            sep = [abs(s_) for s_ in add_noise(sep, sigma, rng)]
            self.obs["separation"] = (times, sep, [a, b], None)
            self.echo("projected separation of %s from %s at %s pc: %s to %s mas"
                      % (a, b, _fmt(dist / 206264.806, 4), _fmt(min(sep) / MAS, 4),
                         _fmt(max(sep) / MAS, 4)))
            if node.path:
                self.write_csv(node.path, ["time[yr]", "separation[mas]",
                                           "position_angle[deg]"]
                               + (["error[mas]"] if sigma else []),
                               [["%.10g" % t, "%.6g" % (s_ / MAS), "%.3f" % p_]
                                + (["%.4g" % (sigma / MAS)] if sigma else [])
                                for t, s_, p_ in zip(times, sep, pa)])
        elif kind == "astrometry":
            dist = self.need_distance(node, "`observe astrometry`")
            body = node.subjects[0] if node.subjects else traj.system.primary().name
            k = traj.body_index(body)
            basis = _sky_basis(direction)
            times, xs, ys = list(traj.times), [], []
            for i_snap, snap in enumerate(traj.pos):
                ms = traj.masses_at(i_snap)
                mtot = sum(ms)
                bary = [sum(m * p[j] for m, p in zip(ms, snap)) / mtot
                        for j in range(3)]
                d = tuple(snap[k][j] - bary[j] for j in range(3))
                x, y, _ = _project(d, basis)
                xs.append(x / dist / MAS)
                ys.append(y / dist / MAS)
            times = self._seen_times(traj, k, spec, direction)
            xs = add_noise(xs, sigma / MAS, rng)
            ys = add_noise(ys, sigma / MAS, rng)
            self.obs["astrometry"] = (times, xs, ys, body, dist)
            amp = max(math.hypot(x, y) for x, y in zip(xs, ys))
            self.echo("astrometric wobble of %s at %s pc: up to %s mas (%s uas) from "
                      "the barycentre" % (body, _fmt(dist / 206264.806, 4), _fmt(amp, 4),
                                          _fmt(amp * 1000, 4)))
            if node.path:
                self.write_csv(node.path, ["time[yr]", "x[mas]", "y[mas]"]
                               + (["error[mas]"] if sigma else []),
                               [["%.10g" % t, "%.8g" % x, "%.8g" % y]
                                + (["%.4g" % (sigma / MAS)] if sigma else [])
                                for t, x, y in zip(times, xs, ys)])
        elif kind == "separation":
            if len(node.subjects) < 2:
                self.fail("`observe separation` needs two targets and an observer: "
                          "observe separation of Venus, Mars from Earth", node)
            times, sep = obsmod.angular_separation(traj, node.subjects[0], node.subjects[1],
                                                   node.around)
            self.obs["separation"] = (times, sep, node.subjects, node.around)
            self.echo("angular separation of %s and %s from %s: %.3f deg to %.3f deg"
                      % (node.subjects[0], node.subjects[1], node.around,
                         min(sep) / DEG, max(sep) / DEG))
            if node.path:
                self.write_csv(node.path, ["time[yr]", "separation[deg]"],
                               [["%.10g" % t, "%.6f" % (s / DEG)] for t, s in zip(times, sep)])
        else:
            self.fail("don't know how to observe %r" % kind, node,
                      hint="observe transits | transit timing | light curve | "
                           "radial velocity | periodogram | sky track | separation | "
                           "astrometry")

    @staticmethod
    def _plan_text(spec, count, noise, unit):
        bits = []
        if spec.get("rng") is not None:
            bits.append("%d observation%s" % (count, "" if count == 1 else "s"))
        if noise:
            bits.append("noise %s %s" % (_fmt(noise, 3), unit))
        if spec.get("light"):
            bits.append("light travel time")
        return " (%s)" % ", ".join(bits) if bits else ""

    def need_distance(self, node, what):
        d = self.observer.distance
        if not d:
            self.fail("%s needs to know how far away you are" % what, node,
                      hint="add  observer { distance 10 pc }")
        return d

    def write_csv(self, name, header, rows):
        path = self.path_for(name)
        _ensure_dir(path)
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
        self.outputs.append(path)
        self.echo("wrote %s  (%d rows)" % (name, len(rows)))

    # -- plotting ------------------------------------------------------
    def do_plot(self, node):
        fig = self.build_figure(node)
        if isinstance(fig, Scene3D):
            path = self.path_for(node.path)
            _ensure_dir(path)
            fig.save(path)
            self.outputs.append(path)
            self.echo("wrote %s  (3D, az %.0f deg, el %.0f deg)"
                      % (node.path, fig.azimuth, fig.elevation))
            return
        if "width" in node.options:
            fig.width = int(self.q(node.options["width"], DIMLESS, "width", node))
        if "height" in node.options:
            fig.height = int(self.q(node.options["height"], DIMLESS, "height", node))
        path = self.path_for(node.path)
        _ensure_dir(path)
        fig.save(path)
        self.outputs.append(path)
        self.echo("wrote %s" % node.path)

    def ground_track_figure(self, node, title):
        """Latitude against longitude over the body each subject circles."""
        traj = self.need_run(node, "`plot ground track`")
        names = node.subjects
        if not names:
            self.fail("say whose ground track: `plot ground track of ISS`", node)
        bodies = {b.name.lower(): b for b in traj.system.bodies}
        fig = Figure(title=title, xlabel="longitude [deg]", ylabel="latitude [deg]",
                     width=920, height=520)
        fig.limits = (-180.0, 180.0, -90.0, 90.0)
        fig.fixed_ticks = (list(range(-180, 181, 60)), list(range(-90, 91, 30)))
        fig.hline(0.0)
        over = None
        for name in names:
            try:
                k = traj.body_index(name)
            except PhysicsError as exc:
                self.fail(exc.message, node)
            first = traj.pos[0]
            solid = [j for j in range(len(traj.names))
                     if j != k and traj.radii[j] and j not in getattr(traj, "gone", {})]
            if not solid:
                self.fail("a ground track needs a body with a radius to be over", node)
            ref = min(solid, key=lambda j: math.dist(first[k], first[j]) - traj.radii[j])
            over = traj.names[ref]
            xs, ys = [], []
            for t, p in zip(traj.times, traj.pos):
                lat, lon, _h = self.surface_coordinates(
                    bodies.get(over.lower()), traj.radii[ref], p[k], p[ref], t, True, node)
                lon = math.degrees(lon)
                if xs and abs(lon - xs[-1]) > 180:
                    # crossing the antimeridian: lift the pen
                    fig.line(xs, ys, color=traj.colors[k], width=1.4)
                    xs, ys = [], []
                xs.append(lon)
                ys.append(math.degrees(lat))
            fig.line(xs, ys, color=traj.colors[k], width=1.4, label=name)
            fig.scatter([xs[-1]], [ys[-1]], color=traj.colors[k], size=4)
        if not title:
            fig.title = "Ground track of %s over %s" % (", ".join(names), over)
        return fig

    def build_figure(self, node):
        kind = node.kind
        opts = node.options
        title = opts.get("title")
        if kind == "heatmap":
            return self.heatmap_figure(node)
        if kind in ("interior", "structure", "mass_radius") or (
                kind == "atmosphere" and (self.planets or not self.run)):
            return self.planet_figure(node)
        if kind == "orbits":
            traj = self.need_run(node, "`plot orbits`")
            proj = opts.get("projection", "xy")
            lu = traj.system.units.get("length", "AU")
            lf = lookup_unit(lu)[0]
            names = node.subjects or traj.names
            if proj in ("3d", "xyz", "perspective"):
                return self.scene_for(node, traj, names, lu, lf)
            axes = {"xy": (0, 1), "xz": (0, 2), "yz": (1, 2), "zx": (2, 0)}.get(proj)
            if axes is None:
                self.fail("unknown projection %r (use xy, xz, yz or 3d)" % proj, node)
            fig = Figure(title=title or "%s - orbits" % traj.system.name,
                         xlabel="%s [%s]" % (proj[0], lu), ylabel="%s [%s]" % (proj[1], lu),
                         equal=True, width=760, height=720,
                         subtitle="%s, %s yr, dt = %s yr" % (traj.integrator,
                                                             _fmt(traj.duration), _fmt(traj.dt)))
            for name in names:
                k = traj.body_index(name)
                xs = [p[k][axes[0]] / lf for p in traj.pos]
                ys = [p[k][axes[1]] / lf for p in traj.pos]
                fig.line(xs, ys, label=name, color=traj.colors[k], width=1.6)
                fig.marker(xs[-1], ys[-1], color=traj.colors[k])
            return fig
        if kind in ("energy", "energy_drift"):
            traj = self.need_run(node, "`plot energy`")
            e0 = traj.energy[0]
            ys = [abs((e - e0) / e0) if e0 else abs(e - e0) for e in traj.energy]
            fig = Figure(title=title or "Relative energy error", xlabel="time [yr]",
                         ylabel="|dE / E0|", ylog=True,
                         subtitle="integrator: %s, dt = %s yr" % (traj.integrator, _fmt(traj.dt)))
            fig.line(traj.times, ys, label=traj.integrator, color=PALETTE[1])
            return fig
        if kind == "separation":
            traj = self.need_run(node, "`plot separation`")
            lu = traj.system.units.get("length", "AU")
            lf = lookup_unit(lu)[0]
            fig = Figure(title=title or "Separation", xlabel="time [yr]",
                         ylabel="distance [%s]" % lu)
            names = node.subjects or traj.names
            if len(names) == 2:
                a, b = traj.body_index(names[0]), traj.body_index(names[1])
                ys = [math.sqrt(sum((p[a][j] - p[b][j]) ** 2 for j in range(3))) / lf
                      for p in traj.pos]
                fig.line(traj.times, ys, label="%s - %s" % (names[0], names[1]))
            else:
                for name in names:
                    k = traj.body_index(name)
                    ys = [math.sqrt(sum(c * c for c in p[k])) / lf for p in traj.pos]
                    fig.line(traj.times, ys, label=name, color=traj.colors[k])
            return fig
        if kind == "speed":
            traj = self.need_run(node, "`plot speed`")
            fig = Figure(title=title or "Speed", xlabel="time [yr]", ylabel="speed [AU/yr]")
            for name in (node.subjects or traj.names):
                k = traj.body_index(name)
                fig.line(traj.times, [math.sqrt(sum(c * c for c in v[k])) for v in traj.vel],
                         label=name, color=traj.colors[k])
            return fig
        if kind in ("semimajor", "eccentricity", "inclination", "node", "periapsis"):
            traj = self.need_run(node, "`plot %s`" % kind)
            lu = traj.system.units.get("length", "AU")
            lf = lookup_unit(lu)[0]
            spec = {
                "semimajor": ("a", 1.0 / lf, "semi-major axis [%s]" % lu, False),
                "eccentricity": ("e", 1.0, "eccentricity", False),
                "inclination": ("i", 1.0 / DEG, "inclination [deg]", False),
                "node": ("node", 1.0 / DEG, "longitude of ascending node [deg]", True),
                "periapsis": ("peri", 1.0 / DEG, "argument of periapsis [deg]", True),
            }[kind]
            key, scale, ylabel, unwrap = spec
            names = node.subjects or [b for b in traj.names
                                      if b != traj.system.primary().name]
            fig = Figure(title=title or ylabel.split(" [")[0].capitalize(),
                         xlabel="time [yr]", ylabel=ylabel)
            for name in names:
                series, about = self.element_series(traj, name, key, unwrap)
                fig.line(traj.times, [v * scale for v in series],
                         label="%s about %s" % (name, about),
                         color=traj.colors[traj.body_index(name)])
            return fig
        if kind == "groundtrack":
            return self.ground_track_figure(node, title)
        if kind == "megno":
            res = self.obs.get("megno")
            if res is None:
                self.fail("`plot megno` needs a `report chaos` statement first", node)
            fig = Figure(title=title or "MEGNO", xlabel="time [yr]",
                         ylabel="mean exponential growth <Y>",
                         subtitle="2 is regular; linear growth is chaotic")
            fig.line(res["times"], res["megno"], color=PALETTE[3],
                     label="MEGNO = %s" % _fmt(res["final"], 4))
            fig.hline(2.0)
            return fig
        if kind == "ttv":
            res = self.obs.get("ttv")
            if not res:
                self.fail("`plot ttv` needs an `observe transit timing` first", node)
            names = node.subjects or list(res)
            fig = Figure(title=title or "Transit timing variations",
                         xlabel="epoch", ylabel="O - C [minutes]",
                         subtitle="departures from a strictly periodic clock")
            for name in names:
                s_ = res.get(name)
                if not s_:
                    continue
                fig.line(s_["epochs"], s_["minutes"], label="%s (%.1f min rms)"
                         % (name, s_["rms_minutes"]), width=1.6)
            fig.hline(0.0)
            return fig
        if kind == "periodogram":
            pg = self.obs.get("periodogram")
            if pg is None:
                self.fail("`plot periodogram` needs an `observe periodogram` first",
                          node)
            periods, curve, best, power, fap, body = pg
            fig = Figure(title=title or "Periodogram of %s" % body,
                         xlabel="period [days]", ylabel="normalised power",
                         xlog=True,
                         subtitle="peak at %s d, power %.3f, FAP %.1e"
                                  % (_fmt(best * 365.25, 6), power, fap))
            fig.line([p * 365.25 for p in periods], curve, color=PALETTE[0])
            fig.marker(best * 365.25, power, color=PALETTE[3], label="peak")
            return fig
        if kind == "rotation":
            sysdef = self.system
            if sysdef is None or not sysdef.potentials:
                self.fail("`plot rotation curve` needs a system with a `potential`",
                          node)
            kpc = pots.KPC
            rmax = (self.q(node.options["until"], LENGTH, "outer radius", node)
                    if "until" in node.options else 60.0 * kpc)
            fig = Figure(title=title or "Rotation curve",
                         xlabel="galactocentric radius [kpc]",
                         ylabel="circular speed [km/s]",
                         subtitle="; ".join(p.describe() for p in sysdef.potentials)[:110])
            n = 300
            for pot in sysdef.potentials:
                parts = getattr(pot, "parts", None) or [pot]
                if len(parts) > 1:
                    for sub in parts:
                        xs = [rmax * (k + 1) / n for k in range(n)]
                        fig.line([x / kpc for x in xs],
                                 [sub.v_circ(x) / pots.KMS for x in xs],
                                 label=sub.name, width=1.2)
                xs = [rmax * (k + 1) / n for k in range(n)]
                fig.line([x / kpc for x in xs],
                         [pot.v_circ(x) / pots.KMS for x in xs],
                         label="total", width=2.4, color=PALETTE[3])
            return fig
        if kind == "lightcurve":
            if "lightcurve" not in self.obs:
                self.fail("`plot lightcurve` needs an `observe light curve` statement first",
                          node)
            times, flux, star, planets = self.obs["lightcurve"]
            fig = Figure(title=title or "Light curve of %s" % star, xlabel="time [days]",
                         ylabel="relative flux",
                         subtitle="transiting: " + ", ".join(planets))
            fig.line([t * 365.25 for t in times], flux, color=PALETTE[0], width=1.4)
            return fig
        if kind == "astrometry":
            if "astrometry" not in self.obs:
                self.fail("`plot astrometry` needs an `observe astrometry` first", node)
            times, xs, ys, body, dist = self.obs["astrometry"]
            fig = Figure(title=title or "Astrometric wobble of %s" % body,
                         xlabel="offset on the sky [mas]", ylabel="offset on the sky [mas]",
                         equal=True, legend=False,
                         subtitle="seen from %s pc, relative to the barycentre"
                         % _fmt(dist / 206264.806, 4))
            fig.line(xs, ys, color=PALETTE[0], width=1.4)
            fig.marker(0.0, 0.0, color=MUTED_MARK)
            return fig
        if kind == "rv":
            if "rv" not in self.obs:
                self.fail("`plot radial velocity` needs an `observe radial velocity` first",
                          node)
            times, rv, body = self.obs["rv"]
            fig = Figure(title=title or "Radial velocity of %s" % body,
                         xlabel="time [days]", ylabel="RV [m/s]")
            fig.line([t * 365.25 for t in times], [obsmod.to_m_per_s(v) for v in rv],
                     color=PALETTE[2], width=1.4)
            fig.hline(0.0)
            return fig
        if kind == "sky":
            if "sky" not in self.obs:
                self.fail("`plot sky` needs an `observe sky track` statement first", node)
            times, lon, lat, dist, target, origin = self.obs["sky"]
            fig = Figure(title=title or "Sky track of %s%s" % (target,
                                                              " from " + origin if origin else ""),
                         xlabel="longitude [deg]", ylabel="latitude [deg]", invert_x=True)
            fig.scatter([a / DEG for a in lon], [b / DEG for b in lat], size=1.6,
                        color=PALETTE[4], label=target)
            return fig
        if kind == "hr":
            pop, name = self.population_for(node)
            teffs, lums, cols = [], [], []
            for m in pop.masses:
                phase, lum, rad, teff, mm = stellar.state_at(m, pop.age)
                if lum <= 0 or teff <= 0:
                    continue
                teffs.append(teff)
                lums.append(lum)
                cols.append(_teff_color(teff))
            fig = Figure(title=title or "HR diagram - %s" % name,
                         xlabel="effective temperature [K]", ylabel="luminosity [Lsun]",
                         xlog=True, ylog=True, invert_x=True,
                         subtitle="%d stars, age %s Myr (approximate analytic tracks)"
                                  % (len(pop.masses), _fmt(pop.age / 1e6)))
            fig.scatter(teffs, lums, size=3.0, colors=cols, alpha=0.85)
            return fig
        if kind == "massfunction":
            pop, name = self.population_for(node)
            lo, hi = min(pop.masses), max(pop.masses)
            nbins = int(self.q(node.options["limit"], DIMLESS, "bins", node)) \
                if "limit" in node.options else 24
            edges = [lo * (hi / lo) ** (i / nbins) for i in range(nbins + 1)]
            counts = [0] * nbins
            for m in pop.masses:
                j = min(nbins - 1, int(nbins * math.log(m / lo) / math.log(hi / lo)))
                counts[j] += 1
            dens = [c / (edges[i + 1] - edges[i]) if c else float("nan")
                    for i, c in enumerate(counts)]
            fig = Figure(title=title or "Mass function - %s" % name,
                         xlabel="mass [Msun]", ylabel="dN / dM", xlog=True, ylog=True,
                         subtitle="%d stars, %s IMF" % (len(pop.masses), pop.imf))
            fig.step(edges, dens, color=PALETTE[3], label=pop.imf)
            return fig
        if kind == "cluster":
            pop, name = self.population_for(node)
            if opts.get("projection") in ("3d", "xyz", "perspective"):
                az, el, zoom, style = self.camera_opts(node)
                pc = lookup_unit("pc")[0]
                scene = Scene3D(title=title or "%s in 3D" % name,
                                subtitle="%d stars" % len(pop.masses), unit="pc",
                                azimuth=az, elevation=el, zoom=zoom, style=style,
                                legend=False, shadows=False)
                for m, p in zip(pop.masses, pop.positions):
                    scene.add_marker(tuple(c / pc for c in p),
                                     color=_teff_color(stellar.ms_teff(m)),
                                     size=max(1.2, min(6.0, 2.0 * m ** 0.5)), drop=False)
                return scene
            xs = [p[0] / lookup_unit("pc")[0] for p in pop.positions]
            ys = [p[1] / lookup_unit("pc")[0] for p in pop.positions]
            cols = [_teff_color(stellar.ms_teff(m)) for m in pop.masses]
            sizes = [max(1.2, min(7.0, 2.0 * m ** 0.5)) for m in pop.masses]
            fig = Figure(title=title or "%s - projected" % name, xlabel="x [pc]",
                         ylabel="y [pc]", equal=True, width=760, height=720)
            for x, y, c, s in zip(xs, ys, cols, sizes):
                fig.scatter([x], [y], size=s, color=c, alpha=0.9)
            fig.legend = False
            return fig
        if kind == "evolution":
            names = node.subjects or list(self.stars)
            if not names:
                self.fail("`plot evolution` needs a star: `star Vega { mass 2.1 Msun }`", node)
            fig = Figure(title=title or "Evolutionary tracks", xlabel="effective temperature [K]",
                         ylabel="luminosity [Lsun]", xlog=True, ylog=True, invert_x=True,
                         subtitle="approximate analytic tracks")
            for nm in names:
                star = self.stars.get(nm.lower())
                if star is None:
                    self.fail("no star named %r" % nm, node)
                until = self.q(node.options["until"], TIME, "until", node) \
                    if "until" in node.options else 1.3 * stellar.ms_lifetime(star.mass)
                pts = stellar.track(star.mass, until, 400)
                fig.line([p[4] for p in pts if p[2] > 0], [p[2] for p in pts if p[2] > 0],
                         label="%s (%s Msun)" % (star.name, _fmt(star.mass, 3)), width=1.8)
            return fig
        self.fail("don't know how to plot %r" % kind, node,
                  hint="plot orbits | energy | separation | speed | light curve | "
                       "radial velocity | periodogram | megno | rotation curve | "
                       "sky | hr diagram | mass function | cluster | evolution | "
                       "eccentricity | inclination | node | periapsis | semimajor")

    def heatmap_figure(self, node):
        """A map of a swept quantity over two swept parameters, from a CSV."""
        opts = node.options
        source = opts.get("source") or self.last_collect
        if not source:
            self.fail("`plot heatmap` needs data: run a two-variable sweep with "
                      "`collect` first, or name a CSV", node,
                      hint='plot heatmap of "map.csv" x a y e value survived into "map.svg"')
        path = self.path_for(source)
        if path in self.collectors:            # still open inside a sweep
            self.collectors[path].flush()
        if not os.path.exists(path):
            self.fail("no such file %r" % source, node)
        with open(path, newline="", encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        if len(rows) < 2 or len(rows[0]) < 3:
            self.fail("%s needs a header and at least three columns (x, y, value)"
                      % source, node)
        header = rows[0]

        def column(key, default):
            if key not in opts:
                return default
            want = opts[key]
            for k, h in enumerate(header):
                if h == want:
                    return k
            for k, h in enumerate(header):
                if h.lower() == want.lower() or h.split("[")[0].lower() == want.lower():
                    return k
            self.fail("%s has no column %r (it has: %s)"
                      % (source, want, ", ".join(header)), node)

        cx, cy = column("x", 0), column("y", 1)
        cv = column("value", next(k for k in range(len(header)) if k not in (cx, cy)))

        def num(text):
            try:
                return float(text)
            except ValueError:
                return float("nan")

        xs, ys, vs = [], [], []
        for r in rows[1:]:
            if len(r) <= max(cx, cy, cv):
                continue
            x, y = num(r[cx]), num(r[cy])
            if not (math.isfinite(x) and math.isfinite(y)):
                continue
            xs.append(x)
            ys.append(y)
            vs.append(num(r[cv]))
        if not xs:
            self.fail("%s has no rows with numeric x and y" % source, node)
        fig = Figure(title=opts.get("title") or "%s over %s and %s"
                     % (header[cv], header[cx], header[cy]),
                     xlabel=header[cx], ylabel=header[cy],
                     subtitle="%d cells from %s" % (len(xs), os.path.basename(source)))
        fig.heatmap(xs, ys, vs, label=header[cv], log=bool(opts.get("log")))
        return fig

    def camera_opts(self, node, default_az=45.0, default_el=25.0):
        o = node.options
        az = (self.angle(o["azimuth"], "azimuth", node) / DEG) if "azimuth" in o else default_az
        el = (self.angle(o["elevation"], "elevation", node) / DEG) if "elevation" in o else default_el
        zoom = self.q(o["zoom"], DIMLESS, "zoom", node) if "zoom" in o else 1.0
        style = o.get("style", "dark")
        if style not in ("dark", "light"):
            self.fail("unknown style %r (use dark or light)" % style, node)
        return az, el, zoom, style

    def element_series(self, traj, name, key, unwrap=False):
        k = traj.body_index(name)
        about, host_idx = self.host(traj, name)
        out = []
        for i in range(traj.alive_until(k)):
            mu, r, v = self.relative_state(traj, k, host_idx, i)
            out.append(kepler.state_to_elements(mu, r, v)[key])
        if unwrap:
            span = 2 * math.pi
            for i in range(1, len(out)):
                while out[i] - out[i - 1] > span / 2:
                    out[i] -= span
                while out[i] - out[i - 1] < -span / 2:
                    out[i] += span
        return out, about

    def orbit_normal(self, traj, name, index=-1):
        k = traj.body_index(name)
        about, host_idx = self.host(traj, name)
        i = index if index >= 0 else len(traj) - 1
        _, r, v = self.relative_state(traj, k, host_idx, i)
        h = (r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0])
        n = math.sqrt(sum(c * c for c in h))
        if n == 0:
            return (0.0, 0.0, 0.0), about
        return tuple(c / n for c in h), about

    def scene_for(self, node, traj, names, lu, lf):
        az, el, zoom, style = self.camera_opts(node)
        scene = Scene3D(title=node.options.get("title") or "%s - orbits in 3D" % traj.system.name,
                        subtitle="%s, %s yr, dt = %s yr" % (traj.integrator,
                                                            _fmt(traj.duration), _fmt(traj.dt)),
                        width=int(self.q(node.options["width"], DIMLESS, "width", node))
                        if "width" in node.options else 900,
                        height=int(self.q(node.options["height"], DIMLESS, "height", node))
                        if "height" in node.options else 760,
                        azimuth=az, elevation=el, zoom=zoom, unit=lu, style=style)
        step = max(1, len(traj) // 3000)
        for name in names:
            k = traj.body_index(name)
            pts = [tuple(c / lf for c in traj.pos[i][k]) for i in range(0, len(traj), step)]
            scene.add_path(pts, color=traj.colors[k], label=name, width=1.4)
            scene.add_marker(tuple(c / lf for c in traj.pos[-1][k]), color=traj.colors[k])
        return scene

    def population_for(self, node):
        if node.subjects:
            pop = self.populations.get(node.subjects[0].lower())
            if pop is None:
                self.fail("no population named %r" % node.subjects[0], node)
            return pop, pop.name
        if len(self.populations) == 1:
            pop = next(iter(self.populations.values()))
            return pop, pop.name
        self.fail("which population? add `of <name>`", node)

    def do_animate(self, node):
        traj = self.need_run(node, "`animate`")
        if node.kind != "orbits":
            self.fail("only `animate orbits` is supported so far", node)
        lu = traj.system.units.get("length", "AU")
        lf = lookup_unit(lu)[0]
        names = node.subjects or traj.names
        frames = int(self.q(node.options["frames"], DIMLESS, "frames", node)) \
            if "frames" in node.options else 240
        step = max(1, len(traj) // max(frames, 2))
        idx = list(range(0, len(traj), step))
        tracks, colors, radii = [], [], []
        for name in names:
            k = traj.body_index(name)
            tracks.append([(traj.pos[i][k][0] / lf, traj.pos[i][k][1] / lf) for i in idx])
            colors.append(traj.colors[k])
            radii.append((traj.radii[k] or 0.0) / lf)
        path = self.path_for(node.path)
        _ensure_dir(path)
        if not path.lower().endswith(".svg"):
            self.fail("animations are written as animated SVG; give a .svg file name", node,
                      hint="for an interactive 3D scene use `view ... into \"scene.html\"`")
        if node.options.get("projection") in ("3d", "xyz", "perspective"):
            az, el, zoom, style = self.camera_opts(node)
            tracks3 = []
            for name in names:
                k = traj.body_index(name)
                tracks3.append([tuple(c / lf for c in traj.pos[i][k]) for i in idx])
            animated_scene3d_svg(path, names, colors, radii, tracks3,
                                 [traj.times[i] for i in idx], unit=lu,
                                 title=node.options.get("title") or traj.system.name,
                                 subtitle="%s, %s yr" % (traj.integrator, _fmt(traj.duration)),
                                 azimuth=az, elevation=el, zoom=zoom, style=style)
        else:
            animated_orbits_svg(names, tracks, colors, [traj.times[i] for i in idx], path,
                                title=node.options.get("title") or traj.system.name,
                                radii=radii)
        self.outputs.append(path)
        self.echo("wrote %s  (%d frames)" % (node.path, len(idx)))

    LOOK_DEFAULTS = {
        "star": ("#fff2cc", "#ff9c33"),
        "ice": ("#cfd8e0", "#6b7480"),
        "moon": ("#9a958d", "#5f5a53"),
        "gas": (None, None),
        "rocky": (None, None),
    }

    def scene_appearance(self, bodies):
        """Per-body appearance arrays for the 3D renderer."""
        looks, s1, s2, atmo, rings, spins, poles, lums = [], [], [], [], [], [], [], []
        for b in bodies:
            look = b.appearance()
            d1, d2 = self.LOOK_DEFAULTS.get(look, (None, None))
            looks.append(look)
            s1.append(b.surf1 or d1)
            s2.append(b.surf2 or d2)
            atmo.append(b.atmosphere)
            rings.append(b.rings)
            spins.append(b.rotation)
            poles.append(b.pole)
            if look == "star":
                lums.append(b.luminosity if b.luminosity else
                            stellar.ms_luminosity(b.mass) if b.mass > 0 else 1.0)
            else:
                lums.append(0.0)
        return looks, s1, s2, atmo, rings, spins, poles, lums

    def do_view(self, node):
        path = self.path_for(node.path)
        _ensure_dir(path)
        if not path.lower().endswith((".html", ".htm")):
            self.fail("`view` writes an interactive 3D scene; give a .html file name", node,
                      hint="e.g. view orbits into \"scene.html\"")
        az, el, zoom, style = self.camera_opts(node, default_az=40.0, default_el=14.0)
        trail = int(self.q(node.options["trail"], DIMLESS, "trail", node)) \
            if "trail" in node.options else 400

        if node.kind == "cluster" or (node.kind == "orbits" and self.run is None
                                      and self.populations):
            pop, name = self.population_for(node)
            pc = lookup_unit("pc")[0]
            width = len(str(len(pop.masses)))
            names = ["%s_%0*d" % (pop.name, width, i + 1) for i in range(len(pop.masses))]
            cols, lums = [], []
            for m in pop.masses:
                phase, lum, rad, teff, mm = stellar.state_at(m, pop.age)
                cols.append(_teff_color(teff if teff > 0 else 3000.0))
                lums.append(max(lum, 1e-4))
            radii = [max(stellar.ms_radius(m) * RSUN / pc, 1e-9) for m in pop.masses]
            scene = build_scene(
                names, cols, radii, [0.0],
                [[tuple(c / pc for c in p) for p in pop.positions]],
                kinds=["star"] * len(names), luminosities=lums, surf1=cols,
                unit="pc", time_unit="Myr",
                title=node.options.get("title") or name,
                subtitle="%d stars, age %s Myr" % (len(names), _fmt(pop.age / 1e6, 4)),
                trail=0, azimuth=az, elevation=el, focus=0)
            write_scene_html(path, scene)
            self.outputs.append(path)
            self.echo("wrote %s  (interactive 3D: %d stars)" % (node.path, len(names)))
            return

        if node.kind in ("planet", "world", "globe"):
            return self.view_planet(node, path, az, el)
        traj = self.need_run(node, "`view`")
        if node.kind != "orbits":
            self.fail("`view` understands `orbits` and `cluster`", node)
        lu = traj.system.units.get("length", "AU")
        tu = traj.system.units.get("time", "yr")
        lf, tf = lookup_unit(lu)[0], lookup_unit(tu)[0]
        names = node.subjects or traj.names
        bodies = [traj.system.by_name(n) for n in names]
        if any(b is None for b in bodies):
            self.fail("no such body in the simulated system", node)
        nb = len(names)
        cap = max(2, min(1500, int(220000 / max(nb, 1))))
        want = int(self.q(node.options["frames"], DIMLESS, "frames", node)) \
            if "frames" in node.options else 720
        target = max(2, min(want, cap, len(traj)))
        step = max(1, len(traj) // target)
        idx = list(range(0, len(traj), step))
        keys = [traj.body_index(n) for n in names]
        frames = [[tuple(c / lf for c in traj.pos[i][k]) for k in keys] for i in idx]
        looks, s1, s2, atmo, rings, spins, poles, lums = self.scene_appearance(bodies)
        xaxes = [b.xaxis for b in bodies]
        phases = [b.phase0 for b in bodies]
        maps = [b.map for b in bodies]
        cloudy = [b.cloudy for b in bodies]
        focus = 0
        best = -1.0
        for j, b in enumerate(bodies):
            if looks[j] != "star" and (b.radius or 0) > best:
                best, focus = (b.radius or 0), j
        scene = build_scene(
            names, [traj.colors[k] for k in keys],
            [(traj.radii[k] or 0.0) / lf for k in keys],
            [traj.times[i] / tf for i in idx], frames,
            kinds=looks, surf1=s1, surf2=s2, atmospheres=atmo,
            rings=rings, spins=[sp / tf for sp in spins], poles=poles,
            xaxes=xaxes, phases=phases, maps=maps, cloudy=cloudy,
            worlds=[self.world_render(b) for b in bodies],
            luminosities=lums, unit=lu, time_unit=tu,
            title=node.options.get("title") or traj.system.name,
            subtitle="%s, %s %s" % (traj.integrator, _fmt(traj.duration / tf), tu),
            trail=trail, azimuth=az, elevation=el, focus=focus)
        write_scene_html(path, scene)
        self.outputs.append(path)
        self.echo("wrote %s  (interactive 3D: %d bodies, %d frames - drag to orbit)"
                  % (node.path, nb, len(idx)))

    # -- reports -------------------------------------------------------
    def do_report(self, node):
        kind = node.kind
        if kind in ("energy_drift", "energy"):
            traj = self.need_run(node, "`report energy`")
            e0, e1 = traj.energy[0], traj.energy[-1]
            self.echo("energy [%s, dt = %s yr]" % (traj.integrator, _fmt(traj.dt)))
            self.echo("  initial      %s Msun AU^2/yr^2" % _fmt(e0, 10))
            self.echo("  final        %s Msun AU^2/yr^2" % _fmt(e1, 10))
            self.echo("  max drift    %.3e  (relative%s)"
                      % (traj.energy_drift(),
                         ", measured between collisions" if traj.collisions else ""))
            if traj.collisions:
                self.echo("  mergers      %+s Msun AU^2/yr^2 across %d merger%s"
                          % (_fmt(traj.merger_energy_change, 6), len(traj.collisions),
                             "" if len(traj.collisions) == 1 else "s"))
                self.echo("               (merging conserves mass and momentum "
                          "exactly, energy only approximately)")
            self.echo("  final drift  %.3e" % (abs((e1 - e0) / e0) if e0 else abs(e1 - e0)))
        elif kind == "momentum" or kind == "angular_momentum":
            traj = self.need_run(node, "`report momentum`")
            p = nbody.linear_momentum(traj.vel[-1], traj.masses_at(-1))
            l0 = nbody.angular_momentum(traj.pos[0], traj.vel[0], traj.masses_at(0))
            l1 = nbody.angular_momentum(traj.pos[-1], traj.vel[-1], traj.masses_at(-1))
            self.echo("momentum")
            self.echo("  linear (final)    (%s)" % ", ".join(_fmt(c, 4) for c in p))
            self.echo("  angular (initial) (%s)" % ", ".join(_fmt(c, 8) for c in l0))
            self.echo("  angular (final)   (%s)" % ", ".join(_fmt(c, 8) for c in l1))
            dl = math.sqrt(sum((a - b) ** 2 for a, b in zip(l0, l1)))
            n0 = math.sqrt(sum(c * c for c in l0)) or 1.0
            self.echo("  |dL| / |L0|       %.3e" % (dl / n0))
        elif kind == "elements":
            traj = self.need_run(node, "`report elements`")
            names = node.subjects or [b for b in traj.names
                                      if b != traj.system.primary().name]
            when = self.q(node.options["at"], TIME, "time", node) if "at" in node.options else None
            i = len(traj) - 1 if when is None else min(
                range(len(traj)), key=lambda j: abs(traj.times[j] - when))
            rows = []
            for name in names:
                k = traj.body_index(name)
                about, host_idx = self.host(traj, name)
                mu, r, v = self.relative_state(traj, k, host_idx, i)
                el = kepler.state_to_elements(mu, r, v)
                rows.append([name, about, _fmt(el["a"], 8), _fmt(el["e"], 5),
                             _fmt(el["i"] / DEG, 5), _fmt(el["node"] / DEG, 5),
                             _fmt(el["peri"] / DEG, 5), _fmt(el["period"], 6)])
            self.echo("osculating elements at t = %s yr" % _fmt(traj.times[i]))
            self.echo(_table(rows, ["body", "about", "a[AU]", "e", "i[deg]",
                                    "node[deg]", "peri[deg]", "P[yr]"]))
        elif kind in ("summary", "bodies", "system"):
            self.report_summary(node)
        elif kind in ("star", "stars"):
            self.report_star(node)
        elif kind in ("planet", "planets", "world", "worlds", "interior"):
            self.report_planet(node)
        elif kind == "population":
            self.report_population(node)
        elif kind in ("chaos", "megno", "lyapunov"):
            self.report_chaos(node)
        elif kind in ("resonance", "resonances", "commensurabilities"):
            self.report_resonances(node)
        elif kind in ("stability", "amd"):
            self.report_stability(node)
        elif kind in ("cluster", "clusters"):
            if node.subjects and node.subjects[0].lower() in self.populations:
                self.report_population(node)
            else:
                self.report_cluster(node)
        elif kind in ("tides", "tidal"):
            self.report_tides(node)
        elif kind in ("forces", "force", "model"):
            self.report_forces(node)
        elif kind in ("inclination", "inclinations", "orientation", "planes"):
            self.report_inclinations(node)
        elif kind == "transits":
            events = self.obs.get("transits")
            if events is None:
                self.fail("`report transits` needs an `observe transits` statement first", node)
            self.echo("transits (%d)" % len(events))
            self.echo(_table([[e["planet"], _fmt(e["mid"], 8),
                               _fmt(e["duration"] * 365.25 * 24, 4),
                               "%.1f" % (e["depth"] * 1e6), "%.3f" % e["impact_parameter"]]
                              for e in events],
                             ["planet", "mid[yr]", "duration[h]", "depth[ppm]", "b"]))
        elif kind == "observer":
            o = self.observer
            self.echo("observer: direction (%s), limb darkening u1=%s u2=%s"
                      % (", ".join(_fmt(c, 4) for c in o.direction), _fmt(o.u1), _fmt(o.u2)))
            if o.distance:
                self.echo("  distance %s pc (%s ly): 1 AU subtends %s mas"
                          % (_fmt(o.distance / 206264.806, 5),
                             _fmt(o.distance / 63241.077, 5), _fmt(1.0 / o.distance / MAS, 5)))
        else:
            self.fail("don't know how to report %r" % kind, node,
                      hint="report summary | energy drift | momentum | elements | "
                           "inclinations | chaos | resonances | stability | "
                           "cluster | forces | tides | transits | star X | planet X | "
                           "population X")

    def final_elements(self, traj, index=-1):
        """(name, mass, a, e, i, period, peri, mean longitude) about the primary."""
        i = index if index >= 0 else len(traj) - 1
        primary = traj.system.primary()
        pk = traj.body_index(primary.name)
        out = []
        for name in traj.names:
            if name == primary.name:
                continue
            k = traj.body_index(name)
            mu = G * (primary.mass + traj.masses[k])
            r = tuple(traj.pos[i][k][j] - traj.pos[i][pk][j] for j in range(3))
            v = tuple(traj.vel[i][k][j] - traj.vel[i][pk][j] for j in range(3))
            el = kepler.state_to_elements(mu, r, v)
            lam = (el["node"] + el["peri"] + el["anomaly"]) % (2 * math.pi) \
                if math.isfinite(el["anomaly"]) else float("nan")
            out.append({"name": name, "mass": traj.masses[k], "a": el["a"],
                        "e": el["e"], "i": el["i"], "period": el["period"],
                        "peri": el["node"] + el["peri"], "lam": lam,
                        "node": el["node"]})
        out.sort(key=lambda d: d["a"])
        return primary, out

    def report_chaos(self, node):
        sysdef = self.system
        if sysdef is None:
            self.fail("`report chaos` needs a system", node)
        if "over" in node.options:
            duration = self.q(node.options["over"], TIME, "chaos span", node)
        elif self.run is not None:
            duration = self.run.duration
        else:
            self.fail("how long for? add `over 10000 yr`", node)
        if "step" in node.options:
            dt = self.q(node.options["step"], TIME, "step", node)
        elif self.run is not None and not self.run.adaptive:
            dt = self.run.dt
        else:
            dt = duration / 200000.0
        try:
            res = anal.megno(sysdef, duration, dt)
        except PhysicsError as exc:
            self.fail(exc.message, node, hint=exc.hint, cls=PhysicsError)
        self.obs["megno"] = res
        self.echo("chaos indicator (MEGNO, %s yr at dt = %s yr)"
                  % (_fmt(duration), _fmt(dt)))
        self.echo("  MEGNO          %s   (2 means regular, growing means chaotic)"
                  % _fmt(res["final"], 5))
        if res["chaotic"]:
            self.echo("  Lyapunov time  %s yr" % _fmt(res["lyapunov_time"], 5))
            self.echo("  verdict        chaotic - predictability is lost after a "
                      "few Lyapunov times")
        else:
            self.echo("  verdict        regular over this span")

    def report_resonances(self, node):
        traj = self.need_run(node, "`report resonances`")
        primary, els = self.final_elements(traj)
        periods = [e["period"] for e in els]
        names = [e["name"] for e in els]
        found = anal.find_resonances(periods, names)
        if not found:
            self.echo("no low-order period commensurabilities among %d bodies"
                      % len(names))
            return
        self.echo("period commensurabilities about %s (measured over %s yr)"
                  % (primary.name, _fmt(traj.duration)))
        rows = []
        for r in found:
            angles = self.resonant_angle_series(traj, r)
            amp = anal.libration_amplitude(angles) if angles else float("nan")
            if traj.duration < 5.0 * max(periods):
                libr = "span too short"
            else:
                libr = "librates" if amp < 2.7 else "circulates"
            rows.append([r["inner"], r["outer"], "%d:%d" % (r["p"], r["q"]),
                         str(r["order"]), "%.4f" % r["ratio"],
                         "%+.2f%%" % (100 * r["offset"]),
                         "%.0f deg" % math.degrees(amp) if amp == amp else "-",
                         libr])
        self.echo(_table(rows, ["inner", "outer", "ratio", "order", "P_out/P_in",
                                "offset", "libration", "angle"]))

    def resonant_angle_series(self, traj, res, limit=400):
        """phi = p*lam_out - q*lam_in - (p-q)*varpi_in, through the run."""
        primary = traj.system.primary()
        pk = traj.body_index(primary.name)
        ki = traj.body_index(res["inner"])
        ko = traj.body_index(res["outer"])
        step = max(1, len(traj) // limit)
        angles = []
        for idx in range(0, len(traj), step):
            els = {}
            for k in (ki, ko):
                mu = G * (primary.mass + traj.masses[k])
                r = tuple(traj.pos[idx][k][j] - traj.pos[idx][pk][j] for j in range(3))
                v = tuple(traj.vel[idx][k][j] - traj.vel[idx][pk][j] for j in range(3))
                els[k] = kepler.state_to_elements(mu, r, v)
            a_in, a_out = els[ki], els[ko]
            if not (math.isfinite(a_in["anomaly"]) and math.isfinite(a_out["anomaly"])):
                continue
            lam_in = a_in["node"] + a_in["peri"] + a_in["anomaly"]
            lam_out = a_out["node"] + a_out["peri"] + a_out["anomaly"]
            angles.append(anal.resonant_angle(res["p"], res["q"], lam_in, lam_out,
                                              a_in["node"] + a_in["peri"]))
        return angles

    def report_stability(self, node):
        traj = self.need_run(node, "`report stability`")
        primary, els = self.final_elements(traj)
        if len(els) < 2:
            self.fail("stability needs at least two bodies orbiting %s"
                      % primary.name, node)
        planets = [(e["name"], e["mass"], e["a"], e["e"], e["i"]) for e in els]
        total, pairs = anal.amd_stability(primary.mass, planets)
        self.echo("secular stability about %s   (total AMD = %s)"
                  % (primary.name, _fmt(total, 5)))
        rows = []
        for p in pairs:
            rows.append([p["inner"], p["outer"], "%.4f" % p["alpha"],
                         "%.1f" % p["hill"],
                         "%.3g" % p["critical"], "%.3g" % p["beta"],
                         "AMD stable" if p["stable"] else "AMD unstable"])
        self.echo(_table(rows, ["inner", "outer", "a_in/a_out", "Hill sep",
                                "C_crit", "beta", "verdict"]))
        self.echo("  Hill separation is in mutual Hill radii: a pair needs about "
                  "3.5 to be")
        self.echo("  Hill stable and roughly 10 to survive indefinitely. beta < 1 "
                  "means the")
        self.echo("  system's angular momentum deficit cannot bring the pair to "
                  "crossing orbits.")
        if any(not p["stable"] for p in pairs):
            self.echo("  AMD is a sufficient condition, not a necessary one: it "
                      "assumes secular")
            self.echo("  dynamics and knows nothing about resonances, which can "
                      "protect a chain")
            self.echo("  it calls unstable. `report resonances` is the other half "
                      "of the answer.")

    def report_cluster(self, node):
        traj = self.need_run(node, "`report cluster`")
        pos, vel = traj.active_rows(traj.pos[-1]), traj.active_rows(traj.vel[-1])
        masses = traj.active_rows(traj.masses)
        soft2 = traj.softening ** 2
        pc = lookup_unit("pc")[0]
        q = anal.virial_ratio(pos, vel, masses, soft2)
        lag = anal.lagrangian_radii(pos, masses)
        seg = anal.mass_segregation(pos, masses)
        esc = anal.escapers(pos, vel, masses, soft2)
        rh = lag.get(0.5, 0.0)
        self.echo("cluster diagnostics at t = %s yr" % _fmt(traj.times[-1]))
        self.echo("  bodies          %d, total mass %s Msun" % (len(masses),
                                                                _fmt(sum(masses), 6)))
        self.echo("  virial ratio    %s   (internal motion; 1.0 is equilibrium)"
                  % _fmt(q, 4))
        self.echo("  half-mass r     %s pc" % _fmt(rh / pc, 4))
        self.echo("  relaxation t    %s Myr"
                  % _fmt(anal.half_mass_relaxation(len(masses), sum(masses), rh) / 1e6, 4))
        self.echo("  unbound         %d (%.1f%%)" % (len(esc),
                                                     100.0 * len(esc) / max(len(masses), 1)))
        self.echo(_table([["%.0f%%" % (f * 100), _fmt(r / pc, 4)]
                          for f, r in sorted(lag.items())],
                         ["mass fraction", "radius [pc]"]))
        self.echo("  mass segregation")
        self.echo(_table([[str(s["shell"]), str(s["n"]),
                           "%.3f-%.3f" % (s["r_min"] / pc, s["r_max"] / pc),
                           _fmt(s["mean_mass"], 4), _fmt(s["max_mass"], 4)]
                          for s in seg],
                         ["shell", "n", "r range [pc]", "mean M", "max M"],
                         indent="    "))

    def _linear_rate(self, times, values):
        n = len(times)
        if n < 3:
            return 0.0
        mx = sum(times) / n
        my = sum(values) / n
        den = sum((t - mx) ** 2 for t in times)
        if den == 0:
            return 0.0
        return sum((t - mx) * (v - my) for t, v in zip(times, values)) / den

    def report_tides(self, node):
        traj = self.need_run(node, "`report tides`")
        force = traj.force
        if not force or not force.tidal:
            self.fail("no body in this system raises tides", node,
                      hint="give one a `k2` and either a `q` or a `tidal_lag`")
        self.echo("equilibrium tides over %s yr" % _fmt(traj.duration))
        au_cm = AU_M * 100.0
        for slot, (i, k2, radius, lag, quality, alpha) in enumerate(force.tidal):
            name = traj.names[i]
            period = force.spin_period(slot)
            body = traj.system.bodies[i]
            start = body.rotation or float("inf")
            self.echo("  %s: k2 = %s, %s, moment factor %s"
                      % (name, _fmt(k2, 4),
                         ("Q = %s" % _fmt(quality, 4)) if quality
                         else ("lag = %s s" % _fmt(lag * YR_S, 4)),
                         _fmt(alpha, 3)))
            self.echo("    spin period  %s h -> %s h"
                      % (_fmt(start * 365.25 * 24, 7), _fmt(period * 365.25 * 24, 7)))
            rows = []
            # the tide that matters is the one raised by the body it orbits (or,
            # for the primary itself, the ones raised by what orbits it)
            others = [k for k in range(len(traj.names)) if k != i]
            heavier = [k for k in others if traj.masses[k] > traj.masses[i]]
            if heavier:
                partners = [max(heavier, key=lambda k: traj.masses[k])]
            else:
                partners = others
            for k in partners:
                name_j = traj.names[k]
                orbiter = name_j if traj.masses[k] <= traj.masses[i] else name
                about = name if orbiter == name_j else name_j
                try:
                    a_s, _ = self.element_series(traj, orbiter, "a")
                    e_s, _ = self.element_series(traj, orbiter, "e")
                except (PhysicsError, RuntimeError_):
                    continue
                da = self._linear_rate(traj.times, a_s)
                de = self._linear_rate(traj.times, e_s)
                # Hut (1981) rates for the tide raised on this body, with the
                # same lag the force model uses: dt = 1/(Q f), f = max(2|W - n|, n)
                a, e = a_s[-1], min(max(e_s[-1], 0.0), 0.99)
                mu = G * (traj.masses[i] + traj.masses[k])
                n = math.sqrt(mu / a ** 3) if a > 0 else 0.0
                omega = 2 * math.pi / period if period and math.isfinite(period) else 0.0
                tau = lag or (1.0 / (quality * max(2.0 * abs(omega - n), n))
                              if quality and n else 0.0)
                pred_a = pred_e = 0.0
                if tau and a > 0 and traj.masses[i] > 0:
                    e2 = e * e
                    f1 = 1 + 31 / 2 * e2 + 255 / 8 * e2 ** 2 + 185 / 16 * e2 ** 3 + 25 / 64 * e2 ** 4
                    f2 = 1 + 15 / 2 * e2 + 45 / 8 * e2 ** 2 + 5 / 16 * e2 ** 3
                    f3 = 1 + 15 / 4 * e2 + 15 / 8 * e2 ** 2 + 5 / 64 * e2 ** 3
                    f4 = 1 + 3 / 2 * e2 + 1 / 8 * e2 ** 2
                    base = (k2 * tau * n * n * traj.masses[k] / traj.masses[i]
                            * (radius / a) ** 5)
                    w = omega / n
                    pred_a = 6 * base * a * (f2 * (1 - e2) ** 1.5 * w - f1) / (1 - e2) ** 7.5
                    pred_e = 27 * base * e * (11 / 18 * f4 * (1 - e2) ** 1.5 * w - f3) \
                        / (1 - e2) ** 6.5
                t_a = abs(a / pred_a) if pred_a else float("inf")
                t_e = abs(e / pred_e) if pred_e and e > 0 else float("inf")
                rows.append(["%s about %s" % (orbiter, about),
                             "%+.4g" % (pred_a * au_cm), _fmt(t_a / 1e9, 4),
                             "%+.3g" % pred_e, _fmt(t_e / 1e9, 4),
                             "%+.4g" % (da * au_cm), "%+.3g" % de])
            if rows:
                self.echo(_table(rows, ["orbit", "tidal da/dt [cm/yr]", "t_a [Gyr]",
                                        "tidal de/dt [1/yr]", "t_e [Gyr]",
                                        "run da/dt", "run de/dt"], indent="    "))
        self.echo("  (tidal: orbit-averaged Hut 1981 rates for the tide raised on each "
                  "body; run: the drift\n   measured in the simulation from every force. "
                  "They differ when other planets\n   perturb the orbit, when the run is "
                  "short, or near synchronous rotation on an\n   eccentric orbit, where "
                  "a Q-lag that follows the local orbital rate matters)")

    def report_forces(self, node):
        traj = self.run
        if traj is None or traj.force is None:
            sysdef = self.system
            if sysdef is None:
                self.fail("nothing to describe yet", node)
            force = nbody.build_force(sysdef, 0.0, sysdef.relativity, sysdef.potentials)
        else:
            force = traj.force
        self.echo("force model: " + force.describe())
        if traj is not None:
            self.echo("  integrator     %s%s" % (traj.integrator,
                                                 ", tol %.0e" % traj.tolerance
                                                 if traj.tolerance else ""))
            self.echo("  steps          %d (%d rejected), %d force evaluations"
                      % (traj.steps, traj.rejected, traj.evaluations))
            if traj.encounters:
                self.echo("  encounters     %d, %d steps handed to the adaptive "
                          "integrator" % (traj.encounters, traj.encounter_steps))
            if traj.closest_hill < 1e6:
                self.echo("  closest pass   %.2f mutual Hill radii" % traj.closest_hill)
            self.echo("  energy drift   %.3e" % traj.energy_drift())

    def report_inclinations(self, node):
        traj = self.need_run(node, "`report inclinations`")
        names = node.subjects or [b for b in traj.names
                                  if b != traj.system.primary().name]
        rows = []
        normals = {}
        for name in names:
            k = traj.body_index(name)
            normal, about = self.orbit_normal(traj, name)
            normals[name] = normal
            mu, r, v = self.relative_state(traj, k, self.host(traj, name)[1], len(traj) - 1)
            el = kepler.state_to_elements(mu, r, v)
            rows.append([name, about, _fmt(el["i"] / DEG, 5), _fmt(el["node"] / DEG, 5),
                         "(%s)" % ", ".join(_fmt(c, 4) for c in normal)])
        self.echo("orbit orientation at t = %s yr "
                  "(i measured from the x-y plane = the plane of the sky)"
                  % _fmt(traj.times[-1]))
        self.echo(_table(rows, ["body", "about", "i[deg]", "node[deg]", "orbit normal"]))
        if 2 <= len(names) <= 8:
            self.echo("  mutual inclinations [deg]")
            head = [""] + list(names)
            matrix = []
            for a in names:
                row = [a]
                for b in names:
                    if a == b:
                        row.append("-")
                        continue
                    d = sum(x * y for x, y in zip(normals[a], normals[b]))
                    row.append(_fmt(math.degrees(math.acos(max(-1.0, min(1.0, d)))), 4))
                matrix.append(row)
            self.echo(_table(matrix, head, indent="    "))

    def report_summary(self, node):
        sysdef = self.system
        if sysdef is None:
            self.fail("nothing to summarise yet", node)
        self.echo("system: %s" % sysdef.name)
        self.echo("  bodies %d, total mass %s Msun, frame %s"
                  % (len(sysdef.bodies), _fmt(sysdef.total_mass, 8), sysdef.frame))
        if sysdef.ephemeris:
            self.echo("  epoch  %s (JPL Horizons)" % (sysdef.epoch_label or
                                                      sysdef.ephemeris[1]))
        if sysdef.archive:
            self.echo("  source NASA Exoplanet Archive, host %s"
                      % sysdef.archive["host"])
        rows = []
        for b in sysdef.bodies[:60]:
            rows.append([b.name, _fmt(b.mass, 6),
                         _fmt(b.radius / lookup_unit("Rsun")[0], 4) if b.radius else "-",
                         "(%s)" % ", ".join(_fmt(c, 4) for c in b.position),
                         "(%s)" % ", ".join(_fmt(c, 4) for c in b.velocity)])
        self.echo(_table(rows, ["body", "mass[Msun]", "radius[Rsun]", "position[AU]",
                                "velocity[AU/yr]"]))
        if len(sysdef.bodies) > 60:
            self.echo("  ... and %d more" % (len(sysdef.bodies) - 60))
        oblate = [b for b in sysdef.bodies if b.j2]
        if oblate:
            self.echo("  oblate: " + ", ".join(
                "%s (J2 = %s, pole (%s))"
                % (b.name, _fmt(b.j2, 5), ", ".join(_fmt(c, 3) for c in b.pole))
                for b in oblate))
        if self.run is not None:
            traj = self.run
            self.echo("last run: %s, %s yr, dt %s yr, %d snapshots, energy drift %.2e"
                      % (traj.integrator, _fmt(traj.duration), _fmt(traj.dt), len(traj),
                         traj.energy_drift()))

    def report_star(self, node):
        names = node.subjects or list(self.stars)
        if not names:
            self.fail("no stars declared; add `star Vega { mass 2.1 Msun }`", node)
        age_opt = self.q(node.options["at"], TIME, "age", node) if "at" in node.options else None
        rows = []
        for nm in names:
            star = self.stars.get(nm.lower())
            if star is None:
                self.fail("no star named %r" % nm, node)
            age = age_opt if age_opt is not None else star.age
            phase, lum, rad, teff, mass = stellar.state_at(star.mass, age)
            rows.append([star.name, _fmt(star.mass, 4), _fmt(age / 1e6, 5), phase,
                         _fmt(lum, 5), _fmt(rad, 5), _fmt(teff, 5),
                         stellar.spectral_type(teff) if teff > 0 else "-",
                         _fmt(stellar.ms_lifetime(star.mass) / 1e6, 5)])
        self.echo("stars (approximate analytic tracks)")
        self.echo(_table(rows, ["star", "M[Msun]", "age[Myr]", "phase", "L[Lsun]",
                                "R[Rsun]", "Teff[K]", "type", "t_MS[Myr]"]))

    def report_population(self, node):
        pop, name = self.population_for(node)
        ms = pop.masses
        mtot = sum(ms)
        self.echo("population: %s" % name)
        self.echo("  stars        %d" % len(ms))
        self.echo("  IMF          %s   mass range %s - %s Msun"
                  % (pop.imf, _fmt(min(ms), 3), _fmt(max(ms), 4)))
        self.echo("  total mass   %s Msun (mean %s Msun)" % (_fmt(mtot, 6), _fmt(mtot / len(ms), 4)))
        self.echo("  age          %s Myr" % _fmt(pop.age / 1e6, 5))
        counts = {}
        for m in ms:
            phase, lum, rad, teff, mm = stellar.state_at(m, pop.age)
            counts[phase] = counts.get(phase, 0) + 1
        self.echo("  phases       " + ", ".join("%s %d" % (k, v) for k, v in
                                                sorted(counts.items(), key=lambda kv: -kv[1])))
        if pop.age > 0:
            alive = [m for m in ms if stellar.ms_lifetime(m) > pop.age]
            self.echo("  turn-off     %s Msun (most massive survivor in this draw: %s Msun)"
                      % (_fmt(stellar.turnoff_mass(pop.age), 4),
                         _fmt(max(alive), 4) if alive else "none"))
        if pop.radius:
            rh = stellar.half_mass_radius(pop.positions, ms)
            pc = lookup_unit("pc")[0]
            self.echo("  scale radius %s pc, half-mass radius %s pc"
                      % (_fmt(pop.radius / pc, 4), _fmt(rh / pc, 4)))
            self.echo("  crossing t   %s Myr, relaxation t %s Myr"
                      % (_fmt(stellar.crossing_time(mtot, rh) / 1e6, 4),
                         _fmt(stellar.relaxation_time(len(ms), mtot, rh) / 1e6, 4)))


class _FakeNode:
    """Just enough of a CollectStmt for the row writer."""

    def __init__(self, path):
        self.path = path


_SWEEP_JOB = None
_FIT_JOB = None


def _fit_worker(theta):
    """One model run of a `fit`, in a forked child."""
    try:
        return _FIT_JOB._fit_log_post(theta)
    except Exception:                                       # pragma: no cover
        return float("-inf")


def _sweep_worker(item):
    """One trial, in a forked child. Returns rows rather than writing files."""
    index, value = item
    interp, node = _SWEEP_JOB
    interp._assign(node, value)
    interp.run = None
    interp.obs = {}
    interp._metric_cache = {}
    interp.collect_buffer = []
    interp.loop_depth = 1
    interp.quiet = True          # the parent prints what the trial printed
    interp.trial_key, interp._rng = index, None
    interp.random_used = False
    lines_before = len(interp.lines)
    error = None
    try:
        for stmt in node.body:
            interp.exec_stmt(stmt)
    except IBScriptError as exc:
        error = exc.message
        interp.run = None
        interp._metric_cache = {}
        interp._collect_failure(node.body)
    except Exception as exc:                            # pragma: no cover
        error = str(exc)
    printed = [ln for ln in interp.lines[lines_before:]]
    return index, list(interp.collect_buffer), printed, error, interp.random_used


_KMS = 1e3 * YR_S / AU_M          # 1 km/s in AU/yr
_NEWTON = lookup_unit("N")[0]      # 1 N in Msun AU/yr^2


def units_G0():
    from .physics.spacecraft import G0
    return G0


def _cell(v):
    return v if isinstance(v, str) else "%.10g" % v


_IMPACTS = {
    "graze_merge": "grazed and merged with",
    "partial_accretion": "accreted part of",
    "erosion": "was eroded by",
    "super_catastrophic": "was shattered by",
    "hit_and_run": "was hit and run by",
}


def _describe_collision(c, bounces=1):
    kind = c.get("type", "merge")
    when = "at t = %s yr: " % _fmt(c["time"])
    speed = "impact speed %s AU/yr" % _fmt(c["speed"], 4)
    if kind == "merge":
        return ("collision %s%s absorbed %s (now %s Msun, %s)"
                % (when, c["kept"], c["absorbed"], _fmt(c["mass"], 5), speed))
    if kind == "bounce":
        if bounces > 1:
            return ("%d bounces between %s and %s from t = %s yr, the first at %s"
                    % (bounces, c["kept"], c["absorbed"], _fmt(c["time"]), speed))
        return "bounce %s%s and %s, %s" % (when, c["kept"], c["absorbed"], speed)
    bits = ["%s left with %s Msun" % (c["kept"], _fmt(c["mass"], 5))]
    if c.get("second"):
        bits.append("%s with %s" % (c["absorbed"], _fmt(c["second"], 5)))
    if c.get("fragments"):
        bits.append("%d fragments of %s Msun" % (c["fragments"],
                                                 _fmt(c["fragment_mass"], 3)))
    if "escape_speed" in c:
        speed += " = %s v_esc" % _fmt(c["speed"] / c["escape_speed"], 3)
    return ("collision %s%s %s %s (%s; %s)"
            % (when, c["kept"], _IMPACTS.get(kind, kind), c["absorbed"],
               ", ".join(bits), speed))


def _append_run(traj, more):
    """Fold the run `more`, which started where `traj` ended, into `traj`.

    `more` was built from the bodies still alive, so its body k is
    traj.active[k]; bodies merged away earlier follow whatever absorbed them.
    """
    off = len(traj.energy) - 1
    to_full = list(traj.active)                 # more's index -> traj's index
    # bodies the new run made (collision fragments) join the end of the list,
    # sitting on their parent in every snapshot from before they existed
    for k in range(len(to_full), len(more.names)):
        b = more.born[k]
        full = traj.add_body(more.names[k], more.masses[k], more.radii[k],
                             more.colors[k], to_full[b["from"]], b["time"])
        traj.born[full]["snapshot"] = b["snapshot"] + off
        traj.born[full]["from"] = to_full[b["from"]]
        to_full.append(full)

    def widen(rows):
        full = [None] * len(traj.names)
        for k, row in enumerate(rows):
            full[to_full[k]] = row
        for k in range(len(full)):
            j = k
            while full[j] is None:
                j = traj.gone[j]["into"]
            full[k] = full[j]
        return tuple(full)

    # the joining snapshot is the same state; take its energy as the new run
    # measured it, in case the forces changed, and measure drift from there
    traj.energy[off] = more.energy[0]
    traj.energy_breaks.append(off)
    traj.since.update({(to_full[k] if isinstance(k, int)
                        else tuple(sorted((to_full[k[0]], to_full[k[1]])))): t
                       for k, t in more.since.items()})
    for k, g in more.gone.items():              # mergers during the new run
        traj.gone[to_full[k]] = {"time": g["time"], "snapshot": g["snapshot"] + off,
                                 "into": to_full[g["into"]]}
    traj.times.extend(more.times[1:])
    traj.pos.extend(widen(r) for r in more.pos[1:])
    traj.vel.extend(widen(r) for r in more.vel[1:])
    traj.energy.extend(more.energy[1:])
    for c in more.collisions:
        c = dict(c)
        if c.get("snapshot") is not None:
            c["snapshot"] += off
        traj.collisions.append(c)
    for start, masses in more.mass_history[1:]:
        full = list(traj.masses_at(off))
        for k, m in enumerate(masses):
            full[to_full[k]] = m
        traj.mass_history.append((start + off, tuple(full)))
    for k, m in enumerate(more.masses):
        traj.masses[to_full[k]] = m
        traj.radii[to_full[k]] = more.radii[k]
    traj.active = [to_full[k] for k in more.active]
    traj.energy_breaks.extend(b + off for b in more.energy_breaks if b > 0)
    for attr in ("system", "force", "integrator", "dt", "tolerance", "stopped_at",
                 "duration", "requested_duration", "run_options", "oblate"):
        setattr(traj, attr, getattr(more, attr))
    for attr in ("steps", "evaluations", "wall_seconds", "rejected", "encounter_steps",
                 "encounters", "merger_energy_change", "checkpoints"):
        setattr(traj, attr, getattr(traj, attr) + getattr(more, attr))
    traj.closest_hill = min(traj.closest_hill, more.closest_hill)
    traj.notes.extend(n for n in more.notes if n not in traj.notes)
    traj.megno = traj.lyapunov = None
    return traj


def _statement_name(node):
    words = {"SimulateStmt": "simulate", "SystemDecl": "system", "ForStmt": "a sweep",
             "RecordStmt": "record", "PlotStmt": "plot", "ReportStmt": "report",
             "FunctionDef": "fn", "IncludeStmt": "include", "SeedStmt": "seed",
             "SystemTemplate": "system template", "ObserveStmt": "observe",
             "AnimateStmt": "animate", "ViewStmt": "view"}
    return words.get(type(node).__name__, type(node).__name__)


class Namespace:
    """What one `include "file" as name` defined."""

    def __init__(self, name, filename):
        self.name, self.filename = name, filename
        self.env, self.functions, self.templates = {}, {}, {}

    def contents(self):
        parts = []
        if self.functions:
            parts.append("functions: " + ", ".join(
                "%s.%s()" % (self.name, f) for f in sorted(self.functions)))
        if self.templates:
            parts.append("templates: " + ", ".join(
                "%s.%s" % (self.name, t.name) for t in self.templates.values()))
        if self.env:
            parts.append("variables: " + ", ".join(
                "%s.%s" % (self.name, v) for v in sorted(self.env)))
        return "%s defines %s" % (self.filename, "; ".join(parts) or "nothing")


class _ProbeTooLong(Exception):
    """Trying a function body at its definition is taking too long: give up."""


def _describe(v):
    """A value and what kind it is, for type errors."""
    if isinstance(v, Quantity):
        return "%s (%s)" % (v.display(), dims_label(v.dims))
    if isinstance(v, list):
        return "a list"
    if isinstance(v, str):
        return "text %r" % v
    return _show_value(v)


def _a(word):
    return "an" if word[:1].lower() in "aeiou" else "a"


def _show_value(v):
    if isinstance(v, Quantity):
        return v.display()
    if isinstance(v, list):
        return "[" + ", ".join(_show_value(x) for x in v) + "]"
    return str(v)


def _expr_text(node):
    """An expression written back out readably, for messages."""
    t = type(node)
    if t is A.Literal:
        v = node.value
        return '"%s"' % v if isinstance(v, str) else _show_value(v)
    if t is A.Name:
        return node.name
    if t is A.Attribute:
        return ".".join(node.path)
    if t is A.Call:
        return "%s(%s)" % (node.func, ", ".join(_expr_text(a) for a in node.args))
    if t is A.Unary:
        return node.op + _expr_text(node.operand)
    if t is A.Binary:
        return "%s %s %s" % (_wrap(node.left), node.op, _wrap(node.right))
    if t is A.Logical:
        if node.op == "not":
            return "not " + _wrap(node.left)
        return "%s %s %s" % (_wrap(node.left), node.op, _wrap(node.right))
    if t is A.VectorLit:
        return "(" + ", ".join(_expr_text(p) for p in node.parts) + ")"
    return "..."


def _wrap(node):
    text = _expr_text(node)
    return "(%s)" % text if isinstance(node, (A.Binary, A.Logical)) else text


class SnapshotView:
    """A stored snapshot of a finished run, shaped like a one-snapshot
    trajectory, so the current-state functions can be asked about it."""

    def __init__(self, traj, i):
        self._traj = traj
        self._i = i
        self.times = [traj.times[i]]
        self.pos = [traj.pos[i]]
        self.vel = [traj.vel[i]]

    def __getattr__(self, name):
        return getattr(self._traj, name)

    def current_energy(self):
        return self._traj.energy[self._i]


class _Const(A.Node):
    """An already-evaluated value standing in an expression tree."""

    def __init__(self, value):
        super().__init__()
        self.value = value


class _SortKey:
    def __init__(self, q):
        self.q = q

    def __lt__(self, other):
        return self.q < other.q


def _csv_cell(v):
    if isinstance(v, Quantity):
        return "%.10g" % v.value if not v.is_vector else ";".join("%.10g" % c for c in v.value)
    if isinstance(v, list):
        return ";".join(_csv_cell(x) for x in v)
    return str(v)


def _kind(v):
    if isinstance(v, list):
        return "a list"
    if isinstance(v, str):
        return "text (%r)" % v
    if isinstance(v, Quantity):
        return "a vector" if v.is_vector else "a number"
    return "a %s" % type(v).__name__


def _reason(exc):
    text = str(exc)
    return {"math domain error": "outside the function's domain",
            "math range error": "the result is too large"}.get(text, text)


def _expr_label(node):
    """A readable column name for a collected expression."""
    if isinstance(node, A.Name):
        return node.name
    if isinstance(node, A.Call):
        inner = ",".join(_expr_label(a) for a in node.args)
        return "%s(%s)" % (node.func, inner)
    if isinstance(node, A.Literal):
        return node.value if isinstance(node.value, str) else str(node.value)
    if isinstance(node, A.Attribute):
        return ".".join(node.path)
    if isinstance(node, A.Binary):
        return "%s%s%s" % (_expr_label(node.left), node.op, _expr_label(node.right))
    return "value"


def _hermite_extreme(r0, v0, r1, v1, h, sign):
    """The least (sign 1) or greatest (sign -1) |r| over one interval of
    length h, from the cubic Hermite curve through (r0, v0) and (r1, v1)."""
    def dist(u):
        u2, u3 = u * u, u * u * u
        h00, h10 = 2 * u3 - 3 * u2 + 1, u3 - 2 * u2 + u
        h01, h11 = -2 * u3 + 3 * u2, u3 - u2
        return math.sqrt(sum((h00 * r0[k] + h10 * h * v0[k] + h01 * r1[k]
                              + h11 * h * v1[k]) ** 2 for k in range(3)))
    us = [j / 32.0 for j in range(33)]
    ds = [sign * dist(u) for u in us]
    j = min(range(33), key=lambda q: ds[q])
    lo, hi = us[max(j - 1, 0)], us[min(j + 1, 32)]
    g = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = hi - g * (hi - lo), lo + g * (hi - lo)
    fa, fb = sign * dist(a), sign * dist(b)
    for _ in range(40):
        if fa < fb:
            hi, b, fb = b, a, fa
            a = hi - g * (hi - lo)
            fa = sign * dist(a)
        else:
            lo, a, fa = a, b, fb
            b = lo + g * (hi - lo)
            fb = sign * dist(b)
    return sign * min(ds[j], fa, fb)


def _replayable(traj):
    """Whether the run can be integrated again between two snapshots with
    its own force model: nothing changed the bodies along the way."""
    force = getattr(traj, "force", None)
    if force is None or traj.collisions or getattr(traj, "evolving", None) \
            or getattr(traj, "born", None):
        return False
    from .physics.spacecraft import Thrust
    if any(isinstance(e, Thrust) for e in getattr(force, "extras", ())):
        return False
    n = getattr(force, "n", None)
    return all(len(p) == n for p in (traj.pos[0], traj.pos[-1]))


def _replay_extreme(traj, i, ka, kb, sign):
    """Integrate the whole system again from snapshot i to i + 1 with IAS15,
    and find the extreme separation of ka and kb along the way."""
    from .physics.ias15 import IAS15
    from .physics.nbody import subset_force
    t0, t1 = traj.times[i], traj.times[i + 1]
    force = traj.force
    # massless bodies pull on nothing: leave out all but the two measured
    keep = [k for k in range(force.n)
            if force.masses[k] > 0.0 or k in (ka, kb) or k in force.light_sources]
    if len(keep) < force.n:
        sub = subset_force(force, keep)
        if sub is not None:
            force = sub
            ka, kb = keep.index(ka), keep.index(kb)
        else:
            keep = list(range(force.n))
    stepper = IAS15(force)
    stepper.begin([list(traj.pos[i][k]) for k in keep],
                  [list(traj.vel[i][k]) for k in keep], t0)

    def rel(pos, vel):
        return ([pos[ka][k] - pos[kb][k] for k in range(3)],
                [vel[ka][k] - vel[kb][k] for k in range(3)])
    r_prev, v_prev = rel(*stepper.state())
    best = sign * math.sqrt(sum(c * c for c in r_prev))
    t, nxt = t0, None
    for _ in range(100000):
        if t >= t1:
            break
        want = nxt or (t1 - t)
        used, nxt = stepper.step(min(want, t1 - t))
        t += used
        r_now, v_now = rel(*stepper.state())
        best = min(best, _hermite_extreme(r_prev, v_prev, r_now, v_now, used, sign))
        r_prev, v_prev = r_now, v_now
    return sign * best


def _extreme_separation(traj, ka, kb, closest=True):
    """The least (or greatest) distance between two bodies over a run.

    Snapshots alone miss what happens between them, by far more than a close
    approach is worth: two bodies passing at 10 km/s move 900,000 km in a
    day. Around every sampled extreme the relative motion is filled in by
    cubic Hermite interpolation from the snapshots either side; then the most
    promising of those intervals are integrated again, every body included,
    with IAS15, which follows the bend of a close encounter exactly.
    """
    pos, vel, times = traj.pos, traj.vel, traj.times
    n = len(pos)
    seps = [math.sqrt(sum((p[ka][k] - p[kb][k]) ** 2 for k in range(3))) for p in pos]
    best = min(seps) if closest else max(seps)
    if n < 2 or len(vel) != n or len(times) != n:
        return best
    sign = 1.0 if closest else -1.0

    def rel(i):
        return ([pos[i][ka][k] - pos[i][kb][k] for k in range(3)],
                [vel[i][ka][k] - vel[i][kb][k] for k in range(3)])
    candidates = {}
    for i in range(n):
        left = seps[i - 1] if i > 0 else None
        right = seps[i + 1] if i + 1 < n else None
        if any(x is not None and sign * x < sign * seps[i] for x in (left, right)):
            continue                  # not a sampled extreme
        for k in (i - 1, i):
            if 0 <= k < n - 1 and k not in candidates and times[k + 1] > times[k]:
                (r0, v0), (r1, v1) = rel(k), rel(k + 1)
                candidates[k] = _hermite_extreme(r0, v0, r1, v1, times[k + 1] - times[k],
                                                 sign)
    for d in candidates.values():
        if sign * d < sign * best:
            best = d
    if not closest or not candidates or not _replayable(traj):
        return best
    # the interpolation can be out by a few per cent in a strong encounter:
    # integrate again every interval that might hold the true minimum
    exact = None
    for k in sorted(candidates, key=lambda q: candidates[q]):
        if exact is not None and candidates[k] > 1.5 * exact:
            break
        try:
            d = _replay_extreme(traj, k, ka, kb, sign)
        except Exception:
            return best
        exact = d if exact is None else min(exact, d)
    return min(exact, min(seps)) if exact is not None else best


def _teff_color(teff):
    stops = [(2500, "#ff6b4a"), (3700, "#ff9d5c"), (5200, "#ffcf70"),
             (6000, "#fff3c4"), (7500, "#ffffff"), (10000, "#cfe3ff"),
             (30000, "#9bb8ff"), (60000, "#7d9dff")]
    if teff <= stops[0][0]:
        return stops[0][1]
    for (t0, c0), (t1, c1) in zip(stops, stops[1:]):
        if teff <= t1:
            f = (teff - t0) / (t1 - t0)
            return _mix(c0, c1, f)
    return stops[-1][1]


def _mix(c0, c1, f):
    a = [int(c0[i:i + 2], 16) for i in (1, 3, 5)]
    b = [int(c1[i:i + 2], 16) for i in (1, 3, 5)]
    return "#%02x%02x%02x" % tuple(int(round(a[i] + (b[i] - a[i]) * f)) for i in range(3))


def _ensure_dir(path):
    d = os.path.dirname(os.path.abspath(path))
    if d and not os.path.isdir(d):
        os.makedirs(d, exist_ok=True)


# --- public API ------------------------------------------------------------
def parse_override(text):
    """`a=1.2 AU` -> ("a", Quantity). The value is an IBScript expression; a
    bare word that is not a known name is taken as a string."""
    from .parser import Parser
    if "=" not in text:
        raise RuntimeError_("--set needs NAME=VALUE, e.g. --set a=1.2AU (got %r)" % text)
    name, value = text.split("=", 1)
    name, value = name.strip(), value.strip()
    if not name.replace("_", "a").isalnum() or name[0].isdigit():
        raise RuntimeError_("--set: %r is not a valid variable name" % name)
    try:
        p = Parser(value, "--set %s" % name)
        expr = p.expression()
        if p.peek().kind not in ("NEWLINE", "EOF"):
            raise RuntimeError_("--set %s: could not read %r as one value" % (name, value))
        return name, Interpreter(value, "--set %s" % name).eval(expr)
    except IBScriptError:
        if value and all(c.isalnum() or c in "_-. " for c in value):
            return name, value
        raise


def run_source(source, filename=None, out_dir=None, quiet=False, overrides=None):
    program = parse(source, filename)
    interp = Interpreter(source, filename, out_dir, quiet, overrides=overrides)
    interp.execute(program)
    for name in sorted(set(interp.overrides) - interp.overrides_used):
        interp.echo("note: --set %s was never used by the script" % name, force=True)
    interp.report_checks()
    return interp


def run_file(path, out_dir=None, quiet=False, overrides=None):
    with open(path, "r", encoding="utf-8") as fh:
        source = fh.read()
    return run_source(source, path, out_dir, quiet, overrides=overrides)


def check_source(source, filename=None):
    """Parse only - returns the AST, raises IBScriptError on a syntax problem.
    Files pulled in with `include` are parsed too, when they can be found."""
    program = parse(source, filename)
    _check_includes(program.statements, filename, [])
    return program


def _check_includes(statements, filename, stack):
    base = os.path.dirname(os.path.abspath(filename)) if filename and \
        not filename.startswith("<") else os.getcwd()
    for stmt in statements:
        if isinstance(stmt, A.IncludeStmt):
            path = os.path.normpath(os.path.join(base, stmt.path))
            if not os.path.exists(path) and os.path.exists(path + ".ibs"):
                path += ".ibs"
            if not os.path.exists(path) or path in stack:
                continue                   # reported properly when it runs
            with open(path, encoding="utf-8") as fh:
                inner = parse(fh.read(), path)
            _check_includes(inner.statements, path, stack + [path])
        for child in ([b for _, b in getattr(stmt, "branches", [])] +
                      [getattr(stmt, "otherwise", None) or [],
                       getattr(stmt, "body", None) if isinstance(stmt, A.ForStmt) else []]):
            if child:
                _check_includes(child, filename, stack)
