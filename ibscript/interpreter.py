"""The IBScript interpreter: walks the AST and does the astronomy."""
from __future__ import annotations

import csv
import math
import os

from . import ast_nodes as A
from . import catalog
from . import archive as _archive
from . import horizons as _horizons
from .charts import PALETTE, Figure, animated_orbits_svg
from .render3d import build_scene, has_texture as render_has_texture, write_scene_html
from .scene3d import Scene3D, animated_scene3d_svg
from .errors import IBScriptError, PhysicsError, RuntimeError_, UnitError
from .parser import parse
from .physics import analysis as anal
from .physics import kepler, nbody, observe as obsmod, potentials as pots, stellar
from .worlds import WorldsMixin
from .units import (ANGLE, DIMLESS, G, LENGTH, LSUN, LUMINOSITY, MASS, RSUN, TEMPERATURE,
                    TIME, VELOCITY, Quantity, as_quantity, cross, dot, is_unit, lookup_unit,
                    quantity, AU_M, YR_S)

DEG = math.pi / 180.0


# --- runtime objects -------------------------------------------------------
class Body:
    __slots__ = ("name", "mass", "radius", "position", "velocity", "color",
                 "luminosity", "temperature", "fixed", "j2", "pole",
                 "look", "surf1", "surf2", "atmosphere", "rings", "rotation", "tilt",
                 "horizons", "xaxis", "phase0", "map", "cloudy", "preset_name",
                 "beta", "k2", "tidal_q", "tidal_lag", "inertia_factor", "world")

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
        self.frame_explicit = False
        self.potentials = []
        self.archive = None
        self.ephemeris = None          # (source, epoch) once resolved
        self.epoch_label = None
        self.epoch_jd = 2451545.0      # J2000 unless an ephemeris says otherwise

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
        return best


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
    def __init__(self, source="", filename=None, out_dir=None, quiet=False):
        self.source = source
        self.filename = filename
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
        for stmt in program.statements:
            self.exec_stmt(stmt)
        return self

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
            A.CollectStmt: self.do_collect,
        }.get(type(node))
        if handler is None:
            self.fail("cannot execute %s" % type(node).__name__, node)
        try:
            return handler(node)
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
            return node.value
        if t is A.Name:
            key = node.name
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
        if t is A.Unary:
            v = self.eval(node.operand)
            return -v if node.op == "-" else v
        if t is A.Binary:
            return self.eval_binary(node)
        if t is A.Call:
            return self.eval_call(node)
        if t is A.Attribute:
            self.fail("%r cannot be used as a value here" % ".".join(node.path), node)
        self.fail("cannot evaluate %s" % t.__name__, node)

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
        try:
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
        except UnitError as exc:
            self.fail(exc.message, node, cls=UnitError)

    FUNCS1 = {
        "sqrt": math.sqrt, "exp": math.exp, "log": math.log, "ln": math.log,
        "log10": math.log10, "floor": math.floor, "ceil": math.ceil,
        "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh,
    }

    def eval_call(self, node):
        name = node.func
        args = [self.eval(a) for a in node.args]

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
            seps = [math.sqrt(sum((p[ka][k] - p[kb][k]) ** 2 for k in range(3)))
                    for p in traj.pos]
            return Quantity(min(seps) if name.startswith("min") else max(seps), LENGTH)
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
                       "min_separation, max_separation; planets: radius_of, "
                       "gravity_of, density_of, surface_temperature_of, j2_of, k2_of, "
                       "inertia_of, core_radius_of, central_pressure_of, ...")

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
        self.env[node.name] = self.eval(node.value)

    def do_print(self, node):
        parts = []
        for p in node.parts:
            if isinstance(p, A.InUnits):
                v = self.eval(p.expr)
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
            parts.append(v.display() if isinstance(v, Quantity) else str(v))
        self.echo(" ".join(parts), force=True)

    def do_for(self, node):
        if node.values:
            values = [self.eval(v) for v in node.values]
        else:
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
                values = [Quantity(start.value + span * k / (n - 1 if n > 1 else 1),
                                   start.dims) for k in range(n)]
            else:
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
        if not values:
            self.fail("the sweep range is empty", node)

        workers = 1
        if node.parallel is not None:
            workers = int(self.q(node.parallel, DIMLESS, "worker count", node))
        saved = self.env.get(node.name)
        had = node.name in self.env
        if not self.loop_depth:
            self.echo("sweep %s: %d runs from %s to %s"
                      % (node.name, len(values), values[0].display(),
                         values[-1].display()), force=True)
        if workers > 1 and not self.loop_depth:
            try:
                return self._sweep_parallel(node, values, workers, saved, had)
            except NotImplementedError as exc:
                self.echo("  %s; running in one process" % exc, force=True)
        self.loop_depth += 1
        failures = 0
        try:
            for k, value in enumerate(values):
                self.env[node.name] = value
                self._metric_cache = {}
                try:
                    for stmt in node.body:
                        self.exec_stmt(stmt)
                except IBScriptError as exc:
                    failures += 1
                    if failures <= 3:
                        self.echo("  %s = %s failed: %s"
                                  % (node.name, value.display(), exc.message),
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
            if had:
                self.env[node.name] = saved
            else:
                self.env.pop(node.name, None)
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
        if had:
            self.env[node.name] = saved
        else:
            self.env.pop(node.name, None)
        failures = 0
        for _index, rows, lines, error in results:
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

    def _collect_failure(self, body):
        for stmt in body:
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
            if isinstance(v, Quantity):
                values.append("%.10g" % v.value if not v.is_vector
                              else ";".join("%.10g" % c for c in v.value))
            else:
                values.append(str(v))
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
    def do_system(self, node):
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
            elif opt.key == "potential":
                sysdef.potentials.append(self.build_potential(opt))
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
                               "potential NAME { }, tides via a body's k2, "
                               "ephemeris horizons at \"YYYY-MM-DD\", "
                               "from population NAME, from archive \"HOST\"")
        for decl in node.bodies:
            sysdef.bodies.append(self.build_body(decl, sysdef))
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
        return sysdef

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
        days = sysdef.epoch_jd - 2451545.0
        for b in sysdef.bodies:
            if b.xaxis and b.rotation:
                b.phase0 = (b.phase0 + 2 * math.pi * (days / 365.25) / b.rotation) \
                    % (2 * math.pi)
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
            explicit = {pr.key for pr in decl.props}
            if ("orbit" in preset and sysdef.by_name(preset.get("parent", ""))
                    and not (explicit & {"at", "velocity", "orbit"})):
                orbit_spec = (preset["parent"], dict(preset["orbit"]), None)

        world_blocks, world_model = [], None
        for p in decl.props:
            key = p.key
            if key == "preset":
                continue
            elif key == "planet_block":
                world_blocks.append((p.extra["kind"], p.extra["items"]))
            elif key == "model":
                world_model = p.extra["name"]
            elif key == "mass":
                body.mass = self.q(p.value, MASS, "mass of %s" % body.name, p)
            elif key == "radius":
                body.radius = self.q(p.value, LENGTH, "radius of %s" % body.name, p)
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
            elif key in ("inertia", "moment", "inertia_factor"):
                body.inertia_factor = self.q(p.value, DIMLESS,
                                             "moment factor of %s" % body.name, p)
            elif key in ("beta", "radiation"):
                body.beta = self.q(p.value, DIMLESS,
                                   "radiation parameter of %s" % body.name, p)
            elif key in ("j2", "oblateness"):
                body.j2 = self.q(p.value, DIMLESS, "J2 of %s" % body.name, p)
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
                               "tidal_lag, inertia, model, interior {}, "
                               "atmosphere {}, surface {}")

        if orbit_spec and (has_pos or circular_around):
            self.fail("%s has both an `orbit` block and an explicit position/velocity"
                      % body.name, decl)

        if orbit_spec:
            parent_name, elements, pnode = orbit_spec
            parent = sysdef.by_name(parent_name)
            if parent is None:
                self.fail("%s orbits %r, which is not defined above it"
                          % (body.name, parent_name), pnode or decl,
                          hint="declare the central body before the ones that orbit it")
            self.apply_orbit(body, parent, elements, pnode or decl)
        elif circular_around:
            parent_name, pnode = circular_around
            parent = sysdef.by_name(parent_name)
            if parent is None:
                self.fail("%s orbits %r, which is not defined above it"
                          % (body.name, parent_name), pnode)
            if not has_pos:
                self.fail("`velocity circular around %s` needs a position: add `at (r, 0, 0)`"
                          % parent_name, pnode)
            rel = tuple(body.position[k] - parent.position[k] for k in range(3))
            mu = G * (parent.mass + body.mass)
            v = kepler.circular_velocity(mu, rel)
            body.velocity = tuple(v[k] + parent.velocity[k] for k in range(3))
        if world_blocks or world_model:
            self.body_world(body, decl, sysdef, world_model, world_blocks, decl)
        return body

    def apply_orbit(self, body, parent, elements, node):
        kw = {}
        for key, expr in elements.items():
            if key in ("i", "node", "peri", "anomaly", "true_anomaly"):
                kw[key] = self.angle(expr, "orbital element %r" % key, node)
            elif key in ("a", "q", "apo"):
                kw[key] = self.q(expr, LENGTH, "orbital element %r" % key, node)
            elif key == "period":
                kw["period"] = self.q(expr, TIME, "orbital period", node)
            elif key == "e":
                kw["e"] = self.q(expr, DIMLESS, "eccentricity", node)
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
            star_row, planets, notes = _archive.build(host, rows)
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
        if node.system:
            sysdef = self.systems.get(node.system.lower())
            if sysdef is None:
                self.fail("no system named %r" % node.system, node)
        else:
            sysdef = self.system
        if sysdef is None:
            self.fail("there is no system to simulate", node,
                      hint="declare one first:  system \"name\" { body Sun { mass 1 Msun } }")
        duration = self.q(node.duration, TIME, "simulation duration", node)
        adaptive = node.integrator in ("bs", "bulirsch", "dp54", "rk45")
        if node.step is not None:
            dt = self.q(node.step, TIME, "time step", node)
        elif adaptive:
            dt = None
        else:
            dt = duration / 20000.0
            self.echo("note: no `step` given, using %s yr (duration/20000)" % _fmt(dt))
        sample = self.q(node.sample, TIME, "sample interval", node) if node.sample else None
        soft = self.q(node.softening, LENGTH, "softening length", node) if node.softening else 0.0
        opts = node.options
        tol = self.q(opts["tolerance"], DIMLESS, "tolerance", node) \
            if "tolerance" in opts else None
        theta = self.q(opts["theta"], DIMLESS, "opening angle", node) \
            if "theta" in opts else 0.5
        relativity = sysdef.relativity or bool(opts.get("relativity"))
        try:
            traj = nbody.simulate(
                sysdef, duration, dt, node.integrator, sample, soft,
                tolerance=tol, relativity=relativity,
                potentials=sysdef.potentials,
                collisions=bool(opts.get("collisions")),
                use_tree=bool(opts.get("tree")), theta=theta,
                checkpoint=(self.path_for(opts["checkpoint"])
                            if "checkpoint" in opts else None),
                checkpoint_every=(self.q(opts["checkpoint_every"], TIME,
                                         "checkpoint interval", node)
                                  if "checkpoint_every" in opts else None),
                resume=bool(opts.get("resume")))
        except PhysicsError as exc:
            self.fail(exc.message, node, hint=exc.hint, cls=PhysicsError)
        self.run = traj
        self.obs = {}
        tu = sysdef.units.get("time", "yr")
        extra = ""
        if traj.tolerance:
            extra = ", tol %.0e, %d rejected" % (traj.tolerance, traj.rejected)
        self.echo("simulated %s: %d bodies, %s %s in %d steps (%s%s), %d snapshots, %.2fs"
                  % (sysdef.name, len(sysdef.bodies),
                     _fmt(Quantity(duration, TIME).to(tu)), tu, traj.steps,
                     node.integrator, extra, len(traj), traj.wall_seconds))
        desc = traj.force.describe() if traj.force else ""
        if desc and desc != "Newtonian point masses":
            self.echo("  forces: " + desc)
        if traj.resumed_from:
            self.echo("  resumed from a checkpoint at t = %s yr"
                      % _fmt(traj.resumed_from))
        if traj.checkpoints:
            self.echo("  wrote %d checkpoint%s to %s"
                      % (traj.checkpoints, "" if traj.checkpoints == 1 else "s",
                         opts.get("checkpoint")))
        for note in traj.notes:
            self.echo("  note: " + note)
        for c in traj.collisions:
            self.echo("  collision at t = %s yr: %s absorbed %s (now %s Msun, "
                      "impact speed %s AU/yr)"
                      % (_fmt(c["time"]), c["kept"], c["absorbed"],
                         _fmt(c["mass"], 5), _fmt(c["speed"], 4)))
        drift = traj.energy_drift()
        if drift > 1e-3:
            self.echo("  warning: energy drifted by %.3g - try a smaller `step` or "
                      "`using yoshida`" % drift)
        return traj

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
            columns.extend(self.columns_for(target, traj))
        path = self.path_for(node.path)
        _ensure_dir(path)
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow([c[0] for c in columns])
            for i in idx:
                w.writerow(["%.10g" % c[1](i) for c in columns])
        self.outputs.append(path)
        self.echo("wrote %s  (%d rows x %d columns)" % (node.path, len(idx), len(columns)))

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
                return lambda i: nbody.linear_momentum(traj.vel[i], traj.masses)[k]
            return [("p%s" % ax, comp(k)) for k, ax in enumerate("xyz")]
        if head in ("angular_momentum", "angular"):
            def comp(k):
                return lambda i: nbody.angular_momentum(traj.pos[i], traj.vel[i], traj.masses)[k]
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
            primary = traj.system.primary(exclude=target.path[0])
            pk = traj.body_index(primary.name)
            mu = G * (primary.mass + traj.masses[k])

            def elem(name, scale=1.0):
                def f(i):
                    r = tuple(traj.pos[i][k][j] - traj.pos[i][pk][j] for j in range(3))
                    v = tuple(traj.vel[i][k][j] - traj.vel[i][pk][j] for j in range(3))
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
    def do_observe(self, node):
        traj = self.need_run(node, "`observe`")
        direction = self.observer.direction
        kind = node.kind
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
            events.sort(key=lambda e: e["mid"])
            self.obs["transits"] = events
            self.echo("observed %d transit%s of %s across %s"
                      % (len(events), "" if len(events) == 1 else "s",
                         ", ".join(planets), star))
            if node.path:
                self.write_csv(node.path,
                               ["planet", "star", "mid[yr]", "duration[day]", "depth",
                                "depth[ppm]", "impact_parameter"],
                               [[e["planet"], e["star"], "%.8g" % e["mid"],
                                 "%.6g" % (e["duration"] * 365.25), "%.6g" % e["depth"],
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
            self.obs["lightcurve"] = (times, flux, star, planets)
            depth = 1.0 - min(flux)
            self.echo("light curve of %s with %s: deepest dip %.1f ppm"
                      % (star, ", ".join(planets), depth * 1e6))
            if node.path:
                self.write_csv(node.path, ["time[yr]", "flux"],
                               [["%.10g" % t, "%.10g" % f] for t, f in zip(times, flux)])
        elif kind == "rv":
            body = node.subjects[0] if node.subjects else traj.system.primary().name
            times, rv = obsmod.radial_velocity(traj, body, direction)
            self.obs["rv"] = (times, rv, body)
            amp = (max(rv) - min(rv)) / 2
            self.echo("radial velocity of %s: semi-amplitude %.4g m/s"
                      % (body, obsmod.to_m_per_s(amp)))
            if node.path:
                self.write_csv(node.path, ["time[yr]", "rv[m/s]"],
                               [["%.10g" % t, "%.8g" % obsmod.to_m_per_s(v)]
                                for t, v in zip(times, rv)])
        elif kind == "ttv":
            star = node.around or traj.system.primary().name
            planets = node.subjects or [n for n in traj.names
                                        if n != star and traj.radii[traj.body_index(n)]]
            if not planets:
                self.fail("transit timing needs a body with a `radius`", node)
            results, rows = {}, []
            for p in planets:
                events = obsmod.find_transits(traj, p, star, direction,
                                              self.observer.u1, self.observer.u2)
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
                                 "%.6g" % (events[k]["depth"] * 1e6)])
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
                                "O-C[min]", "depth[ppm]"], rows)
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
        elif kind == "separation":
            if len(node.subjects) < 2 or not node.around:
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
                           "radial velocity | periodogram | sky track | separation")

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

    def build_figure(self, node):
        kind = node.kind
        opts = node.options
        title = opts.get("title")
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
        primary = traj.system.primary(exclude=name)
        pk = traj.body_index(primary.name)
        mu = G * (primary.mass + traj.masses[k])
        out = []
        for i in range(len(traj)):
            r = tuple(traj.pos[i][k][j] - traj.pos[i][pk][j] for j in range(3))
            v = tuple(traj.vel[i][k][j] - traj.vel[i][pk][j] for j in range(3))
            out.append(kepler.state_to_elements(mu, r, v)[key])
        if unwrap:
            span = 2 * math.pi
            for i in range(1, len(out)):
                while out[i] - out[i - 1] > span / 2:
                    out[i] -= span
                while out[i] - out[i - 1] < -span / 2:
                    out[i] += span
        return out, primary.name

    def orbit_normal(self, traj, name, index=-1):
        k = traj.body_index(name)
        primary = traj.system.primary(exclude=name)
        pk = traj.body_index(primary.name)
        i = index if index >= 0 else len(traj) - 1
        r = tuple(traj.pos[i][k][j] - traj.pos[i][pk][j] for j in range(3))
        v = tuple(traj.vel[i][k][j] - traj.vel[i][pk][j] for j in range(3))
        h = (r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0])
        n = math.sqrt(sum(c * c for c in h))
        if n == 0:
            return (0.0, 0.0, 0.0), primary.name
        return tuple(c / n for c in h), primary.name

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
            p = nbody.linear_momentum(traj.vel[-1], traj.masses)
            l0 = nbody.angular_momentum(traj.pos[0], traj.vel[0], traj.masses)
            l1 = nbody.angular_momentum(traj.pos[-1], traj.vel[-1], traj.masses)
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
                primary = traj.system.primary(exclude=name)
                pk = traj.body_index(primary.name)
                mu = G * (primary.mass + traj.masses[k])
                r = tuple(traj.pos[i][k][j] - traj.pos[i][pk][j] for j in range(3))
                v = tuple(traj.vel[i][k][j] - traj.vel[i][pk][j] for j in range(3))
                el = kepler.state_to_elements(mu, r, v)
                rows.append([name, primary.name, _fmt(el["a"], 8), _fmt(el["e"], 5),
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
        pos, vel = traj.pos[-1], traj.vel[-1]
        masses = traj.masses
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
            primary = traj.system.by_name(about)
            pk = traj.body_index(about)
            mu = G * (primary.mass + traj.masses[k])
            r = tuple(traj.pos[-1][k][j] - traj.pos[-1][pk][j] for j in range(3))
            v = tuple(traj.vel[-1][k][j] - traj.vel[-1][pk][j] for j in range(3))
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


def _sweep_worker(item):
    """One trial, in a forked child. Returns rows rather than writing files."""
    index, value = item
    interp, node = _SWEEP_JOB
    interp.env[node.name] = value
    interp.run = None
    interp.obs = {}
    interp._metric_cache = {}
    interp.collect_buffer = []
    interp.loop_depth = 1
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
    return index, list(interp.collect_buffer), printed, error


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
def run_source(source, filename=None, out_dir=None, quiet=False):
    program = parse(source, filename)
    interp = Interpreter(source, filename, out_dir, quiet)
    interp.execute(program)
    return interp


def run_file(path, out_dir=None, quiet=False):
    with open(path, "r", encoding="utf-8") as fh:
        source = fh.read()
    return run_source(source, path, out_dir, quiet)


def check_source(source, filename=None):
    """Parse only - returns the AST, raises IBScriptError on a syntax problem."""
    return parse(source, filename)
