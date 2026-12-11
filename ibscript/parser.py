"""Recursive-descent parser for IBScript."""
from __future__ import annotations

from . import ast_nodes as A
from .errors import ParseError
from .lexer import EOF, IDENT, NEWLINE, NUMBER, OP, STRING, tokenize
from .units import (ACCELERATION, ANGLE, DENSITY, DIMLESS, FLUX, LENGTH, LUMINOSITY, MASS,
                    PRESSURE, TEMPERATURE, TIME, VELOCITY, Quantity, is_unit, lookup_unit,
                    div_dims, mul_dims, pow_dims)

# words that terminate a name list or a bare target
CLAUSE_WORDS = {
    "of", "into", "from", "every", "using", "with", "step", "sample", "softening",
    "at", "until", "over", "around", "between", "and", "to", "title", "projection",
    "frames", "fps", "trail", "style", "log", "equal", "limit", "samples", "loop",
    "system", "width", "height", "scale", "seed", "resolution", "across",
    "azimuth", "elevation", "zoom", "shadows", "dark", "light",
    "tolerance", "theta", "collisions", "tree", "relativity", "over", "bins",
    "restitution", "min_fragment", "as", "named", "through", "by", "points",
    "values", "parallel", "workers", "noise", "epochs", "nights", "season",
}

# clauses that may continue a `simulate` onto the next line; `for` is excluded
# because it also starts a statement
SIM_CLAUSES = {
    "step", "timestep", "dt", "using", "with", "integrator", "sample", "sampling",
    "snapshots", "softening", "soften", "tolerance", "tol", "accuracy", "theta",
    "opening", "collisions", "merging", "merge", "tree", "barnes_hut", "octree",
    "relativity", "relativistic", "gr", "checkpoint", "checkpointing", "every",
    "resume", "continue", "restart", "until", "stop", "checking", "check", "on",
    "restitution", "bounciness", "min_fragment", "smallest_fragment", "fragment_mass",
}
# (`thrust` is a clause too, but a line that begins with it is the `thrust`
# statement, never the tail of the simulate above)

# words that start a statement; a line beginning with one of these is never a
# continuation of the line before
STATEMENT_WORDS = {
    "let", "set", "define", "system", "star", "planet", "world", "population",
    "cluster", "observer", "simulate", "run", "record", "save", "plot", "animate",
    "report", "show", "view", "observe", "print", "say", "for", "scan", "sweep",
    "collect", "row", "if", "else", "elif", "otherwise", "fn", "function", "def",
    "include", "import", "use", "assert", "require", "seed", "repeat",
    "continue", "extend", "burn", "thrust", "fit", "likelihood",
}
# (`stop` starts a statement inside an `on` block, but is left out of
# STATEMENT_WORDS so that `simulate ...` may still wrap onto `stop when`)

# clauses that may carry a plot/animate/view/report/observe onto the next line
OUTPUT_CLAUSES = {
    "of", "into", "to", "from", "around", "across", "title", "projection", "style",
    "using", "with", "frames", "fps", "trail", "width", "height", "limit", "samples",
    "resolution", "seed", "scale", "azimuth", "elevation", "zoom", "at", "until",
    "over", "after", "step", "bins", "log", "loop", "equal", "grid",
    "noise", "every", "epochs", "season", "nights",
}

INTEGRATORS = {"euler", "leapfrog", "verlet", "kdk", "yoshida", "yoshida4", "rk4",
               "pefrl", "bs", "bulirsch", "dp54", "rk45", "whfast", "wh", "ias15",
               "hybrid", "mercurius"}

PLOT_KINDS = {
    "orbits": "orbits", "orbit": "orbits", "trajectory": "orbits", "trajectories": "orbits",
    "energy": "energy", "momentum": "momentum", "separation": "separation",
    "distance": "separation", "lightcurve": "lightcurve", "rv": "rv",
    "hr": "hr", "hrd": "hr", "imf": "massfunction", "massfunction": "massfunction",
    "evolution": "evolution", "track": "evolution", "sky": "sky", "speed": "speed",
    "elements": "elements", "cluster": "cluster",
    "inclination": "inclination", "inclinations": "inclination",
    "eccentricity": "eccentricity", "ecc": "eccentricity",
    "semimajor": "semimajor", "a": "semimajor",
    "node": "node", "periapsis": "periapsis",
    "megno": "megno", "chaos": "megno", "periodogram": "periodogram",
    "ttv": "ttv", "ttvs": "ttv",
    "interior": "interior", "structure": "structure", "cutaway": "structure",
    "planet": "planet", "world": "planet", "globe": "planet",
    "atmosphere": "atmosphere", "profile": "interior",
    "rotation": "rotation", "power": "periodogram",
    "heatmap": "heatmap", "map": "heatmap", "astrometry": "astrometry", "wobble": "astrometry",
    "groundtrack": "groundtrack", "ground_track": "groundtrack",
}

TWO_WORD = {
    ("energy", "drift"): "energy_drift",
    ("light", "curve"): "lightcurve",
    ("radial", "velocity"): "rv",
    ("mass", "function"): "massfunction",
    ("hr", "diagram"): "hr",
    ("sky", "track"): "sky",
    ("angular", "momentum"): "angular_momentum",
    ("close", "approaches"): "close_approaches",
    ("initial", "conditions"): "initial_conditions",
    ("rotation", "curve"): "rotation",
    ("transit", "timing"): "ttv",
    ("mass", "radius"): "mass_radius",
    ("cross", "section"): "structure",
    ("timing", "variations"): "ttv",
    ("secondary", "eclipse"): "secondary",
    ("phase", "curve"): "phase",
    ("lyapunov", "time"): "megno",
    ("ground", "track"): "groundtrack",
}


class Parser:
    def __init__(self, source, filename=None):
        self.source = source
        self.filename = filename
        self.toks = tokenize(source, filename)
        self.i = 0
        self.no_and = False        # inside `between X and Y`, `and` is not logical

    # -- token helpers -------------------------------------------------
    def peek(self, k=0):
        j = min(self.i + k, len(self.toks) - 1)
        return self.toks[j]

    def next(self):
        t = self.toks[self.i]
        if t.kind != EOF:
            self.i += 1
        return t

    def error(self, msg, tok=None, hint=None):
        tok = tok or self.peek()
        raise ParseError(msg, line=tok.line, col=tok.col, source=self.source,
                         filename=self.filename, hint=hint)

    def skip_newlines(self):
        while self.peek().kind == NEWLINE or self.peek().is_op(";"):
            self.next()

    def skip_seps(self):
        """Skip statement separators inside a block (newline, ';', ',')."""
        while (self.peek().kind == NEWLINE or self.peek().is_op(";") or self.peek().is_op(",")):
            self.next()

    def expect_op(self, op):
        t = self.peek()
        if not t.is_op(op):
            self.error("expected %r but found %r" % (op, t.text or "end of input"))
        return self.next()

    def expect_ident(self, what="a name"):
        t = self.peek()
        if t.kind != IDENT:
            self.error("expected %s but found %r" % (what, t.text or "end of input"))
        return self.next()

    def expect_string(self, what="a quoted string"):
        t = self.peek()
        if t.kind != STRING:
            self.error("expected %s but found %r" % (what, t.text or "end of input"))
        return self.next()

    def word(self, k=0):
        t = self.peek(k)
        return t.text.lower() if t.kind == IDENT else None

    def continues(self, words):
        """A statement may wrap onto the next line when that line begins with
        one of its own clause words. If it does, step over the line break."""
        if self.peek().kind != NEWLINE:
            return False
        k = 0
        while self.peek(k).kind == NEWLINE:
            k += 1
        nxt = self.peek(k)
        if nxt.kind != IDENT:
            return False
        w = nxt.text.lower()
        if w not in words or w in STATEMENT_WORDS:
            return False
        for _ in range(k):
            self.next()
        return True

    def eat_word(self, *words):
        if self.word() in words:
            return self.next()
        return None

    # -- program -------------------------------------------------------
    def parse(self):
        prog = A.Program(line=1, col=1)
        self.skip_newlines()
        while self.peek().kind != EOF:
            prog.statements.append(self.statement())
            self.skip_newlines()
        return prog

    def statement(self):
        t = self.peek()
        if t.kind != IDENT:
            self.error("expected the start of a statement (e.g. system, simulate, "
                       "plot, report) but found %r" % (t.text or "end of input"))
        w = t.text.lower()
        table = {
            "let": self.let_stmt, "set": self.let_stmt, "define": self.let_stmt,
            "system": self.system_decl,
            "star": self.star_decl,
            "planet": self.planet_decl, "world": self.planet_decl,
            "population": self.population_decl,
            "cluster": self.population_decl,
            "observer": self.observer_decl,
            "simulate": self.simulate_stmt, "run": self.simulate_stmt,
            "record": self.record_stmt, "save": self.record_stmt,
            "plot": self.plot_stmt,
            "animate": self.animate_stmt,
            "report": self.report_stmt, "show": self.report_stmt,
            "view": self.view_stmt,
            "observe": self.observe_stmt,
            "print": self.print_stmt, "say": self.print_stmt,
            "for": self.for_stmt, "scan": self.for_stmt, "sweep": self.for_stmt,
            "collect": self.collect_stmt, "row": self.collect_stmt,
            "if": self.if_stmt,
            "assert": self.assert_stmt, "require": self.assert_stmt,
            "seed": self.seed_stmt, "repeat": self.repeat_stmt,
            "fit": self.fit_stmt, "likelihood": self.likelihood_stmt,
            "stop": self.stop_stmt,
            "continue": self.continue_stmt, "extend": self.continue_stmt,
            "burn": self.burn_stmt, "kick": self.burn_stmt,
            "thrust": self.thrust_stmt, "fire": self.thrust_stmt,
            "fn": self.function_def, "function": self.function_def,
            "def": self.function_def,
            "include": self.include_stmt, "import": self.include_stmt,
            "use": self.include_stmt,
        }
        fn = table.get(w)
        if fn is None:
            self.error("unknown statement %r" % t.text,
                       hint="statements are: let, fn, include, system, planet, star, "
                            "population, observer, simulate, continue, burn, thrust, "
                            "record, "
                            "observe, plot, animate, view, report, print, if, for, "
                            "repeat, collect, assert, seed, fit, likelihood")
        return fn()

    # -- blocks --------------------------------------------------------
    def block(self, item_parser):
        self.expect_op("{")
        items = []
        self.skip_seps()
        while not self.peek().is_op("}"):
            if self.peek().kind == EOF:
                self.error("unexpected end of file: missing '}'")
            items.append(item_parser())
            self.skip_seps()
        self.expect_op("}")
        return items

    # -- declarations --------------------------------------------------
    def let_stmt(self):
        t = self.next()
        name = self.expect_ident("a variable name")
        if self.peek().is_op(".") and self.peek(1).kind == IDENT:
            self.next()
            field = self.next()
            f = {"position": "position", "pos": "position", "r": "position",
                 "velocity": "velocity", "vel": "velocity", "v": "velocity"
                 }.get(field.text.lower())
            if f is None:
                self.error("only a body's position and velocity can be set, not %r"
                           % field.text, field)
            self.expect_op("=")
            return A.SetBodyStmt(line=t.line, col=t.col, body=name.text, field=f,
                                 value=self.expression())
        self.expect_op("=")
        value = self.expression()
        return A.LetStmt(line=t.line, col=t.col, name=name.text, value=value)

    def system_decl(self):
        t = self.next()
        if self.word() == "template" and self.peek(1).kind == IDENT \
                and self.peek(2).is_op("("):
            self.next()
            name = self.next()
            params, types = self.param_list(name)
            self.skip_newlines()
            if not self.peek().is_op("{"):
                self.error("expected `{` and the bodies of template %s" % name.text)
            decl = A.SystemDecl(line=t.line, col=t.col, name=name.text)
            self.system_block(decl)
            return A.SystemTemplate(line=t.line, col=t.col, name=name.text,
                                    params=params, types=types, decl=decl)
        name = ""
        if self.peek().kind == STRING:
            name = self.next().value
        elif self.peek().kind == IDENT and not self.peek().is_op("{"):
            name = self.next().text
            if self.peek().is_op(".") and self.peek(1).kind == IDENT \
                    and self.peek(2).is_op("("):
                self.next()
                name += "." + self.next().text
        node = A.SystemDecl(line=t.line, col=t.col, name=name or "system")
        if name and self.peek().is_op("(") and self.toks[self.i - 1].kind == IDENT:
            node.template = name
            self.next()
            self.skip_newlines()
            if not self.peek().is_op(")"):
                while True:
                    node.args.append(self.expression())
                    self.skip_newlines()
                    if not self.peek().is_op(","):
                        break
                    self.next()
                    self.skip_newlines()
            self.expect_op(")")
            if not self.peek().is_op("{"):
                return node                        # nothing added
        return self.system_block(node)

    def system_block(self, node):
        self.expect_op("{")
        self.skip_seps()
        while not self.peek().is_op("}"):
            if self.peek().kind == EOF:
                self.error("unexpected end of file: missing '}' closing the system block")
            w = self.word()
            if w == "units":
                self.next()
                for k, v in self.units_block():
                    node.units[k] = v
            elif w in ("body", "particle", "planet", "moon"):
                self.next()
                node.bodies.append(self.body_decl())
            else:
                node.options.append(self.system_option())
            self.skip_seps()
        self.expect_op("}")
        return node

    def units_block(self):
        pairs = []
        self.expect_op("{")
        self.skip_seps()
        while not self.peek().is_op("}"):
            key = self.expect_ident("a dimension name (length, mass, time, angle)")
            if self.peek().is_op(":") or self.peek().is_op("="):
                self.next()
            val = self.expect_ident("a unit name")
            text = val.text
            while self.peek().is_op("/", "*") and self.peek(1).kind == IDENT:
                text += self.next().text + self.next().text
            lookup_unit(text, val.line, val.col)
            pairs.append((key.text.lower(), text))
            self.skip_seps()
        self.expect_op("}")
        return pairs

    def system_option(self):
        t = self.expect_ident("a system setting")
        key = t.text.lower()
        if key == "from":
            if self.word() in ("archive", "exoplanet", "nasa", "catalogue", "catalog"):
                self.next()
                self.eat_word("archive", "catalogue", "catalog")
                tok = self.expect_string("a host star name, e.g. \"TRAPPIST-1\"")
                uncertain = False
                if self.eat_word("with"):
                    if not self.eat_word("uncertainties", "errors", "error_bars"):
                        self.error("expected `with uncertainties` after the host name",
                                   self.peek())
                    uncertain = True
                return A.Prop(line=t.line, col=t.col, key="from_archive", value=None,
                              extra={"name": tok.value, "uncertain": uncertain})
            self.eat_word("population", "cluster")
            name = self.expect_ident("a population name")
            return A.Prop(line=t.line, col=t.col, key="from_population", value=None,
                          extra={"name": name.text})
        if key in ("relativity", "relativistic", "gr", "post_newtonian"):
            return A.Prop(line=t.line, col=t.col, key="relativity", value=None,
                          extra={"flag": True})
        if key in ("gravitational_waves", "gravitational_radiation", "radiation_reaction",
                   "inspiral"):
            return A.Prop(line=t.line, col=t.col, key="gravitational_waves", value=None,
                          extra={"flag": True})
        if key in ("frame_dragging", "lense_thirring", "gravitomagnetism"):
            return A.Prop(line=t.line, col=t.col, key="frame_dragging", value=None,
                          extra={"flag": True})

        if key in ("potential", "field", "background"):
            which = self.expect_ident("a potential name (milkyway, plummer, "
                                      "hernquist, nfw, disc, logarithmic, point)")
            props = []
            if self.peek().is_op("{"):
                props = self.block(self.orbit_free_prop)
            return A.Prop(line=t.line, col=t.col, key="potential", value=None,
                          extra={"name": which.text.lower(), "props": props})

        if key in ("galactic_tide", "galaxy_tide", "tide_of_the_galaxy"):
            props = self.block(self.disc_prop) if self.peek().is_op("{") else []
            return A.Prop(line=t.line, col=t.col, key="galactic_tide", value=None,
                          extra={"props": props})
        if key in ("passing_stars", "stellar_encounters", "field_stars"):
            props = self.block(self.disc_prop) if self.peek().is_op("{") else []
            return A.Prop(line=t.line, col=t.col, key="passing_stars", value=None,
                          extra={"props": props})
        if key in ("flyby", "passing_star", "encounter"):
            if not self.peek().is_op("{"):
                self.error("a flyby needs its star: flyby { mass 0.5 Msun; closest "
                           "0.1 pc; speed 20 km/s; at 1 Myr }")
            return A.Prop(line=t.line, col=t.col, key="flyby", value=None,
                          extra={"props": self.block(self.disc_prop)})
        if key in ("gas_disc", "gas_disk", "disc", "disk", "nebula") and self.peek().is_op("{"):
            return A.Prop(line=t.line, col=t.col, key="gas_disc", value=None,
                          extra={"props": self.block(self.disc_prop)})

        if key in ("epoch", "date", "start_date"):
            tok = self.peek()
            if tok.kind == STRING:
                self.next()
                return A.Prop(line=t.line, col=t.col, key="epoch", value=None,
                              extra={"date": tok.value})
            if tok.kind == IDENT and tok.text.lower() in ("now", "today"):
                self.next()
                return A.Prop(line=t.line, col=t.col, key="epoch", value=None,
                              extra={"date": tok.text.lower()})
            self.error("expected a quoted date such as \"2026-12-06 14:30 UTC\", or `now`",
                       tok)

        if key in ("ephemeris", "ephem"):
            src = self.expect_ident("an ephemeris source (horizons)")
            extra = {"source": src.text.lower()}
            if self.eat_word("at", "on", "for"):
                tok = self.peek()
                if tok.kind == STRING:
                    extra["epoch"] = self.next().value
                elif tok.kind == IDENT and tok.text.lower() in ("now", "today"):
                    self.next()
                    extra["epoch"] = "now"
                else:
                    self.error("expected a quoted date such as \"2026-09-12\", or `now`",
                               tok)
            return A.Prop(line=t.line, col=t.col, key="ephemeris", value=None, extra=extra)

        if key in ("frame", "integrator", "center"):
            v = self.expect_ident("a value")
            return A.Prop(line=t.line, col=t.col, key=key, value=None, extra={"name": v.text.lower()})
        if self.peek().kind in (NEWLINE, EOF) or self.peek().is_op(";", "}"):
            return A.Prop(line=t.line, col=t.col, key=key, value=None, extra={"flag": True})
        return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())

    def disc_prop(self):
        """One line of a `gas_disc { }` block."""
        t = self.expect_ident("a disc setting")
        key = t.text.lower()
        if self.peek().is_op("=") or self.peek().is_op(":"):
            self.next()
        if key in ("around", "star", "host", "central"):
            name = self.expect_ident("the name of the star the disc surrounds")
            return A.Prop(line=t.line, col=t.col, key="around", value=None,
                          extra={"name": name.text})
        if self.word() in ("on", "off", "yes", "no", "none"):
            flag = self.next().text.lower() in ("on", "yes")
            return A.Prop(line=t.line, col=t.col, key=key, value=None,
                          extra={"flag": flag})
        return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())

    def orbit_free_prop(self):
        """A plain `key value` line, used inside potential blocks."""
        t = self.expect_ident("a property name")
        if self.peek().is_op("=") or self.peek().is_op(":"):
            self.next()
        return A.Prop(line=t.line, col=t.col, key=t.text.lower(),
                      value=self.expression())

    def body_decl(self):
        name = self.expect_ident("a body name")
        node = A.BodyDecl(line=name.line, col=name.col, name=name.text)
        if self.peek().is_op("{"):
            node.props = self.block(self.body_prop)
        return node

    def parent_names(self, what):
        """`Star` or `A + B [+ C ...]` (also `A and B`): the body or bodies orbited.
        One name comes back as a string, several as a tuple."""
        names = [self.expect_ident(what).text]
        while self.peek().is_op("+") or self.word() == "and":
            self.next()
            names.append(self.expect_ident(what).text)
        return names[0] if len(names) == 1 else tuple(names)

    def body_prop(self):
        t = self.expect_ident("a body property")
        key = t.text.lower()
        aliases = {"position": "at", "pos": "at", "r": "at", "v": "velocity",
                   "vel": "velocity", "m": "mass", "rad": "radius", "temp": "temperature",
                   "teff": "temperature", "lum": "luminosity", "l": "luminosity",
                   "spin": "rotation", "day": "rotation", "obliquity": "tilt",
                   "ring": "rings", "atmo": "atmosphere", "clouds": "atmosphere"}
        key = aliases.get(key, key)

        if key in ("orbit", "orbiting", "orbits"):
            parents = self.parent_names("the name of the body being orbited")
            elems = {}
            if self.peek().is_op("{"):
                for p in self.block(self.orbit_prop):
                    elems[p.key] = p.value
            return A.Prop(line=t.line, col=t.col, key="orbit", value=None,
                          extra={"parent": parents, "elements": elems})

        if key == "rings" and self.peek().is_op("("):
            # `rings (inner, outer)`: two numbers, which is not a vector
            self.next()
            inner = self.expression()
            self.expect_op(",")
            outer = self.expression()
            self.expect_op(")")
            return A.Prop(line=t.line, col=t.col, key="rings", value=None,
                          extra={"edges": (inner, outer)})

        if key == "velocity":
            if self.word() in ("circular", "kepler", "keplerian"):
                self.next()
                self.eat_word("around", "about", "orbiting")
                parents = self.parent_names("the name of the central body")
                return A.Prop(line=t.line, col=t.col, key="velocity", value=None,
                              extra={"circular": parents})
            return A.Prop(line=t.line, col=t.col, key="velocity", value=self.expression())

        if key in ("preset", "like", "template"):
            tok = self.next()
            if tok.kind not in (IDENT, STRING):
                self.error("expected a preset name", tok)
            return A.Prop(line=t.line, col=t.col, key="preset", value=None,
                          extra={"name": tok.value if tok.kind == STRING else tok.text})

        if key in ("interior", "surface", "atmosphere") and self.peek().is_op("{"):
            items = self.planet_block(key)
            return A.Prop(line=t.line, col=t.col, key="planet_block", value=None,
                          extra={"kind": key, "items": items})
        if key in ("model", "design", "world"):
            tok = self.next()
            if tok.kind not in (IDENT, STRING):
                self.error("expected the name of a `planet` declared earlier", tok)
            return A.Prop(line=t.line, col=t.col, key="model", value=None,
                          extra={"name": tok.value if tok.kind == STRING else tok.text})

        if key in ("air_density", "air", "air_model", "density_model"):
            tok = self.peek()
            if tok.kind == IDENT and not is_unit(tok.text):
                self.next()
                return A.Prop(line=t.line, col=t.col, key="air", value=None,
                              extra={"name": tok.text})
            if tok.kind == STRING:
                self.next()
                return A.Prop(line=t.line, col=t.col, key="air", value=None,
                              extra={"name": tok.value})
            rho = self.expression()
            if not self.eat_word("scale", "scale_height", "height"):
                self.error("an exponential atmosphere needs a scale height: "
                           "air_density 1.2 kg/m^3 scale 8.5 km")
            self.eat_word("height")
            return A.Prop(line=t.line, col=t.col, key="air", value=rho,
                          extra={"scale": self.expression()})

        if key in ("tle", "two_line_elements"):
            if self.eat_word("file", "from"):
                path = self.expect_string("the path of a TLE file")
                entry = None
                if self.eat_word("entry", "named", "name", "number", "satellite", "select"):
                    tok = self.next()
                    if tok.kind not in (STRING, NUMBER, IDENT):
                        self.error("expected a satellite name or catalogue number", tok)
                    entry = tok.value if tok.kind == STRING else tok.text
                return A.Prop(line=t.line, col=t.col, key="tle", value=None,
                              extra={"file": path.value, "entry": entry})
            first = self.expect_string("the first line of the element set, in quotes")
            self.skip_newlines()
            second = self.expect_string("the second line of the element set, in quotes")
            return A.Prop(line=t.line, col=t.col, key="tle", value=None,
                          extra={"lines": (first.value, second.value)})

        if key in ("horizons", "spk", "naif"):
            tok = self.next()
            if tok.kind not in (IDENT, STRING, NUMBER):
                self.error("expected a Horizons object id", tok)
            return A.Prop(line=t.line, col=t.col, key="horizons", value=None,
                          extra={"name": tok.text})

        if key in ("map", "texture"):
            tok = self.next()
            if tok.kind not in (IDENT, STRING):
                self.error("expected a map name such as \"earth\", or `none`", tok)
            return A.Prop(line=t.line, col=t.col, key="map", value=None,
                          extra={"name": tok.value if tok.kind == STRING else tok.text})

        if key in ("appearance", "look", "type", "surface", "surface2", "shade"):
            tok = self.next()
            if tok.kind not in (IDENT, STRING):
                self.error("expected a name or quoted value for %r" % key, tok)
            canon = {"look": "appearance", "type": "appearance",
                     "shade": "surface2"}.get(key, key)
            return A.Prop(line=t.line, col=t.col, key=canon, value=None,
                          extra={"name": tok.value if tok.kind == STRING else tok.text})

        if key in ("color", "colour", "label"):
            tok = self.next()
            if tok.kind not in (IDENT, STRING):
                self.error("expected a colour name or string", tok)
            return A.Prop(line=t.line, col=t.col, key="color", value=None,
                          extra={"name": tok.value if tok.kind == STRING else tok.text})

        if key in ("fixed", "anchored", "static"):
            return A.Prop(line=t.line, col=t.col, key="fixed", value=None, extra={"flag": True})

        return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())

    def orbit_prop(self):
        t = self.expect_ident("an orbital element")
        key = t.text.lower()
        aliases = {
            "a": "a", "semimajor": "a", "semi_major_axis": "a", "sma": "a", "axis": "a",
            "e": "e", "eccentricity": "e", "ecc": "e",
            "i": "i", "inc": "i", "inclination": "i",
            "node": "node", "raan": "node", "omega_big": "node", "longitude_of_node": "node",
            "peri": "peri", "periapsis": "peri", "argument": "peri", "arg_peri": "peri",
            "omega": "peri", "argument_of_periapsis": "peri",
            "anomaly": "anomaly", "mean_anomaly": "anomaly", "m": "anomaly",
            "true_anomaly": "true_anomaly", "nu": "true_anomaly",
            "period": "period", "p": "period", "phase": "phase", "epoch": "epoch",
            "periapsis_distance": "q", "q": "q", "apo": "apo", "apoapsis": "apo", "apoapsis_distance": "apo",
            "since_periapsis": "since_periapsis", "since_peri": "since_periapsis",
            "time_from_periapsis": "since_periapsis", "tp": "since_periapsis",
        }
        if key not in aliases:
            self.error("unknown orbital element %r" % t.text, t,
                       hint="use a, e, i, node, periapsis, anomaly, true_anomaly, "
                            "period, phase, q, apo, since_periapsis")
        if self.peek().is_op("=") or self.peek().is_op(":"):
            self.next()
        return A.Prop(line=t.line, col=t.col, key=aliases[key], value=self.expression())

    # -- planets built from the inside out --------------------------------
    PLANET_BLOCKS = ("interior", "atmosphere", "surface")

    def planet_decl(self):
        t = self.next()
        name = self.expect_ident("a planet name")
        node = A.PlanetDecl(line=t.line, col=t.col, name=name.text)
        self.expect_op("{")
        self.skip_seps()
        while not self.peek().is_op("}"):
            if self.peek().kind == EOF:
                self.error("unexpected end of file: missing '}' closing the planet")
            w = self.word()
            if w in self.PLANET_BLOCKS and self.peek(1).is_op("{"):
                self.next()
                node.blocks[w] = self.planet_block(w)
            else:
                node.props.append(self.planet_prop())
            self.skip_seps()
        self.expect_op("}")
        return node

    def planet_prop(self):
        t = self.expect_ident("a planet property")
        key = t.text.lower()
        key = {"spin": "rotation", "day": "rotation", "obliquity": "tilt",
               "flux": "insolation", "irradiation": "insolation"}.get(key, key)
        if key in ("from", "like"):
            self.eat_word("archive", "catalogue", "catalog")
            tok = self.expect_string("a planet name such as \"TRAPPIST-1 e\"")
            return A.Prop(line=t.line, col=t.col, key="from_archive", value=None,
                          extra={"name": tok.value})
        if key in ("star", "host"):
            # `star temperature 3000 K`, `host luminosity 0.02 Lsun`, `star radius 0.2 Rsun`
            what = self.expect_ident("temperature, luminosity or radius").text.lower()
            what = {"teff": "temperature", "temp": "temperature", "lum": "luminosity",
                    "l": "luminosity", "r": "radius"}.get(what, what)
            return A.Prop(line=t.line, col=t.col, key="star_" + what,
                          value=self.expression())
        if key in ("preset", "color", "colour"):
            tok = self.next()
            key = "color" if key == "colour" else key
            return A.Prop(line=t.line, col=t.col, key=key, value=None,
                          extra={"name": tok.value if tok.kind == STRING else tok.text})
        if self.peek().is_op("=") or self.peek().is_op(":"):
            self.next()
        return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())

    def planet_block(self, kind):
        return self.block({"interior": self.interior_item,
                           "atmosphere": self.atmosphere_item,
                           "surface": self.surface_item}[kind])

    def interior_item(self):
        t = self.expect_ident("a layer (e.g. `core alloy 32.5 percent`) or a setting")
        key = t.text.lower()
        if key in ("rigidity", "shear", "shear_modulus"):
            return A.Prop(line=t.line, col=t.col, key="rigidity", value=self.expression())
        if key in ("potential", "mantle_temperature", "interior_temperature"):
            self.eat_word("temperature")
            return A.Prop(line=t.line, col=t.col, key="potential", value=self.expression())
        if key in ("boundary", "jump"):
            self.eat_word("jump", "layer")
            return A.Prop(line=t.line, col=t.col, key="jump", value=self.expression())
        if key in ("thermal", "resolution", "steps"):
            return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())
        if key == "layer":
            t = self.expect_ident("a layer name")
        mat = self.expect_ident("a material: iron, alloy, silicate, water, hydrogen")
        frac_tok = self.peek()
        extra = {"name": t.text, "material": mat.text.lower()}
        if self.word() in ("rest", "remainder", "balance"):
            self.next()
            extra["fraction"] = "rest"
        elif self.word() in ("fit", "fitted", "solve"):
            self.next()
            extra["fraction"] = "fit"
        else:
            if frac_tok.kind in (NEWLINE, EOF) or frac_tok.is_op("}", ";"):
                self.error("give the %s layer a mass fraction, `rest` or `fit`" % t.text,
                           frac_tok)
            extra["fraction"] = self.expression()
        if self.eat_word("light", "lighter"):
            extra["light"] = self.expression()
        return A.Prop(line=t.line, col=t.col, key="layer", value=None, extra=extra)

    def atmosphere_item(self):
        t = self.expect_ident("a gas (N2, O2, CO2...) or a setting (pressure, clouds...)")
        key = t.text.lower()
        if key == "surface":
            self.eat_word("temperature")
            key = "temperature"
        if key == "gas":
            gas = self.expect_ident("a gas name")
            return A.Prop(line=t.line, col=t.col, key="gas", value=self.expression(),
                          extra={"species": gas.text})
        settings = {"pressure": "pressure", "greenhouse": "greenhouse", "tau": "greenhouse",
                    "lapse": "lapse", "lapse_rate": "lapse", "clouds": "clouds",
                    "cloud": "clouds", "exosphere": "exosphere", "temperature": "temperature",
                    "albedo": "albedo"}
        if key in settings:
            self.eat_word("rate", "cover", "coverage", "temperature")
            return A.Prop(line=t.line, col=t.col, key=settings[key], value=self.expression())
        # a bare gas: `N2 78.08 percent`
        return A.Prop(line=t.line, col=t.col, key="gas", value=self.expression(),
                      extra={"species": t.text})

    def surface_item(self):
        t = self.expect_ident("a surface property (albedo, ocean, field, color)")
        key = t.text.lower()
        if key == "magnetic":
            self.eat_word("field")
            key = "field"
        key = {"oceans": "ocean", "water": "ocean", "magnetism": "field",
               "dipole": "field", "colour": "color", "land": "color",
               "sea": "color2", "ocean_color": "color2", "colour2": "color2"}.get(key, key)
        if key in ("color", "color2"):
            if key == "color2":
                self.eat_word("color", "colour")
            tok = self.next()
            if tok.kind not in (IDENT, STRING):
                self.error("expected a colour", tok)
            return A.Prop(line=t.line, col=t.col, key=key, value=None,
                          extra={"name": tok.value if tok.kind == STRING else tok.text})
        return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())

    def star_decl(self):
        t = self.next()
        name = self.expect_ident("a star name")
        node = A.StarDecl(line=t.line, col=t.col, name=name.text)
        node.props = self.block(self.simple_prop)
        return node

    def population_decl(self):
        t = self.next()
        name = self.expect_ident("a population name")
        node = A.PopulationDecl(line=t.line, col=t.col, name=name.text)
        node.props = self.block(self.population_prop)
        return node

    def population_prop(self):
        t = self.expect_ident("a population property")
        key = t.text.lower()
        if key == "imf":
            which = self.expect_ident("an IMF name (salpeter, kroupa, chabrier, flat)")
            extra = {"name": which.text.lower()}
            if self.eat_word("between", "from"):
                self.no_and = True
                try:
                    extra["min"] = self.expression()
                finally:
                    self.no_and = False
                if not (self.eat_word("and", "to")):
                    self.error("expected 'and' between the IMF mass limits")
                extra["max"] = self.expression()
            if self.eat_word("slope", "alpha"):
                extra["slope"] = self.expression()
            return A.Prop(line=t.line, col=t.col, key="imf", value=None, extra=extra)
        if key in ("profile", "shape"):
            which = self.expect_ident("a profile name (plummer, uniform, shell)")
            extra = {"name": which.text.lower()}
            if self.eat_word("radius", "scale"):
                extra["radius"] = self.expression()
            return A.Prop(line=t.line, col=t.col, key="profile", value=None, extra=extra)
        if self.peek().is_op("=") or self.peek().is_op(":"):
            self.next()
        return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())

    def observer_decl(self):
        t = self.next()
        node = A.ObserverDecl(line=t.line, col=t.col)
        node.props = self.block(self.simple_prop)
        return node

    def simple_prop(self):
        t = self.expect_ident("a property name")
        key = t.text.lower()
        if self.peek().is_op("=") or self.peek().is_op(":"):
            self.next()
        tok = self.peek()
        if tok.kind == IDENT and not is_unit(tok.text) and self.peek(1).kind in (NEWLINE, EOF) \
                or (tok.kind == IDENT and not is_unit(tok.text) and self.peek(1).is_op(";", "}", ",")):
            self.next()
            return A.Prop(line=t.line, col=t.col, key=key, value=None, extra={"name": tok.text})
        if tok.kind == STRING:
            self.next()
            return A.Prop(line=t.line, col=t.col, key=key, value=None, extra={"name": tok.value})
        return A.Prop(line=t.line, col=t.col, key=key, value=self.expression())

    # -- statements ----------------------------------------------------
    def simulate_stmt(self):
        t = self.next()
        node = A.SimulateStmt(line=t.line, col=t.col)
        if self.word() == "system":
            self.next()
            node.system = self.expect_ident("a system name").text
        elif self.word() == "for":
            self.next()
        node.duration = self.expression()
        return self.sim_clauses(node)

    def continue_stmt(self):
        """`continue 10 yr [clauses]`: carry the last run on from where it ended."""
        t = self.next()
        if self.peek().kind in (NEWLINE, EOF) or self.peek().is_op("}", ";"):
            self.error("`continue` carries the last run on: say for how long, e.g. "
                       "`continue 10 yr`", t,
                       hint="there is no loop `continue`; skip part of a loop body "
                            "with `if`")
        node = A.SimulateStmt(line=t.line, col=t.col, integrator=None)
        node.options["continue_run"] = True
        self.eat_word("for", "by")
        node.duration = self.expression()
        return self.sim_clauses(node)

    BURN_DIRECTIONS = {
        "prograde": "prograde", "forward": "prograde", "along": "prograde",
        "retrograde": "retrograde", "backward": "retrograde",
        "radial": "radial", "outward": "radial", "radially": "radial",
        "inward": "inward", "normal": "normal", "antinormal": "antinormal",
    }

    def burn_stmt(self):
        t = self.next()
        body = self.expect_ident("the body to change, e.g. burn Probe 1 km/s prograde")
        self.eat_word("by", "of")
        node = A.BurnStmt(line=t.line, col=t.col, body=body.text, dv=self.expression())
        w = self.word()
        if w in self.BURN_DIRECTIONS:
            self.next()
            node.direction = self.BURN_DIRECTIONS[w]
        if self.eat_word("relative", "about", "around", "from"):
            self.eat_word("to", "of")
            node.ref = self.expect_ident("the body to measure the direction from").text
        return node

    def thrust_spec(self, allow_for=False):
        """`BODY FORCE [DIRECTION] [relative to REF] [isp T]` after `thrust`;
        with allow_for, also `for DURATION` (the standalone statement)."""
        body = self.expect_ident("the body whose engine fires, e.g. thrust Probe 0.5 N")
        spec = {"line": body.line, "col": body.col, "body": body.text,
                "force": self.expression(), "direction": "prograde", "ref": None,
                "isp": None, "duration": None}
        while True:
            w = self.word()
            if w in self.BURN_DIRECTIONS:
                self.next()
                spec["direction"] = self.BURN_DIRECTIONS[w]
            elif w in ("relative", "about", "around"):
                self.next()
                self.eat_word("to", "of")
                spec["ref"] = self.expect_ident("the body to steer relative to").text
            elif w in ("isp", "specific_impulse", "exhaust"):
                self.next()
                spec["isp"] = self.expression()
            elif w == "for" and allow_for and spec["duration"] is None:
                self.next()
                spec["duration"] = self.expression()
            else:
                break
        return spec

    def thrust_stmt(self):
        """`thrust Probe 0.5 N for 3 day prograde isp 3000 s`: carry the last run
        on for that long with the engine firing."""
        t = self.next()
        spec = self.thrust_spec(allow_for=True)
        if spec["duration"] is None:
            self.error("say how long the engine fires: thrust %s ... for 3 day"
                       % spec["body"], t,
                       hint="to fire an engine throughout a run, use the `thrust` "
                            "clause of simulate or continue")
        node = A.SimulateStmt(line=t.line, col=t.col, integrator=None)
        node.options["continue_run"] = True
        node.options["thrust"] = [spec]
        node.duration = spec["duration"]
        return self.sim_clauses(node)

    def sim_clauses(self, node):
        while True:
            if self.peek().kind == NEWLINE:
                # a long simulate statement may wrap, as long as the next line
                # begins with one of its own clauses
                k = 0
                while self.peek(k).kind == NEWLINE:
                    k += 1
                nxt = self.peek(k)
                after = self.peek(k + 1)
                if nxt.kind == IDENT and nxt.text.lower() in SIM_CLAUSES and not (
                        nxt.text.lower() == "stop" and
                        after.text.lower() not in ("when", "if")) and not (
                        # `continue 10 yr` on its own line is a new statement
                        nxt.text.lower() == "continue" and after.kind != NEWLINE
                        and after.kind != EOF):
                    for _ in range(k):
                        self.next()
                else:
                    break
            w = self.word()
            if w == "for":
                self.next()
                node.duration = self.expression()
            elif w in ("step", "timestep", "dt"):
                self.next()
                node.step = self.expression()
            elif w in ("using", "with", "integrator"):
                self.next()
                name = self.expect_ident("an integrator name")
                if name.text.lower() not in INTEGRATORS:
                    self.error("unknown integrator %r" % name.text, name,
                               hint="choose from: " + ", ".join(sorted(INTEGRATORS)))
                node.integrator = name.text.lower()
            elif w in ("sample", "sampling", "snapshots"):
                self.next()
                node.sample = self.expression()
            elif w in ("softening", "soften"):
                self.next()
                node.softening = self.expression()
            elif w in ("tolerance", "tol", "accuracy"):
                self.next()
                node.options["tolerance"] = self.expression()
            elif w in ("theta", "opening"):
                self.next()
                node.options["theta"] = self.expression()
            elif w in ("collisions", "merging", "merge"):
                self.next()
                node.options["collisions"] = True
                mode = self.word()
                if mode in ("merge", "merging", "merger", "mergers"):
                    self.next()
                    node.options["collision_mode"] = "merge"
                elif mode in ("bounce", "bouncing", "elastic"):
                    self.next()
                    node.options["collision_mode"] = "bounce"
                elif mode in ("fragment", "fragments", "fragmentation", "fragmenting",
                              "realistic"):
                    self.next()
                    node.options["collision_mode"] = "fragment"
            elif w in ("restitution", "bounciness"):
                self.next()
                node.options["restitution"] = self.expression()
            elif w in ("min_fragment", "smallest_fragment", "fragment_mass"):
                self.next()
                node.options["min_fragment"] = self.expression()
            elif w in ("tree", "barnes_hut", "octree"):
                self.next()
                node.options["tree"] = True
            elif w in ("relativity", "relativistic", "gr"):
                self.next()
                node.options["relativity"] = True
            elif w in ("checkpoint", "checkpointing"):
                self.next()
                node.options["checkpoint"] = self.expect_string(
                    "a checkpoint file name").value
            elif w == "every":
                self.next()
                node.options["checkpoint_every"] = self.expression()
            elif w in ("resume", "continue", "restart"):
                self.next()
                node.options["resume"] = True
            elif w in ("checking", "check"):
                self.next()
                self.eat_word("every")
                node.options["check_every"] = self.expression()
            elif w in ("on", "when", "whenever"):
                tok = self.next()
                ev = A.Event(line=tok.line, col=tok.col, condition=self.expression())
                if self.eat_word("once"):
                    ev.once = True
                self.skip_newlines()
                if not self.peek().is_op("{"):
                    self.error("expected `{` and what to do when the condition becomes "
                               "true: on separation(A, B) < 1 AU { print time() }")
                ev.body = self.block(self.statement)
                node.events.append(ev)
            elif w in ("thrust", "fire"):
                self.next()
                node.options.setdefault("thrust", []).append(self.thrust_spec())
            elif w in ("until", "stop"):
                tok = self.next()
                if w == "stop" and not self.eat_word("when", "if"):
                    self.error("expected `stop when <condition>`")
                if node.until is not None:
                    self.error("a simulate statement takes one stop condition; "
                               "join them with `or`", tok)
                node.until = self.expression()
            else:
                break
        return node

    def record_stmt(self):
        t = self.next()
        node = A.RecordStmt(line=t.line, col=t.col)
        node.targets.append(self.target())
        while self.peek().is_op(","):
            self.next()
            self.skip_newlines()
            node.targets.append(self.target())
        self.continues({"every", "sampled", "into", "to", "as"})
        if self.eat_word("every", "sampled"):
            node.every = self.expression()
        self.continues({"into", "to", "as"})
        if not self.eat_word("into", "to", "as"):
            self.error("expected 'into \"file.csv\"' at the end of a record statement")
        node.path = self.expect_string("an output file name").value
        return node

    def _record_clause_at(self, k):
        """Does a record clause (every, into, ...) come k tokens ahead, perhaps
        at the start of the next line? Then `as "x"` before it is a label."""
        while self.peek(k).kind == NEWLINE:
            k += 1
        t = self.peek(k)
        return t.kind == IDENT and t.text.lower() in ("every", "sampled", "into", "to")

    def target(self):
        t = self.peek()
        if (t.kind == IDENT and self.peek(1).is_op("(")) or t.kind in (NUMBER, STRING) \
                or t.is_op("(", "[", "-"):
            part = self.print_part()
            label = None
            if self.word() == "as" and self.peek(1).kind == STRING and (
                    self.peek(2).is_op(",") or self._record_clause_at(2)):
                self.next()
                label = self.next().value
            return A.RecordExpr(line=t.line, col=t.col, expr=part, label=label)
        t = self.expect_ident("something to record (a body name, or energy/momentum)")
        parts = [t.text]
        while self.peek().is_op("."):
            self.next()
            parts.append(self.expect_ident("a field name").text)
        if len(parts) == 1:
            w = self.word()
            if w and w not in CLAUSE_WORDS:
                parts.append(self.next().text)
        return A.Attribute(line=t.line, col=t.col, path=parts)

    def kind_words(self, table):
        t = self.expect_ident("what to produce")
        first = t.text.lower()
        nxt = self.word()
        if nxt and (first, nxt) in TWO_WORD:
            self.next()
            return TWO_WORD[(first, nxt)], t
        return table.get(first, first), t

    def name_list(self):
        names = []
        while True:
            tok = self.peek()
            if tok.kind != IDENT or (tok.text.lower() in CLAUSE_WORDS and names):
                break
            names.append(self.next().text)
            if self.peek().is_op(","):
                self.next()
                self.skip_newlines()
                continue
            break
        return names

    def clauses(self, node_options, allow):
        subjects = []
        path = None
        around = None
        while True:
            self.continues(OUTPUT_CLAUSES)
            w = self.word()
            if w is None:
                break
            if w == "of" and "of" in allow:
                self.next()
                subjects = self.name_list()
            elif w in ("into", "to") and "into" in allow:
                self.next()
                path = self.expect_string("an output file name").value
            elif w in ("from", "around", "across") and "from" in allow:
                self.next()
                around = self.expect_ident("a body or observer name").text
            elif w == "title":
                self.next()
                node_options["title"] = self.expect_string("a title").value
            elif w in ("projection", "style", "using", "with"):
                self.next()
                node_options[w] = self.option_word()
            elif w in ("frames", "fps", "trail", "width", "height", "limit",
                       "samples", "resolution", "seed", "scale",
                       "azimuth", "elevation", "zoom"):
                self.next()
                node_options[w] = self.expression()
            elif w in ("at", "until", "over", "after", "step", "bins"):
                self.next()
                node_options[w] = self.expression()
            elif w in ("log", "loop", "equal", "grid"):
                self.next()
                node_options[w] = True
            elif "survey" in allow and w in ("noise", "every", "epochs", "season"):
                self.next()
                node_options[w] = self.expression()
            elif "survey" in allow and w in ("nights", "night", "nightly"):
                self.next()
                node_options["nights"] = True
            else:
                break
        return subjects, path, around

    def option_word(self):
        """A value word; also accepts things like `3d`, which lexes as 3 then d."""
        t = self.peek()
        nxt = self.peek(1)
        if (t.kind == NUMBER and nxt.kind == IDENT and nxt.line == t.line
                and nxt.col == t.col + len(t.text)):
            self.next()
            self.next()
            return (t.text + nxt.text).lower()
        return self.expect_ident("a value").text.lower()

    def plot_stmt(self):
        t = self.next()
        kind, ktok = self.kind_words(PLOT_KINDS)
        node = A.PlotStmt(line=t.line, col=t.col, kind=kind)
        if kind == "heatmap":
            return self.heatmap_clauses(node, ktok)
        pre = self.name_list() if (self.word() and self.word() not in CLAUSE_WORDS) else []
        subjects, path, _ = self.clauses(node.options, {"of", "into", "from"})
        node.subjects = subjects or pre
        if not path:
            self.error("expected 'into \"file.svg\"' in a plot statement", ktok)
        node.path = path
        return node

    def heatmap_clauses(self, node, ktok):
        """plot heatmap [of "sweep.csv"] [x COL] [y COL] [value COL] into "map.svg"."""
        def column():
            tok = self.next()
            if tok.kind not in (IDENT, STRING):
                self.error("expected a column name from the CSV", tok)
            return tok.value if tok.kind == STRING else tok.text
        while True:
            self.continues(OUTPUT_CLAUSES | {"x", "y", "value", "values", "z", "color",
                                             "colour", "showing"})
            w = self.word()
            if w in ("of", "from") and self.peek(1).kind == STRING:
                self.next()
                node.options["source"] = self.next().value
            elif self.peek().kind == STRING and "source" not in node.options:
                node.options["source"] = self.next().value
            elif w in ("x", "y"):
                self.next()
                node.options[w] = column()
            elif w in ("value", "values", "z", "color", "colour", "showing"):
                self.next()
                node.options["value"] = column()
            else:
                break
        _, path, _ = self.clauses(node.options, {"into"})
        if not path:
            self.error("expected 'into \"map.svg\"' in a plot statement", ktok)
        node.path = path
        return node

    def animate_stmt(self):
        t = self.next()
        kind, ktok = self.kind_words(PLOT_KINDS)
        node = A.AnimateStmt(line=t.line, col=t.col, kind=kind)
        pre = self.name_list() if (self.word() and self.word() not in CLAUSE_WORDS) else []
        subjects, path, _ = self.clauses(node.options, {"of", "into"})
        node.subjects = subjects or pre
        if not path:
            self.error("expected 'into \"movie.svg\"' in an animate statement", ktok)
        node.path = path
        return node

    def view_stmt(self):
        t = self.next()
        kind, ktok = self.kind_words(PLOT_KINDS)
        node = A.ViewStmt(line=t.line, col=t.col, kind=kind)
        pre = self.name_list() if (self.word() and self.word() not in CLAUSE_WORDS) else []
        subjects, path, _ = self.clauses(node.options, {"of", "into"})
        node.subjects = subjects or pre
        if not path:
            self.error("expected 'into \"scene.html\"' in a view statement", ktok)
        node.path = path
        return node

    def report_stmt(self):
        t = self.next()
        kind, _ = self.kind_words({})
        node = A.ReportStmt(line=t.line, col=t.col, kind=kind)
        pre = self.name_list() if (self.word() and self.word() not in CLAUSE_WORDS) else []
        subjects, path, _ = self.clauses(node.options, {"of", "into"})
        node.subjects = subjects or pre
        if path:
            node.options["into"] = path
        return node

    def observe_stmt(self):
        t = self.next()
        kind, _ = self.kind_words({"rv": "rv", "transits": "transits", "transit": "transits",
                                  "lightcurve": "lightcurve", "sky": "sky",
                                  "separation": "separation", "separations": "separation",
                                  "astrometry": "astrometry", "wobble": "astrometry"})
        node = A.ObserveStmt(line=t.line, col=t.col, kind=kind)
        pre = self.name_list() if (self.word() and self.word() not in CLAUSE_WORDS) else []
        subjects, path, around = self.clauses(node.options, {"of", "into", "from", "survey"})
        node.subjects = subjects or pre
        node.path = path
        node.around = around
        return node

    def for_stmt(self):
        t = self.next()
        node = self.for_spec(t)
        while self.peek().is_op(","):
            self.next()
            self.skip_newlines()
            node.more.append(self.for_spec(self.peek()))
        if self.eat_word("parallel", "across", "workers"):
            node.parallel = self.expression()
        self.skip_newlines()
        node.body = self.block(self.statement)
        return node

    def _starts_loop_var(self):
        """After a comma: `name =` or `name in` begins another grid variable."""
        return (self.peek().kind == IDENT and
                (self.peek(1).is_op("=") or
                 (self.peek(1).kind == IDENT and self.peek(1).text.lower() in ("in", "over"))))

    def for_spec(self, t):
        name = self.expect_ident("a variable name")
        node = A.ForStmt(line=t.line, col=t.col, name=name.text)
        if self.peek().is_op("="):
            self.next()
            node.start = self.expression()
            if not self.eat_word("to", "through", "until"):
                self.error("expected `to` in a for statement")
            node.stop = self.expression()
            if self.eat_word("step", "by"):
                node.step = self.expression()
            elif self.eat_word("in", "over"):
                node.count = self.expression()
                self.eat_word("steps", "step", "points", "values")
            else:
                self.error("say how far apart: `step 0.1 AU` or `in 20 steps`")
        elif self.eat_word("in", "over"):
            node.values.append(self.expression())
            while self.peek().is_op(","):
                save = self.i
                self.next()
                self.skip_newlines()
                if self._starts_loop_var():
                    self.i = save          # the comma belongs to the grid
                    break
                node.values.append(self.expression())
        else:
            self.error("expected `=` or `in` after the loop variable")
        return node

    def if_stmt(self):
        t = self.next()
        node = A.IfStmt(line=t.line, col=t.col)
        cond = self.expression()
        self.skip_newlines()
        node.branches.append((cond, self.block(self.statement)))
        while True:
            k = 0
            while self.peek(k).kind == NEWLINE or self.peek(k).is_op(";"):
                k += 1
            if not (self.peek(k).kind == IDENT and
                    self.peek(k).text.lower() in ("else", "elif", "otherwise")):
                break
            for _ in range(k):
                self.next()
            w = self.next().text.lower()
            if w == "elif" or self.eat_word("if"):
                cond = self.expression()
                self.skip_newlines()
                node.branches.append((cond, self.block(self.statement)))
                continue
            self.skip_newlines()
            node.otherwise = self.block(self.statement)
            break
        return node

    def stop_stmt(self):
        t = self.next()
        self.eat_word("run", "simulation", "here")
        return A.StopStmt(line=t.line, col=t.col)

    def seed_stmt(self):
        t = self.next()
        return A.SeedStmt(line=t.line, col=t.col, value=self.expression())

    def repeat_stmt(self):
        """`repeat N [times] [as k] [parallel M] { }`: N trials, numbered from 1
        in `trial` (or k). Each trial has its own random stream."""
        t = self.next()
        count = self.expression()
        self.eat_word("times", "trials", "runs")
        name = "trial"
        if self.eat_word("as", "named"):
            name = self.expect_ident("a name for the trial number").text
        node = A.ForStmt(line=t.line, col=t.col, name=name, repeat=True,
                         start=A.Literal(line=t.line, col=t.col, value=Quantity(1.0)),
                         stop=count, step=A.Literal(line=t.line, col=t.col,
                                                    value=Quantity(1.0)))
        if self.eat_word("parallel", "across", "workers"):
            node.parallel = self.expression()
        self.skip_newlines()
        node.body = self.block(self.statement)
        return node

    def fit_stmt(self):
        """`fit m = 0.1 Mjup to 5 Mjup [log] [start GUESS], P = 3.52 day +- 0.01 day
        [walkers N] [steps N] [burn N] [thin N] [parallel N] [seed N]
        [into "file.csv"] { model }`"""
        t = self.next()
        node = A.FitStmt(line=t.line, col=t.col)
        while True:
            name = self.expect_ident("a parameter name")
            if not (self.peek().is_op("=") or self.peek().is_word("in")):
                self.error("give the parameter its prior: `%s = low to high` or "
                           "`%s = value +- sigma`" % (name.text, name.text))
            self.next()
            par = A.FitParam(line=name.line, col=name.col, name=name.text)
            first = self.expression()
            if self.eat_word("to", "through"):
                par.low, par.high = first, self.expression()
                par.log = bool(self.eat_word("log", "logarithmic", "log_uniform"))
            elif isinstance(first, A.Binary) and first.op == "+-":
                par.prior = first
            else:
                self.error("give %s a range, `%s = 0.1 Mjup to 5 Mjup`, or a Gaussian "
                           "prior, `%s = 3.52 day +- 0.01 day`"
                           % (name.text, name.text, name.text))
            if self.eat_word("start", "starting"):
                self.eat_word("at", "near", "from")
                par.start = self.expression()
            node.params.append(par)
            if self.peek().is_op(","):
                self.next()
                self.skip_newlines()
                continue
            break
        while True:
            save = self.i
            self.skip_newlines()            # options may continue on the next line
            w = self.word()
            if w in ("walkers", "steps", "burn", "parallel", "seed", "thin"):
                self.next()
                node.options[w] = self.expression()
            elif w in ("into", "to"):
                self.next()
                node.path = self.expect_string("an output file name").value
            else:
                self.i = save
                break
        self.skip_newlines()
        node.body = self.block(self.statement)
        return node

    def likelihood_stmt(self):
        """`likelihood rv [of Star] against "rv.csv"`, `likelihood transits [of b]
        [across Star] against "t.csv"`, or `likelihood EXPR` (a log-likelihood)."""
        t = self.next()
        node = A.LikelihoodStmt(line=t.line, col=t.col)
        w = self.word()
        nxt = self.peek(1)
        data_word = nxt.kind == IDENT and nxt.text.lower() in (
            "of", "against", "across", "around", "velocity", "velocities")
        if w in ("rv", "radial", "transits", "transit") and data_word:
            self.next()
            if w == "radial":
                self.eat_word("velocity", "velocities")
            node.kind = "rv" if w in ("rv", "radial") else "transits"
            while True:
                w = self.word()
                if w == "of":
                    self.next()
                    node.subjects = self.name_list()
                elif w in ("across", "around"):
                    self.next()
                    node.around = self.expect_ident("a star").text
                elif w in ("against", "from", "with"):
                    self.next()
                    node.path = self.expect_string("the data file").value
                else:
                    break
            if node.path is None:
                self.error("say which data to compare with: `likelihood %s against "
                           "\"data.csv\"`" % node.kind)
            return node
        node.value = self.expression()
        return node

    def assert_stmt(self):
        t = self.next()
        cond = self.expression()
        message = None
        if self.peek().is_op(",") or self.eat_word("else", "otherwise"):
            if self.peek().is_op(","):
                self.next()
            message = self.expression()
        return A.AssertStmt(line=t.line, col=t.col, condition=cond, message=message)

    def function_def(self):
        t = self.next()
        name = self.expect_ident("a function name")
        params, types = self.param_list(name)
        returns = None
        if self.peek().is_op("->"):
            returns = self.type_spec()
        if not (self.peek().is_op("=") or self.eat_word("is")):
            self.error("expected `=` and an expression: fn %s(%s) = ..."
                       % (name.text, ", ".join(params)))
        if self.peek().is_op("="):
            self.next()
        self.skip_newlines()
        body = self.expression()
        return A.FunctionDef(line=t.line, col=t.col, name=name.text.lower(),
                             params=params, body=body, types=types, returns=returns)

    def param_list(self, name):
        """`(a: length, e, M: mass)`, after a function or template name."""
        self.expect_op("(")
        params, types = [], []
        self.skip_newlines()
        if not self.peek().is_op(")"):
            while True:
                params.append(self.expect_ident("a parameter name").text)
                types.append(self.type_spec() if self.peek().is_op(":") else None)
                if not self.peek().is_op(","):
                    break
                self.next()
                self.skip_newlines()
        self.skip_newlines()
        self.expect_op(")")
        if len(set(params)) != len(params):
            self.error("a parameter name is repeated in %s()" % name.text, name)
        return params, types

    TYPE_NAMES = {
        "length": LENGTH, "distance": LENGTH, "mass": MASS, "time": TIME,
        "duration": TIME, "angle": ANGLE, "temperature": TEMPERATURE,
        "velocity": VELOCITY, "speed": VELOCITY, "acceleration": ACCELERATION,
        "luminosity": LUMINOSITY, "power": LUMINOSITY, "pressure": PRESSURE,
        "density": DENSITY, "flux": FLUX, "irradiance": FLUX,
        "force": (1.0, 1.0, -2.0, 0.0, 0.0), "thrust": (1.0, 1.0, -2.0, 0.0, 0.0),
        "area": (2.0, 0.0, 0.0, 0.0, 0.0),
        "energy": (2.0, 1.0, -2.0, 0.0, 0.0), "momentum": (1.0, 1.0, -1.0, 0.0, 0.0),
        "frequency": (0.0, 0.0, -1.0, 0.0, 0.0),
        "number": DIMLESS, "dimensionless": DIMLESS, "ratio": DIMLESS, "count": DIMLESS,
    }
    TYPE_KINDS = {"text": "text", "string": "text", "body": "body", "list": "list",
                  "any": "any"}

    def type_spec(self):
        """`: length`, `: km/s`, `-> mass`: the kind of value a parameter takes
        or a function gives back."""
        self.next()                                   # ':' or '->'
        tok = self.peek()
        if tok.kind != IDENT:
            self.error("expected a kind of value after %r, such as length, mass, "
                       "time, velocity, number, text or body, or a unit such as km/s"
                       % self.toks[self.i - 1].text, tok)
        word = tok.text.lower()
        if word in self.TYPE_NAMES:
            self.next()
            return A.TypeSpec(line=tok.line, col=tok.col, kind="dims",
                              dims=self.TYPE_NAMES[word], label=word)
        if word in self.TYPE_KINDS:
            self.next()
            return A.TypeSpec(line=tok.line, col=tok.col, kind=self.TYPE_KINDS[word],
                              label=word)
        if is_unit(tok.text):
            start = self.i
            q = self.unit_suffix(1.0)
            label = "".join(t.text if t.kind != NUMBER else "%g" % t.value
                            for t in self.toks[start:self.i])
            return A.TypeSpec(line=tok.line, col=tok.col, kind="dims", dims=q.dims,
                              label=label)
        self.error("unknown kind of value %r: use length, mass, time, angle, velocity, "
                   "acceleration, energy, temperature, luminosity, pressure, density, "
                   "number, text, body, list or any, or a unit such as km/s"
                   % tok.text, tok)

    def include_stmt(self):
        t = self.next()
        tok = self.expect_string("a quoted file name, e.g. include \"common.ibs\"")
        alias = ""
        if self.eat_word("as"):
            alias = self.expect_ident("a name for the library, e.g. include "
                                      "\"orbits.ibs\" as orb").text
        return A.IncludeStmt(line=t.line, col=t.col, path=tok.value, alias=alias)

    def collect_stmt(self):
        t = self.next()
        node = A.CollectStmt(line=t.line, col=t.col)
        while True:
            expr = self.expression()
            label = None
            if self.eat_word("as", "named"):
                label = self.expect_string("a column name").value
            node.columns.append((label, expr))
            if self.peek().is_op(","):
                self.next()
                self.skip_newlines()
                continue
            break
        self.continues({"into", "to"})
        if not self.eat_word("into", "to"):
            self.error("expected 'into \"file.csv\"' at the end of a collect statement")
        node.path = self.expect_string("an output file name").value
        return node

    def print_stmt(self):
        t = self.next()
        node = A.PrintStmt(line=t.line, col=t.col)
        node.parts.append(self.print_part())
        while self.peek().is_op(","):
            self.next()
            self.skip_newlines()
            node.parts.append(self.print_part())
        return node

    def print_part(self):
        expr = self.expression()
        if self.word() in ("in", "as") and self.peek(1).kind == IDENT and \
                is_unit(self.peek(1).text):
            kw = self.next()
            start = self.i
            q = self.unit_suffix(1.0)
            label = "".join(tok.text if tok.kind != NUMBER else "%g" % tok.value
                            for tok in self.toks[start:self.i])
            return A.InUnits(line=kw.line, col=kw.col, expr=expr, label=label,
                             factor=q.value, dims=q.dims)
        return expr

    # -- expressions ---------------------------------------------------
    def expression(self):
        return self.logic_or()

    def logic_or(self):
        left = self.logic_and()
        while self.word() == "or" or self.peek().is_op("||"):
            op = self.next()
            right = self.logic_and()
            left = A.Logical(line=op.line, col=op.col, op="or", left=left, right=right)
        return left

    def logic_and(self):
        left = self.logic_not()
        while (self.word() == "and" and not self.no_and) or self.peek().is_op("&&"):
            op = self.next()
            right = self.logic_not()
            left = A.Logical(line=op.line, col=op.col, op="and", left=left, right=right)
        return left

    def logic_not(self):
        t = self.peek()
        nxt = self.peek(1)
        if (t.is_word("not") and nxt.kind in (IDENT, NUMBER, STRING) or
                t.is_word("not") and nxt.is_op("(", "-", "+")) or t.is_op("!"):
            self.next()
            return A.Logical(line=t.line, col=t.col, op="not", left=self.logic_not())
        return self.comparison()

    def comparison(self):
        left = self.uncertain()
        while self.peek().is_op("<", ">", "<=", ">=", "==", "!="):
            op = self.next()
            right = self.uncertain()
            left = A.Binary(line=op.line, col=op.col, op=op.text, left=left, right=right)
        return left

    def uncertain(self):
        """`value +- sigma` (or `value \u00b1 sigma`): a measured value. It is the
        value itself, except in a `repeat` trial or a body's clones, where it is
        drawn from a normal distribution."""
        left = self.additive()
        if self.peek().is_op("+-", "\u00b1"):
            op = self.next()
            right = self.additive()
            left = A.Binary(line=op.line, col=op.col, op="+-", left=left, right=right)
            if self.peek().is_op("+-", "\u00b1"):
                self.error("a value has one uncertainty: `x +- sigma`", self.peek())
        return left

    def additive(self):
        left = self.multiplicative()
        while self.peek().is_op("+", "-"):
            op = self.next()
            right = self.multiplicative()
            left = A.Binary(line=op.line, col=op.col, op=op.text, left=left, right=right)
        return left

    def multiplicative(self):
        left = self.unary()
        while self.peek().is_op("*", "/"):
            op = self.next()
            right = self.unary()
            left = A.Binary(line=op.line, col=op.col, op=op.text, left=left, right=right)
        return left

    def unary(self):
        if self.peek().is_op("-", "+"):
            op = self.next()
            return A.Unary(line=op.line, col=op.col, op=op.text, operand=self.unary())
        return self.power()

    def power(self):
        base = self.primary()
        while self.peek().is_op("["):             # xs[0], grid[1][2]
            op = self.next()
            self.skip_newlines()
            index = self.expression()
            self.skip_newlines()
            self.expect_op("]")
            base = A.Index(line=op.line, col=op.col, base=base, index=index)
        if self.peek().is_op("^", "**"):
            op = self.next()
            return A.Binary(line=op.line, col=op.col, op="^", left=base, right=self.unary())
        return base

    def primary(self):
        t = self.peek()
        if t.kind == NUMBER:
            self.next()
            q = self.unit_suffix(t.value)
            return A.Literal(line=t.line, col=t.col, value=q)
        if t.kind == STRING:
            self.next()
            return A.Literal(line=t.line, col=t.col, value=t.value)
        if t.kind == IDENT:
            self.next()
            if self.peek().is_op("("):
                return self.primary_call(t, t.text.lower())
            if self.peek().is_op("."):
                parts = [t.text]
                while self.peek().is_op("."):
                    self.next()
                    parts.append(self.expect_ident("a field name").text)
                if len(parts) == 2 and self.peek().is_op("("):
                    return self.primary_call(t, ".".join(parts).lower())
                return A.Attribute(line=t.line, col=t.col, path=parts)
            return A.Name(line=t.line, col=t.col, name=t.text)
        return self.primary_rest(t)

    def primary_call(self, t, func):
        """`name(args)` or `lib.name(args)`: the `(` is next."""
        self.next()
        args = []
        self.skip_newlines()
        if not self.peek().is_op(")"):
            args.append(self.expression())
            while self.peek().is_op(","):
                self.next()
                self.skip_newlines()
                args.append(self.expression())
        self.skip_newlines()
        self.expect_op(")")
        return A.Call(line=t.line, col=t.col, func=func, args=args)

    def primary_rest(self, t):
        """The rest of primary(): lists, brackets and vectors."""
        if t.is_op("["):
            self.next()
            items = []
            self.skip_newlines()
            while not self.peek().is_op("]"):
                items.append(self.expression())
                self.skip_newlines()
                if self.peek().is_op(","):
                    self.next()
                    self.skip_newlines()
                elif not self.peek().is_op("]"):
                    self.error("expected ',' or ']' in a list")
            self.expect_op("]")
            return A.ListLit(line=t.line, col=t.col, items=items)
        if t.is_op("("):
            self.next()
            self.skip_newlines()
            first = self.expression()
            if self.peek().is_op(","):
                parts = [first]
                while self.peek().is_op(","):
                    self.next()
                    self.skip_newlines()
                    parts.append(self.expression())
                self.skip_newlines()
                self.expect_op(")")
                if len(parts) != 3:
                    self.error("a vector needs exactly 3 components, got %d" % len(parts), t)
                return A.VectorLit(line=t.line, col=t.col, parts=parts)
            self.expect_op(")")
            return first
        self.error("expected a value but found %r" % (t.text or "end of input"))

    def unit_suffix(self, number):
        """Parse an optional unit expression after a number: `3 km/s`, `9.8 m/s^2`."""
        tok = self.peek()
        if tok.kind != IDENT or not is_unit(tok.text):
            return Quantity(number, DIMLESS)
        factor, dims = lookup_unit(self.next().text, tok.line, tok.col)
        factor, dims = self._unit_power(factor, dims)
        while True:
            op = self.peek()
            nxt = self.peek(1)
            if op.is_op("/", "*") and nxt.kind == IDENT and is_unit(nxt.text):
                self.next()
                f2, d2 = lookup_unit(self.next().text, nxt.line, nxt.col)
                f2, d2 = self._unit_power(f2, d2)
                if op.text == "/":
                    factor /= f2
                    dims = div_dims(dims, d2)
                else:
                    factor *= f2
                    dims = mul_dims(dims, d2)
                continue
            break
        return Quantity(number * factor, dims)

    def _unit_power(self, factor, dims):
        if self.peek().is_op("^", "**") and self.peek(1).kind == NUMBER:
            self.next()
            tok = self.next()
            n = tok.value
            try:
                f = factor ** n
            except OverflowError:
                f = float("inf")
            if not (0.0 < f < float("inf")) or abs(n) > 12:
                self.error("a unit raised to the power %s is out of range" % tok.text, tok,
                           hint="unit powers are small numbers, as in m/s^2 or AU^3")
            return f, pow_dims(dims, n)
        return factor, dims


def parse(source, filename=None):
    try:
        return Parser(source, filename).parse()
    except RecursionError:
        raise ParseError("this script is nested too deeply to read: simplify the "
                         "brackets or blocks", source=source,
                         filename=filename) from None
