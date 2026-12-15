"""Test suite for IBScript.  Run with:  python3 -m unittest discover -s tests"""
import contextlib
import math
import os
import sys
import re
import tempfile
import unittest
import builtins

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import ibscript
from ibscript import units
from ibscript.errors import IBScriptError, ParseError, PhysicsError, UnitError
from ibscript import catalog
from ibscript.physics import analysis, kepler, nbody, observe, potentials, stellar
from ibscript.scene3d import Camera, Scene3D


def open(file, mode="r", *args, **kw):
    """IBScript reads and writes UTF-8 everywhere; so do the tests, whatever
    the platform's default encoding (cp1252 on Windows)."""
    if "b" not in mode and "encoding" not in kw and len(args) < 2:
        kw["encoding"] = "utf-8"
    return builtins.open(file, mode, *args, **kw)


class python_only:
    """Run without the compiled core."""

    def __enter__(self):
        from ibscript.physics import fast
        self._saved = fast.available
        fast.available = lambda: False

    def __exit__(self, *exc):
        from ibscript.physics import fast
        fast.available = self._saved


def run(src, **kw):
    kw.setdefault("quiet", True)
    return ibscript.run_source(src, "<test>", **kw)


class TestUnits(unittest.TestCase):
    def test_base_constants(self):
        self.assertAlmostEqual(units.G, 4 * math.pi ** 2, delta=0.02)
        self.assertAlmostEqual(units.C, 63241.0, delta=5.0)     # AU per year

    def test_conversions(self):
        self.assertAlmostEqual(units.quantity(1, "pc").to("AU"), 206264.806, places=2)
        self.assertAlmostEqual(units.quantity(1, "day").to("s"), 86400.0, places=3)
        self.assertAlmostEqual(units.quantity(1, "Mearth").to("kg"), 5.97217e24, delta=1e20)

    def test_arithmetic_and_dimensions(self):
        v = units.quantity(1, "AU") / units.quantity(1, "yr")
        self.assertEqual(v.dims, units.VELOCITY)
        with self.assertRaises(UnitError):
            units.quantity(1, "AU") + units.quantity(1, "kg")

    def test_vectors(self):
        a = units.Quantity((3.0, 4.0, 0.0), units.LENGTH)
        self.assertAlmostEqual(a.magnitude().value, 5.0)
        self.assertAlmostEqual(units.dot(a, a).value, 25.0)
        self.assertAlmostEqual(units.cross(a, a).magnitude().value, 0.0)


class TestParser(unittest.TestCase):
    def test_compound_units(self):
        i = run('let v = 30 km/s\nprint v')
        self.assertAlmostEqual(i.env["v"].to("km/s"), 30.0, places=9)

    def test_comments_and_separators(self):
        prog = ibscript.check_source(
            "# a comment\n/* block */ system X { body A { mass 1 Msun } } // trailing")
        self.assertEqual(len(prog.statements), 1)

    def test_syntax_error_points_at_the_token(self):
        with self.assertRaises(ParseError) as ctx:
            ibscript.check_source("system X {\n  body A { mass 1 Msun\n}", "bad.ibs")
        self.assertIsNotNone(ctx.exception.line)
        self.assertIn("bad.ibs", ctx.exception.render())

    def test_unknown_unit_is_reported(self):
        with self.assertRaises(IBScriptError) as ctx:
            run("let x = 3 furlongs")
        self.assertIn("furlong", str(ctx.exception))

    def test_unknown_statement_suggests_alternatives(self):
        with self.assertRaises(ParseError) as ctx:
            ibscript.check_source("simmulate 3 yr")
        self.assertIn("simulate", ctx.exception.render())


class TestKepler(unittest.TestCase):
    def test_round_trip(self):
        mu = kepler.mu_for(1.0)
        for e in (0.1, 0.7, 0.95):
            r, v = kepler.elements_to_state(
                mu, a=2.5, e=e, i=math.radians(23.0), node=math.radians(60.0),
                peri=math.radians(110.0), anomaly=1.3)
            el = kepler.state_to_elements(mu, r, v)
            self.assertAlmostEqual(el["a"], 2.5, places=9)
            self.assertAlmostEqual(el["e"], e, places=9)
            self.assertAlmostEqual(math.degrees(el["i"]), 23.0, places=8)
            self.assertAlmostEqual(math.degrees(el["node"]), 60.0, places=8)
            self.assertAlmostEqual(el["anomaly"], 1.3, places=8)

    def test_round_trip_circular(self):
        """A circular orbit has no periapsis, so the anomaly is measured from the node."""
        mu = kepler.mu_for(1.0)
        r, v = kepler.elements_to_state(mu, a=1.5, e=0.0, i=math.radians(30.0),
                                        node=math.radians(45.0), peri=math.radians(110.0),
                                        anomaly=1.3)
        el = kepler.state_to_elements(mu, r, v)
        self.assertAlmostEqual(el["a"], 1.5, places=9)
        self.assertLess(el["e"], 1e-12)
        self.assertAlmostEqual(math.degrees(el["node"]), 45.0, places=8)
        self.assertAlmostEqual((el["peri"] + el["anomaly"]) % (2 * math.pi),
                               (math.radians(110.0) + 1.3) % (2 * math.pi), places=8)

    def test_kepler_third_law(self):
        mu = kepler.mu_for(1.0)
        self.assertAlmostEqual(kepler.orbital_period(mu, 1.0), 1.0, places=4)
        self.assertAlmostEqual(kepler.orbital_period(mu, 4.0), 8.0, places=3)

    def test_circular_velocity(self):
        mu = kepler.mu_for(1.0)
        v = kepler.circular_velocity(mu, (1.0, 0.0, 0.0))
        self.assertAlmostEqual(math.sqrt(sum(c * c for c in v)), math.sqrt(units.G), places=12)


class TestIntegrators(unittest.TestCase):
    SRC = """
    system "T" {
      body Star { mass 1 Msun }
      body P    { mass 1e-8 Msun; orbit Star { a 1 AU; e 0.3 } }
    }
    simulate 20 yr step 1 day using %s
    """

    def test_energy_conservation_ordering(self):
        drifts = {}
        for name in ("euler", "leapfrog", "yoshida"):
            drifts[name] = run(self.SRC % name).run.energy_drift()
        self.assertLess(drifts["leapfrog"], drifts["euler"])
        self.assertLess(drifts["yoshida"], drifts["leapfrog"])
        self.assertLess(drifts["yoshida"], 1e-6)

    def test_orbit_closes_after_one_period(self):
        i = run("""
        system "T" {
          body Star { mass 1 Msun }
          body P    { mass 1e-12 Msun; orbit Star { a 1 AU; e 0.2 } }
        }
        simulate %.12f yr step 1 hour using yoshida sample 1 hour
        """ % (2 * math.pi / math.sqrt(units.G)))
        traj = i.run
        first = traj.positions_of("P")[0]
        last = traj.positions_of("P")[-1]
        err = math.sqrt(sum((a - b) ** 2 for a, b in zip(first, last)))
        self.assertLess(err, 1e-4)

    def test_figure_eight_is_periodic(self):
        i = run("""
        let vx = -0.93240737 * 2 * pi * AU/yr
        let vy = -0.86473146 * 2 * pi * AU/yr
        let r0 = (0.97000436 AU, -0.24308753 AU, 0)
        system "8" {
          frame origin
          body A { mass 1 Msun; at  r0 ; velocity (-vx/2, -vy/2, 0) }
          body B { mass 1 Msun; at (-r0); velocity (-vx/2, -vy/2, 0) }
          body C { mass 1 Msun; at origin; velocity (vx, vy, 0) }
        }
        simulate 1.00682 yr step 60 s using yoshida sample 1 hour
        """)
        traj = i.run
        start = traj.positions_of("A")[0]
        end = traj.positions_of("A")[-1]
        err = math.sqrt(sum((a - b) ** 2 for a, b in zip(start, end)))
        self.assertLess(err, 2e-3)
        self.assertLess(traj.energy_drift(), 1e-11)

    def test_pure_python_matches_numpy(self):
        from ibscript.physics import nbody as nb
        saved = nb._np
        try:
            i_np = run(self.SRC % "leapfrog")
            nb._np = None
            i_py = run(self.SRC % "leapfrog")
        finally:
            nb._np = saved
        a = i_np.run.positions_of("P")[-1]
        b = i_py.run.positions_of("P")[-1]
        for x, y in zip(a, b):
            self.assertAlmostEqual(x, y, places=9)


class TestThreeD(unittest.TestCase):
    """The dynamics were always 3D; these check the 3D physics and rendering."""

    J2_SRC = """
    system "LEO" {
      body Earth { mass 1 Mearth; radius 6371 km; j2 1.08263e-3; pole (0, 0, 1) }
      body Sat   { mass 1 kg; orbit Earth { a 7000 km; e 0.001; i %s deg; node 0 deg } }
    }
    simulate 2 day step 20 s using yoshida sample 1 min
    """

    def _node_rate(self, inclination):
        """Measured dNode/dt in deg/day, and the analytic J2 prediction."""
        i = run(self.J2_SRC % inclination)
        traj = i.run
        node, _ = i.element_series(traj, "Sat", "node", unwrap=True)
        rate = (node[-1] - node[0]) / (traj.times[-1] - traj.times[0])   # rad/yr
        rate = math.degrees(rate) / 365.25                               # deg/day

        m_e = units.lookup_unit("Mearth")[0]
        a = 7000.0 * units.lookup_unit("km")[0]
        r_e = 6371.0 * units.lookup_unit("km")[0]
        e = 0.001
        n = math.sqrt(units.G * m_e / a ** 3)
        theory = (-1.5 * n * 1.08263e-3 * (r_e / a) ** 2 *
                  math.cos(math.radians(inclination)) / (1 - e * e) ** 2)
        theory = math.degrees(theory) / 365.25
        return rate, theory, i

    def test_j2_nodal_regression_matches_theory(self):
        rate, theory, _ = self._node_rate(51.6)
        self.assertLess(rate, 0.0)                        # the node regresses
        self.assertAlmostEqual(rate, theory, delta=0.02 * abs(theory))

    def test_j2_node_advances_for_a_retrograde_orbit(self):
        rate, theory, _ = self._node_rate(110.0)
        self.assertGreater(rate, 0.0)
        self.assertAlmostEqual(rate, theory, delta=0.02 * abs(theory))

    def test_j2_inclination_oscillates_but_does_not_drift(self):
        """J2 leaves the mean inclination alone; only the short-period wobble moves."""
        _, _, i = self._node_rate(51.6)
        traj = i.run
        inc, _ = i.element_series(traj, "Sat", "i")
        period, _ = i.element_series(traj, "Sat", "period")
        per_orbit = max(4, int(round(period[0] / traj.sample_dt)))

        # short-period amplitude: peak-to-peak = (3/4) J2 (R/p)^2 sin(2i)
        a = 7000.0 * units.lookup_unit("km")[0]
        r_e = 6371.0 * units.lookup_unit("km")[0]
        p = a * (1 - 0.001 ** 2)
        expected = 0.75 * 1.08263e-3 * (r_e / p) ** 2 * math.sin(2 * math.radians(51.6))
        self.assertAlmostEqual(max(inc) - min(inc), expected, delta=0.05 * expected)

        # ...and the orbit-averaged inclination is the same at both ends
        first = sum(inc[:per_orbit]) / per_orbit
        last = sum(inc[-per_orbit:]) / per_orbit
        self.assertAlmostEqual(first, last, delta=1e-5)
        self.assertLess(traj.energy_drift(), 1e-8)

    def test_j2_is_off_without_a_coefficient(self):
        plain = run(self.J2_SRC.replace("j2 1.08263e-3; ", "") % 51.6)
        node, _ = plain.element_series(plain.run, "Sat", "node", unwrap=True)
        self.assertAlmostEqual(math.degrees(node[-1] - node[0]), 0.0, delta=0.05)

    def test_j2_same_in_both_backends(self):
        from ibscript.physics import nbody as nb
        saved = nb.NUMPY_MIN_BODIES
        try:
            nb.NUMPY_MIN_BODIES = 1                       # force the NumPy path
            a = run(self.J2_SRC % 51.6)
            nb.NUMPY_MIN_BODIES = 999                     # force the pure-Python path
            b = run(self.J2_SRC % 51.6)
        finally:
            nb.NUMPY_MIN_BODIES = saved
        for x, y in zip(a.run.positions_of("Sat")[-1], b.run.positions_of("Sat")[-1]):
            self.assertAlmostEqual(x, y, places=12)

    def test_kozai_lidov_exchanges_inclination_for_eccentricity(self):
        i = run("""
        system "Triple" {
          body Star   { mass 1 Msun }
          body Planet { mass 1e-3 Msun; orbit Star { a 2 AU; e 0.02; i 68 deg } }
          body Comp   { mass 1 Msun;    orbit Star { a 15 AU; e 0.0; i 0 deg } }
        }
        simulate 1400 yr step 0.004 yr using yoshida sample 2 yr
        """)
        ecc, _ = i.element_series(i.run, "Planet", "e")
        inc, _ = i.element_series(i.run, "Planet", "i")
        sma, _ = i.element_series(i.run, "Planet", "a")
        self.assertGreater(max(ecc), 0.6)                 # e climbs a long way
        self.assertLess(math.degrees(min(inc)), 52.0)     # ...paid for with inclination
        self.assertLess((max(sma) - min(sma)) / sma[0], 0.02)   # a is left alone
        k = ecc.index(max(ecc))
        self.assertLess(inc[k], inc[0])                   # they move in opposition

    def test_report_inclinations(self):
        i = run("""
        system "S" {
          body Sun { mass 1 Msun }
          body A   { mass 1e-6 Msun; orbit Sun { a 1 AU; i 0 deg } }
          body B   { mass 1e-6 Msun; orbit Sun { a 2 AU; i 30 deg; node 0 deg } }
        }
        simulate 1 yr step 1 day
        report inclinations
        """)
        text = "\n".join(i.lines)
        self.assertIn("mutual inclinations", text)
        self.assertIn("30", text)

    def test_camera_projection(self):
        cam = Camera((0.0, 0.0, 0.0), 1.0, azimuth=0.0, elevation=0.0,
                     width=800, height=600)
        x, y, z = cam.project((0.0, 0.0, 0.0))
        self.assertAlmostEqual(x, 400.0, places=6)
        self.assertAlmostEqual(y, 300.0, places=6)
        self.assertGreater(z, 0.0)
        self.assertLess(cam.project((0.0, 0.0, 0.5))[1], 300.0)   # +z is up on screen
        self.assertIsNone(cam.project((100.0, 0.0, 0.0))[0])      # behind the camera

    def test_scene3d_svg(self):
        import xml.dom.minidom as minidom
        with tempfile.TemporaryDirectory() as d:
            run("""
            system "S" {
              body Sun { preset sun }
              body Earth { preset earth }
              body Mars { preset mars }
            }
            simulate 2 yr step 1 day sample 2 day
            plot orbits into "a.svg" projection 3d
            plot orbits into "b.svg" projection xyz azimuth 10 deg elevation 70 deg zoom 2
            plot orbits into "c.svg" projection perspective style light
            animate orbits into "d.svg" projection 3d frames 60
            """, out_dir=d)
            for name in ("a.svg", "b.svg", "c.svg", "d.svg"):
                doc = minidom.parse(os.path.join(d, name))
                self.assertEqual(doc.documentElement.tagName, "svg")

    def test_interactive_viewer_is_self_contained(self):
        with tempfile.TemporaryDirectory() as d:
            i = run("""
            system "S" { body Sun { preset sun } body Earth { preset earth } }
            simulate 2 yr step 1 day sample 2 day
            view orbits into "scene.html" trail 200 frames 120
            """, out_dir=d)
            with open(os.path.join(d, "scene.html"), encoding="utf-8") as fh:
                html = fh.read()
            self.assertTrue(html.startswith("<!doctype html>"))
            self.assertIn("const D = {", html)
            self.assertNotIn("__DATA__", html)
            self.assertNotIn("__TITLE__", html)
            self.assertNotIn("<script src", html)          # no external dependencies
            self.assertNotIn("http://", html)
            self.assertIn('"names":["Sun","Earth"]', html)
            self.assertIn("scene.html", i.outputs[0])

    def test_view_a_population(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            population C { count 40; imf kroupa between 0.3 Msun and 8 Msun; seed 2
                           profile plummer radius 1 pc }
            view cluster of C into "cluster.html"
            plot cluster of C into "cluster.svg" projection 3d
            """, out_dir=d)
            self.assertTrue(os.path.exists(os.path.join(d, "cluster.html")))
            self.assertTrue(os.path.exists(os.path.join(d, "cluster.svg")))

    def test_element_time_series_plots(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            system "S" { body Sun { preset sun } body Mars { preset mars } }
            simulate 3 yr step 1 day sample 2 day
            plot eccentricity of Mars into "e.svg"
            plot inclination of Mars into "i.svg"
            plot semimajor of Mars into "a.svg"
            plot node of Mars into "n.svg"
            plot periapsis of Mars into "p.svg"
            """, out_dir=d)
            for name in ("e.svg", "i.svg", "a.svg", "n.svg", "p.svg"):
                self.assertTrue(os.path.exists(os.path.join(d, name)), name)

    def test_view_needs_an_html_name(self):
        with self.assertRaises(IBScriptError) as ctx:
            src = ('system "S" { body A { mass 1 Msun } }\n'
                   'simulate 1 yr step 1 day\n'
                   'view orbits into "x.svg"')
            run(src)
        self.assertIn(".html", ctx.exception.render())


class TestHybridAndTides(unittest.TestCase):
    """The close-encounter integrator, and equilibrium tides."""

    SCATTER = """
    system "Scatter" {
      body Star  { mass 1 Msun }
      body Inner { mass 1e-3 Msun; orbit Star { a 1.0 AU; e 0.02 } }
      body Outer { mass 1e-3 Msun; orbit Star { a 1.15 AU; e 0.02; anomaly 40 deg } }
    }
    """

    def _run(self, src, duration, dt=None, method="leapfrog", **kw):
        return nbody.simulate(run(src).system, duration, dt, method, **kw)

    def test_whfast_fails_where_hybrid_copes(self):
        # WHFast has no business here: either its energy shows it or the
        # encounter blows the Kepler drift up outright
        try:
            wh = self._run(self.SCATTER, 200.0, 1 / 365.25, "whfast", sample_dt=2.0)
            self.assertGreater(wh.energy_drift(), 1e-2)
        except PhysicsError as exc:
            self.assertIn("hybrid", exc.hint)
        hy = self._run(self.SCATTER, 200.0, 1 / 365.25, "hybrid",
                       tolerance=1e-11, sample_dt=2.0)
        # which encounters happen is chaotic (it differs between Python
        # versions through rounding); across them hybrid keeps 4e-7 to 1.2e-5
        self.assertLess(hy.energy_drift(), 1e-4)
        self.assertGreater(hy.encounters, 0)
        self.assertGreater(hy.encounter_steps, 0)

    def test_hybrid_reaches_a_tolerance_near_rounding(self):
        # at 1e-13 the encounter integrator's error estimate is rounding
        # noise; it used to shrink its step until time stopped advancing
        hy = self._run(self.SCATTER, 70.0, 1 / 365.25, "hybrid",
                       tolerance=1e-13, sample_dt=10.0)
        self.assertLess(hy.energy_drift(), 1e-5)

    def test_whfast_says_when_its_assumption_breaks(self):
        try:
            i = run(self.SCATTER + "\nsimulate 200 yr step 1 day using whfast")
        except PhysicsError as exc:
            text = exc.hint
        else:
            text = "\n".join(i.lines)
            self.assertLess(i.run.closest_hill, 3.0)
        self.assertIn("Hill radii", text)
        self.assertIn("hybrid", text)

    def test_hybrid_matches_bs_on_a_quiet_system(self):
        src = """
        system "S" {
          body Sun { preset sun } body Earth { preset earth } body Jupiter { preset jupiter }
        }
        """
        ref = self._run(src, 40.0, None, "bs", tolerance=1e-13, sample_dt=40.0)
        hy = self._run(src, 40.0, 4 / 365.25, "hybrid", tolerance=1e-12, sample_dt=40.0)
        for name in ("Earth", "Jupiter"):
            a = ref.positions_of(name)[-1]
            b = hy.positions_of(name)[-1]
            err = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
            self.assertLess(err, 2e-4, "%s drifted by %.3g AU" % (name, err))
        self.assertEqual(hy.encounters, 0)      # nothing close, so pure WHFast

    # -- tides ---------------------------------------------------------
    EARTH_MOON = """
    system "EM" {
      body Terra  { mass 1 Mearth; radius 6371 km; k2 0.299; q %s
                    rotation 23.9345 hour; tilt 0 deg; inertia 0.3307 }
      body Selene { mass 0.0123000371 Mearth
                    orbit Terra { a 384748 km; e 0.0549; i 5.145 deg } }
    }
    """

    def _recession(self, q, span=40.0):
        """da/dt of the Moon, in cm per year."""
        system = run(self.EARTH_MOON % q if q else
                     self.EARTH_MOON.replace("k2 0.299; q %s", "")).system
        mu = units.G * (system.bodies[0].mass + system.bodies[1].mass)
        tr = nbody.simulate(system, span, None, "bs", tolerance=1e-13,
                            sample_dt=span / 200)
        xs, ys = tr.times, []
        for i in range(len(tr)):
            r = [tr.pos[i][1][k] - tr.pos[i][0][k] for k in range(3)]
            v = [tr.vel[i][1][k] - tr.vel[i][0][k] for k in range(3)]
            ys.append(kepler.state_to_elements(mu, r, v)["a"])
        n = len(xs)
        mx, my = sum(xs) / n, sum(ys) / n
        slope = (sum((x - mx) * (y - my) for x, y in zip(xs, ys))
                 / sum((x - mx) ** 2 for x in xs))
        return slope * units.AU_M * 100.0

    def test_lunar_recession(self):
        """Lunar laser ranging has measured 3.830 cm/yr since 1969."""
        rate = self._recession(12)
        self.assertAlmostEqual(rate, 3.83, delta=0.25)

    def test_recession_scales_inversely_with_q(self):
        fast, slow = self._recession(6, 25.0), self._recession(24, 25.0)
        self.assertAlmostEqual(fast / slow, 4.0, delta=0.3)

    def test_no_tide_without_a_quality_factor(self):
        system = run("""
        system "EM" {
          body Terra  { mass 1 Mearth; radius 6371 km; rotation 23.9345 hour
                        tilt 0 deg }
          body Selene { mass 0.0123 Mearth; orbit Terra { a 384748 km; e 0.0549 } }
        }
        """).system
        tr = nbody.simulate(system, 20.0, None, "bs", tolerance=1e-13, sample_dt=1.0)
        self.assertFalse(tr.force.tidal)

    def test_a_locked_hot_jupiter_circularises(self):
        i = run("""
        system "HJ" {
          body Star   { mass 1 Msun; radius 1 Rsun; rotation 25 day; tilt 0 deg }
          body Planet { mass 1 Mjup; radius 1 Rjup; k2 0.38; q 3e4; inertia 0.25
                        rotation 4.1 day; tilt 0 deg
                        orbit Star { a 0.05 AU; e 0.15 } }
        }
        simulate 30 yr using bs tolerance 1e-11 sample 0.5 yr
        """)
        ecc, _ = i.element_series(i.run, "Planet", "e")
        sma, _ = i.element_series(i.run, "Planet", "a")
        self.assertLess(ecc[-1], ecc[0])          # eccentricity damps
        self.assertLess(sma[-1], sma[0])          # and the orbit shrinks
        # e-folding time near the analytic (2/21)(Q/k2)(m/M)(a/R)^5 / n
        times = i.run.times
        rate = (ecc[-1] - ecc[0]) / (times[-1] - times[0])
        tau = abs(ecc[-1] / rate)
        # an order-of-magnitude check against
        # (2/21)(Q/k2)(m_p/M)(a/R_p)^5 / n = 1.8e8 yr
        self.assertGreater(tau, 5e6)
        self.assertLess(tau, 2e9)

    def test_the_lag_does_not_diverge_at_synchronous_rotation(self):
        """A constant-Q lag goes to infinity as |Omega - n| -> 0 unless the
        tidal frequency is floored, which used to blow the answer up."""
        i = run("""
        system "Sync" {
          body Star   { mass 1 Msun; radius 1 Rsun; rotation 25 day; tilt 0 deg }
          body Planet { mass 1 Mjup; radius 1 Rjup; k2 0.38; q 3e4; inertia 0.25
                        rotation 4.0839 day; tilt 0 deg
                        orbit Star { a 0.05 AU; e 0.05 } }
        }
        simulate 10 yr using bs tolerance 1e-11 sample 0.5 yr
        """)
        sma, _ = i.element_series(i.run, "Planet", "a")
        self.assertLess(abs(sma[-1] / sma[0] - 1.0), 1e-3)
        self.assertLess(i.run.energy_drift(), 1e-6)

    def test_report_tides(self):
        i = run(self.EARTH_MOON % 12 + """
        simulate 15 yr using bs tolerance 1e-13 sample 0.2 yr
        report tides
        """)
        text = "\n".join(i.lines)
        self.assertIn("spin period", text)
        self.assertIn("Selene about Terra", text)
        self.assertIn("da/dt", text)


class TestArchiveAndTiming(unittest.TestCase):
    """Real exoplanet systems, and what you would observe of them."""

    @staticmethod
    def _reachable():
        from ibscript import archive
        try:
            archive.fetch("TRAPPIST-1")
            return True
        except IBScriptError:
            return False

    def setUp(self):
        if not self._reachable():
            self.skipTest("the NASA Exoplanet Archive is not reachable and "
                          "nothing is cached")

    def test_trappist1_loads_with_its_published_parameters(self):
        i = run('system "T1" { from archive "TRAPPIST-1" }')
        system = i.system
        self.assertEqual(len(system.bodies), 8)            # star + 7 planets
        self.assertEqual([b.name for b in system.bodies][1:],
                         ["b", "c", "d", "e", "f", "g", "h"])
        star = system.bodies[0]
        self.assertAlmostEqual(star.mass, 0.0898, delta=0.01)
        # published semi-major axes
        for name, a in (("b", 0.01154), ("e", 0.02925), ("h", 0.06189)):
            body = system.by_name(name)
            r = math.sqrt(sum((body.position[k] - star.position[k]) ** 2
                              for k in range(3)))
            self.assertAlmostEqual(r, a, delta=0.35 * a)   # r varies around a
        self.assertEqual(system.archive["host"], "TRAPPIST-1")

    def test_the_resonant_chain_comes_out_of_the_integration(self):
        i = run("""
        system "T1" { from archive "TRAPPIST-1" }
        simulate 6 yr step 0.0001 yr using whfast sample 0.01 yr
        report resonances
        """)
        text = "\n".join(i.lines)
        self.assertLess(i.run.energy_drift(), 1e-6)
        for ratio in ("3:2", "5:3", "8:5", "4:3"):
            self.assertIn(ratio, text)

    def test_an_unknown_host_suggests_real_ones(self):
        with self.assertRaises(IBScriptError) as ctx:
            run('system "X" { from archive "Tatooine Prime" }')
        self.assertIn("Tatooine Prime", str(ctx.exception))

    def test_transit_timing(self):
        i = run("""
        system "T1" { from archive "TRAPPIST-1" }
        observer { toward (0, 0, 1) }
        simulate 1 yr step 0.00005 yr using whfast sample 0.00005 yr
        observe transit timing
        """)
        ttv = i.obs["ttv"]
        self.assertIn("b", ttv)
        # the fitted period should match what the archive says
        self.assertAlmostEqual(ttv["b"]["period"] * 365.25, 1.5108, delta=0.01)
        self.assertAlmostEqual(ttv["e"]["period"] * 365.25, 6.1010, delta=0.05)
        self.assertGreater(ttv["b"]["transits"], 200)
        # a resonant chain has TTVs of order minutes to an hour
        self.assertGreater(ttv["b"]["rms_minutes"], 0.5)
        self.assertLess(ttv["b"]["rms_minutes"], 200.0)

    def test_linear_ephemeris_fit(self):
        # a perfectly periodic clock has no timing variation
        exact = [2.0 + 3.0 * k for k in range(10)]
        summary = analysis.ttv_summary(exact)
        self.assertAlmostEqual(summary["period"], 3.0, places=12)
        self.assertAlmostEqual(summary["t0"], 2.0, places=12)
        self.assertLess(summary["rms_minutes"], 1e-6)
        # add a known wobble and it should come back out
        import math as _m
        wobbled = [t + 1e-4 * _m.sin(k) for k, t in enumerate(exact)]
        summary = analysis.ttv_summary(wobbled)
        self.assertGreater(summary["rms_minutes"], 10.0)


class TestParallelSweeps(unittest.TestCase):
    SRC = """
    for a = 1.10 AU to 1.60 AU in 11 steps %s {
      system "t" {
        body Star  { mass 1 Msun }
        body Inner { mass 1e-3 Msun; orbit Star { a 1.0 AU; e 0.02 } }
        body Outer { mass 1e-3 Msun; orbit Star { a a; e 0.02; anomaly 40 deg } }
      }
      simulate 300 yr step 2 day using leapfrog sample 5 yr
      collect a, survived(), max_e("Inner") into "map.csv"
    }
    """

    def _map(self, clause):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC % clause, out_dir=d)
            with open(os.path.join(d, "map.csv")) as fh:
                return fh.read()

    def test_parallel_matches_serial_exactly(self):
        if not hasattr(os, "fork"):
            self.skipTest("parallel sweeps need fork")
        self.assertEqual(self._map(""), self._map("parallel 4"))

    def test_parallel_keeps_the_rows_in_order(self):
        if not hasattr(os, "fork"):
            self.skipTest("parallel sweeps need fork")
        rows = self._map("parallel 4").strip().split("\n")[1:]
        xs = [float(r.split(",")[0]) for r in rows]
        self.assertEqual(xs, sorted(xs))
        self.assertEqual(len(xs), 11)


class TestCheckpoints(unittest.TestCase):
    SRC = """
    system "S" {
      body Sun { preset sun } body Earth { preset earth } body Jupiter { preset jupiter }
    }
    simulate %d yr step 4 day using whfast sample 5 yr
    checkpoint "run.ckpt" every 10 yr resume
    """

    def test_resuming_continues_where_it_stopped(self):
        with tempfile.TemporaryDirectory() as d:
            first = run(self.SRC % 40, out_dir=d)
            self.assertTrue(os.path.exists(os.path.join(d, "run.ckpt")))
            self.assertGreater(first.run.checkpoints, 1)
            self.assertIsNone(first.run.resumed_from)

            second = run(self.SRC % 80, out_dir=d)
            self.assertAlmostEqual(second.run.resumed_from, 40.0, places=6)
            # it only had to integrate the second half
            self.assertLess(second.run.steps, 0.6 * first.run.steps * 2)

            os.remove(os.path.join(d, "run.ckpt"))
            whole = run(self.SRC % 80, out_dir=d)
            a = second.run.positions_of("Earth")[-1]
            b = whole.run.positions_of("Earth")[-1]
            err = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
            self.assertLess(err, 1e-6, "resumed run diverged by %.3g AU" % err)

    def test_a_checkpoint_past_the_end_is_reported(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC % 40, out_dir=d)
            with self.assertRaises(IBScriptError) as ctx:
                run(self.SRC % 20, out_dir=d)
            self.assertIn("already at", str(ctx.exception))

    def test_a_checkpoint_only_resumes_its_own_system(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC % 20, out_dir=d)
            with self.assertRaises(IBScriptError) as ctx:
                run("""
                system "Other" { body Sun { preset sun } body Mars { preset mars } }
                simulate 40 yr step 4 day using whfast checkpoint "run.ckpt" resume
                """, out_dir=d)
            self.assertIn("checkpoint", str(ctx.exception).lower())

    def test_checkpoint_files_are_written_atomically(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC % 20, out_dir=d)
            # no half-written temporary left behind
            self.assertEqual([f for f in os.listdir(d) if f.endswith(".part")], [])
            import json as _json
            with open(os.path.join(d, "run.ckpt")) as fh:
                data = _json.load(fh)
            self.assertEqual(data["format"], "ibscript-checkpoint-1")
            self.assertEqual([b["name"] for b in data["bodies"]],
                             ["Sun", "Earth", "Jupiter"])


class TestSweeps(unittest.TestCase):
    """`for` and `collect`: running a grid and writing one row per trial."""

    MAP = """
    for a = %s to %s in %d steps {
      system "trial" {
        body Star  { mass 1 Msun }
        body Inner { mass 1e-3 Msun; orbit Star { a 1.0 AU; e 0.02 } }
        body Outer { mass 1e-3 Msun; orbit Star { a a; e 0.02; anomaly 40 deg } }
      }
      simulate %s yr step 2 day using leapfrog sample 4 yr
      collect a as "a_outer", survived(), max_e("Inner"), drift() into "map.csv"
    }
    """

    def _map(self, d, lo="1.10 AU", hi="1.50 AU", n=5, span=300):
        run(self.MAP % (lo, hi, n, span), out_dir=d)
        import csv as _csv
        with open(os.path.join(d, "map.csv")) as fh:
            return list(_csv.DictReader(fh))

    def test_a_sweep_writes_one_row_per_trial(self):
        with tempfile.TemporaryDirectory() as d:
            rows = self._map(d, n=5)
            self.assertEqual(len(rows), 5)
            self.assertEqual(list(rows[0]),
                             ["a_outer", "survived()", "max_e(Inner)", "drift()"])
            xs = [float(r["a_outer"]) for r in rows]
            self.assertAlmostEqual(xs[0], 1.10, places=6)
            self.assertAlmostEqual(xs[-1], 1.50, places=6)

    def test_the_sweep_finds_the_stability_boundary(self):
        with tempfile.TemporaryDirectory() as d:
            rows = self._map(d, "1.10 AU", "1.55 AU", 10, 800)
            alive = [float(r["a_outer"]) for r in rows if r["survived()"] == "1"]
            dead = [float(r["a_outer"]) for r in rows if r["survived()"] != "1"]
            self.assertTrue(dead, "nothing was destroyed; the grid is too wide")
            self.assertTrue(alive, "nothing survived; the grid is too tight")
            # Gladman's criterion: pairs wider than 2*sqrt(3) mutual Hill
            # radii are safe, so everything clear of it survives. Inside it
            # the dynamics is chaotic and a trial may live by luck, so only
            # the outermost loss is held to the boundary.
            rh = (2e-3 / 3.0) ** (1 / 3.0) * 0.5 * (1.0 + 1.3)
            edge = 1.0 + 2 * math.sqrt(3) * rh
            self.assertTrue(all(float(r["a_outer"]) in alive for r in rows
                                if float(r["a_outer"]) > edge + 0.02), rows)
            self.assertAlmostEqual(max(dead) - 1.0, 3.46 * rh, delta=0.12)

    def test_a_failed_trial_still_produces_a_row(self):
        # which trial overflows depends on rounding in a chaotic run, so pin
        # the pure-Python path this expectation was measured on
        with python_only(), tempfile.TemporaryDirectory() as d:
            # whfast cannot survive the close encounters in the tight trials
            run("""
            for a = 1.16 AU to 1.28 AU in 4 steps {
              system "t" {
                body Star  { mass 1 Msun }
                body Inner { mass 1e-3 Msun; orbit Star { a 1.0 AU; e 0.02 } }
                body Outer { mass 1e-3 Msun; orbit Star { a a; e 0.02
                                                          anomaly 40 deg } }
              }
              simulate 400 yr step 1 day using whfast sample 2 yr
              collect a, survived(), max_e("Inner") into "m.csv"
            }
            """, out_dir=d)
            import csv as _csv
            with open(os.path.join(d, "m.csv")) as fh:
                rows = list(_csv.DictReader(fh))
            self.assertEqual(len(rows), 4, "a blown-up trial left a hole in the map")
            failed = [r for r in rows if r["max_e(Inner)"] == "nan"]
            self.assertTrue(failed)
            for r in failed:
                self.assertEqual(r["survived()"], "0")

    def test_range_forms(self):
        i = run("""
        let seen = 0
        for x = 1 AU to 2 AU step 0.25 AU { print x }
        for y in 1 Mearth, 10 Mearth, 1 Mjup { print y }
        """)
        # only the `print` output, not the sweep's own header lines
        printed = [ln for ln in i.lines
                   if not ln.startswith(("sweep", " ", "note"))]
        self.assertEqual([p for p in printed if p.endswith("AU")],
                         ["1 AU", "1.25 AU", "1.5 AU", "1.75 AU", "2 AU"])
        # masses print in the display unit for their dimension, which is Msun
        masses = [p for p in printed if p.endswith("Msun")]
        self.assertEqual(len(masses), 3)
        self.assertAlmostEqual(float(masses[0].split()[0]) / 3.00349e-06, 1.0,
                               places=3)
        self.assertAlmostEqual(float(masses[2].split()[0]) / 9.54576e-04, 1.0,
                               places=3)

    def test_the_loop_variable_does_not_escape(self):
        i = run("""
        let a = 99 AU
        for a = 1 AU to 2 AU in 2 steps { print a }
        print a
        """)
        self.assertEqual(i.env["a"].to("AU"), 99.0)
        self.assertIn("99 AU", i.lines[-1])

    def test_nested_sweeps_share_one_file(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            for e = 0.0 to 0.1 in 2 steps {
              for a = 1.4 AU to 1.5 AU in 3 steps {
                system "t" {
                  body Star  { mass 1 Msun }
                  body Inner { mass 1e-4 Msun; orbit Star { a 1.0 AU } }
                  body Outer { mass 1e-4 Msun; orbit Star { a a; e e } }
                }
                simulate 60 yr step 2 day using whfast sample 5 yr
                collect a, e, survived() into "grid.csv"
              }
            }
            """, out_dir=d)
            import csv as _csv
            with open(os.path.join(d, "grid.csv")) as fh:
                rows = list(_csv.DictReader(fh))
            self.assertEqual(len(rows), 6)          # 2 x 3, nothing truncated
            self.assertEqual(len({r["e"] for r in rows}), 2)
            self.assertEqual(len({r["a"] for r in rows}), 3)

    def test_measurements_of_a_run(self):
        i = run("""
        system "S" {
          body Sun { preset sun } body Earth { preset earth } body Mars { preset mars }
        }
        simulate 30 yr step 2 day using whfast sample 1 yr
        """)
        env = {}
        for expr, check in (
                ("drift()", lambda v: 0 < v < 1e-6),
                ("survived()", lambda v: v == 1.0),
                ("max_e(\"Earth\")", lambda v: 0.01 < v < 0.03),
                ("final_a(\"Mars\")", lambda v: abs(v - 1.5237) < 0.01),
                ("min_separation(\"Earth\", \"Mars\")", lambda v: 0.3 < v < 0.8),
                ("steps()", lambda v: v > 1000)):
            j = run("""
            system "S" {
              body Sun { preset sun } body Earth { preset earth }
              body Mars { preset mars }
            }
            simulate 30 yr step 2 day using whfast sample 1 yr
            let value = %s
            """ % expr)
            v = j.env["value"].value
            self.assertTrue(check(v), "%s gave %r" % (expr, v))

    def test_measurement_without_a_run_is_a_clear_error(self):
        with self.assertRaises(IBScriptError) as ctx:
            run("let x = drift()")
        self.assertIn("simulation", str(ctx.exception))


class TestSimulationCore(unittest.TestCase):
    """The integrators, the force model, and the analysis, each checked against
    something published or analytic."""

    KEP = """
    system "K" {
      body Star { mass 1 Msun }
      body P    { mass 1e-9 Msun; orbit Star { a 1 AU; e %s } }
    }
    """

    # -- Kepler propagation -------------------------------------------
    def test_universal_kepler_is_exact(self):
        mu = kepler.mu_for(1.0)
        worst = 0.0
        for e in (0.0, 0.0167, 0.7, 0.95, 0.995, 0.99999, 1.4, 4.0):
            for frac in (0.01, 0.37, 1.0, 2.7, -0.4):
                a = 2.0
                r0, v0 = kepler.elements_to_state(
                    mu, a=a, e=e, i=0.5, node=0.4, peri=1.1, anomaly=0.3)
                n = math.sqrt(mu / a ** 3)
                dt = frac * (2 * math.pi / n if e < 1 else 1.0)
                r1, v1 = kepler.elements_to_state(
                    mu, a=a, e=e, i=0.5, node=0.4, peri=1.1, anomaly=0.3 + n * dt)
                r2, v2 = kepler.kepler_step(mu, r0, v0, dt)
                scale = math.sqrt(sum(c * c for c in r1)) or 1.0
                worst = max(worst, math.sqrt(sum((x - y) ** 2
                                                 for x, y in zip(r1, r2))) / scale)
        self.assertLess(worst, 1e-11, "universal Kepler step lost accuracy")

    # -- integrators ---------------------------------------------------
    def _run(self, src, duration, dt=None, method="leapfrog", **kw):
        system = run(src).system
        return nbody.simulate(system, duration, dt, method, **kw)

    def test_every_integrator_reproduces_the_same_orbit(self):
        src = self.KEP % "0.3"
        ref = self._run(src, 12.0, 1.0 / 365.25, "bs", tolerance=1e-13, sample_dt=12.0)
        want = ref.positions_of("P")[-1]
        for method, dt, kw in (("leapfrog", 0.2 / 365.25, {}),
                               ("yoshida", 1.0 / 365.25, {}),
                               ("pefrl", 1.0 / 365.25, {}),
                               ("rk4", 1.0 / 365.25, {}),
                               ("whfast", 1.0 / 365.25, {}),
                               ("dp54", None, {"tolerance": 1e-12})):
            tr = self._run(src, 12.0, dt, method, sample_dt=12.0, **kw)
            got = tr.positions_of("P")[-1]
            err = math.sqrt(sum((a - b) ** 2 for a, b in zip(want, got)))
            self.assertLess(err, 3e-3, "%s disagrees by %.3g AU" % (method, err))

    def test_symplectic_error_is_bounded_and_rk4_drifts(self):
        src = self.KEP % "0.2"
        bounded = self._run(src, 400.0, 2.0 / 365.25, "leapfrog", sample_dt=1.0)
        drifting = self._run(src, 400.0, 2.0 / 365.25, "rk4", sample_dt=1.0)
        def growth(tr):
            """How much the energy error grows from mid-run to the end."""
            e0 = tr.energy[0]
            mid = max(abs((e - e0) / e0) for e in tr.energy[:len(tr) // 2])
            end = max(abs((e - e0) / e0) for e in tr.energy[len(tr) // 2:])
            return end / max(mid, 1e-300)
        # a symplectic scheme oscillates inside a fixed envelope
        self.assertLess(growth(bounded), 1.6)
        # rk4 ratchets: the second half is measurably worse than the first
        self.assertGreater(growth(drifting), 1.8)

    def test_adaptive_integrators_hit_their_tolerance(self):
        src = self.KEP % "0.6"
        for method, tol in (("bs", 1e-12), ("dp54", 1e-10)):
            tr = self._run(src, 40.0, None, method, tolerance=tol, sample_dt=10.0)
            self.assertLess(tr.energy_drift(), tol * 500,
                            "%s missed its tolerance" % method)
            self.assertTrue(tr.adaptive)

    def test_whfast_beats_leapfrog_at_the_same_step(self):
        src = """
        system "S" {
          body Sun { preset sun }
          body Earth { preset earth }
          body Jupiter { preset jupiter }
        }
        """
        dt = 8.0 / 365.25
        wh = self._run(src, 120.0, dt, "whfast", sample_dt=2.0)
        lf = self._run(src, 120.0, dt, "leapfrog", sample_dt=2.0)
        self.assertLess(wh.energy_drift(), 0.2 * lf.energy_drift())

    def test_coincident_bodies_are_reported_clearly(self):
        with self.assertRaises(IBScriptError) as ctx:
            run("""
            system "S" { body A { mass 1 Msun } body B { mass 1 Msun } }
            simulate 1 yr step 1 day
            """)
        self.assertIn("same position", str(ctx.exception))
        self.assertIn("orbit", ctx.exception.render())

    # -- relativity ----------------------------------------------------
    def _perihelion_rate(self, relativity):
        src = """
        system "M" {
          body Sun { mass 1 Msun }
          body Mercury { mass 1.66012e-7 Msun
                         orbit Sun { a 0.38709893 AU; e 0.20563069 } }
        }
        """
        tr = self._run(src, 120.0, 2.0 / 365.25, "whfast", sample_dt=0.5,
                       relativity=relativity)
        mu = units.G * (1.0 + 1.66012e-7)
        peri = []
        for i in range(len(tr)):
            r = [tr.pos[i][1][k] - tr.pos[i][0][k] for k in range(3)]
            v = [tr.vel[i][1][k] - tr.vel[i][0][k] for k in range(3)]
            peri.append(kepler.state_to_elements(mu, r, v)["peri"])
        for i in range(1, len(peri)):
            while peri[i] - peri[i - 1] > math.pi:
                peri[i] -= 2 * math.pi
            while peri[i] - peri[i - 1] < -math.pi:
                peri[i] += 2 * math.pi
        return math.degrees((peri[-1] - peri[0]) / tr.times[-1]) * 3600 * 100

    def test_mercury_perihelion_advance(self):
        """The classic test: 42.98 arcsec per century, from the 1PN term."""
        self.assertAlmostEqual(self._perihelion_rate(True), 42.98, delta=0.15)
        self.assertAlmostEqual(self._perihelion_rate(False), 0.0, delta=0.05)

    # -- radiation -----------------------------------------------------
    def test_poynting_robertson_drag_rate(self):
        """A grain spirals in at da/dt = -2 beta GM / (c a), which is the
        familiar 400 a^2 / beta years."""
        beta = 0.05
        # start on the circular orbit for the *radiation-reduced* gravity,
        # otherwise the pressure term alone would inflate the orbit
        v = math.sqrt((1.0 - beta) * units.G * 1.0 / 1.0)
        src = """
        system "D" {
          frame origin
          body Sun  { mass 1 Msun; luminosity 1 Lsun; fixed }
          body Dust { mass 1e-20 Msun; beta %s
                      at (1 AU, 0, 0); velocity (0, %.10f AU/yr, 0) }
        }
        """ % (beta, v)
        tr = self._run(src, 4.0, 0.5 / 365.25, "leapfrog", sample_dt=0.25)
        mu = units.G * 1.0 * (1.0 - beta)
        def sma(i):
            r = [tr.pos[i][1][k] - tr.pos[i][0][k] for k in range(3)]
            v = [tr.vel[i][1][k] - tr.vel[i][0][k] for k in range(3)]
            return kepler.state_to_elements(mu, r, v)["a"]
        rate = (sma(len(tr) - 1) - sma(0)) / tr.times[-1]
        theory = -2.0 * beta * units.G * 1.0 / (units.C * 1.0)
        self.assertLess(rate, 0.0, "the grain should spiral inwards")
        self.assertAlmostEqual(rate, theory, delta=0.12 * abs(theory))

    # -- collisions ----------------------------------------------------
    def test_collisions_conserve_mass_and_momentum(self):
        src = """
        system "C" {
          frame origin
          body A { mass 1 Msun;   radius 0.05 AU; at (0, 0, 0); velocity (0, 0, 0) }
          body B { mass 0.5 Msun; radius 0.05 AU; at (1 AU, 0, 0)
                   velocity (-2 AU/yr, 0, 0) }
        }
        """
        system = run(src).system
        m0 = sum(b.mass for b in system.bodies)
        p0 = [sum(b.mass * b.velocity[k] for b in system.bodies) for k in range(3)]
        tr = nbody.simulate(system, 2.0, 0.002, "leapfrog", sample_dt=0.01,
                            collisions=True)
        self.assertEqual(len(tr.collisions), 1)
        self.assertEqual(tr.active, [0])
        self.assertEqual(tr.gone[1]["into"], 0)
        self.assertAlmostEqual(sum(tr.masses_at(-1)), m0, places=12)
        p1 = [sum(m * v[k] for m, v in zip(tr.masses_at(-1), tr.vel[-1])) for k in range(3)]
        for a, b in zip(p0, p1):
            self.assertAlmostEqual(a, b, places=9)
        # the declared system is untouched
        self.assertEqual(len(system.bodies), 2)
        self.assertEqual(system.bodies[0].mass, 1.0)

    MERGE = """
    system "M" {
      frame origin
      body Star { mass 1 Msun; radius 0.01 AU; at (0, 0, 0) }
      body A { mass 1e-3 Msun; radius 0.001 AU; at (1 AU, 0, 0); velocity (0, 0.5 AU/yr, 0) }
      body B { mass 1e-3 Msun; radius 0.001 AU; at (-1 AU, 0, 0); velocity (0, -6.28 AU/yr, 0) }
    }
    """

    def test_bodies_keep_their_columns_through_a_merger(self):
        with tempfile.TemporaryDirectory() as d:
            i = run(self.MERGE + 'simulate 1 yr step 0.001 yr collisions\n'
                    'record A.position, B.position every 0.1 yr into "m.csv"\n'
                    'let eb = max_e(B)', out_dir=d)
            with open(os.path.join(d, "m.csv")) as fh:
                rows = list(csv_reader(fh))
        self.assertEqual(len(i.run.collisions), 1)
        self.assertEqual(rows[1][1:], ["1", "0", "0", "-1", "0", "0"])
        self.assertEqual(rows[-1][1:4], ["", "", ""])       # A is gone by the end
        self.assertNotEqual(rows[-1][4], "")
        self.assertLess(i.env["eb"].value, 0.1)             # B's own nearly circular orbit

    def test_rerunning_after_a_merger_starts_from_the_declared_system(self):
        i = run(self.MERGE + 'simulate 1 yr step 0.001 yr collisions\n'
                'simulate 0.01 yr step 0.001 yr')
        self.assertEqual(len(i.run.collisions), 0)
        self.assertEqual(i.run.active, [0, 1, 2])
        self.assertAlmostEqual(i.run.pos[0][1][0], 1.0)

    def test_continue_after_a_merger(self):
        i = run(self.MERGE + 'simulate 0.5 yr step 0.001 yr collisions\n'
                'continue 0.5 yr\nburn B 1 km/s\ncontinue 0.2 yr\n'
                'let t = time()\nlet d = drift()')
        self.assertAlmostEqual(i.env["t"].value, 1.2, places=9)
        self.assertEqual(i.run.active, [0, 2])
        self.assertEqual(i.run.pos[-1][1], i.run.pos[-1][0])   # A rides with Star
        self.assertAlmostEqual(sum(i.run.masses_at(-1)), 1.002, places=12)
        with self.assertRaises(IBScriptError):
            run(self.MERGE + 'simulate 0.5 yr step 0.001 yr collisions\nburn A 1 km/s')

    def test_merger_keeps_tides_and_j2_on_the_right_body(self):
        src = """
        system "T" {
          frame origin
          body Star { mass 1 Msun; radius 0.01 AU; at (0, 0, 0) }
          body X { mass 1e-6 Msun; radius 0.001 AU; at (-0.02 AU, 0, 0); velocity (0, 0, 0) }
          body P { mass 1e-3 Msun; radius 0.0005 AU; j2 0.01; orbit Star { a 0.5 AU } }
        }
        """
        i = run(src + 'simulate 0.05 yr step 0.0001 yr collisions')
        self.assertEqual(i.run.collisions[0]["absorbed"], "X")
        self.assertEqual([e[0] for e in i.run.force.oblate], [1])    # P's slot after X left

    # -- external potentials -------------------------------------------
    def test_milky_way_rotation_curve(self):
        mw = potentials.milky_way()
        kpc = potentials.KPC
        v8 = mw.v_circ(8.2 * kpc) / potentials.KMS
        self.assertAlmostEqual(v8, 215.0, delta=15.0)
        # flat between 3 and 20 kpc
        speeds = [mw.v_circ(r * kpc) / potentials.KMS for r in (3, 5, 8, 12, 20)]
        self.assertLess(max(speeds) - min(speeds), 25.0)
        self.assertGreater(mw.enclosed_mass(8.2 * kpc), 5e10)
        self.assertLess(mw.enclosed_mass(8.2 * kpc), 1.5e11)

    def test_a_star_on_a_galactic_orbit(self):
        i = run("""
        system "G" {
          units { length: pc, time: Myr }
          potential milkyway
          body Star { mass 1 Msun; at (8200 pc, 0, 0); velocity (0, 211 km/s, 0) }
        }
        simulate 400 Myr step 0.2 Myr using leapfrog sample 2 Myr
        """)
        self.assertEqual(i.system.frame, "origin")      # the potential sets it
        tr = i.run
        kpc = potentials.KPC
        radii = [math.hypot(p[0][0], p[0][1]) / kpc for p in tr.pos]
        # launched at the local circular speed, so the orbit stays near-circular
        self.assertLess(max(radii) - min(radii), 0.6)
        self.assertLess(tr.energy_drift(), 1e-5)

    def test_potential_energy_includes_the_field(self):
        i = run("""
        system "G" {
          potential point { mass 1e6 Msun }
          body Star { mass 1 Msun; at (1000 AU, 0, 0)
                      velocity (0, 198.68 AU/yr, 0) }   # circular at 1000 AU
        }
        simulate 100 yr step 0.002 yr sample 5 yr
        """)
        self.assertLess(i.run.energy_drift(), 1e-6)
        self.assertLess(i.run.energy[0], 0.0)

    # -- Barnes-Hut ----------------------------------------------------
    def test_tree_matches_direct_summation(self):
        import random as _random
        from ibscript.physics.forces import newtonian_py
        from ibscript.physics.tree import BarnesHut
        rng = _random.Random(11)
        n = 300
        pos = [[rng.gauss(0, 1) for _ in range(3)] for _ in range(n)]
        mass = [rng.uniform(0.2, 3.0) for _ in range(n)]
        exact = [[0.0] * 3 for _ in range(n)]
        newtonian_py(pos, mass, 1e-4, exact)

        def mean_error(theta):
            bh = BarnesHut(theta=theta)
            acc = [[0.0] * 3 for _ in range(n)]
            bh.accel(pos, mass, 1e-4, acc)
            num = sum(math.sqrt(sum((acc[i][k] - exact[i][k]) ** 2 for k in range(3)))
                      for i in range(n))
            den = sum(math.sqrt(sum(exact[i][k] ** 2 for k in range(3)))
                      for i in range(n))
            return num / den

        self.assertLess(mean_error(0.0), 1e-12)      # exact when nothing is lumped
        self.assertLess(mean_error(0.5), 1e-2)
        self.assertGreater(mean_error(0.9), mean_error(0.3))

    # -- chaos ---------------------------------------------------------
    def test_megno_separates_regular_from_chaotic(self):
        regular = analysis.megno(run("""
        system "R" { body Sun { mass 1 Msun }
                     body P { mass 1e-9 Msun; orbit Sun { a 1 AU; e 0.1 } } }
        """).system, 200.0, 1.0 / 365.25)
        self.assertAlmostEqual(regular["final"], 2.0, delta=0.25)
        self.assertFalse(regular["chaotic"])

        chaotic = analysis.megno(run("""
        system "C" { body Sun { mass 1 Msun }
                     body B { mass 2e-3 Msun; orbit Sun { a 1.00 AU; e 0.05 } }
                     body C { mass 2e-3 Msun; orbit Sun { a 1.15 AU; e 0.05
                                                          anomaly 40 deg } } }
        """).system, 400.0, 1.0 / 365.25)
        self.assertGreater(chaotic["final"], 20.0)
        self.assertTrue(chaotic["chaotic"])
        self.assertLess(chaotic["lyapunov_time"], 50.0)

    # -- resonances and stability --------------------------------------
    def test_finds_the_jupiter_saturn_great_inequality(self):
        i = run("""
        system "O" {
          body Sun { preset sun } body Jupiter { preset jupiter }
          body Saturn { preset saturn }
        }
        simulate 200 yr step 8 day using whfast sample 1 yr
        report resonances
        """)
        text = "\n".join(i.lines)
        self.assertIn("5:2", text)               # the Great Inequality
        self.assertIn("Jupiter", text)

    def test_amd_reproduces_the_published_solar_system_result(self):
        """Laskar & Petit (2017): the giants are AMD stable, the terrestrials
        are not - which is why Mercury's orbit is the one at risk."""
        planets = [("Mercury", 1.66012e-7, 0.38710, 0.2056, math.radians(7.00)),
                   ("Venus", 2.44784e-6, 0.72333, 0.0068, math.radians(3.39)),
                   ("Earth", 3.00349e-6, 1.0, 0.0167, 0.0),
                   ("Mars", 3.22715e-7, 1.52371, 0.0934, math.radians(1.85)),
                   ("Jupiter", 9.54791e-4, 5.20289, 0.0484, math.radians(1.30)),
                   ("Saturn", 2.85886e-4, 9.53668, 0.0539, math.radians(2.49)),
                   ("Uranus", 4.36624e-5, 19.18916, 0.0473, math.radians(0.77)),
                   ("Neptune", 5.15139e-5, 30.06992, 0.0086, math.radians(1.77))]
        total, pairs = analysis.amd_stability(1.0, planets)
        verdict = {(p["inner"], p["outer"]): p["stable"] for p in pairs}
        self.assertFalse(verdict[("Mercury", "Venus")])
        self.assertFalse(verdict[("Venus", "Earth")])
        self.assertTrue(verdict[("Mars", "Jupiter")])
        self.assertTrue(verdict[("Jupiter", "Saturn")])
        self.assertTrue(verdict[("Saturn", "Uranus")])
        self.assertTrue(verdict[("Uranus", "Neptune")])
        self.assertGreater(total, 0.0)

    def test_hill_separations(self):
        # Jupiter and Saturn sit about 8 mutual Hill radii apart
        self.assertAlmostEqual(
            analysis.hill_separation(1.0, 9.5479e-4, 5.2029, 2.8588e-4, 9.5367),
            7.9, delta=0.6)
        # a pair inside 2*sqrt(3) is Hill unstable
        self.assertLess(analysis.hill_separation(1.0, 2e-3, 1.0, 2e-3, 1.15), 3.47)

    # -- period searches -----------------------------------------------
    def test_periodogram_recovers_an_injected_planet(self):
        import random as _random
        i = run("""
        system "HJ" {
          body Star { mass 1 Msun; radius 1 Rsun }
          body b { mass 1 Mjup; orbit Star { period 4.23 day; i 90 deg } }
        }
        observer { toward (0, 0, 1) }
        simulate 150 day step 400 s sample 1 hour
        observe radial velocity of Star
        """)
        times, rv, _body = i.obs["rv"]
        rng = _random.Random(5)
        idx = sorted(rng.sample(range(len(times)), 150))
        t = [times[k] for k in idx]
        v = [rv[k] * units.AU_M / units.YR_S + rng.gauss(0, 20.0) for k in idx]
        best, power, fap, _p, _c = analysis.best_period(
            t, v, min_period=0.5 / 365.25, max_period=40 / 365.25)
        self.assertAlmostEqual(best * 365.25, 4.23, delta=0.02)
        self.assertGreater(power, 0.5)
        self.assertLess(fap, 1e-6)
        self.assertLessEqual(power, 1.0)

    # -- clusters ------------------------------------------------------
    def test_a_plummer_sphere_is_in_virial_equilibrium(self):
        masses = [1.0] * 400
        pos, vel = stellar.plummer_sphere(masses, 1.0, seed=17)
        q = analysis.virial_ratio(pos, vel, masses)
        self.assertAlmostEqual(q, 1.0, delta=0.25)
        lag = analysis.lagrangian_radii(pos, masses)
        self.assertAlmostEqual(lag[0.5], 1.305, delta=0.25)   # Plummer half-mass
        self.assertLess(lag[0.1], lag[0.5])
        self.assertLess(lag[0.5], lag[0.9])

    def test_cluster_report(self):
        i = run("""
        population C { count 60; imf kroupa between 0.3 Msun and 10 Msun; seed 9
                       profile plummer radius 1 pc }
        system "Cl" { from population C }
        simulate 0.2 Myr step 500 yr softening 200 AU sample 0.05 Myr
        report cluster
        """)
        text = "\n".join(i.lines)
        self.assertIn("virial ratio", text)
        self.assertIn("mass segregation", text)
        self.assertIn("half-mass", text)


class TestRealData(unittest.TestCase):
    """Everything that comes from a published catalogue rather than from noise."""

    # -- the sky ------------------------------------------------------
    @staticmethod
    def _unit(lon, lat):
        a, b = math.radians(lon), math.radians(lat)
        return (math.cos(b) * math.cos(a), math.cos(b) * math.sin(a), math.sin(b))

    @staticmethod
    def _sep(u, v):
        return math.degrees(math.acos(max(-1.0, min(1.0, sum(a * b for a, b in zip(u, v))))))

    def test_star_catalogue_matches_the_published_positions(self):
        """Angles between stars are frame-independent, so they check both the
        catalogue and the equatorial -> ecliptic rotation at once."""
        from ibscript.data import sky
        self.assertGreater(len(sky.STARS), 8000)
        stored = {n: self._unit(lon, lat) for n, lon, lat, _m in sky.NAMED}

        # published J2000 right ascension / declination, in degrees
        equatorial = {
            "Sirius": (101.28715, -16.71611), "Vega": (279.23473, 38.78369),
            "Betelgeuse": (88.79294, 7.40706), "Rigel": (78.63446, -8.20164),
            "Polaris": (37.95456, 89.26411), "Arcturus": (213.91530, 19.18241),
            "Altair": (297.69582, 8.86832), "Spica": (201.29825, -11.16132),
        }
        names = sorted(equatorial)
        for i, a in enumerate(names):
            self.assertIn(a, stored, a + " missing from the catalogue")
            for b in names[i + 1:]:
                want = self._sep(self._unit(*equatorial[a]), self._unit(*equatorial[b]))
                got = self._sep(stored[a], stored[b])
                self.assertAlmostEqual(got, want, delta=0.02,
                                       msg="%s to %s separation" % (a, b))

    def test_star_magnitudes(self):
        from ibscript.data import sky
        mags = {n: m for n, _lon, _lat, m in sky.NAMED}
        for name, mag in (("Sirius", -1.46), ("Vega", 0.03), ("Betelgeuse", 0.50),
                          ("Rigel", 0.12), ("Polaris", 2.02), ("Arcturus", -0.04)):
            self.assertAlmostEqual(mags[name], mag, delta=0.03, msg=name)

    def test_the_ecliptic_rotation_used_the_right_obliquity(self):
        """Polaris sits 0.74 deg from the celestial pole, which is itself exactly
        one obliquity away from the ecliptic pole."""
        from ibscript.data import sky
        polaris = {n: (lon, lat) for n, lon, lat, _m in sky.NAMED}["Polaris"]
        pole_latitude = 90.0 - 23.4392911
        self.assertAlmostEqual(polaris[1], pole_latitude, delta=0.75)
        self.assertGreater(polaris[1], pole_latitude - 0.75)

    def test_galactic_pole(self):
        from ibscript.data import sky
        lon, lat = sky.GALACTIC_POLE
        self.assertAlmostEqual(lon, 180.023, delta=0.01)
        self.assertAlmostEqual(lat, 29.811, delta=0.01)

    def test_constellation_figures(self):
        from ibscript.data import sky
        ids = {name for name, _ in sky.FIGURES}
        self.assertGreaterEqual(len(sky.FIGURES), 88)
        for expect in ("Ori", "UMa", "Cru", "Sco"):
            self.assertIn(expect, ids)
        verts = sum(len(seg) for _n, segs in sky.FIGURES for seg in segs)
        self.assertGreater(verts, 500)

    def test_sky_payload_is_quantised_sanely(self):
        from ibscript.render3d import sky_payload
        p = sky_payload(mag_limit=5.0)
        self.assertEqual(len(p["stars"]) % 4, 0)
        self.assertLess(p["n"], 2000)
        mags = [p["stars"][i * 4 + 2] / 20.0 - 2.0 for i in range(p["n"])]
        self.assertLessEqual(max(mags), 5.001)

    # -- IAU rotation -------------------------------------------------
    def test_iau_rotation_frames(self):
        # (body, rotation period in hours, tilt of the pole to the ecliptic pole)
        expect = {"earth": (23.9345, 23.44), "mars": (24.6230, 25.19),
                  "jupiter": (9.9250, 3.13), "saturn": (10.656, 26.73),
                  "uranus": (-17.240, 97.77), "venus": (-5832.4, 177.36),
                  "mercury": (1407.5, 7.0), "neptune": (16.110, 28.32)}
        for name, (hours, _tilt) in expect.items():
            pole, node, period, w0 = catalog.rotation_frame(name)
            self.assertAlmostEqual(period * 365.25 * 24, hours, delta=abs(hours) * 0.001,
                                   msg=name + " rotation period")
            self.assertAlmostEqual(math.sqrt(sum(c * c for c in pole)), 1.0, places=9)
            self.assertAlmostEqual(math.sqrt(sum(c * c for c in node)), 1.0, places=9)
            self.assertAlmostEqual(sum(a * b for a, b in zip(pole, node)), 0.0, places=9)

    def test_earth_pole_points_at_the_celestial_pole(self):
        pole, _node, _p, _w = catalog.rotation_frame("earth")
        # Earth's rotation axis is the celestial pole, so its angle from the
        # ecliptic pole is exactly the obliquity
        self.assertAlmostEqual(math.degrees(math.acos(pole[2])), 23.4392911, places=4)

    def test_uranus_lies_on_its_side(self):
        pole, _node, period, _w = catalog.rotation_frame("uranus")
        self.assertGreater(math.degrees(math.acos(abs(pole[2]))), 75.0)
        self.assertLess(period, 0.0)                  # retrograde

    def test_presets_adopt_the_iau_frame(self):
        i = run('system "S" { body Sun { preset sun } body Earth { preset earth } }')
        earth = i.system.by_name("Earth")
        self.assertIsNotNone(earth.xaxis)
        self.assertAlmostEqual(earth.rotation * 365.25 * 24, 23.9345, places=3)
        self.assertAlmostEqual(math.degrees(math.acos(earth.pole[2])), 23.439, places=2)

    def test_an_explicit_tilt_overrides_the_catalogue(self):
        i = run("""
        system "S" {
          body Sun { preset sun }
          body Earth { preset earth; tilt 0 deg; rotation 12 hour }
        }
        """)
        earth = i.system.by_name("Earth")
        self.assertIsNone(earth.xaxis)
        self.assertAlmostEqual(earth.pole[2], 1.0, places=9)
        self.assertAlmostEqual(earth.rotation * 365.25 * 24, 12.0, places=6)

    # -- surface maps -------------------------------------------------
    def test_texture_manifest(self):
        from ibscript import render3d
        man = render3d.texture_manifest()
        for name in ("earth", "mars", "jupiter", "saturn", "sun", "moon",
                     "mercury", "venus", "uranus", "neptune", "saturn_rings"):
            self.assertIn(name, man)
            entry = man[name]
            path = os.path.join(render3d.TEXTURE_DIR, entry["file"])
            self.assertTrue(os.path.exists(path), name)
            self.assertEqual(os.path.getsize(path), entry["bytes"])
            self.assertTrue(entry["credit"] and entry["licence"] and entry["source"])
        for name in ("earth", "mars"):
            self.assertEqual((man[name]["w"], man[name]["h"]), (1024, 512))

    def test_textures_are_embedded_with_credit(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            system "S" {
              body Sun { preset sun }
              body Earth { preset earth }
              body Saturn { preset saturn }
            }
            simulate 1 yr step 2 day sample 8 day
            view orbits into "s.html"
            """, out_dir=d)
            with open(os.path.join(d, "s.html"), encoding="utf-8") as fh:
                html = fh.read()
            import json as _json
            import re as _re
            data = _json.loads(_re.search(r"const D = (\{.*?\});", html, re.S).group(1))
            self.assertEqual(data["texNames"], ["sun", "earth", "saturn"])
            self.assertEqual(data["texLayer"], [0, 1, 2])
            for uri in data["textures"]:
                self.assertTrue(uri.startswith("data:image/jpeg;base64,"))
            self.assertTrue(data["ringTexture"].startswith("data:image/png;base64,"))
            self.assertTrue(any("NASA" in c for c in data["credits"]))
            self.assertTrue(any("CC BY 4.0" in c for c in data["credits"]))
            self.assertIn("maps: ", html)
            self.assertNotIn("http://", html)

    def test_map_can_be_chosen_or_switched_off(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            system "S" {
              body Sun { preset sun; map none }
              body Rock { mass 1 Mearth; radius 1 Rearth; map "mars"
                          orbit Sun { a 1 AU } }
            }
            simulate 1 yr step 2 day sample 8 day
            view orbits into "s.html"
            """, out_dir=d)
            with open(os.path.join(d, "s.html"), encoding="utf-8") as fh:
                html = fh.read()
            import json as _json
            import re as _re
            data = _json.loads(_re.search(r"const D = (\{.*?\});", html, re.S).group(1))
            self.assertEqual(data["texNames"], ["mars"])
            self.assertEqual(data["texLayer"], [-1, 0])

    def test_unknown_map_is_a_helpful_error(self):
        with self.assertRaises(IBScriptError) as ctx:
            run('system "S" { body A { mass 1 Msun; map "tatooine" } }')
        self.assertIn("tatooine", str(ctx.exception))
        self.assertIn("jupiter", ctx.exception.render())

    # -- JPL Horizons -------------------------------------------------
    SAMPLE = """
*******************************************************************************
$$SOE
2461295.500000000 = A.D. 2026-Sep-12 00:00:00.0000 TDB
 X = 9.877587791584876E-01 Y =-1.938950845882477E-01 Z = 7.149664043768403E-06
 VX= 3.035435318057156E-03 VY= 1.682496565474034E-02 VZ=-4.418561780400221E-07
$$EOE
*******************************************************************************
"""

    def test_horizons_parser(self):
        from ibscript import horizons
        pos, vel, label, jd = horizons.parse_vectors(self.SAMPLE)
        self.assertAlmostEqual(pos[0], 0.9877587791584876, places=12)
        self.assertAlmostEqual(jd, 2461295.5, places=6)
        self.assertIn("2026-Sep-12", label)
        # AU/day in, AU/yr out
        self.assertAlmostEqual(vel[1], 1.682496565474034e-02 * 365.25, places=10)
        speed = math.sqrt(sum(v * v for v in vel))
        self.assertAlmostEqual(speed * units.AU_M / units.YR_S / 1000.0, 29.6, delta=0.4)

    def test_horizons_rejects_a_bad_reply(self):
        from ibscript import horizons
        with self.assertRaises(IBScriptError):
            horizons.parse_vectors("service unavailable")

    def test_horizons_ids(self):
        from ibscript import horizons
        self.assertEqual(horizons.id_for("Earth"), "399")
        self.assertEqual(horizons.id_for("jupiter"), "599")
        self.assertIsNone(horizons.id_for("tatooine"))

    def _horizons_available(self):
        from ibscript import horizons
        try:
            horizons.fetch("399", "2026-09-12")
            return True
        except IBScriptError:
            return False

    def test_real_ephemeris_reproduces_the_real_orbits(self):
        if not self._horizons_available():
            self.skipTest("JPL Horizons not reachable and nothing cached")
        i = run("""
        system "Real" {
          ephemeris horizons at "2026-09-12"
          body Sun     { preset sun }
          body Mercury { preset mercury }
          body Earth   { preset earth }
          body Jupiter { preset jupiter }
        }
        simulate 1 yr step 1 day using yoshida sample 4 day
        """)
        self.assertEqual(i.system.ephemeris[0], "horizons")
        self.assertAlmostEqual(i.system.epoch_jd, 2461295.5, places=3)
        traj = i.run
        # elements recovered from the real state vectors must match the real ones
        for name, a, e, inc in (("Mercury", 0.38710, 0.2056, 7.004),
                                ("Earth", 1.00000, 0.0167, 0.0),
                                ("Jupiter", 5.2029, 0.0484, 1.304)):
            el = kepler.state_to_elements(
                units.G * (1.0 + traj.masses[traj.body_index(name)]),
                tuple(traj.pos[0][traj.body_index(name)][k] -
                      traj.pos[0][traj.body_index("Sun")][k] for k in range(3)),
                tuple(traj.vel[0][traj.body_index(name)][k] -
                      traj.vel[0][traj.body_index("Sun")][k] for k in range(3)))
            self.assertAlmostEqual(el["a"], a, delta=0.003, msg=name + " a")
            self.assertAlmostEqual(el["e"], e, delta=0.004, msg=name + " e")
            self.assertAlmostEqual(math.degrees(el["i"]), inc, delta=0.05,
                                   msg=name + " i")
        # the Sun is displaced from the origin by the giant planets
        sun = i.system.by_name("Sun")
        self.assertGreater(math.sqrt(sum(c * c for c in sun.position)), 1e-4)

    def test_missing_ephemeris_falls_back_instead_of_failing(self):
        i = run("""
        system "S" {
          ephemeris horizons at "1066-10-14"
          body Sun { preset sun }
          body Earth { preset earth }
        }
        """, )
        # whatever happened, a usable system came out of it
        self.assertEqual(len(i.system.bodies), 2)
        earth = i.system.by_name("Earth")
        self.assertGreater(math.sqrt(sum(c * c for c in earth.position)), 0.9)


class TestRenderer(unittest.TestCase):
    """The WebGL scene: data plumbing, and - if a browser is available - that it
    really compiles its shaders and draws something."""

    SRC = """
    system "Sol" {
      body Sun     { preset sun }
      body Earth   { preset earth }
      body Saturn  { preset saturn }
    }
    simulate 2 yr step 1 day sample 4 day
    view orbits into "scene.html" trail 300
    """

    def _write(self, d, src=None):
        run(src or self.SRC, out_dir=d)
        with open(os.path.join(d, "scene.html"), encoding="utf-8") as fh:
            return fh.read()

    @staticmethod
    def _payload(html):
        import json
        import re
        return json.loads(re.search(r"const D = (\{.*?\});", html, re.S).group(1))

    def test_appearance_is_inferred_from_the_physics(self):
        i = run("""
        system "S" {
          body A { mass 1 Msun }
          body B { mass 1 Mjup;   at (5 AU,0,0); velocity circular around A }
          body C { mass 1 Mearth; at (1 AU,0,0); velocity circular around A }
          body D { mass 0.01 Mearth; at (2 AU,0,0); velocity circular around A }
          body E { mass 1 Mearth; appearance ice; at (9 AU,0,0); velocity circular around A }
        }
        """)
        looks = {b.name: b.appearance() for b in i.system.bodies}
        self.assertEqual(looks, {"A": "star", "B": "gas", "C": "rocky",
                                 "D": "moon", "E": "ice"})

    def test_catalog_supplies_real_appearance(self):
        i = run('system "S" { body Sun { preset sun } body Saturn { preset saturn } }')
        sat = i.system.by_name("Saturn")
        self.assertEqual(sat.appearance(), "gas")
        self.assertEqual(sat.rings, (1.24, 2.27))
        self.assertAlmostEqual(math.degrees(sat.tilt), 26.73, places=2)
        self.assertAlmostEqual(sat.rotation * 365.25, 0.44401, places=4)
        self.assertGreater(i.system.by_name("Sun").luminosity, 0)

    def test_scene_payload(self):
        with tempfile.TemporaryDirectory() as d:
            html = self._write(d)
            self.assertTrue(html.startswith("<!doctype html>"))
            self.assertNotIn("__DATA__", html)
            self.assertNotIn("<script src", html)      # nothing external
            self.assertNotIn("http://", html)
            self.assertIn("webgl2", html)
            d = self._payload(html)
            self.assertEqual(d["names"], ["Sun", "Earth", "Saturn"])
            self.assertEqual(d["kinds"], [0, 1, 2])           # star, rocky, gas
            self.assertEqual(d["rings"][2], [1.24, 2.27])
            self.assertEqual(d["surf1"], ["#fff4d6", "#4e7a3a", "#e6ca92"])
            self.assertEqual(d["lums"][0], 1.0)
            self.assertAlmostEqual(d["atmos"][1], 0.026)
            self.assertEqual(d["focus"], 2)                   # the biggest globe
            self.assertEqual(len(d["frames"][0]), 3)
            for tag in ("BG_FS", "BODY_FS", "GLARE_FS", "TRAIL_FS"):
                self.assertIn(tag, html)

    def test_custom_appearance_reaches_the_scene(self):
        with tempfile.TemporaryDirectory() as d:
            html = self._write(d, """
            system "S" {
              body Star { mass 1 Msun; radius 1 Rsun }
              body Bob  { mass 1 Mjup; radius 1 Rjup; appearance ice
                          surface "#112233"; surface2 "#445566"; rings 3.1
                          rotation 10 hour; tilt 40 deg
                          orbit Star { a 3 AU } }
            }
            simulate 1 yr step 1 day sample 4 day
            view orbits into "scene.html"
            """)
            d = self._payload(html)
            self.assertEqual(d["kinds"], [0, 3])              # star, ice
            self.assertEqual(d["surf1"][1], "#112233")
            self.assertEqual(d["surf2"][1], "#445566")
            self.assertEqual(d["rings"][1], [1.25, 3.1])
            self.assertAlmostEqual(d["spins"][1] * 365.25 * 24, 10.0, places=4)

    # -- the real thing, when a browser is around ----------------------
    @staticmethod
    def _chrome():
        import glob as _glob
        import shutil
        for name in ("chromium", "chromium-browser", "google-chrome",
                     "google-chrome-stable"):
            found = shutil.which(name)
            if found:
                return found
        for pat in (os.path.expanduser("~/.cache/ms-playwright/chromium-*/chrome-linux*/chrome"),
                    "/usr/lib/chromium/chromium"):
            hits = sorted(_glob.glob(pat))
            if hits:
                return hits[-1]
        return None

    def test_it_actually_renders(self):
        chrome = self._chrome()
        if not chrome:
            self.skipTest("no chromium available to render with")
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            self._write(d)
            shot = os.path.join(d, "shot.png")
            cmd = [chrome, "--headless", "--disable-gpu", "--enable-unsafe-swiftshader",
                   "--no-sandbox", "--virtual-time-budget=6000", "--hide-scrollbars",
                   "--window-size=640,420", "--screenshot=" + shot,
                   "--dump-dom", "file://" + os.path.join(d, "scene.html") + "#play=0&frame=40"]
            try:
                dom = subprocess.run(cmd, capture_output=True, timeout=180).stdout.decode(
                    "utf-8", "replace")
            except Exception as exc:
                self.skipTest("could not run chromium: %s" % exc)
            # the page only sets this title once every shader has compiled and linked
            self.assertIn("ready</title>", dom,
                          "shaders did not compile or link:\n" + dom[-2500:])
            self.assertTrue(os.path.exists(shot), "no screenshot was produced")
            self.assertGreater(os.path.getsize(shot), 8000, "the frame looks empty")


class TestObservations(unittest.TestCase):
    SRC = """
    system "HJ" {
      body Star   { mass 1 Msun; radius 1 Rsun }
      body Planet { mass 1 Mjup; radius 1 Rjup; orbit Star { period 4 day; i 90 deg } }
    }
    observer { toward (0, 0, 1) }
    simulate 8 day step 30 s sample 2 min
    observe transits
    observe light curve
    observe radial velocity of Star
    """

    def test_transit_depth_and_count(self):
        i = run(self.SRC)
        events = i.obs["transits"]
        self.assertEqual(len(events), 2)
        expected = (units.lookup_unit("Rjup")[0] / units.lookup_unit("Rsun")[0]) ** 2
        self.assertAlmostEqual(events[0]["depth"], expected, delta=0.1 * expected)
        self.assertLess(events[0]["impact_parameter"], 0.05)

    def test_rv_semi_amplitude_matches_theory(self):
        i = run(self.SRC)
        times, rv, body = i.obs["rv"]
        k_sim = (max(rv) - min(rv)) / 2
        a = (units.G * (1.0 + units.lookup_unit("Mjup")[0]) *
             (4 / 365.25 / (2 * math.pi)) ** 2) ** (1 / 3)
        k_theory = observe.rv_semi_amplitude(1.0, units.lookup_unit("Mjup")[0], a)
        self.assertAlmostEqual(k_sim, k_theory, delta=0.03 * k_theory)

    def test_face_on_orbit_has_no_transits(self):
        i = run(self.SRC.replace("i 90 deg", "i 0 deg"))
        self.assertEqual(len(i.obs["transits"]), 0)

    def test_retrograde_motion_of_mars(self):
        i = run("""
        system "S" { body Sun { preset sun } body Earth { preset earth } body Mars { preset mars } }
        simulate 3 yr step 0.5 day sample 1 day
        observe sky track of Mars from Earth
        """)
        times, lon, lat, dist, target, origin = i.obs["sky"]
        steps = [((lon[k + 1] - lon[k] + math.pi) % (2 * math.pi)) - math.pi
                 for k in range(len(lon) - 1)]
        back = sum(1 for s in steps if s < 0)
        self.assertGreater(back, 50)       # Mars really does loop backwards
        self.assertLess(back, 120)


class TestStellar(unittest.TestCase):
    def test_solar_values(self):
        self.assertAlmostEqual(stellar.ms_luminosity(1.0), 1.0, places=6)
        self.assertAlmostEqual(stellar.ms_teff(1.0), 5772.0, places=3)
        self.assertAlmostEqual(stellar.ms_lifetime(1.0) / 1e9, 10.0, delta=0.1)

    def test_massive_stars_die_young(self):
        self.assertLess(stellar.ms_lifetime(20.0), stellar.ms_lifetime(2.0))
        self.assertGreater(stellar.ms_lifetime(20.0), 3e6)

    def test_imf_mean_mass(self):
        ms = stellar.sample_imf("kroupa", 20000, 0.08, 100.0, seed=7)
        self.assertAlmostEqual(sum(ms) / len(ms), 0.6, delta=0.1)
        self.assertTrue(all(0.08 <= m <= 100.0 for m in ms))

    def test_plummer_half_mass_radius(self):
        masses = [1.0] * 500
        pos, vel = stellar.plummer_sphere(masses, 1.0, seed=11)
        self.assertAlmostEqual(stellar.half_mass_radius(pos, masses), 1.305, delta=0.25)
        px = sum(v[0] for v in vel)
        self.assertAlmostEqual(px, 0.0, places=9)

    def test_turnoff_mass(self):
        # the Pleiades are ~120 Myr old and turn off around 5 Msun
        self.assertAlmostEqual(stellar.turnoff_mass(120e6), 5.0, delta=1.0)
        self.assertAlmostEqual(stellar.turnoff_mass(10e9), 1.0, delta=0.15)
        self.assertGreater(stellar.turnoff_mass(1e6), stellar.turnoff_mass(1e9))

    def test_remnants(self):
        self.assertEqual(stellar.remnant(1.0)[0], "white dwarf")
        self.assertEqual(stellar.remnant(12.0)[0], "neutron star")
        self.assertEqual(stellar.remnant(40.0)[0], "black hole")


class TestLanguage(unittest.TestCase):
    def test_barycentric_frame_zeroes_momentum(self):
        i = run("""
        system "B" {
          body A { mass 1 Msun; at (0,0,0); velocity (1 AU/yr, 0, 0) }
          body B { mass 1 Msun; at (1 AU, 0, 0); velocity (0, 3 AU/yr, 0) }
        }
        """)
        p = [sum(b.mass * b.velocity[k] for b in i.system.bodies) for k in range(3)]
        for c in p:
            self.assertAlmostEqual(c, 0.0, places=12)

    def test_frame_origin_keeps_positions(self):
        i = run("""
        system "B" {
          frame origin
          body A { mass 1 Msun; at (0,0,0) }
          body B { mass 1 Msun; at (1 AU, 0, 0) }
        }
        """)
        self.assertEqual(i.system.by_name("A").position, (0.0, 0.0, 0.0))

    def test_period_and_semimajor_are_interchangeable(self):
        i = run("""
        system "B" {
          body S { mass 1 Msun }
          body P { mass 1e-12 Msun; orbit S { period 8 yr } }
        }
        """)
        r = i.system.by_name("P").position
        self.assertAlmostEqual(math.sqrt(sum(c * c for c in r)), 4.0, delta=1e-3)

    def test_circular_velocity_shorthand(self):
        i = run("""
        system "B" {
          body S { mass 1 Msun }
          body P { mass 1e-12 Msun; at (1 AU, 0, 0); velocity circular around S }
        }
        """)
        v = i.system.by_name("P").velocity
        self.assertAlmostEqual(math.sqrt(sum(c * c for c in v)), math.sqrt(units.G),
                               delta=1e-9)

    def test_units_block_changes_csv_units(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            system "B" {
              units { length: km }
              body S { mass 1 Msun }
              body P { mass 1e-12 Msun; at (1 AU, 0, 0); velocity circular around S }
            }
            simulate 1 yr step 1 day
            record P.position every 30 day into "p.csv"
            """, out_dir=d)
            with open(os.path.join(d, "p.csv")) as fh:
                lines = fh.readlines()
            self.assertIn("P.x[km]", lines[0])
            self.assertAlmostEqual(float(lines[1].split(",")[1]) / 1.495978707e8, 1.0, places=4)

    def test_missing_parent_is_a_helpful_error(self):
        with self.assertRaises(IBScriptError) as ctx:
            run('system "B" { body P { mass 1 Msun; orbit Nowhere { a 1 AU } } }')
        self.assertIn("Nowhere", str(ctx.exception))
        self.assertIn("declare the central body", ctx.exception.render())

    def test_plot_without_simulate_explains_itself(self):
        with self.assertRaises(IBScriptError) as ctx:
            run('system "B" { body S { mass 1 Msun } }\nplot orbits into "x.svg"')
        self.assertIn("simulate", ctx.exception.render())

    def test_dimension_mismatch_is_caught(self):
        with self.assertRaises(IBScriptError) as ctx:
            run('system "B" { body S { mass 1 AU } }')
        self.assertIn("mass", str(ctx.exception))

    def test_presets(self):
        i = run('system "S" { body Sun { preset sun } body Earth { preset earth } }')
        earth = i.system.by_name("Earth")
        self.assertAlmostEqual(math.sqrt(sum(c * c for c in earth.position)), 1.0, delta=0.02)

    def test_expressions_and_functions(self):
        i = run("""
        let a = 2 AU
        let b = sqrt(4 AU^2)
        let ang = deg(rad(45))
        let n = mag((3 AU, 4 AU, 0))
        """)
        self.assertAlmostEqual(i.env["b"].to("AU"), 2.0, places=9)
        self.assertAlmostEqual(i.env["ang"].value, 45.0, places=9)
        self.assertAlmostEqual(i.env["n"].to("AU"), 5.0, places=9)


class TestDisplay(unittest.TestCase):
    def test_composite_units_print_readably(self):
        i = run('let a = 9.8 m/s^2\nlet w = 1 Msun*AU^2/yr^2\nprint a, w')
        self.assertIn("AU/yr^2", i.lines[0])
        self.assertIn("AU^2", i.lines[0])

    def test_display_units_flow_into_csv_headers(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            system "U" {
              units { length: km, time: day, mass: Mearth }
              body S { mass 1 Msun }
              body P { mass 1e-9 Msun; orbit S { a 1 AU } }
            }
            simulate 30 day step 1 hour
            record P.position, P.velocity every 1 day into "u.csv"
            """, out_dir=d)
            with open(os.path.join(d, "u.csv")) as fh:
                head = fh.readline()
            self.assertIn("time[day]", head)
            self.assertIn("P.x[km]", head)
            self.assertIn("P.vx[km/day]", head)

    def test_across_selects_the_star(self):
        i = run("""
        system "A" {
          body Star { mass 1 Msun; radius 1 Rsun }
          body B    { mass 1 Mjup; radius 1 Rjup; orbit Star { period 3 day; i 90 deg } }
        }
        simulate 4 day step 60 s sample 5 min
        observe transits of B across Star
        """)
        self.assertEqual(len(i.obs["transits"]), 2)
        self.assertEqual(i.obs["transits"][0]["star"], "Star")


class TestCLI(unittest.TestCase):
    def test_check_and_run(self):
        from ibscript import cli
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        path = os.path.join(here, "examples", "07_retrograde_mars.ibs")
        self.assertEqual(cli.main(["check", path]), 0)
        with tempfile.TemporaryDirectory() as d:
            self.assertEqual(cli.main(["run", path, "-o", d, "-q"]), 0)
            self.assertTrue(os.path.exists(os.path.join(d, "out", "mars_sky.csv")))

    def test_bad_script_exits_nonzero(self):
        from ibscript import cli
        with tempfile.NamedTemporaryFile("w", suffix=".ibs", delete=False,
                                         encoding="utf-8") as fh:
            fh.write("simulate 3 parsecs\n")
            name = fh.name
        try:
            self.assertEqual(cli.main(["run", name, "-q"]), 1)
        finally:
            os.unlink(name)


class TestOutputs(unittest.TestCase):
    def test_end_to_end_writes_files(self):
        with tempfile.TemporaryDirectory() as d:
            i = run("""
            system "S" {
              body Sun   { preset sun }
              body Earth { preset earth }
              body Mars  { preset mars }
            }
            simulate 2 yr step 1 day sample 2 day
            record all positions every 10 day into "traj.csv"
            record energy every 10 day into "energy.csv"
            plot orbits into "orbits.svg"
            plot energy into "energy.svg"
            plot separation of Earth, Mars into "sep.svg"
            animate orbits into "movie.svg" frames 100
            """, out_dir=d)
            for name in ("traj.csv", "energy.csv", "orbits.svg", "energy.svg",
                         "sep.svg", "movie.svg"):
                self.assertTrue(os.path.exists(os.path.join(d, name)), name)
            self.assertEqual(len(i.outputs), 6)
            with open(os.path.join(d, "traj.csv")) as fh:
                head = fh.readline().strip().split(",")
            self.assertEqual(len(head), 10)      # time + 3 bodies x 3 components

    def test_svg_is_well_formed(self):
        import xml.dom.minidom as minidom
        with tempfile.TemporaryDirectory() as d:
            run("""
            population C { count 60; imf salpeter between 0.2 Msun and 20 Msun; seed 3
                           profile plummer radius 1 pc; age 50 Myr }
            plot hr diagram of C into "hr.svg"
            plot mass function of C into "imf.svg"
            plot cluster of C into "xy.svg"
            """, out_dir=d)
            for name in ("hr.svg", "imf.svg", "xy.svg"):
                minidom.parse(os.path.join(d, name))

    def test_population_to_nbody(self):
        i = run("""
        population C { count 30; imf kroupa between 0.3 Msun and 5 Msun; seed 5
                       profile plummer radius 0.5 pc }
        system "C-body" { from population C }
        simulate 0.2 Myr step 200 yr softening 500 AU
        """)
        self.assertEqual(len(i.system.bodies), 30)
        self.assertLess(i.run.energy_drift(), 1e-3)


class TestPlanetModels(unittest.TestCase):
    """Planets built from their layers: the solver against the Solar System."""

    def test_solar_system_radii(self):
        from ibscript.physics import planet as PL
        for name, tol in (("earth", 0.015), ("venus", 0.02), ("mars", 0.015),
                          ("mercury", 0.015), ("moon", 0.015), ("jupiter", 0.03),
                          ("saturn", 0.03), ("uranus", 0.03), ("neptune", 0.03)):
            pm = PL.build_preset(name)
            ref = PL.PLANET_PRESETS[name]["radius"]
            self.assertLess(abs(pm.radius / ref - 1), tol, name)

    def test_earth_interior_and_shape(self):
        from ibscript.physics import planet as PL
        pm = PL.build_preset("earth")
        core = pm.layers[0]
        self.assertAlmostEqual(core.r_outer / 1e3, 3480, delta=80)        # CMB
        self.assertAlmostEqual(core.p_top / 1e9, 136, delta=10)
        self.assertAlmostEqual(pm.central_pressure / 1e9, 364, delta=25)
        self.assertAlmostEqual(pm.inertia, 0.3307, delta=0.006)
        self.assertAlmostEqual(pm.j2, 1.0826e-3, delta=0.06e-3)
        self.assertAlmostEqual(pm.k2, 0.299, delta=0.03)
        self.assertAlmostEqual(1 / pm.flattening, 298.3, delta=12)

    def test_earth_atmosphere_and_environment(self):
        from ibscript.physics import planet as PL
        pm = PL.build_preset("earth")
        a = pm.atmosphere
        self.assertAlmostEqual(a["mu"], 28.97, delta=0.1)
        self.assertAlmostEqual(a["t_surface"], 288, delta=3)
        self.assertAlmostEqual(a["scale_height"] / 1e3, 8.4, delta=0.4)
        self.assertAlmostEqual(a["mass"], 5.1e18, delta=0.2e18)
        kept = {g for g, _v, _r, k in a["escape"] if k}
        self.assertIn("N2", kept)
        self.assertNotIn("H", kept)
        self.assertAlmostEqual(pm.magnetopause, 10, delta=1.5)
        self.assertIn("conservative", pm.hz)

    def test_giants_moment_and_fluid_love_number(self):
        from ibscript.physics import planet as PL
        jup = PL.build_preset("jupiter")
        self.assertAlmostEqual(jup.inertia, 0.254, delta=0.01)
        self.assertEqual(jup.rigidity, 0.0)             # fluid all the way out
        self.assertGreater(jup.k2, 0.4)

    def test_puffy_envelope_converges(self):
        from ibscript.physics import planet as PL
        m = 2 * PL.M_EARTH
        rs = [PL.radius_of(m, [("core", "alloy", 0.1), ("mantle", "silicate", 0.9 - f),
                               ("envelope", "hhe", f)], 1e5) for f in (0.01, 0.05, 0.2)]
        self.assertTrue(rs[0] < rs[1] < rs[2])

    def test_language_planet_declaration(self):
        i = run("""
        planet Terra {
          mass 1 Mearth
          rotation 23.93 hour
          insolation 1
          interior { core alloy 32.5 percent; mantle silicate rest; rigidity 78 GPa }
          atmosphere { pressure 1 bar; N2 78 percent; O2 21 percent; Ar 1 percent
                       greenhouse 0.83; lapse 6.5 K/km; clouds 60 percent }
          surface { albedo 0.3; ocean 70 percent; magnetic field 0.3 gauss }
        }
        let r = radius_of("Terra")
        let g = gravity_of("Terra")
        report planet Terra
        """)
        self.assertAlmostEqual(i.env["r"].to("km"), 6316, delta=40)
        self.assertAlmostEqual(i.env["g"].to("m/s^2"), 9.99, delta=0.1)
        pm = i.planets["terra"].model
        self.assertAlmostEqual(pm.atmosphere["lapse"], 0.0065, places=6)
        self.assertAlmostEqual(pm.field, 3e-5, delta=1e-7)
        self.assertAlmostEqual(pm.ocean, 0.7)
        self.assertTrue(any("moment C/MR^2" in ln for ln in i.lines))

    def test_fit_core_to_radius(self):
        i = run("""
        planet Dense { mass 1 Mearth; radius 0.95 Rearth
          interior { core alloy fit; mantle silicate rest } }
        planet Light { mass 1 Mearth; radius 1.03 Rearth
          interior { core alloy fit; mantle silicate rest } }
        """)
        dense = i.planets["dense"].model.fitted["core"]
        light = i.planets["light"].model.fitted["core"]
        self.assertGreater(dense, light)
        self.assertAlmostEqual(i.planets["dense"].model.radius / 6.371e6, 0.95, delta=0.003)

    def test_impossible_radius_is_explained(self):
        with self.assertRaises(IBScriptError) as cm:
            run("""planet X { mass 1 Mearth; radius 3 Rearth
                   interior { core alloy fit; mantle silicate rest } }""")
        self.assertIn("less dense", cm.exception.message)

    def test_bad_layer_totals(self):
        with self.assertRaises(IBScriptError):
            run("planet X { mass 1 Mearth\n interior { core iron 70 percent; "
                "mantle silicate 60 percent } }")
        with self.assertRaises(IBScriptError):
            run("planet X { mass 1 Mearth\n interior { core unobtainium 50 percent; "
                "mantle silicate rest } }")
        with self.assertRaises(IBScriptError):
            run("planet X { mass 1 Mearth\n atmosphere { N2 100 percent } }")

    def test_model_feeds_the_nbody_bodies(self):
        i = run("""
        planet Aqua { mass 1.5 Mearth; rotation 20 hour
          interior { core alloy 25 percent; mantle silicate rest }
          atmosphere { pressure 1 bar; N2 80 percent; O2 20 percent; greenhouse 0.8 } }
        system "S" {
          body Star { mass 1 Msun; luminosity 1 Lsun; temperature 5772 K }
          body Aqua { model Aqua; orbit Star { a 2 AU } }
          body Inner { mass 0.5 Mearth; rotation 30 hour; orbit Star { a 0.5 AU }
                       interior { core iron 40 percent; mantle silicate rest } }
        }
        simulate 0.1 yr step 0.001 yr
        """)
        aqua = i.system.by_name("Aqua")
        pm = i.planets["aqua"].model
        self.assertAlmostEqual(aqua.radius * units.AU_M, pm.radius, delta=1.0)
        self.assertAlmostEqual(aqua.j2, pm.j2)
        self.assertAlmostEqual(aqua.k2, pm.k2)
        # starlight comes from the system: 1/4 of Earth's at 2 AU
        self.assertAlmostEqual(pm.insolation / 1361.0, 0.25, delta=0.01)
        inner = i.planets["inner"].model
        self.assertAlmostEqual(inner.insolation / 1361.0, 4.0, delta=0.1)
        self.assertGreater(inner.t_eq, pm.t_eq)

    def test_preset_by_name_and_render_data(self):
        i = run('planet Mars { tilt 25 deg }\nplanet Venus { }')
        mars = i.planets["mars"]
        self.assertEqual(mars.source, "preset mars")
        self.assertAlmostEqual(mars.model.radius / 1e3, 3390, delta=40)
        from ibscript.interpreter import Body
        b = Body("Venus")
        i.apply_world(b, i.planets["venus"])
        w = i.world_render(b)
        self.assertEqual(len(w), 8)
        self.assertGreater(w[7], 700)                    # hot surface for the glow

    def test_planet_plots(self):
        with tempfile.TemporaryDirectory() as d:
            run("""
            planet Terra { preset earth }
            plot interior of Terra into "i.svg"
            plot structure of Terra into "s.svg"
            plot atmosphere of Terra into "a.svg"
            plot mass radius of Terra into "m.svg"
            view planet Terra into "v.html"
            """, out_dir=d)
            for f in ("i.svg", "s.svg", "a.svg", "m.svg", "v.html"):
                path = os.path.join(d, f)
                self.assertTrue(os.path.getsize(path) > 1000, f)
            with open(os.path.join(d, "v.html"), encoding="utf-8") as fh:
                self.assertIn('"worlds"', fh.read())

    def test_parse_errors_point_at_the_problem(self):
        with self.assertRaises(ParseError):
            ibscript.check_source("planet X { interior { core iron } }")


class TestExamples(unittest.TestCase):
    def test_all_examples_parse(self):
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        ex = os.path.join(here, "examples")
        files = [f for f in sorted(os.listdir(ex)) if f.endswith(".ibs")]
        self.assertGreaterEqual(len(files), 5)
        for f in files:
            with open(os.path.join(ex, f), encoding="utf-8") as fh:
                ibscript.check_source(fh.read(), f)


PAIR = """
system "pair" {
  body Star  { mass 1 Msun }
  body Inner { mass 1e-3 Msun; orbit Star { a 1.0 AU; e 0.02 } }
  body Outer { mass 1e-3 Msun; orbit Star { a %s; e 0.02; anomaly 40 deg } }
}
"""


class TestControlFlow(unittest.TestCase):
    def test_if_else_chain(self):
        i = run('let x = 3\n'
                'if x < 0 { let r = 1 }\n'
                'else if x == 3 { let r = 2 }\n'
                'else { let r = 3 }')
        self.assertEqual(i.env["r"].value, 2.0)
        i = run('let x = 9\nif x < 0 { let r = 1 } else { let r = 3 }')
        self.assertEqual(i.env["r"].value, 3.0)

    def test_logic_short_circuits(self):
        # the right-hand side would fail: no simulation has run
        i = run('let a = 0 and drift() > 1\nlet b = 1 or drift() > 1\n'
                'let c = not (1 > 2)\nlet d = 1 && 0 || 1')
        self.assertEqual([i.env[k].value for k in "abcd"], [0.0, 1.0, 1.0, 1.0])

    def test_between_and_is_not_logical(self):
        i = run('population P { count 50; imf kroupa between 0.2 Msun and 10 Msun; seed 1 }')
        self.assertIn("p", i.populations)

    def test_user_functions(self):
        i = run('fn hill(a, m, M) = a * (m / (3 * M))^(1/3)\n'
                'fn fact(n) = if(n <= 1, 1, n * fact(n - 1))\n'
                'let h = hill(1 AU, 1e-3 Msun, 1 Msun)\nlet f = fact(6)')
        self.assertAlmostEqual(i.env["h"].to("AU"), (1e-3 / 3) ** (1 / 3), places=12)
        self.assertEqual(i.env["f"].value, 720.0)

    def test_function_parameters_do_not_leak(self):
        i = run('let x = 5\nfn f(x) = x * 2\nlet y = f(1)')
        self.assertEqual((i.env["x"].value, i.env["y"].value), (5.0, 2.0))

    def test_runaway_recursion_is_an_error(self):
        with self.assertRaises(IBScriptError) as ctx:
            run('fn f(n) = f(n + 1)\nlet y = f(1)')
        self.assertIn("100", ctx.exception.message)

    def test_wrong_arity(self):
        with self.assertRaises(IBScriptError):
            run('fn f(a, b) = a + b\nlet y = f(1)')

    def test_include(self):
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "lib.ibs"), "w") as fh:
                fh.write('fn double(x) = 2 * x\nlet base = 21\n')
            main = os.path.join(d, "main.ibs")
            with open(main, "w") as fh:
                fh.write('include "lib.ibs"\nlet y = double(base)\n')
            i = ibscript.run_file(main, quiet=True)
            self.assertEqual(i.env["y"].value, 42.0)

    def test_include_cycle_and_missing(self):
        with tempfile.TemporaryDirectory() as d:
            a, b = os.path.join(d, "a.ibs"), os.path.join(d, "b.ibs")
            with open(a, "w") as fh:
                fh.write('include "b.ibs"\n')
            with open(b, "w") as fh:
                fh.write('include "a.ibs"\n')
            with self.assertRaises(IBScriptError) as ctx:
                ibscript.run_file(a, quiet=True)
            self.assertIn("includes itself", ctx.exception.message)
            with open(a, "w") as fh:
                fh.write('include "nope.ibs"\n')
            with self.assertRaises(IBScriptError):
                ibscript.run_file(a, quiet=True)

    def test_errors_in_included_files_name_that_file(self):
        with tempfile.TemporaryDirectory() as d:
            with open(os.path.join(d, "lib.ibs"), "w") as fh:
                fh.write('let ok = 1\nlet bad = nonesuch\n')
            main = os.path.join(d, "main.ibs")
            with open(main, "w") as fh:
                fh.write('include "lib.ibs"\n')
            with self.assertRaises(IBScriptError) as ctx:
                ibscript.run_file(main, quiet=True)
            self.assertTrue(ctx.exception.filename.endswith("lib.ibs"))
            self.assertEqual(ctx.exception.line, 2)


class TestStopConditions(unittest.TestCase):
    def test_until_stops_at_the_encounter(self):
        i = run(PAIR % "1.15 AU" +
                'simulate 3000 yr step 1 day using hybrid until separation(Inner, Outer) < 0.05 AU')
        traj = i.run
        self.assertIsNotNone(traj.stopped_at)
        self.assertLess(traj.stopped_at, 3000)
        self.assertAlmostEqual(traj.times[-1], traj.stopped_at)
        # stopped on the first step that crossed the line
        k = traj.body_index("Inner"), traj.body_index("Outer")
        p = traj.pos[-1]
        self.assertLess(math.dist(p[k[0]], p[k[1]]), 0.05)
        self.assertEqual(run_value(i, "stopped()"), 1.0)
        self.assertAlmostEqual(run_value(i, "stop_time()"), traj.stopped_at)

    def test_until_never_true_runs_to_the_end(self):
        i = run(PAIR % "2 AU" + 'simulate 20 yr step 2 day using whfast '
                'until unbound(Outer) or energy_error() > 0.1')
        self.assertIsNone(i.run.stopped_at)
        self.assertAlmostEqual(run_value(i, "stop_time()"), 20.0)
        self.assertEqual(run_value(i, "stopped()"), 0.0)

    def test_stop_when_and_time(self):
        i = run(PAIR % "2 AU" + 'simulate 20 yr step 1 day\n  stop when time() >= 5 yr')
        self.assertAlmostEqual(i.run.stopped_at, 5.0, delta=1.5 / 365.25)

    def test_checking_every(self):
        i = run(PAIR % "2 AU" + 'simulate 20 yr step 1 day stop when time() > 5 yr '
                'checking every 2 yr')
        self.assertAlmostEqual(i.run.stopped_at, 6.0, delta=2 / 365.25)

    def test_state_functions_after_a_run(self):
        i = run(PAIR % "2 AU" + 'simulate 1 yr step 1 day using whfast')
        self.assertAlmostEqual(run_value(i, "semimajor(Inner)"), 1.0, delta=0.01)
        self.assertAlmostEqual(run_value(i, 'eccentricity("Inner")'), 0.02, delta=0.01)
        self.assertEqual(run_value(i, "bound(Outer)"), 1.0)
        self.assertGreater(run_value(i, "distance(Outer)"), 1.5)
        self.assertAlmostEqual(run_value(i, "speed(Inner)"), 2 * math.pi, delta=0.2)
        self.assertEqual(run_value(i, "time()"), i.run.times[-1])

    def test_a_variable_wins_over_a_body_name(self):
        i = run(PAIR % "2 AU" + 'simulate 1 yr step 1 day\nlet Inner = "Outer"\n'
                'let d = distance(Inner)')
        self.assertGreater(i.env["d"].to("AU"), 1.5)

    def test_failed_trial_takes_the_else_branch(self):
        with tempfile.TemporaryDirectory() as d:
            run('for a = 1.02 AU to 2 AU in 3 steps {\n'
                'system "t" { body Star { mass 1 Msun }\n'
                '  body Inner { mass 1e-3 Msun; orbit Star { a 1.0 AU } }\n'
                '  body Outer { mass 1e-3 Msun; orbit Star { a a } } }\n'
                'simulate 50 yr step 5 day using whfast\n'
                'if survived() { collect a, max_e(Inner) into "ok.csv" }\n'
                'else { collect a, survived() into "lost.csv" }\n}', out_dir=d)
            with open(os.path.join(d, "lost.csv")) as fh:
                lost = list(csv_reader(fh))
            with open(os.path.join(d, "ok.csv")) as fh:
                ok = list(csv_reader(fh))
        self.assertEqual(lost[1:], [["1.02", "0"]])       # WHFast cannot survive this
        self.assertEqual(len(ok), 3)

    def test_stop_time_sweep_marks_the_unstable_corner(self):
        with tempfile.TemporaryDirectory() as d:
            run('for a = 1.1 AU to 2 AU in 3 steps {\n' + PAIR % "a" +
                'simulate 200 yr step 1 day using hybrid until separation(Inner, Outer) < 0.05 AU\n'
                'collect a, stop_time(), stopped() into "t.csv"\n}', out_dir=d)
            with open(os.path.join(d, "t.csv")) as fh:
                rows = list(csv_reader(fh))[1:]
        self.assertEqual(float(rows[0][2]), 1.0)          # 1.1 AU: inside 2*sqrt(3) Hill
        self.assertEqual(float(rows[-1][2]), 0.0)         # 2 AU: stable
        self.assertEqual(float(rows[-1][1]), 200.0)


class TestLineContinuation(unittest.TestCase):
    SYS = ('system "two" {\n  body Sun { mass 1 Msun }\n'
           '  body Earth { mass 3e-6 Msun; orbit Sun { a 1 AU } }\n}\n'
           'simulate 2 yr step 1 day\n')

    def test_output_statements_wrap(self):
        prog = ibscript.check_source(
            self.SYS + 'record Earth.position\n  every 0.1 yr\n  into "e.csv"\n'
            'plot orbits\n  title "t"\n\n  into "o.svg"\n'
            'observe radial velocity of Sun\n  into "rv.csv"\n'
            'collect drift()\n  into "d.csv"\n'
            'plot heatmap\n  x a\n  into "m.svg"\n')
        self.assertEqual(len(prog.statements), 7)
        self.assertEqual(prog.statements[3].options["title"], "t")
        self.assertEqual(prog.statements[3].path, "o.svg")
        self.assertEqual(prog.statements[6].options["x"], "a")

    def test_a_statement_word_is_never_a_continuation(self):
        prog = ibscript.check_source(self.SYS + 'report energy\nplot orbits into "o.svg"')
        self.assertEqual(len(prog.statements), 4)


class TestGridSweeps(unittest.TestCase):
    SRC = ('for a = 1 to 3 in 3 steps, b in 10, 20 {\n'
           '  collect a, b, a * b as "ab" into "g.csv"\n}\n')

    def _rows(self, src):
        with tempfile.TemporaryDirectory() as d:
            i = run(src, out_dir=d)
            with open(os.path.join(d, "g.csv")) as fh:
                return i, list(csv_reader(fh))

    def test_grid_is_the_full_product(self):
        i, rows = self._rows(self.SRC)
        self.assertEqual(rows[0], ["a", "b", "ab"])
        self.assertEqual([r[:2] for r in rows[1:]],
                         [["1", "10"], ["1", "20"], ["2", "10"], ["2", "20"],
                          ["3", "10"], ["3", "20"]])
        self.assertNotIn("a", i.env)                       # loop variables restored

    def test_parallel_grid_matches_serial(self):
        _, serial = self._rows(self.SRC)
        _, par = self._rows(self.SRC.replace("{", "parallel 3 {", 1))
        self.assertEqual(serial, par)

    def test_parallel_prints_once(self):
        import subprocess
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "p.ibs")
            with open(path, "w") as fh:
                fh.write('for k = 1 to 6 in 6 steps parallel 3 {\n  print "trial", k\n}\n')
            here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
            out = subprocess.run([sys.executable, "-m", "ibscript.cli", "run", path],
                                 cwd=here, capture_output=True, encoding="utf-8",
                                 env=dict(os.environ, PYTHONIOENCODING="utf-8")).stdout
        self.assertEqual(sum(1 for ln in out.splitlines() if ln.startswith("trial")), 6)

    def test_value_list_then_range(self):
        _, rows = self._rows('for b in 10, 20, a = 1 to 2 step 1 {\n'
                             '  collect a, b into "g.csv"\n}\n')
        self.assertEqual(len(rows), 5)

    def test_heatmap(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC + 'plot heatmap x a y b value ab into "m.svg"\n'
                'plot heatmap of "g.csv" log into "m2.svg"', out_dir=d)
            with open(os.path.join(d, "m.svg")) as fh:
                svg = fh.read()
            self.assertEqual(svg.count("<title>"), 6)
            self.assertIn("linearGradient", svg)
            self.assertTrue(os.path.exists(os.path.join(d, "m2.svg")))

    def test_heatmap_unknown_column(self):
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(IBScriptError) as ctx:
                run(self.SRC + 'plot heatmap value nope into "m.svg"', out_dir=d)
            self.assertIn("has no column", ctx.exception.message)


class TestCommandLineOverrides(unittest.TestCase):
    def test_set_overrides_let(self):
        from ibscript.interpreter import parse_override
        ov = dict([parse_override("a=2.5 AU"), parse_override("tag=hello")])
        i = run('let a = 1 AU\nlet tag = 3\nlet b = a * 2', overrides=ov)
        self.assertAlmostEqual(i.env["b"].to("AU"), 5.0)
        self.assertEqual(i.env["tag"], "hello")

    def test_bad_override(self):
        from ibscript.interpreter import parse_override
        with self.assertRaises(IBScriptError):
            parse_override("no_equals_sign")
        with self.assertRaises(IBScriptError):
            parse_override("a=(1 AU")

    def test_cli(self):
        from ibscript import cli
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "m.ibs")
            with open(path, "w") as fh:
                fh.write('let n = 1\ncollect n into "o.csv"\n')
            self.assertEqual(cli.main(["run", path, "-q", "--set", "n=7"]), 0)
            with open(os.path.join(d, "o.csv")) as fh:
                self.assertEqual(fh.read().split()[1], "7")


class TestUnboundOrbits(unittest.TestCase):
    MU = 4 * math.pi ** 2

    def test_parabola(self):
        r, v = kepler.elements_to_state(self.MU, e=1.0, q=0.5, true_anomaly=math.radians(60))
        energy = 0.5 * sum(c * c for c in v) - self.MU / math.sqrt(sum(c * c for c in r))
        self.assertAlmostEqual(energy, 0.0, places=10)
        el = kepler.state_to_elements(self.MU, r, v)
        self.assertAlmostEqual(el["q"], 0.5, places=10)

    def test_barker_matches_propagation(self):
        t = 0.3
        r1, _ = kepler.elements_to_state(self.MU, e=1.0, q=0.5, since_periapsis=t)
        nu = kepler.parabolic_true_anomaly(math.sqrt(self.MU / (2 * 0.5 ** 3)) * t)
        r2, _ = kepler.elements_to_state(self.MU, e=1.0, q=0.5, true_anomaly=nu)
        for a, b in zip(r1, r2):
            self.assertAlmostEqual(a, b, places=12)

    def test_since_periapsis_matches_mean_anomaly(self):
        r1, _ = kepler.elements_to_state(self.MU, a=1.0, e=0.3, since_periapsis=0.25)
        r2, _ = kepler.elements_to_state(self.MU, a=1.0, e=0.3, anomaly=math.pi / 2)
        for a, b in zip(r1, r2):
            self.assertAlmostEqual(a, b, places=12)

    def test_hyperbola_from_q(self):
        r, v = kepler.elements_to_state(self.MU, e=1.5, q=1.0)
        self.assertAlmostEqual(kepler.state_to_elements(self.MU, r, v)["q"], 1.0, places=12)

    def test_parabola_needs_q(self):
        with self.assertRaises(IBScriptError):
            kepler.elements_to_state(self.MU, a=1.0, e=1.0)

    def test_comet_flyby_in_a_script(self):
        i = run('system "flyby" {\n  body Sun { mass 1 Msun }\n'
                '  body Comet { mass 0; orbit Sun { e 1; q 0.3 AU; since_periapsis -60 day } }\n}\n'
                'simulate 120 day step 0.05 day using bs\n'
                'let q = min_separation(Sun, Comet)')
        self.assertAlmostEqual(i.env["q"].to("AU"), 0.3, delta=2e-4)

    def test_kepler_overflow_is_a_physics_error(self):
        from ibscript.errors import PhysicsError
        with self.assertRaises(PhysicsError):
            kepler.kepler_step(self.MU, (1e-9, 0, 0), (1e9, 0, 0), -1e6)


class TestObserverDistance(unittest.TestCase):
    SRC = ('system "SJ" {\n  body Sun { mass 1 Msun }\n'
           '  body Jupiter { mass 1 Mjup; orbit Sun { a 5.2 AU } }\n}\n'
           'observer { distance 10 pc }\nsimulate 12 yr step 5 day\n')

    def test_astrometric_wobble(self):
        i = run(self.SRC + 'observe astrometry of Sun')
        times, xs, ys, body, dist = i.obs["astrometry"]
        amp = max(math.hypot(x, y) for x, y in zip(xs, ys))
        m = units.quantity(1, "Mjup").value
        expected = 5.2 * m / (1 + m) * 100.0      # 1 AU subtends 100 mas at 10 pc
        self.assertAlmostEqual(amp, expected, delta=expected * 0.01)

    def test_imaging_separation_and_angular(self):
        i = run(self.SRC + 'observe separation of Jupiter\nlet s = angular(1 AU)')
        sep = i.obs["separation"][1]
        self.assertAlmostEqual(sep[0] / (math.pi / 180 / 3.6e6), 520.0, delta=1.0)
        self.assertAlmostEqual(i.env["s"].to("mas"), 100.0, places=3)

    def test_needs_a_distance(self):
        with self.assertRaises(IBScriptError):
            run(self.SRC.replace("observer { distance 10 pc }\n", "") +
                'observe astrometry')


class TestRobustness(unittest.TestCase):
    """Anything a script can do ends in an IBScript error, never a traceback."""

    BAD = {
        "sqrt of a negative": ('let x = sqrt(-1)', "not defined"),
        "log of zero": ('let x = log(0)', "not defined"),
        "text plus number": ('let x = "a" + 1', "between text"),
        "ordering vectors": ('let x = (1,2,3) < 2', "cannot order vectors"),
        "overflow": ('let x = 1e308 * 1e308', "overflowed"),
        "exp overflow": ('let x = exp(1000)', "too large"),
        "huge literal": ('let x = 1e999', "too large"),
        "text into sin": ('let x = sin("a")', "not text"),
        "negating text": ('let x = -"s"', "cannot negate"),
        "vector power": ('let x = 2 ^ (1,2,3)', "plain number"),
        "deep brackets": ('let x = ' + '(' * 3000 + '1' + ')' * 3000, "nested too deeply"),
        "silly unit power": ('let x = 30 km/s ^ 90', "out of range"),
        "nothing to orbit": ('system "one" { body Lone { mass 1 Msun } }\n'
                             'simulate 0.1 yr step 1 day\nreport elements of Lone',
                             "nothing to orbit"),
        "negative a": ('system "s" { body S { mass 1 Msun }\n'
                       '  body P { mass 1e-3 Msun; orbit S { a -1 AU } } }', "positive"),
        "massless system": ('system "s" { body A { mass 0 }\n'
                            '  body B { mass 0; at (1 AU, 0, 0) } }\n'
                            'simulate 1 yr step 1 day using whfast', "massless"),
        "negative mass": ('system "s" { body A { mass 1 Msun }\n'
                          '  body B { mass -1 Msun; at (1 AU, 0, 0) } }\n'
                          'simulate 1 yr step 1 day', "negative mass"),
        "negative radius": ('system "s" { body A { mass 1 Msun; radius 1 Rsun }\n'
                            '  body B { mass 1e-3 Msun; radius -1 Rjup; orbit A { a 1 AU } } }\n'
                            'simulate 1 yr step 1 day collisions', "negative or undefined radius"),
        "massless oblate body": ('system "s" { body E { mass 0; radius 1 Rearth; j2 1e-3 }\n'
                                 '  body S { mass 1e-20 Msun; orbit E { a 1e-4 AU } } }\n'
                                 'simulate 1 day step 1 h', "no mass"),
        # a path through an existing file can be written on no system
        "unwritable output": ('system "s" { body S { mass 1 Msun } }\nsimulate 1 yr step 1 day\n'
                              'record S.position into "%s/x.csv"' % __file__.replace("\\", "/"),
                              "could not write"),
    }

    def test_bad_scripts_give_clean_errors(self):
        for name, (src, needle) in self.BAD.items():
            with self.subTest(name):
                with self.assertRaises(IBScriptError) as ctx:
                    with tempfile.TemporaryDirectory() as d:
                        run(src, out_dir=d)
                self.assertIn(needle, ctx.exception.message)

    def test_backslashes_in_strings(self):
        i = run('let p = "C:\\Users\\me\\x.csv"\nlet q = "a\\tb\\\\c\\"d"')
        self.assertEqual(i.env["p"], "C:\\Users\\me\\x.csv")
        self.assertEqual(i.env["q"], 'a\tb\\c"d')

    def test_text_still_works_where_it_should(self):
        i = run('let a = "ab" + "cd"\nlet b = "x" == "x"\nlet c = "x" != "y"')
        self.assertEqual((i.env["a"], i.env["b"].value, i.env["c"].value), ("abcd", 1.0, 1.0))

    def test_fuzzed_expressions_never_crash(self):
        import random
        from ibscript.interpreter import Interpreter
        funcs = sorted(set(Interpreter.FUNCS1) | Interpreter.MATH_FUNCS | Interpreter.LIVE_FUNCS
                       | Interpreter.LIST_FUNCS) + [
            "min", "max", "period_of", "drift", "survived", "max_e", "stop_time", "if",
            "series", "times", "uniform", "normal", "random", "choice"]
        atoms = ["0", "1", "-2.5", "3 AU", "1 Msun", "2 yr", "30 km/s", "90 deg", "1e300",
                 "1e-300", '"Earth"', '"x"', "Earth", "pi", "origin", "(1 AU, 0, 0)",
                 "(1,2,3)", "nosuch", "[1, 2]", "[1 AU, 2 AU, 3 AU]", "[]", '["a", 1]',
                 "[1, 2][0]", "[1, 2][5]"]
        ops = ["+", "-", "*", "/", "^", "<", "==", "and", "or"]
        rng = random.Random(20261206)

        def expr(d=0):
            r = rng.random()
            if d > 3 or r < 0.3:
                return rng.choice(atoms)
            if r < 0.65:
                return "(%s %s %s)" % (expr(d + 1), rng.choice(ops), expr(d + 1))
            if r < 0.72:
                return "not " + expr(d + 1)
            return "%s(%s)" % (rng.choice(funcs),
                               ", ".join(expr(d + 1) for _ in range(rng.randint(0, 3))))
        interp = run('system "s" { body Sun { mass 1 Msun }\n'
                     '  body Earth { mass 3e-6 Msun; orbit Sun { a 1 AU } } }\n'
                     'simulate 0.05 yr step 1 day\nobserver { distance 10 pc }')
        for _ in range(1500):
            src = "let z = " + expr()
            try:
                for st in ibscript.parse(src).statements:
                    interp.exec_stmt(st)
            except IBScriptError:
                pass
            except Exception as exc:                    # pragma: no cover
                self.fail("%s crashed with %s: %s" % (src, type(exc).__name__, exc))

    def test_cli_reports_internal_errors_without_a_traceback(self):
        import contextlib
        import io
        from ibscript import cli
        from ibscript.interpreter import Interpreter
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "m.ibs")
            with open(path, "w") as fh:
                fh.write("let a = 1\nprint a\n")
            original = Interpreter.do_print
            Interpreter.do_print = lambda self, node: [][1]       # a planted bug
            err = io.StringIO()
            try:
                with contextlib.redirect_stderr(err):
                    code = cli.main(["run", path, "-q"])
            finally:
                Interpreter.do_print = original
        self.assertEqual(code, 70)
        self.assertIn("internal error while running line 2", err.getvalue())
        self.assertNotIn("Traceback", err.getvalue())

    SRC = ('system "s" { body A { mass 1 Msun }\n'
           '  body B { mass 1e-3 Msun; orbit A { a 1 AU } } }\n'
           'simulate 1 yr step 1 day using leapfrog')

    def _with_planted(self, name, replacement):
        from ibscript.errors import PhysicsError
        from ibscript.physics import integrators
        original = getattr(integrators.Symplectic, name)
        setattr(integrators.Symplectic, name, replacement(original))
        try:
            with python_only(), self.assertRaises(PhysicsError) as ctx:
                run(self.SRC)
        finally:
            setattr(integrators.Symplectic, name, original)
        return ctx.exception.message

    def test_arithmetic_failure_mid_run_is_a_physics_error(self):
        def step(original):
            def broken(self, dt):
                if self.t > 0.5:
                    raise OverflowError("math range error")
                return original(self, dt)
            return broken
        self.assertIn("broke down at t = 0.5", self._with_planted("step", step))

    def test_nan_state_is_a_physics_error(self):
        def state(original):
            def broken(self):
                p, v = original(self)
                if self.t > 0.5:
                    p = [[float("nan")] * 3 for _ in p]
                return p, v
            return broken
        self.assertIn("infinite or undefined", self._with_planted("state", state))


class TestPackaging(unittest.TestCase):
    def test_examples_ship_with_the_package(self):
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with open(os.path.join(here, "pyproject.toml")) as fh:
            text = fh.read()
        self.assertIn('"ibscript.examples" = "examples"', text)
        self.assertIn('"ibscript.examples" = ["*.ibs"]', text)

    def test_examples_copy(self):
        import contextlib
        import io
        from ibscript import cli
        with tempfile.TemporaryDirectory() as d:
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(cli.main(["examples", "--copy", d, "figure"]), 0)
            self.assertEqual(os.listdir(d), ["04_figure_eight.ibs"])

    def test_offline_mode_refuses_the_network(self):
        from ibscript import archive, horizons
        old = {k: os.environ.get(k) for k in ("IBSCRIPT_OFFLINE", "IBSCRIPT_CACHE")}
        with tempfile.TemporaryDirectory() as d:
            os.environ["IBSCRIPT_OFFLINE"] = "1"
            os.environ["IBSCRIPT_CACHE"] = d
            try:
                with self.assertRaises(IBScriptError):
                    archive.fetch("NoSuchHost-1")
                with self.assertRaises(IBScriptError):
                    horizons.fetch("499", "2026-01-01")
                self.assertEqual(archive.search("TRAPPIST"), [])
            finally:
                for k, v in old.items():
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v


class TestAssertAndInterpolation(unittest.TestCase):
    def test_assert_passes_and_counts(self):
        i = run('let x = 2\nassert x > 1\nassert x == 2, "two"')
        self.assertEqual(i.asserts_passed, 2)

    def test_assert_failure_shows_values(self):
        from ibscript.errors import AssertionFailed
        with self.assertRaises(AssertionFailed) as ctx:
            run('let x = 3 AU\nassert x < 2 AU, "too far: {x in AU:.1f}"')
        msg = ctx.exception.message
        self.assertIn("x < 2 AU", msg)
        self.assertIn("x is 3 AU", msg)
        self.assertIn("too far: 3.0 AU", msg)
        self.assertEqual(ctx.exception.line, 2)

    def test_assert_in_a_sweep_fails_only_that_trial(self):
        with tempfile.TemporaryDirectory() as d:
            i = run('for k in 1, 2, 3 {\n  assert k != 2\n  collect k into "k.csv"\n}',
                    out_dir=d)
            with open(os.path.join(d, "k.csv")) as fh:
                rows = fh.read().split()
        # the failed trial still gets its row, so a map has no holes
        self.assertEqual(rows, ["k", "1", "2", "3"])
        self.assertIn("2 of 3 runs completed (1 failed)", "\n".join(i.lines))

    def test_interpolation_formats(self):
        i = run('let a = 1.523 AU\n'
                'let s1 = "{a in AU:.2f}"\nlet s2 = "{a}"\nlet s3 = "{{x}} {3:d} {a / AU:.1f}"\n'
                'let s4 = "{(1 AU, 0, 0) in km:.0f}"\nlet s5 = "{a in km:.3e}"')
        self.assertEqual(i.env["s1"], "1.52 AU")
        self.assertEqual(i.env["s2"], "1.523 AU")
        self.assertEqual(i.env["s3"], "{x} 3 1.5")
        self.assertEqual(i.env["s4"], "(149597871, 0, 0) km")
        self.assertEqual(i.env["s5"], "2.278e+08 km")

    def test_interpolation_errors(self):
        for src in ('let s = "{1 AU in kg}"', 'let s = "{nosuch}"', 'let s = "{1:.q}"',
                    'let s = "{1"', 'let s = "a } b"', 'let s = "{}"'):
            with self.subTest(src):
                with self.assertRaises(IBScriptError):
                    run(src)

    def test_paths_and_titles_are_filled_per_trial(self):
        with tempfile.TemporaryDirectory() as d:
            run('for k in 1, 2 {\n  collect k into "k_{k:d}.csv"\n}\n', out_dir=d)
            self.assertEqual(sorted(os.listdir(d)), ["k_1.csv", "k_2.csv"])


class TestLists(unittest.TestCase):
    def ev(self, expr, pre=""):
        return run(pre + "\nlet z = " + expr).env["z"]

    def test_literals_index_and_broadcast(self):
        self.assertEqual([q.value for q in self.ev("[1, 2] + [10, 20]")], [11, 22])
        self.assertEqual([q.value for q in self.ev("-[1, 2] * 3")], [-3, -6])
        self.assertAlmostEqual(self.ev("([1, 2, 5] * Mearth)[-1]").to("Mearth"), 5.0)
        self.assertAlmostEqual(self.ev("(1 AU, 2 AU, 0)[1]").to("AU"), 2.0)
        self.assertEqual([q.value for q in self.ev("[1, 2, 3] > 1")], [0, 1, 1])

    def test_reductions(self):
        self.assertAlmostEqual(self.ev("mean([1, 2, 6] * AU)").to("AU"), 3.0)
        self.assertEqual(self.ev("median([3, 1, 2, 10])").value, 2.5)
        self.assertEqual(self.ev("std([1, 3])").value, 1.0)
        self.assertEqual(self.ev("sum([])").value, 0.0)
        self.assertAlmostEqual(self.ev("max(linspace(1 AU, 2 AU, 5))").to("AU"), 2.0)
        self.assertEqual(self.ev("len(range(4))").value, 4)
        self.assertEqual(self.ev("any([0, 0, 1])").value, 1.0)
        self.assertEqual(self.ev("all([0, 1])").value, 0.0)

    def test_builders(self):
        self.assertEqual([round(q.to("AU"), 9) for q in self.ev("logspace(1 AU, 100 AU, 3)")],
                         [1, 10, 100])
        self.assertEqual([q.to("AU") for q in self.ev("range(1 AU, 2 AU, 0.5 AU)")], [1, 1.5])
        self.assertEqual([q.value for q in self.ev("sort([3, 1, 2])")], [1, 2, 3])
        self.assertEqual([q.value for q in self.ev("concat([1], [2, 3])")], [1, 2, 3])
        self.assertEqual([q.value for q in self.ev("sqrt([1, 4, 9])")], [1, 2, 3])

    def test_errors(self):
        for expr in ("[1, 2] + [1, 2, 3]", "[1, 2][2]", "[1][0.5]", "mean([])",
                     "mean([1 AU, 1 kg])", "sum([1 AU, 1 kg])", "linspace(1 AU, 2 kg, 3)",
                     "range(1, 2, 0)", "range(1e300)", "linspace(0, 1, 1e12)"):
            with self.subTest(expr):
                with self.assertRaises(IBScriptError):
                    self.ev(expr)
        with self.assertRaises(IBScriptError) as ctx:
            run("if [1] { print 1 }")
        self.assertIn("any(", ctx.exception.hint)

    def test_for_over_a_list_and_collect(self):
        with tempfile.TemporaryDirectory() as d:
            run('let ms = [1, 2] * Mearth\nfor m in ms, 5 Mearth {\n'
                '  collect m / Mearth as "m", [m, m] into "m.csv"\n}', out_dir=d)
            with open(os.path.join(d, "m.csv")) as fh:
                rows = fh.read().split()
        self.assertEqual([r.split(",")[0] for r in rows[1:]], ["1", "2", "5"])
        self.assertEqual(len(rows[1].split(",")[1].split(";")), 2)


class TestRecordExpressionsAndSeries(unittest.TestCase):
    SRC = PAIR % "2 AU" + 'simulate 10 yr step 2 day using whfast sample 0.5 yr\n'

    def test_expression_columns(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC + 'record separation(Inner, Outer) in km as "sep", energy_error(),\n'
                '  Inner.position, eccentricity(Inner) every 1 yr into "r.csv"', out_dir=d)
            with open(os.path.join(d, "r.csv")) as fh:
                rows = list(csv_reader(fh))
        self.assertEqual(rows[0][:3], ["time[yr]", "sep[km]", "energy_error()"])
        self.assertEqual(len(rows[0]), 7)
        self.assertGreater(float(rows[1][1]), 1e8)        # about 1 AU, in km
        self.assertEqual(float(rows[1][2]), 0.0)

    def test_as_still_means_into_at_the_end(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC + 'record Inner.position as "p.csv"', out_dir=d)
            self.assertTrue(os.path.exists(os.path.join(d, "p.csv")))

    def test_label_at_the_end_of_a_line(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SRC + 'record time() as "t", distance(Inner) in km as "r"\n'
                '  every 1 yr into "r.csv"', out_dir=d)
            with open(os.path.join(d, "r.csv")) as fh:
                self.assertEqual(next(csv_reader(fh)), ["time[yr]", "t[yr]", "r[km]"])

    def test_example_21_runs_and_its_checks_pass(self):
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with tempfile.TemporaryDirectory() as d:
            i = ibscript.run_file(os.path.join(here, "examples", "21_orbit_transfer.ibs"),
                                  quiet=True, out_dir=d)
            self.assertEqual(i.asserts_passed, 2)
            with open(os.path.join(d, "dispersion.csv")) as fh:
                self.assertEqual(len(list(csv_reader(fh))), 41)

    def test_series_matches_the_builtin_measurements(self):
        i = run(self.SRC + 'let es = series(eccentricity(Inner))\nlet n = len(times())')
        self.assertEqual(len(i.env["es"]), i.env["n"].value)
        self.assertAlmostEqual(max(q.value for q in i.env["es"]),
                               run_value(i, "max_e(Inner)"), places=12)

    def test_series_windows(self):
        i = run(self.SRC + 'let last = series(time(), -2 yr)\nlet mid = series(time(), 2 yr, 4 yr)')
        self.assertTrue(all(q.value >= 8 - 1e-9 for q in i.env["last"]))
        self.assertTrue(all(2 - 1e-9 <= q.value <= 4 + 1e-9 for q in i.env["mid"]))

    def test_series_needs_a_run_and_times(self):
        with self.assertRaises(IBScriptError):
            run("let x = series(time())")
        with self.assertRaises(IBScriptError):
            run(self.SRC + "let x = series(time(), 1 AU)")


class TestTypedFunctions(unittest.TestCase):
    HILL = 'fn hill(a: length, m: mass, M: mass) -> length = a * (m / (3 * M))^(1/3)\n'

    def test_typed_function_works(self):
        i = run(self.HILL + 'let r = hill(1 AU, 3e-6 Msun, 1 Msun)')
        self.assertAlmostEqual(i.env["r"].value, 0.01, places=6)

    def test_wrong_argument_dimensions(self):
        with self.assertRaises(UnitError) as ctx:
            run(self.HILL + 'let r = hill(1 yr, 1 Mearth, 1 Msun)')
        self.assertIn("expects a to be a length, got 1 yr (time)", ctx.exception.message)
        self.assertEqual(ctx.exception.line, 2)

    def test_unit_as_type(self):
        src = 'fn f(v: km/s) = v * 2\n'
        self.assertEqual(run(src + "let x = f(1 AU/yr)").env["x"].dims, units.VELOCITY)
        with self.assertRaises(UnitError) as ctx:
            run(src + 'let x = f(1 AU)')
        self.assertIn("velocity (like km/s)", ctx.exception.message)

    def test_unit_mistake_caught_at_definition(self):
        with self.assertRaises(UnitError) as ctx:
            run('let x = 1\nfn bad(a: length, t: time) = a + t')
        self.assertEqual(ctx.exception.line, 2)
        self.assertIn("in fn bad()", ctx.exception.message)

    def test_return_type(self):
        with self.assertRaises(UnitError) as ctx:
            run('fn f(a: length) -> time = a * 2')
        self.assertIn("should return a time", ctx.exception.message)
        with self.assertRaises(UnitError):
            run('fn f(a) -> time = a * 2\nlet x = f(1 AU)')
        run('fn f(a) -> time = a * 2\nlet x = f(1 yr)')

    def test_probe_ignores_domain_errors(self):
        i = run('fn f(x: number) = log(x - 1)\nlet y = f(3)')
        self.assertAlmostEqual(i.env["y"].value, math.log(2))

    def test_text_body_list_any(self):
        src = PAIR % "2 AU" + ('fn who(b: body) -> text = "<{b}>"\n'
                               'fn n(xs: list, t: text, z: any) = len(xs)\n')
        i = run(src + 'let a = who(Inner)\nlet c = n([1, 2], "x", 3 AU)')
        self.assertEqual(i.env["a"], "<Inner>")
        self.assertEqual(i.env["c"].value, 2)
        for bad in ('let a = who("Nobody")', 'let a = who(3)', 'let c = n(1, "x", 1)',
                    'let c = n([1], 2, 1)'):
            with self.assertRaises(IBScriptError):
                run(src + bad)

    def test_list_of_quantities_checked_elementwise(self):
        src = 'fn total(xs: length) = sum(xs)\n'
        self.assertAlmostEqual(run(src + 'let t = total([1 AU, 2 AU])').env["t"].value, 3)
        with self.assertRaises(UnitError):
            run(src + 'let t = total([1 AU, 2 yr])')

    def test_probe_gives_up_on_expensive_bodies(self):
        i = run('fn g(n: number) = if(n <= 100, g(n + 1) + g(n + 1), 1)\nlet x = 1')
        self.assertEqual(i.env["x"].value, 1)

    def test_unknown_kind_is_a_syntax_error(self):
        with self.assertRaises(ParseError):
            run("fn x(a: wombat) = a")


class TestRandomness(unittest.TestCase):
    def test_seed_makes_runs_repeat(self):
        src = 'seed 11\nlet a = uniform(1 AU, 2 AU)\nlet b = normal(0, 1, 5)'
        i, j = run(src), run(src)
        self.assertEqual(i.env["a"].value, j.env["a"].value)
        self.assertEqual([q.value for q in i.env["b"]], [q.value for q in j.env["b"]])
        self.assertTrue(1 <= i.env["a"].value <= 2)
        self.assertEqual(i.env["a"].dims, units.LENGTH)

    def test_unseeded_run_reports_its_seed(self):
        i = run('let a = random()')
        line = [ln for ln in i.lines if "random seed" in ln][0]
        n = int(re.search(r"seed (\d+)", line).group(1))
        j = run('seed %d\nlet a = random()' % n)
        self.assertEqual(i.env["a"].value, j.env["a"].value)

    def test_no_announcement_without_randomness(self):
        i = run('let a = 1')
        self.assertFalse(any("random seed" in ln for ln in i.lines))

    def test_distributions(self):
        i = run('seed 1\nlet n = normal(10 km/s, 2 km/s, 20000)\n'
                'let l = loguniform(1, 100, 20000)\nlet u = uniform(-1, 1, 20000)\n'
                'let k = randint(1, 6, 2000)\nlet g = lognormal(1 AU, 0.5, 10)')
        n = [q.value for q in i.env["n"]]
        kms = 1e3 * units.YR_S / units.AU_M
        self.assertAlmostEqual(sum(n) / len(n) / kms, 10, delta=0.1)
        logs = [math.log10(q.value) for q in i.env["l"]]
        self.assertAlmostEqual(sum(logs) / len(logs), 1.0, delta=0.03)
        self.assertTrue(all(-1 <= q.value <= 1 for q in i.env["u"]))
        self.assertEqual({q.value for q in i.env["k"]}, {1, 2, 3, 4, 5, 6})
        self.assertTrue(all(q.value > 0 for q in i.env["g"]))

    def test_choice_and_shuffle(self):
        i = run('seed 3\nlet c = choice(["a", "b"])\nlet s = shuffle([1, 2, 3, 4, 5])')
        self.assertIn(i.env["c"], ("a", "b"))
        self.assertEqual(sorted(q.value for q in i.env["s"]), [1, 2, 3, 4, 5])

    def test_bad_arguments(self):
        for src in ('let x = uniform(1 AU, 1 yr)', 'let x = uniform(2, 1)',
                    'let x = normal(0, -1)', 'let x = loguniform(0, 1)',
                    'let x = choice([])', 'let x = choice(3)', 'let x = randint(1.5, 3)',
                    'let x = random(1, 2)', 'let x = uniform(0, 1, -1)',
                    'let x = uniform(0, 1, 1e9)', 'seed -1', 'seed 1.5', 'seed "x"'):
            with self.assertRaises(IBScriptError, msg=src):
                run(src)

    def test_repeat_binds_trial(self):
        with tempfile.TemporaryDirectory() as d:
            run('seed 5\nrepeat 3 {\n  collect trial, uniform(0, 1) into "r.csv"\n}',
                out_dir=d)
            with open(os.path.join(d, "r.csv")) as fh:
                rows = list(csv_reader(fh))
        self.assertEqual([r[0] for r in rows[1:]], ["1", "2", "3"])

    def test_repeat_named_and_errors(self):
        i = run('let total = 0\nrepeat 4 times as k {\n  let total = total + k\n}')
        self.assertEqual(i.env["total"].value, 10)
        for bad in ('repeat 0 { }', 'repeat 2.5 { }', 'repeat 1 AU { }'):
            with self.assertRaises(IBScriptError):
                run(bad)

    def test_trials_are_independent_of_order_and_process(self):
        body = ' {\n  let a = uniform(0, 1)\n  collect trial, a into "%s"\n}\n'
        with tempfile.TemporaryDirectory() as d:
            run('seed 9\nrepeat 6 parallel 3' + body % "p.csv" +
                'repeat 6' + body % "s.csv", out_dir=d)
            with open(os.path.join(d, "p.csv")) as a, open(os.path.join(d, "s.csv")) as b:
                self.assertEqual(a.read(), b.read())

    def test_trial_stream_does_not_disturb_the_main_one(self):
        a = run('seed 2\nlet x = random()\nlet y = random()')
        b = run('seed 2\nlet x = random()\nrepeat 3 {\n  let z = random()\n}\n'
                'let y = random()')
        self.assertEqual(a.env["y"].value, b.env["y"].value)

    def test_typed_fn_probe_leaves_the_stream_alone(self):
        a = run('seed 2\nlet x = random()')
        b = run('seed 2\nfn f(a: number) = a * random()\nlet x = random()')
        self.assertEqual(a.env["x"].value, b.env["x"].value)

    def test_seed_drives_unseeded_populations(self):
        src = ('seed 4\npopulation C {\n  count 50\n  imf kroupa\n  radius 1 pc\n}\n'
               'let m = 0\n')
        i, j = run(src), run(src)
        self.assertEqual(i.populations["c"].masses, j.populations["c"].masses)


class TestSystemTemplates(unittest.TestCase):
    TPL = ('system template Pair(a2: length, e2: number) {\n'
           '  body Star  { mass 1 Msun }\n'
           '  body Inner { mass 1 Mjup; orbit Star { a 1 AU; e 0.05 } }\n'
           '  body Outer { mass 1 Mjup; orbit Star { a a2; e e2 } }\n'
           '}\n')

    def test_instantiate(self):
        i = run(self.TPL + 'system Pair(2 AU, 0.1)\nsimulate 1 yr step 2 day using whfast\n'
                'let e = eccentricity(Outer)\nlet a = semimajor(Outer)')
        self.assertAlmostEqual(i.env["a"].value, 2.0, delta=0.05)
        self.assertAlmostEqual(i.env["e"].value, 0.1, delta=0.03)
        self.assertEqual(i.system.name, "Pair")
        self.assertNotIn("a2", i.env)

    def test_template_does_not_build_anything_by_itself(self):
        i = run(self.TPL)
        self.assertIsNone(i.system)

    def test_extra_and_replaced_bodies(self):
        i = run(self.TPL + 'system Pair(3 AU, 0) {\n'
                '  body Moon { mass 1e-8 Msun; orbit Outer { a 0.01 AU } }\n'
                '  body Inner { mass 2 Mjup; orbit Star { a 0.5 AU } }\n}')
        names = [b.name for b in i.system.bodies]
        self.assertEqual(names, ["Star", "Inner", "Outer", "Moon"])
        self.assertAlmostEqual(i.system.bodies[1].mass, 2 * 9.547919e-4, delta=1e-6)

    def test_in_a_sweep(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.TPL + 'for a = 2 AU to 3 AU in 3 steps parallel 2 {\n'
                '  system Pair(a, 0)\n  simulate 5 yr step 2 day using whfast\n'
                '  collect a, final_a(Outer) into "t.csv"\n}', out_dir=d)
            with open(os.path.join(d, "t.csv")) as fh:
                rows = list(csv_reader(fh))[1:]
        for a, fa in rows:
            self.assertAlmostEqual(float(a), float(fa), delta=0.05)

    def test_errors(self):
        cases = {'system Nope(1 AU)': "unknown system template",
                 'system Pair(1 AU)': "takes 2 arguments",
                 'system Pair(1 yr, 0)': "expects a2 to be a length",
                 'system Pair(1 AU, "x")': "expects e2 to be a number"}
        for src, needle in cases.items():
            with self.assertRaises(IBScriptError, msg=src) as ctx:
                run(self.TPL + src)
            self.assertIn(needle, ctx.exception.message)

    def test_error_inside_the_template_points_there(self):
        with self.assertRaises(IBScriptError) as ctx:
            run(self.TPL + 'let x = 1\nsystem Pair(-1 AU, 0)')
        self.assertEqual(ctx.exception.line, 4)
        self.assertIn("line 7", ctx.exception.hint)

    def test_parameter_hides_a_variable_only_inside(self):
        i = run('let a2 = 9 AU\n' + self.TPL + 'system Pair(2 AU, 0)')
        self.assertEqual(i.env["a2"].value, 9)
        self.assertAlmostEqual(i.system.bodies[2].position[0], 2.0, delta=0.05)


class TestNamedIncludes(unittest.TestCase):
    LIB = ('let x = 99\nlet scale = 2\n'
           'fn period(a: length, M: mass) -> time = 2 * pi * sqrt(a^3 / (g_const * M))\n'
           'fn half(a: length, M: mass) = period(a, M) / 2 + x * 0 yr\n'
           'fn scaled(v) = v * scale\n'
           'system template Pair(a2: length) {\n'
           '  body Star { mass 1 Msun }\n'
           '  body P { mass 1 Mjup; orbit Star { a a2 } }\n'
           '}\n')

    def main(self, src):
        d = tempfile.mkdtemp()
        self.addCleanup(__import__("shutil").rmtree, d)
        with open(os.path.join(d, "orbits.ibs"), "w") as fh:
            fh.write(self.LIB)
        path = os.path.join(d, "main.ibs")
        with open(path, "w") as fh:
            fh.write(src)
        return ibscript.run_file(path, quiet=True)

    def test_names_live_in_the_namespace(self):
        i = self.main('let x = 1\nfn period(a) = 42\ninclude "orbits.ibs" as orb\n'
                      'let p = orb.period(1 AU, 1 Msun)\nlet h = orb.half(1 AU, 1 Msun)\n'
                      'let ox = orb.x\nlet mine = period(1)\nlet s = "{orb.scale}"')
        self.assertAlmostEqual(i.env["p"].value, 1.0, delta=1e-4)
        self.assertAlmostEqual(i.env["h"].value, 0.5, delta=1e-4)
        self.assertEqual((i.env["ox"].value, i.env["x"].value, i.env["mine"].value),
                         (99, 1, 42))
        self.assertEqual(i.env["s"], "2")
        self.assertNotIn("scale", i.env)
        self.assertNotIn("half", i.functions)

    def test_library_functions_see_library_variables_not_the_scripts(self):
        i = self.main('include "orbits.ibs" as orb\nlet scale = 10\nlet y = orb.scaled(3)')
        self.assertEqual(i.env["y"].value, 6)

    def test_template_from_a_library(self):
        i = self.main('include "orbits.ibs" as orb\nsystem orb.Pair(2 AU)')
        self.assertEqual([b.name for b in i.system.bodies], ["Star", "P"])

    def test_errors_list_what_the_library_has(self):
        for src, needle in (('orb.nope(1)', "orb has no function nope()"),
                            ('orb.nope', "orb has no variable 'nope'"),
                            ('zz.f(1)', "no library named 'zz'")):
            with self.assertRaises(IBScriptError) as ctx:
                self.main('include "orbits.ibs" as orb\nlet v = ' + src)
            self.assertIn(needle, ctx.exception.message)
        with self.assertRaises(IBScriptError) as ctx:
            self.main('include "orbits.ibs" as orb\nsystem orb.Nope(1 AU)')
        self.assertIn("orb.Pair", ctx.exception.hint)

    def test_two_aliases_are_independent(self):
        i = self.main('include "orbits.ibs" as a\ninclude "orbits.ibs" as b\n'
                      'let p = a.period(1 AU, 1 Msun) + b.period(4 AU, 1 Msun)')
        self.assertAlmostEqual(i.env["p"].value, 9.0, delta=1e-3)

    def test_plain_include_still_shares(self):
        i = self.main('include "orbits.ibs"\nlet p = period(1 AU, 1 Msun)\nlet q = x')
        self.assertEqual(i.env["q"].value, 99)


class TestEvents(unittest.TestCase):
    ECC = ('system {\n  body Star { mass 1 Msun }\n'
           '  body P { mass 1e-9 Msun; orbit Star { a 1 AU; e 0.5 } }\n}\n')

    def test_fires_on_each_rising_edge(self):
        i = run(self.ECC + 'let n = 0\nlet ts = []\n'
                'simulate 3.2 yr step 1 day using leapfrog\n'
                '  on distance(P) < 0.6 AU {\n'
                '    let n = n + 1\n    let ts = append(ts, time())\n  }\n')
        self.assertEqual(i.env["n"].value, 4)          # t = 0, 1, 2, 3 yr
        for k, t in enumerate(i.env["ts"]):
            self.assertAlmostEqual(t.value, k, delta=0.06)

    def test_once(self):
        i = run(self.ECC + 'let n = 0\nsimulate 3.2 yr step 1 day '
                'on distance(P) < 0.6 AU once { let n = n + 1 }')
        self.assertEqual(i.env["n"].value, 1)

    def test_stop_ends_the_run(self):
        i = run(self.ECC + 'simulate 10 yr step 1 day on distance(P) < 0.6 AU {\n'
                '  if time() > 1.5 yr { stop }\n}\n'
                'let t = stop_time()\nlet s = stopped()')
        self.assertAlmostEqual(i.env["t"].value, 2.0, delta=0.06)
        self.assertEqual(i.env["s"].value, 1)
        self.assertTrue(any("`stop` in the `on` block" in ln for ln in i.lines))

    def test_events_and_until_together(self):
        i = run(self.ECC + 'let n = 0\nsimulate 10 yr step 1 day\n'
                '  on distance(P) > 1.4 AU { let n = n + 1 }\n  until time() > 2.6 yr')
        self.assertEqual(i.env["n"].value, 3)          # aphelia at 0.5, 1.5, 2.5 yr

    def test_collect_in_an_event(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.ECC + 'simulate 2.2 yr step 1 day on distance(P) > 1.45 AU {\n'
                '  collect time(), distance(P) into "ap.csv"\n}', out_dir=d)
            with open(os.path.join(d, "ap.csv")) as fh:
                rows = list(csv_reader(fh))
        self.assertEqual(len(rows), 3)

    def test_events_in_a_parallel_sweep(self):
        with tempfile.TemporaryDirectory() as d:
            run('for ecc in 0.3, 0.5 parallel 2 {\n'
                '  system {\n    body Star { mass 1 Msun }\n'
                '    body P { mass 1e-9 Msun; orbit Star { a 1 AU; e ecc } }\n  }\n'
                '  let n = 0\n'
                '  simulate 3.2 yr step 1 day on distance(P) < 0.8 AU { let n = n + 1 }\n'
                '  collect ecc, n into "s.csv"\n}', out_dir=d)
            with open(os.path.join(d, "s.csv")) as fh:
                rows = list(csv_reader(fh))[1:]
        self.assertEqual([r[1] for r in rows], ["4", "4"])

    def test_disallowed_statements_and_stray_stop(self):
        for body in ('simulate 1 yr step 1 day', 'system { body Q { mass 1 Msun } }',
                     'plot orbits into "x.svg"', 'if 1 { record P.position into "x.csv" }'):
            with self.assertRaises(IBScriptError) as ctx:
                run(self.ECC + 'simulate 1 yr step 1 day on time() > 0 {\n  %s\n}' % body)
            self.assertIn("inside an `on` block", ctx.exception.message)
        with self.assertRaises(IBScriptError):
            run('stop')

    def test_error_in_an_event_points_at_it(self):
        with self.assertRaises(IBScriptError) as ctx:
            run(self.ECC + 'simulate 1 yr step 1 day on time() > 0.5 yr {\n'
                '  print nosuch\n}')
        self.assertEqual(ctx.exception.line, 6)

    def test_simulate_still_wraps_onto_stop_when(self):
        i = run(self.ECC + 'simulate 10 yr step 1 day\n  stop when time() > 1 yr')
        self.assertAlmostEqual(i.run.stopped_at, 1.0, delta=0.01)


class TestContinueAndBurn(unittest.TestCase):
    ORBIT = ('system {\n  body Star { mass 1 Msun }\n'
             '  body P { mass 1e-9 Msun; orbit Star { a 1 AU; e 0.1 } }\n}\n')
    LEO = ('system {\n  body Earth { mass 3e-6 Msun }\n'
           '  body Probe { mass 1e-20 Msun; orbit Earth { a 7000 km } }\n}\n')

    def test_continue_matches_one_long_run(self):
        one = run(self.ORBIT + 'simulate 5 yr step 0.005 yr using leapfrog sample 0.5 yr')
        two = run(self.ORBIT + 'simulate 2 yr step 0.005 yr using leapfrog sample 0.5 yr\n'
                  'continue 3 yr')
        self.assertAlmostEqual(two.run.times[-1], 5.0, places=9)
        self.assertEqual(len(one.run.times), len(two.run.times))
        for a, b in zip(one.run.pos[-1][1], two.run.pos[-1][1]):
            self.assertAlmostEqual(a, b, delta=1e-6)
        self.assertFalse(any("checkpoint" in ln for ln in two.lines))

    def test_continue_takes_new_clauses(self):
        i = run(self.ORBIT + 'simulate 1 yr step 1 day using leapfrog\n'
                'continue 4 yr using bs until time() > 2.5 yr\n'
                'let t = stop_time()\nlet s = stopped()')
        self.assertAlmostEqual(i.env["t"].value, 2.5, delta=0.02)
        self.assertEqual(i.env["s"].value, 1)
        self.assertEqual(i.run.integrator, "bs")

    def test_continue_needs_a_run_and_a_duration(self):
        with self.assertRaises(IBScriptError):
            run(self.ORBIT + 'continue 1 yr')
        with self.assertRaises(ParseError) as ctx:
            run(self.ORBIT + 'simulate 1 yr step 1 day\nfor x in 1, 2 {\n  continue\n}')
        self.assertIn("no loop `continue`", ctx.exception.hint)

    def test_continue_line_is_not_a_resume_clause(self):
        i = run(self.ORBIT + 'simulate 1 yr step 1 day\ncontinue 1 yr')
        self.assertAlmostEqual(i.run.times[-1], 2.0, places=9)

    def test_prograde_burn_raises_the_orbit(self):
        i = run(self.LEO + 'simulate 0.05 day step 10 s using leapfrog\n'
                'burn Probe 0.5 km/s prograde\nlet a = semimajor(Probe)\n'
                'continue 0.5 day\nlet a2 = semimajor(Probe)\nlet d = drift()')
        mu = units.G * 3e-6
        r = 7000e3 / units.AU_M
        v = math.sqrt(mu / r) + 0.5e3 * units.YR_S / units.AU_M
        expected = 1 / (2 / r - v * v / mu)
        self.assertAlmostEqual(i.env["a"].value / expected, 1, delta=1e-3)
        self.assertAlmostEqual(i.env["a2"].value / expected, 1, delta=1e-3)
        self.assertLess(i.env["d"].value, 1e-4)        # the burn is not counted as drift

    def test_burn_directions(self):
        base = self.LEO + 'simulate 0.01 day step 10 s using leapfrog\n'
        a0 = run(base + 'let a = semimajor(Probe)').env["a"].value
        retro = run(base + 'burn Probe 0.3 km/s retrograde\nlet a = semimajor(Probe)')
        self.assertLess(retro.env["a"].value, a0)
        normal = run(base + 'burn Probe 1 km/s normal\nlet i = inclination(Probe)')
        self.assertAlmostEqual(math.degrees(normal.env["i"].value),
                               math.degrees(math.atan2(1, 7.546)), delta=0.2)
        radial = run(base + 'burn Probe 0.3 km/s radial relative to Earth\n'
                     'let e = eccentricity(Probe)')
        self.assertGreater(radial.env["e"].value, 0.03)

    def test_burn_with_a_vector_and_before_any_run(self):
        i = run(self.LEO + 'burn Probe (0, 0, 1 km/s)\nsimulate 0.05 day step 10 s\n'
                'let i = inclination(Probe)')
        self.assertGreater(i.env["i"].value, 0.1)

    def test_burn_inside_an_event(self):
        i = run(self.LEO + 'let n = 0\n'
                'simulate 0.3 day step 10 s using leapfrog on time() > 0.1 day once {\n'
                '  burn Probe 0.5 km/s\n  let n = n + 1\n}\n'
                'let a = semimajor(Probe)\nlet d = drift()')
        self.assertEqual(i.env["n"].value, 1)
        self.assertGreater(i.env["a"].value * units.AU_M / 1e3, 8000)
        self.assertLess(i.env["d"].value, 1e-4)

    def test_set_position_and_velocity(self):
        i = run(self.ORBIT + 'set P.position = (2 AU, 0, 0)\n'
                'set P.velocity = (0, 0.5 * sqrt(g_const * 1 Msun / 2 AU), 0)\n'
                'simulate 1 yr step 1 day\nlet a = semimajor(P)')
        self.assertLess(i.env["a"].value, 2.0)
        for src in ('set P.velocity = (1 AU, 0, 0)', 'set P.position = 3 AU',
                    'set P.mass = 1 Msun', 'set Nobody.velocity = (0, 0, 0)',
                    'burn P 1 AU', 'burn P (1 km/s, 0, 0) prograde'):
            with self.assertRaises(IBScriptError, msg=src):
                run(self.ORBIT + src)

    def test_burn_changes_only_the_end_of_the_run(self):
        i = run(self.ORBIT + 'simulate 1 yr step 1 day\nlet v0 = speed(P)\n'
                'burn P 1 km/s\nlet v1 = speed(P)')
        self.assertAlmostEqual((i.env["v1"].value - i.env["v0"].value) * units.AU_M
                               / units.YR_S / 1e3, 1.0, delta=0.01)
        self.assertNotEqual(i.run.vel[0], i.run.vel[-1])
        self.assertEqual(i.system.bodies[1].velocity, i.run.vel[0][1])


class TestCompiledCore(unittest.TestCase):
    PLANETS = ('system { body Sun { mass 1 Msun }\n'
               '  body J { mass 1 Mjup; orbit Sun { a 5.2 AU; e 0.05 } }\n'
               '  body S { mass 0.000286 Msun; orbit Sun { a 9.5 AU; e 0.05; i 2 deg } } }\n')

    def setUp(self):
        from ibscript.physics import fast
        if not fast.available():
            self.skipTest("no C compiler: " + str(fast.why_not))

    def both(self, src):
        compiled = run(src)
        with python_only():
            plain = run(src)
        return compiled.run, plain.run

    def test_symplectic_schemes_agree_with_python(self):
        for integ in ("leapfrog", "yoshida", "pefrl", "euler"):
            c, p = self.both(self.PLANETS + 'simulate 200 yr step 0.2 yr using %s '
                             'sample 10 yr' % integ)
            self.assertTrue(c.compiled, integ)
            self.assertFalse(p.compiled)
            self.assertEqual(len(c.times), len(p.times))
            for a, b in zip(c.times, p.times):
                self.assertEqual(a, b)
            for k in range(3):
                for j in range(3):
                    self.assertAlmostEqual(c.pos[-1][k][j], p.pos[-1][k][j], delta=1e-10,
                                           msg=integ)
            self.assertEqual(c.evaluations, p.evaluations)

    def test_whfast_agrees_with_python(self):
        c, p = self.both(self.PLANETS + 'simulate 500 yr step 0.5 yr using whfast sample 50 yr')
        self.assertTrue(c.compiled)
        for k in range(3):
            for j in range(3):
                self.assertAlmostEqual(c.pos[-1][k][j], p.pos[-1][k][j], delta=1e-9)
        self.assertAlmostEqual(c.energy_drift(), p.energy_drift(), delta=1e-10)

    def test_softening_and_frozen_bodies(self):
        src = ('system { frame origin\n  body A { mass 1 Msun; fixed }\n'
               '  body B { mass 0.1 Msun; at (1 AU, 0, 0); velocity (0, 6 AU/yr, 0) } }\n'
               'simulate 5 yr step 0.01 yr using leapfrog softening 0.01 AU sample 1 yr')
        c, p = self.both(src)
        self.assertEqual(c.pos[-1][0], (0.0, 0.0, 0.0))
        for j in range(3):
            self.assertAlmostEqual(c.pos[-1][1][j], p.pos[-1][1][j], delta=1e-10)

    def test_extra_physics_falls_back_to_python(self):
        for clause in ('until time() > 1 yr', 'collisions', 'relativity'):
            i = run(self.PLANETS + 'simulate 2 yr step 0.1 yr using leapfrog ' + clause)
            self.assertFalse(i.run.compiled, clause)

    def test_large_n_direct_sum(self):
        from ibscript.physics import fast, forces
        import random
        rng = random.Random(3)
        n = 40
        pos = [[rng.uniform(-1, 1) for _ in range(3)] for _ in range(n)]
        m = [rng.uniform(0.1, 1) for _ in range(n)]
        a = fast.accel(pos, m, 1e-4, forces.G)
        b = [[0.0] * 3 for _ in range(n)]
        forces.newtonian_py(pos, m, 1e-4, b)
        for x, y in zip(a, b):
            for j in range(3):
                self.assertAlmostEqual(x[j], y[j], delta=1e-9 * (1 + abs(y[j])))

    def test_summary_says_compiled(self):
        i = run(self.PLANETS + 'simulate 10 yr step 0.1 yr using whfast')
        self.assertTrue(any("compiled" in ln for ln in i.lines))


class TestIAS15(unittest.TestCase):
    KEPLER = ('system { body Sun { mass 1 Msun }\n'
              '  body P { mass 1e-9 Msun; orbit Sun { a 1 AU; e %s } } }\n')

    def test_nodes_are_the_published_gauss_radau_spacings(self):
        from ibscript.physics import ias15
        published = [0.0, 0.0562625605369221464656522, 0.1802406917368923649875799,
                     0.3526247171131696373739078, 0.5471536263305553830014486,
                     0.7342101772154105315232106, 0.8853209468390957680903598,
                     0.9775206135612875018911745]
        for a, b in zip(ias15.H, published):
            self.assertAlmostEqual(a, b, places=15)

    def test_machine_precision_on_eccentric_orbits(self):
        for e, limit in (("0.0167", 1e-13), ("0.9", 1e-12)):
            for path in ("compiled", "python"):
                src = self.KEPLER % e + 'simulate 20 yr using ias15'
                if path == "python":
                    with python_only():
                        i = run(src)
                else:
                    i = run(src)
                self.assertLess(i.run.energy_drift(), limit, (e, path))
                a = run_value(i, "final_a(P)")
                self.assertAlmostEqual(a, 1.0, delta=limit * 10)

    def test_compiled_and_python_agree(self):
        from ibscript.physics import fast
        if not fast.available():
            self.skipTest("no compiler")
        src = ('system { body Sun { mass 1 Msun }\n'
               '  body A { mass 1 Mjup; orbit Sun { a 1 AU; e 0.1 } }\n'
               '  body B { mass 1 Mjup; orbit Sun { a 1.3 AU; e 0.1; anomaly 50 deg } } }\n'
               'simulate 30 yr using ias15 sample 1 yr')
        c = run(src).run
        with python_only():
            p = run(src).run
        self.assertTrue(c.compiled)
        self.assertFalse(p.compiled)
        for k in range(3):
            for j in range(3):
                self.assertAlmostEqual(c.pos[5][k][j], p.pos[5][k][j], delta=1e-9)

    def test_close_encounter_matches_tight_bs(self):
        src = ('system { body Sun { mass 1 Msun }\n'
               '  body A { mass 1 Mjup; orbit Sun { a 1 AU } }\n'
               '  body B { mass 1 Mjup; orbit Sun { a 1.08 AU; anomaly 15 deg } } }\n'
               'simulate 30 yr using %s sample 0.05 yr\nlet d = min_separation(A, B)')
        ias = run(src % "ias15")
        bs = run(src % "bs tolerance 1e-13")
        d = ias.env["d"].value
        self.assertLess(d, 0.05)                              # a real close approach
        self.assertAlmostEqual(d, bs.env["d"].value, delta=1e-7)
        self.assertLess(ias.run.energy_drift(), 1e-11)

    def test_point_mass_collision_is_an_error_not_a_hang(self):
        # two point masses falling straight into each other: the step must
        # shrink without end, and that has to be an error, not a frozen clock
        src = ('system {\n  frame origin\n'
               '  body A { mass 1 Msun; at (0, 0, 0); velocity (0, 0, 0) }\n'
               '  body B { mass 1 Msun; at (1 AU, 0, 0); velocity (0, 0, 0) } }\n'
               'simulate 1 yr using ias15 sample 0.1 yr')
        for ctx in (python_only(), contextlib.nullcontext()):
            with ctx, self.assertRaises(PhysicsError) as e:
                run(src)
            self.assertIn("collision", e.exception.hint)

    def test_satellite_near_a_planet_far_from_the_origin(self):
        # the classic |b6|/|a| step rule stalls here on rounding (REBOUND's
        # adaptive_mode 0 does too); the timescale rule does not
        src = ("system { body Sun { preset sun }\n body Earth { preset earth }\n"
               " body Sat { mass 1000 kg; orbit Earth { a 6471 km } } }\n"
               "simulate 1 day using ias15 sample 1 day\nlet a = semimajor(Sat, Earth)")
        for ctx in (python_only(), contextlib.nullcontext()):
            with ctx:
                i = run(src)
            self.assertLess(i.run.steps, 2000)
            self.assertAlmostEqual(i.env["a"].value * units.AU_M / 1e3, 6471, delta=1)

    def test_figure_eight_starts_with_zero_acceleration(self):
        from ibscript import validation
        ok, msg = validation.figure_eight()
        self.assertTrue(ok, msg)

    def test_works_with_stop_events_and_extra_forces(self):
        i = run(self.KEPLER % "0.5" + 'simulate 5 yr using ias15 relativity\n'
                '  until time() > 2.5 yr')
        self.assertFalse(i.run.compiled)
        self.assertAlmostEqual(i.run.stopped_at, 2.5, delta=0.05)


class TestValidation(unittest.TestCase):
    ECC = ('system {\n  body Star { mass 1 Msun }\n'
           '  body P { mass 1e-12 Msun; orbit Star { a 1 AU; e 0.999 } }\n}\n')

    def test_validate_suite_passes(self):
        from ibscript import validation
        lines = []
        self.assertEqual(validation.run(out=lines.append), 0, "\n".join(lines))

    def test_validate_cli_lists_cases(self):
        from ibscript import cli, validation
        import io
        from contextlib import redirect_stdout
        buf = io.StringIO()
        with redirect_stdout(buf):
            self.assertEqual(cli.main(["validate", "--list"]), 0)
        self.assertEqual(len(buf.getvalue().strip().splitlines()), len(validation.CASES))

    def test_adaptive_runs_end_at_the_requested_time(self):
        # the duration is not a whole number of samples
        for using in ("ias15", "bs", "dp54"):
            with python_only():
                i = run(PAIR % "1.5 AU" + "simulate 1 yr using %s sample 0.3 yr" % using)
            self.assertAlmostEqual(i.run.times[-1], 1.0, places=12, msg=using)

    def test_elements_to_state_keeps_precision_near_e_1(self):
        from ibscript.physics import kepler
        mu = units.G
        for e, a in ((0.999, 1.0), (0.999999, 1.0), (1.001, -1.0), (0.3, 1.0)):
            r, v = kepler.elements_to_state(mu, a=a, e=e)
            back = kepler.state_to_elements(mu, r, v)
            # the problem itself amplifies one rounding of the speed by
            # (1 + e) / (1 - e); the old formulas lost ten times more than this
            limit = 4e-15 * (1 + e) / abs(1 - e)
            self.assertLess(abs(back["a"] / a - 1), limit, (e, back["a"]))

    def test_ias15_first_step_is_safe_on_a_radial_orbit(self):
        # one sample spanning the run: the first trial step must not be 50 yr
        for ctx in (python_only(), contextlib.nullcontext()):
            with ctx:
                i = run(self.ECC + "simulate 10 yr using ias15 sample 10 yr")
            self.assertLess(i.run.energy_drift(), 1e-11)

    def test_whfast_is_drift_kick_drift(self):
        # REBOUND's splitting: half the error of kick-drift-kick on this system
        src = ("system {\n  body Sun { preset sun }\n  body Jupiter { preset jupiter }\n"
               "  body Saturn { preset saturn }\n}\n"
               "simulate 200 yr %s sample 200 yr")
        ref = run(src % "using ias15").run.pos[-1]
        for ctx in (python_only(), contextlib.nullcontext()):
            with ctx:
                wh = run(src % "step 0.5 yr using whfast").run.pos[-1]
            err = max(math.dist(a, b) for a, b in zip(ref, wh))
            # 2.8e-3 AU; kick-drift-kick gave twice that
            self.assertLess(err, 4e-3)
            self.assertGreater(err, 1e-3)


class TestSpacecraft(unittest.TestCase):
    LEO = """
    system {
      body Earth { preset earth }
      body Probe { mass 1000 kg; dry_mass 600 kg; orbit Earth { a 7000 km } }
    }
    """

    def test_force_units(self):
        i = run("let f = 0.5 N\nlet g = f / (500 kg)\nlet h = 90 mN\n")
        self.assertAlmostEqual(run_value(i, "g / (1 m/s^2)"), 1e-3, places=12)
        self.assertAlmostEqual(run_value(i, "h / (1 N)"), 0.09, places=12)

    def test_low_thrust_spiral_matches_edelbaum_and_the_rocket_equation(self):
        i = run(self.LEO + "simulate 1 hour step 30 s using rk4\n"
                "thrust Probe 0.5 N for 20 day prograde isp 3000 s\n"
                "let a = semimajor(Probe)\nlet m = mass(Probe)")
        mu = units.G * (3.00348959632e-6 + 1000 / units.MSUN_KG)
        km = 1e3 / units.AU_M
        v0 = math.sqrt(mu / (7000 * km))
        v1 = math.sqrt(mu / i.env["a"].value)
        g0 = 9.80665
        used = 0.5 / (3000 * g0) * 20 * 86400                       # kg
        m1 = i.env["m"].value * units.MSUN_KG
        self.assertAlmostEqual(m1, 1000 - used, delta=1e-6)
        dv_rocket = 3000 * g0 * math.log(1000 / m1)                 # m/s
        dv_orbit = (v0 - v1) * units.AU_M / units.YR_S
        self.assertAlmostEqual(dv_orbit / dv_rocket, 1.0, delta=0.005)

    def test_engine_stops_at_the_dry_mass(self):
        i = run(self.LEO + "simulate 1 hour step 30 s using rk4\n"
                "thrust Probe 50 N for 30 day retrograde isp 300 s\n"
                "let m = mass(Probe)")
        self.assertAlmostEqual(i.env["m"].value * units.MSUN_KG, 600, delta=1e-6)
        self.assertTrue(any("ran out of fuel" in n for n in i.run.notes))

    def test_thrust_clause_and_continue_keep_the_new_mass(self):
        i = run(self.LEO + "simulate 2 day step 30 s using rk4 thrust Probe 1 N isp 2000 s\n"
                "continue 1 day\nlet m = mass(Probe)")
        burned = 1.0 / (2000 * 9.80665) * 2 * 86400
        self.assertAlmostEqual(i.env["m"].value * units.MSUN_KG, 1000 - burned, delta=1e-6)

    def test_thrust_errors(self):
        with self.assertRaises(ParseError):
            run(self.LEO + "simulate 1 hour step 30 s\nthrust Probe 1 N prograde")
        with self.assertRaises(UnitError):
            run(self.LEO + "simulate 1 hour step 30 s\nthrust Probe 1 km for 1 day")
        with self.assertRaises(IBScriptError):
            run(self.LEO + "simulate 1 hour step 30 s\nthrust Nobody 1 N for 1 day")

    def test_drag_decay_matches_the_analytic_rate(self):
        # uniform, non-rotating air: da/dt = -rho (Cd A / m) sqrt(mu a)
        i = run("""
        system {
          body Planet { mass 1 Mearth; radius 6371 km; air_density 1e-11 kg/m^3 scale 1e9 km }
          body Sat { mass 1000 kg; area 10 m^2; drag_coefficient 2.0
                     orbit Planet { a 6771 km } }
        }
        simulate 1 day step 5 s using rk4
        let a = semimajor(Sat)
        """)
        mu_si = units.G_SI * (5.97217e24 + 1000)
        a0 = 6771e3
        rate = 1e-11 * (2.0 * 10 / 1000) * math.sqrt(mu_si * a0)      # m/s
        got = (a0 - i.env["a"].value * units.AU_M) / 86400
        self.assertAlmostEqual(got / rate, 1.0, delta=0.02)

    def test_real_atmosphere_density_and_altitude(self):
        i = run("""
        system { body Earth { preset earth }
                 body Sat { mass 400 t; area 1500 m^2; orbit Earth { a 6771 km } } }
        simulate 1 min step 1 s using rk4
        let h = altitude(Sat)
        let rho = air_density(Sat)
        """.replace("400 t", "400 tonne"))
        # altitude is over the WGS84 ellipsoid: 6771 km is 393 km up at the
        # equator and 414 km at the poles
        h = i.env["h"].value * units.AU_M / 1e3
        self.assertTrue(392 < h < 415, h)
        rho = i.env["rho"].value / run_value(i, "1 kg/m^3")
        from ibscript.physics.spacecraft import AirModel
        self.assertAlmostEqual(rho / AirModel.named("earth").density_si(h), 1.0, delta=1e-4)
        self.assertAlmostEqual(AirModel.named("earth").density_si(400.0), 3.725e-12,
                               delta=1e-15)                        # Vallado's table

    def test_radiation_pressure_on_a_flat_plate(self):
        from ibscript.physics import nbody
        i = run("""system { body Sun { preset sun }
                 body Sail { mass 1 kg; area 1 m^2; reflectivity 1
                             orbit Sun { a 1 AU } } }""")
        f = nbody.build_force(i.system)
        bodies = i.system.bodies
        pos = [list(b.position) for b in bodies]
        vel = [[0.0, 0.0, 0.0] for b in bodies]
        with_light = f.accel(pos, vel)[1]
        f.betas = {}
        without = f.accel(pos, vel)[1]
        extra = math.dist(with_light, without) * units.AU_M / units.YR_S ** 2
        # S/c at 1 AU: 3.828e26 / (4 pi AU^2) / c = 4.54e-6 m/s^2 per (m^2/kg)
        want = 3.828e26 / (4 * math.pi * units.AU_M ** 2) / units.C_SI
        self.assertAlmostEqual(extra / want, 1.0, delta=1e-3)

    def test_shadow_fraction_of_a_low_orbit(self):
        from ibscript.units import G
        a = 6771e3 / units.AU_M
        period = 2 * math.pi * math.sqrt(a ** 3 / (G * 3.00348959632e-6))
        i = run("""system { body Sun { preset sun } body Earth { preset earth }
                 body Sat { mass 1000 kg; area 4 m^2; reflectivity 1.3
                            orbit Earth { a 6771 km } } }
                 simulate %r yr step 4 s using rk4 sample 4 s
                 let dark = 1 - mean(series(sunlit(Sat)))""" % (3 * period))
        self.assertAlmostEqual(i.env["dark"].value, math.asin(6371 / 6771) / math.pi,
                               delta=0.002)

    def test_shadow_factor_geometry(self):
        from ibscript.physics.spacecraft import shadow_factor
        sun = (0.0, 0.0, 0.0)
        # seen from p, a disc half the source's angular size, centred on it
        p = (1.0, 0.0, 0.0)
        occ = [(1, 0.25 * 0.00465)]      # at 0.5 AU: half the Sun's angular radius
        pos = [sun, (0.5, 0.0, 0.0), p]
        lit = shadow_factor(p, sun, 0.00465, occ, pos, (2, 0))
        self.assertAlmostEqual(lit, 1 - 0.25, delta=0.01)         # annular: b^2/a^2
        pos[1] = (0.5, 0.0, 0.01)                                # moved clear
        self.assertEqual(shadow_factor(p, sun, 0.00465, occ, pos, (2, 0)), 1.0)
        pos[1] = (0.5, 0.0, 0.0)
        occ = [(1, 0.01)]                                        # much bigger: total
        self.assertEqual(shadow_factor(p, sun, 0.00465, occ, pos, (2, 0)), 0.0)

    def test_reentry_with_collisions(self):
        i = run("""
        system { body Earth { preset earth }
                 body Sat { mass 1000 kg; area 20 m^2; radius 1 m
                            orbit Earth { a 6521 km } } }
        simulate 20 day step 5 s using rk4 collisions sample 10 min
          until altitude(Sat) < 90 km
        """)
        self.assertIsNotNone(i.run.stopped_at)
        self.assertLess(i.run.stopped_at * 365.25, 20)

    def test_spacecraft_properties_are_checked(self):
        for bad in ("area -1 m^2", "reflectivity 3", "drag_coefficient 0",
                    "area 5 m", "air_density nowhere"):
            with self.assertRaises(IBScriptError, msg=bad):
                run("system { body Earth { preset earth }\n"
                    " body S { mass 1 kg; %s; orbit Earth { a 7000 km } } }" % bad)


class TestHarmonics(unittest.TestCase):
    def test_acceleration_is_minus_the_gradient_of_the_potential(self):
        from ibscript.physics.harmonics import Harmonics
        pole = (0.1, -0.3, 0.948683)
        h = Harmonics(0, 4.26e-5, pole, {3: -2.5e-6, 4: -1.6e-6, 5: -2.3e-7, 6: 5.4e-7},
                      c22=1.57e-6, s22=-9.0e-7, rate=2300.0, w0=0.7)
        masses = [3e-6, 1e-20]
        for p1 in ((5e-5, 1e-5, 2e-5), (-1e-5, 6e-5, -3e-5), (2e-5, -2e-5, 5e-5)):
            pos = [[0.0, 0.0, 0.0], list(p1)]
            acc = [[0.0] * 3, [0.0] * 3]
            h.apply(pos, None, 0.01, masses, acc)
            step = 1e-10
            for c in range(3):
                up = [row[:] for row in pos]
                dn = [row[:] for row in pos]
                up[1][c] += step
                dn[1][c] -= step
                grad = (h.potential(up, masses) - h.potential(dn, masses)) / (2 * step)
                want = -grad / masses[1]
                self.assertAlmostEqual(acc[1][c] / want, 1.0, delta=1e-5)

    def test_named_fields_are_rescaled_to_the_body_radius(self):
        from ibscript.physics.harmonics import field_for, KM_AU
        j2, zonal, c22, s22 = field_for("jupiter", 69911 * KM_AU)
        self.assertAlmostEqual(j2, 1.469643e-2 * (71492 / 69911) ** 2, places=12)
        self.assertAlmostEqual(zonal[6], 3.424e-5 * (71492 / 69911) ** 6, places=12)
        i = run("system { body Earth { preset earth; gravity earth } }")
        self.assertAlmostEqual(i.system.bodies[0].j2, 1.0826359e-3 * (6378.1363 / 6371) ** 2,
                               places=12)
        self.assertIn(3, i.system.bodies[0].zonal)

    def test_energy_is_conserved_in_a_static_field(self):
        i = run("""system { body Mars { preset mars; gravity mars }
                 body Probe { mass 1 kg; orbit Mars { a 4000 km; e 0.1; i 60 deg } } }
                 simulate 2 day using ias15""")
        self.assertLess(i.run.energy_drift(), 1e-12)

    def test_geostationary_satellites_drift_toward_75_east(self):
        # C22/S22 put the stable longitudes near 75 E and 255 E (105 W). Two
        # runs differ only in C22/S22; their difference in longitude is the
        # sectoral pull alone, free of the daily wobble and of sampling
        from ibscript.physics.harmonics import Harmonics

        def lons(extra):
            i = run("""system { body Earth { preset earth; gravity earth %s }
                     body Sat { mass 1 kg
                       orbit Earth { a 42164.2 km; i 23.4393 deg; node 0 deg; anomaly 40 deg } } }
                     simulate 30 day using ias15 sample 0.25 day""" % extra)
            h = next(e for e in i.run.force.extras if isinstance(e, Harmonics))
            out = []
            for t, p in zip(i.run.times, i.run.pos):
                e1, e2 = h.axes(t)
                d = [p[1][c] - p[0][c] for c in range(3)]
                x = math.degrees(math.atan2(sum(d[c] * e2[c] for c in range(3)),
                                            sum(d[c] * e1[c] for c in range(3))))
                if out:
                    x += 360 * round((out[-1] - x) / 360)
                out.append(x)
            return out
        with_c22 = lons("")
        without = lons("; c22 0; s22 0")
        start = with_c22[0] % 360                       # about 120 E
        self.assertTrue(100 < start < 140, start)
        shift = with_c22[-1] - without[-1]
        # toward 75 E means westward; at about 45 deg from the stable point the
        # pull is near its largest, ~0.0017 deg/day^2, so ~0.77 deg in 30 days
        self.assertLess(shift, -0.4)
        self.assertGreater(shift, -1.2)

    def test_harmonics_need_a_radius_and_a_known_field(self):
        with self.assertRaises(IBScriptError):
            run("system { body P { mass 1 Mearth; j3 1e-6 }\n"
                " body S { mass 1 kg; orbit P { a 1e4 km } } }\nsimulate 1 day step 1 min")
        with self.assertRaises(IBScriptError):
            run("system { body P { mass 1 Mearth; radius 6000 km; gravity pluto } }")


class TestTimeAndSatellites(unittest.TestCase):
    ISS = ("1 25544U 98067A   26339.50000000  .00000000  00000-0  00000-0 0  9998",
           "2 25544  51.6400 200.0000 0005000  90.0000 270.0000 15.50000000400008")
    ISS_DRAG = ("1 25544U 98067A   26339.50000000  .00016717  00000-0  30000-3 0  9996",
                ISS[1])

    def test_time_scales(self):
        from ibscript import timescales as ts
        self.assertEqual(ts.calendar_to_jd(2000, 1, 1, 12), 2451545.0)
        self.assertEqual(ts.jd_to_calendar(2451545.0), (2000, 1, 1, 12, 0, 0.0))
        # J2000 is noon TT, which was 11:58:55.816 UTC
        self.assertEqual(ts.format_utc(ts.parse("J2000"), 3), "2000-01-01 11:58:55.816 UTC")
        # the leap second at the end of 2016
        gap = (ts.parse("2017-01-01") - ts.parse("2016-12-31 23:59:59")) * 86400
        self.assertAlmostEqual(gap, 2.0, places=4)
        self.assertEqual(ts.tai_minus_utc(ts.calendar_to_jd(2026, 12, 6)), 37)
        # scales and spellings agree
        self.assertAlmostEqual(ts.parse("2026-12-06 00:01:09.184 TT"),
                               ts.parse("2026-12-06T00:00:00Z"), delta=1e-9)
        self.assertAlmostEqual(ts.parse("MJD 61380"), ts.parse("2026-12-06"), delta=1e-9)
        for bad in ("2026-02-30", "2026-12-06 25:00", "2026-12-06 XYZ", "yesterday"):
            with self.assertRaises(ts.DateError, msg=bad):
                ts.parse(bad)
        self.assertAlmostEqual(math.degrees(ts.gmst(2451545.0)), 280.46061837, places=6)

    def test_teme_to_j2000_matches_vallado(self):
        from ibscript import timescales as ts
        # Vallado (2013) example 3-15
        m = ts.teme_to_j2000(ts.parse("2004-04-06 07:51:28.386009"))
        r = ts.apply(m, (5094.18016210, 6127.64465950, 6380.34453270))
        for got, want in zip(r, (5102.50895790, 6123.01140070, 6378.13692820)):
            self.assertAlmostEqual(got, want, delta=1e-3)          # 1 m

    def test_sgp4_reference_case(self):
        from ibscript.physics import sgp4
        tle = sgp4.parse("1 00005U 58002B   00179.78495062  .00000023  00000-0  28098-4 0  4753",
                         "2 00005  34.2682 348.7242 1859667 331.7664  19.3264 10.82419157413667")
        r, v = tle.state(0.0)
        for got, want in zip(r + v, (7022.46529266, -1400.08296755, 0.03995155,
                                     1.893841015, 6.405893759, 4.534807250)):
            self.assertAlmostEqual(got, want, places=7)
        with self.assertRaises(sgp4.SGP4Error):
            sgp4.parse(self.ISS[0][:-1] + "0", self.ISS[1])        # bad checksum

    def _iss(self, lines, extra="", body_extra=""):
        return ('system "LEO" {\n  body Earth { preset earth%s }\n'
                '  body ISS { tle "%s"\n   "%s"%s }\n}\n%s'
                % (body_extra, lines[0], lines[1], "", extra))

    def test_a_tle_starts_where_sgp4_puts_it(self):
        i = run(self._iss(self.ISS, "let lat = latitude(ISS)\nlet lon = longitude(ISS)\n"
                                    "let h = altitude(ISS)\nlet d = date()"))
        # the reference: the sgp4 package, rotated by GMST and put on WGS84
        self.assertAlmostEqual(math.degrees(i.env["lat"].value), -0.1232, delta=2e-4)
        self.assertAlmostEqual(math.degrees(i.env["lon"].value), -54.3995, delta=2e-4)
        self.assertAlmostEqual(i.env["h"].value * units.AU_M / 1e3, 417.49, delta=0.02)
        self.assertEqual(i.env["d"], "2026-12-05 12:00:00 UTC")
        self.assertAlmostEqual(i.system.epoch_jd, 2461380.0 + 69.184 / 86400, delta=2e-8)

    def test_a_day_of_orbits_agrees_with_sgp4(self):
        # with SGP4's own zonal field (whose coefficients belong to its own
        # Earth radius), the numerical orbit and SGP4 stay within a couple of
        # km after a day (an independent integration: 0.9 km)
        i = run(self._iss(self.ISS, "simulate 1 day using ias15 sample 1 day\n"
                                    "let lat = latitude(ISS)\nlet lon = longitude(ISS)\n"
                                    "let d = date()",
                          "; radius 6378.135 km; j2 1.082616e-3; j3 -2.53881e-6; "
                          "j4 -1.65597e-6"))
        self.assertEqual(i.env["d"], "2026-12-06 12:00:00 UTC")
        lat, lon = math.degrees(i.env["lat"].value), math.degrees(i.env["lon"].value)
        self.assertAlmostEqual(lat, -3.0334, delta=0.01)
        self.assertAlmostEqual(lon, 122.1449, delta=0.01)

    def test_drag_comes_from_bstar(self):
        i = run(self._iss(self.ISS_DRAG))
        sat = i.system.by_name("ISS")
        cda_m = 2.2 * sat.area * units.AU_M ** 2 / (sat.mass * units.MSUN_KG)
        self.assertAlmostEqual(cda_m, 2 * 3.0e-4 / 0.15696615, places=9)
        self.assertTrue(any("B*" in line for line in i.lines))

    def test_tle_files_and_their_errors(self):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "sats.txt")
            with open(path, "w") as fh:
                fh.write("ISS (ZARYA)\n%s\n%s\n\nOTHER\n%s\n%s\n" % (
                    self.ISS + self.ISS_DRAG))
            src = ('system { body Earth { preset earth }\n body %s { tle file "%s"%s } }')
            path = path.replace("\\", "/")      # forward slashes work on every system
            i = run(src % ("ISS", path, ""))
            self.assertIn("25544", "\n".join(i.lines))
            run(src % ("Station", path, ' entry "other"'))
            with self.assertRaises(IBScriptError) as e:
                run(src % ("Hubble", path, ""))
            self.assertIn("ISS (ZARYA)", e.exception.hint)
            with self.assertRaises(IBScriptError):
                run(src % ("Sat", path, " entry 25544"))           # two sets match
            with self.assertRaises(IBScriptError):
                run(src % ("Sat", os.path.join(d, "missing.txt").replace("\\", "/"), ""))
        with self.assertRaises(IBScriptError):
            run('system { body ISS { tle "%s" "%s" } }' % self.ISS)  # no Earth
        with self.assertRaises(IBScriptError):
            run('system { body Earth { preset earth }\n'
                ' body ISS { tle "%s" "%s"; orbit Earth { a 7000 km } } }' % self.ISS)

    def test_an_epoch_puts_the_planets_where_they_were(self):
        i = run('system { epoch "2026-03-20 14:46 UTC"\n body Sun { preset sun }\n'
                ' body Earth { preset earth } body Moon { preset moon } }')
        sun, earth = i.system.by_name("Sun"), i.system.by_name("Earth")
        r = [earth.position[k] - sun.position[k] for k in range(3)]
        # the March equinox: the Earth is at 180 deg of date, 179.64 in J2000
        t = (i.system.epoch_jd - 2451545.0) / 36525
        lon = math.degrees(math.atan2(r[1], r[0])) % 360
        self.assertAlmostEqual(lon, 180 - 1.396971 * t, delta=0.02)
        # the full moon of 2026-12-24 01:28 UTC
        i = run('system { epoch "2026-12-24 01:28"\n body Sun { preset sun }\n'
                ' body Earth { preset earth } body Moon { preset moon } }')
        s, e, m = (i.system.by_name(n).position for n in ("Sun", "Earth", "Moon"))
        sun_lon = math.atan2(s[1] - e[1], s[0] - e[0])
        moon_lon = math.atan2(m[1] - e[1], m[0] - e[0])
        self.assertAlmostEqual(math.degrees(moon_lon - sun_lon) % 360, 180, delta=0.5)
        with self.assertRaises(IBScriptError):
            run('system { epoch "2026-13-01"\n body Sun { preset sun } }')
        run('system { epoch now\n body Sun { preset sun } }')

    def test_greenwich_faces_the_sun_at_noon(self):
        # at 12:00 UT the Sun is off Greenwich by the equation of time, which
        # on 2026-03-20 is -7.4 min: it crosses the meridian at 12:07, so at
        # noon it stands 1.85 deg east
        i = run('system { epoch "2026-03-20 12:00"\n body Sun { preset sun }\n'
                ' body Earth { preset earth } }\nlet lon = longitude(Sun, Earth)\n'
                'let lat = latitude(Sun, Earth)')
        self.assertAlmostEqual(math.degrees(i.env["lon"].value), 1.85, delta=0.05)
        self.assertAlmostEqual(math.degrees(i.env["lat"].value), 0.0, delta=0.1)

    def test_ground_track_plot(self):
        with tempfile.TemporaryDirectory() as d:
            i = run(self._iss(self.ISS, 'simulate 3 hour using ias15 sample 1 min\n'
                                        'plot ground track of ISS into "gt.svg"'), out_dir=d)
            with open(os.path.join(d, "gt.svg")) as fh:
                svg = fh.read()
            self.assertIn("Ground track of ISS over Earth", svg)
            self.assertIn(">-180<", svg)
            # two orbits cross the antimeridian, so the pen lifts
            self.assertGreaterEqual(svg.count("<path"), 3)
            with self.assertRaises(IBScriptError):
                run(self._iss(self.ISS, 'simulate 1 hour\nplot ground track into "x.svg"'),
                    out_dir=d)

    def test_geodetic_latitude(self):
        from ibscript import timescales as ts
        a, f = ts.WGS84_A_KM, ts.WGS84_F
        e2 = f * (2 - f)
        for lat_deg, h in ((0, 400), (45, 1), (89.9, 35786), (-60, 0)):
            lat = math.radians(lat_deg)
            n = a / math.sqrt(1 - e2 * math.sin(lat) ** 2)
            x, z = (n + h) * math.cos(lat), (n * (1 - e2) + h) * math.sin(lat)
            got_lat, lon, got_h = ts.geodetic(x * 0.6, x * 0.8, z, a, f)
            self.assertAlmostEqual(math.degrees(got_lat), lat_deg, places=9)
            self.assertAlmostEqual(got_h, h, delta=1e-6)
            self.assertAlmostEqual(lon, math.atan2(0.8, 0.6), places=12)


class TestGasDisc(unittest.TestCase):
    DISC = ('system {\n  gas_disc { surface_density 1700 g/cm^2 at 1 AU; slope 1; '
            'aspect_ratio 0.05; flaring 0; alpha 0%s }\n'
            '  body Sun { mass 1 Msun }\n  body P { mass 10 Mearth%s; orbit Sun { a %s%s } }\n}\n')

    def _t_wave(self, a=1.0, m=10 * 3.00348959632e-6, sigma_g_cm2=1700.0, h=0.05):
        sig = sigma_g_cm2 * run_value(run(""), "1 g/cm^2")
        return (1 / m) * (1 / (sig * a * a)) * h ** 4 / math.sqrt(units.G / a ** 3)

    def test_type_one_migration_rate(self):
        i = run(self.DISC % ("", "", "1 AU", "") + "simulate 50 yr using ias15 sample 50 yr")
        rate = (i.system.by_name("P") and run_value(i, "semimajor(P)") - 1.0) / 50.0
        # Tanaka, Takeuchi & Ward (2002): da/dt = -2a / t_m
        t_m = 2 * self._t_wave() / (2.7 + 1.1) / 0.05 ** 2
        self.assertAlmostEqual(rate / (-2.0 / t_m), 1.0, delta=0.01)

    def test_eccentricity_and_inclination_damping(self):
        i = run(self.DISC % ("; migration off", "", "1 AU", "; e 0.02; i 2 deg")
                + "simulate 20 yr using ias15 sample 20 yr")
        tw = self._t_wave()
        eh, ih = 0.4, math.radians(2) / 0.05
        t_e = tw / 0.780 * (1 - 0.14 * eh ** 2 + 0.06 * eh ** 3 + 0.18 * eh * ih ** 2)
        e = run_value(i, "eccentricity(P)")
        self.assertAlmostEqual(e / (0.02 * math.exp(-20 / t_e)), 1.0, delta=0.02)
        t_i = tw / 0.544 * (1 - 0.30 * ih ** 2 + 0.24 * ih ** 3 + 0.14 * eh ** 2 * ih)
        inc = run_value(i, "inclination(P)")
        # e and i shrink together, so the timescales drift a little; the
        # values at the start predict the end to a couple of per cent
        self.assertAlmostEqual(inc / (math.radians(2) * math.exp(-20 / t_i)), 1.0, delta=0.03)
        self.assertAlmostEqual(run_value(i, "semimajor(P)"), 1.0, delta=5e-4)

    def test_a_gap_slows_a_giant(self):
        src = self.DISC.replace("mass 10 Mearth", "mass 1 Mjup")
        rates = []
        for alpha in ("0", "1e-3"):
            i = run(src.replace("alpha 0", "alpha " + alpha) % ("", "", "1 AU", "")
                    + "simulate 5 yr using ias15 sample 5 yr")
            rates.append(run_value(i, "semimajor(P)") - 1.0)
        q = units.lookup_unit("Mjup")[0]
        kk = q * q * 0.05 ** -5 / 1e-3
        self.assertAlmostEqual(rates[1] / rates[0], 1 / (1 + 0.04 * kk), delta=0.02)

    def test_pebbles_drift_as_nakagawa_says(self):
        # Epstein drag at 30 AU, where the mean free path is ~20 m: a 0.5 m
        # rock has St ~ 1.4 and drifts at -2 eta v_K St / (1 + St^2)
        src = ('system {\n  gas_disc { surface_density 1700 g/cm^2 at 1 AU; slope 1; '
               'aspect_ratio 0.05; flaring 0 }\n  body Sun { mass 1 Msun }\n'
               '  body Rock { mass 523.5988 kg; radius 0.5 m; orbit Sun { a 30 AU } }\n}\n'
               'simulate 700 yr using ias15 sample 700 yr\n')
        i = run(src)
        k = i.run.body_index("Rock")
        p, v = i.run.pos[-1][k], i.run.vel[-1][k]
        r = math.sqrt(sum(c * c for c in p))
        vr = sum(p[c] * v[c] for c in range(3)) / r
        sig = 1700 * run_value(i, "1 g/cm^2") / r
        om = math.sqrt(units.G / r ** 3)
        rho_g = sig / (math.sqrt(2 * math.pi) * 0.05 * r)
        vth = math.sqrt(8 / math.pi) * 0.05 * r * om
        rho_s = 1000 * run_value(i, "1 kg/m^3")
        st = rho_s * 0.5 / units.AU_M / (rho_g * vth) * om
        self.assertTrue(0.5 < st < 3, st)
        eta = 0.5 * 0.05 ** 2 * 3
        self.assertAlmostEqual(vr / (-2 * eta * om * r * st / (1 + st * st)), 1.0, delta=0.01)

    def test_the_inner_edge_and_dispersal_stop_migration(self):
        i = run(self.DISC.replace("1700 g", "300000 g") % ("; inner_edge 0.9 AU", "",
                                                           "1 AU", "")
                + "simulate 30 yr using ias15 sample 1 yr")
        a = run_value(i, "semimajor(P)")
        self.assertTrue(0.85 < a < 0.95, a)                 # parked at the edge
        i = run(self.DISC % ("; lifetime 2 yr", "", "1 AU", "")
                + "simulate 40 yr using ias15 sample 40 yr")
        moved = 1.0 - run_value(i, "semimajor(P)")
        # the gas lasts ~2 yr: it moves the planet as far as 2 yr of full gas
        t_m = 2 * self._t_wave() / (2.7 + 1.1) / 0.05 ** 2
        self.assertAlmostEqual(moved / (2.0 * 2.0 / t_m), 1.0, delta=0.03)

    def test_small_length_units_and_loops_over_names(self):
        self.assertAlmostEqual(run_value(run(""), "1000 mm / 1 m"), 1.0, places=12)
        self.assertAlmostEqual(run_value(run(""), "1e6 um / 1 m"), 1.0, places=12)
        self.assertAlmostEqual(run_value(run(""), "1 micron / 1000 nm"), 1.0, places=12)
        i = run('system { body Sun { mass 1 Msun } body A { mass 1e-6 Msun; orbit Sun { a 1 AU } }\n'
                ' body B { mass 1e-6 Msun; orbit Sun { a 2 AU } } }\n'
                'let total = 0 AU\nfor who in ["A", "B"] { let total = total + distance(who) }')
        self.assertTrue(any("sweep who" in line for line in i.lines))

    def test_minimum_mass_nebula_by_default_and_errors(self):
        i = run("system { gas_disc { }\n body Sun { preset sun } body Earth { preset earth } }")
        spec = i.system.gas_disc
        self.assertEqual(spec["p"], 1.5)
        self.assertAlmostEqual(spec["sigma0"], 1700 * run_value(i, "1 g/cm^2"))
        for bad in ("gas_disc { wobble 3 }", "gas_disc { slope 1 kg }",
                    "gas_disc { aspect_ratio 1.5 }", "gas_disc { inner_edge 5 AU; outer_edge 1 AU }",
                    "gas_disc { }\n gas_disc { }", "gas_disc { around Vega }",
                    "gas_disc { lifetime -1 yr }"):
            with self.assertRaises(IBScriptError, msg=bad):
                run("system { %s\n body Sun { preset sun } body E { preset earth } }\n"
                    "simulate 1 yr" % bad)


class TestCollisionOutcomes(unittest.TestCase):
    """Bounces and Leinhardt & Stewart (2012) impact outcomes."""

    IMPACT = """system "S" {
  body A { mass 1 Mearth; radius 6371 km; at (0 AU, 0 AU, 0 AU)
           velocity (0 AU/yr, 0 AU/yr, 0 AU/yr) }
  body B { mass %s; radius %s; at (0.0004 AU, %s km, 0 AU)
           velocity (%s km/s, 0 km/s, 0 km/s) }
}
simulate 0.0005 yr using ias15 collisions %s sample 0.00001 yr
"""

    def impact(self, speed, offset=0, mode="fragment", mass="0.1 Mearth",
               radius="3390 km"):
        return run(self.IMPACT % (mass, radius, offset, -speed, mode))

    @staticmethod
    def totals(tr, snap):
        m = tr.masses_at(snap)
        mom = [sum(m[k] * tr.vel[snap][k][c] for k in range(len(m))) for c in range(3)]
        return sum(m), mom

    def test_scaling_law(self):
        from ibscript.physics.collide import outcome
        from ibscript.units import G
        m, r = 1e-6, 3e-5
        v_esc = math.sqrt(2 * G * 2 * m / (2 * r))
        slow = outcome(m, m, r, r, [2 * r, 0, 0], [-0.9 * v_esc, 0, 0])
        self.assertEqual(slow["type"], "merge")
        # the speed at which Q_R = Q'*_RD leaves exactly half the mass
        lo, hi = v_esc, 100 * v_esc
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if outcome(m, m, r, r, [2 * r, 0, 0], [-mid, 0, 0])["m_lr"] > m:
                lo = mid
            else:
                hi = mid
        self.assertTrue(1.5 < lo / v_esc < 3.0)
        # the super-catastrophic law joins the linear one at 1.8 Q*
        a = outcome(m, m, r, r, [2 * r, 0, 0], [-lo * math.sqrt(1.8) * 0.999999, 0, 0])
        b = outcome(m, m, r, r, [2 * r, 0, 0], [-lo * math.sqrt(1.8) * 1.000001, 0, 0])
        self.assertAlmostEqual(a["m_lr"] / (2 * m), 0.1, places=4)
        self.assertAlmostEqual(b["m_lr"] / (2 * m), 0.1, places=4)
        self.assertEqual(b["type"], "super_catastrophic")
        # a glancing blow: slow ones still merge, fast ones hit and run
        reach = 2.6 * r
        geo = [reach * math.sqrt(1 - 0.81), reach * 0.9, 0]     # b = 0.9
        v_esc = math.sqrt(2 * G * 5 * m / reach)
        graze = outcome(4 * m, m, 1.6 * r, r, geo, [-1.05 * v_esc, 0, 0])
        self.assertAlmostEqual(graze["b"], 0.9)
        self.assertEqual(graze["type"], "graze_merge")
        hr = outcome(4 * m, m, 1.6 * r, r, geo, [-3 * v_esc, 0, 0])
        self.assertEqual(hr["type"], "hit_and_run")
        self.assertEqual(hr["m_lr"], 4 * m)

    def test_fragments_conserve_mass_and_momentum(self):
        for speed, offset, kind in ((40, 0, "erosion"), (40, 8500, "hit_and_run"),
                                    (20, 5000, "partial_accretion")):
            interp = self.impact(speed, offset)
            tr = interp.run
            self.assertEqual(tr.collisions[0]["type"], kind)
            n = tr.collisions[0]["fragments"]
            self.assertGreater(n, 0)
            self.assertEqual(len(tr.names), 2 + n)
            self.assertEqual(tr.names[2], "A_f1")
            m0, p0 = self.totals(tr, 0)
            m1, p1 = self.totals(tr, -1)
            self.assertAlmostEqual(m1 / m0, 1.0, places=12)
            for a, b in zip(p0, p1):
                self.assertAlmostEqual(a, b, delta=1e-12 * m0)
            # before it was made a fragment weighs nothing and sits on A
            self.assertEqual(tr.masses_at(0)[2], 0.0)
            self.assertEqual(tr.pos[0][2], tr.pos[0][0])
            self.assertGreater(run_value(interp, "mass(A_f1)"), 0)

    def test_super_catastrophic_impact_runs_on(self):
        # the remnant sits at the centre of a symmetric ring of debris, where
        # its acceleration is rounding error: IAS15 must not chase it
        interp = self.impact(150, 0, mass="0.5 Mearth", radius="5000 km")
        self.assertEqual(interp.run.collisions[0]["type"], "super_catastrophic")
        self.assertAlmostEqual(interp.run.times[-1], 0.0005)

    def test_fragments_survive_a_continue(self):
        interp = run(self.IMPACT % ("0.1 Mearth", "3390 km", 0, -40, "fragment")
                     + "continue for 0.001 yr\n")
        tr = interp.run
        n = tr.collisions[0]["fragments"]
        self.assertEqual(len(tr.pos[-1]), 2 + n)
        self.assertAlmostEqual(tr.times[-1], 0.0015)
        self.assertGreater(run_value(interp, "distance(A_f1, A)"), 1e-4)

    def test_bounce(self):
        tr = self.impact(8, 3000, mode="bounce").run
        self.assertEqual([c["type"] for c in tr.collisions], ["bounce"])
        self.assertEqual(len(tr.names), 2)
        self.assertLess(abs(tr.merger_energy_change), 1e-12)
        sticky = self.impact(8, 3000, mode="bounce restitution 0.5").run
        self.assertGreater(len(sticky.collisions), 1)
        self.assertLess(sticky.merger_energy_change, 0.0)
        m0, p0 = self.totals(sticky, 0)
        m1, p1 = self.totals(sticky, -1)
        for a, b in zip(p0, p1):
            self.assertAlmostEqual(a, b, delta=1e-12 * m0)

    def test_options_are_checked(self):
        with self.assertRaises(IBScriptError) as cm:
            self.impact(8, 0, mode="bounce restitution 1.5")
        self.assertIn("restitution", str(cm.exception))
        with self.assertRaises(IBScriptError) as cm:
            run('system "S" { body A { mass 1 Msun } }\n'
                "simulate 1 yr restitution 0.5\n")
        self.assertIn("describe collisions", str(cm.exception))
        # a fragment limit above the debris turns it back into the remnant
        tr = self.impact(40, 0, mode="fragment min_fragment 1 Mearth").run
        self.assertEqual(tr.collisions[0]["fragments"], 0)
        self.assertEqual(len(tr.names), 2)


class TestNonGravitational(unittest.TestCase):
    """Comet outgassing (A1, A2, A3) and the Yarkovsky drift."""

    def test_marsden_law_is_one_at_1_au(self):
        from ibscript.physics.nongrav import g_comet
        self.assertAlmostEqual(g_comet(1.0), 1.0, places=4)
        self.assertLess(g_comet(5.0), 0.01)       # water ice stops subliming

    def test_yarkovsky_drift_of_bennu(self):
        # JPL: A2 = -4.6e-14 AU/day^2, da/dt = -284.6 m/yr (Farnocchia 2021)
        interp = run('''system "Bennu" {
  body Sun   { mass 1 Msun; luminosity 1 Lsun }
  body Bennu { mass 7.3e10 kg; yarkovsky -4.6e-14 AU/day^2
               orbit Sun { a 1.1264 AU; e 0.2037; i 6.03 deg } }
  body Twin  { mass 7.3e10 kg; yarkovsky -284 m/yr
               orbit Sun { a 1.1264 AU; e 0.2037; i 6.03 deg; anomaly 90 deg } }
}
let a0 = semimajor(Bennu)
let b0 = semimajor(Twin)
simulate 11.955 yr using ias15 sample 1.1955 yr
''')
        m_per_yr = units.AU_M
        bennu = (run_value(interp, "semimajor(Bennu) - a0") / 11.955) * m_per_yr
        twin = (run_value(interp, "semimajor(Twin) - b0") / 11.955) * m_per_yr
        self.assertAlmostEqual(bennu, -287.3, delta=1.5)
        self.assertAlmostEqual(twin, -284.0, delta=1.0)

    def test_comet_matches_orbit_averaged_gauss_equations(self):
        from ibscript.physics.nongrav import g_comet
        a, e, A1, A2 = 3.0, 0.7, 3e-8, 1e-9          # AU, AU/day^2 at 1 AU
        day2 = 365.25 ** 2
        mu = units.G
        n = math.sqrt(mu / a ** 3)
        h = math.sqrt(mu * a * (1 - e * e))
        p = a * (1 - e * e)
        # da/dt averaged over mean anomaly, by quadrature
        N, total = 20000, 0.0
        for k in range(N):
            M = 2 * math.pi * (k + 0.5) / N
            E = M
            for _ in range(50):
                E -= (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
            r = a * (1 - e * math.cos(E))
            f = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2),
                               math.sqrt(1 - e) * math.cos(E / 2))
            g = g_comet(r)
            total += 2 * a * a / h * (e * math.sin(f) * A1 * day2 * g
                                      + p / r * A2 * day2 * g)
        expected = total / N * (2 * math.pi / n) * 3      # three orbits
        interp = run('''system "C" {
  body Sun   { mass 1 Msun }
  body Comet { mass 1e12 kg; A1 3e-8 AU/day^2; A2 1e-9 AU/day^2
               orbit Sun { a 3 AU; e 0.7 } }
  body Plain { mass 1e12 kg; orbit Sun { a 3 AU; e 0.7; anomaly 180 deg } }
}
let a0 = semimajor(Comet)
simulate 3 * 3 ^ 1.5 * 1 yr using ias15 tolerance 1e-11 sample 0.1 yr
''')
        got = run_value(interp, "semimajor(Comet) - a0")
        self.assertAlmostEqual(got / expected, 1.0, delta=0.01)
        self.assertIn("comet outgassing", interp.run.force.describe())

    def test_state_functions_read_a_newer_system(self):
        # after a run, declaring another system makes the state functions
        # read it as declared, not the end of the earlier run
        interp = run('system "A" { body Sun { mass 1 Msun } '
                     'body P { mass 0 kg; orbit Sun { a 1 AU } } }\n'
                     "simulate 1 yr step 1 day\n"
                     'system "B" { body Sun { mass 1 Msun } '
                     'body Q { mass 0 kg; orbit Sun { a 2 AU } } }\n'
                     "let aq = semimajor(Q)\n")
        self.assertAlmostEqual(run_value(interp, "aq"), 2.0, places=9)
        interp = run('system "A" { body Sun { mass 1 Msun } '
                     'body P { mass 0 kg; orbit Sun { a 1 AU } } }\n'
                     'system "B" { body Sun { mass 1 Msun } '
                     'body Q { mass 0 kg; orbit Sun { a 2 AU } } }\n'
                     "simulate system A 1 yr step 1 day\n"
                     "let ap = semimajor(P)\n")
        self.assertAlmostEqual(run_value(interp, "ap"), 1.0, places=6)

    def test_errors(self):
        with self.assertRaises(IBScriptError) as cm:
            run('system "S" { body Sun { mass 1 Msun } body X { mass 1 kg; '
                'yarkovsky 3 AU; orbit Sun { a 1 AU } } }\n')
        self.assertIn("yarkovsky takes", str(cm.exception))
        with self.assertRaises(IBScriptError) as cm:
            run('system "S" { body Sun { mass 1 Msun } body X { mass 1 kg; '
                'yarkovsky -100 m/yr; at (1 AU, 0 AU, 0 AU); '
                'velocity (0 AU/yr, 10 AU/yr, 0 AU/yr) } }\n'
                "simulate 1 yr\n")
        self.assertIn("not on a bound orbit", str(cm.exception))
        with self.assertRaises(IBScriptError) as cm:
            run('system "S" { body Sun { mass 1 Msun } body X { mass 1 kg; A2 1 km/s; '
                'orbit Sun { a 1 AU } } }\n')
        self.assertIn("acceleration", str(cm.exception).lower())


class TestEvolvingStars(unittest.TestCase):
    """A star's mass loss carried into its planets' orbits."""

    def test_tracks(self):
        from ibscript.physics.stellar import evolution, evolve_at, ms_lifetime
        for m, final in ((1.0, 0.503), (3.0, 0.721), (15.0, 1.4)):
            rows = evolution(m)
            masses = [r[1] for r in rows]
            self.assertTrue(all(b <= a + 1e-12 for a, b in zip(masses, masses[1:])))
            self.assertAlmostEqual(masses[-1], final, places=3)
            self.assertEqual(evolve_at(m, 0.5 * ms_lifetime(m))[0], m)
        # a massive star loses its last 30% at once, in the supernova
        rows = evolution(15.0)
        self.assertAlmostEqual(rows[-2][1], 10.5, delta=0.05)

    def _system(self, age, a):
        return ('system "S" {\n'
                '  body Star { mass 15 Msun; age %s yr }\n'
                '  body P { mass 0 kg; orbit Star { a %s AU } }\n}\n' % (age, a))

    def test_slow_mass_loss_widens_orbits_adiabatically(self):
        from ibscript.physics.stellar import evolve_at, ms_lifetime
        t_ms = ms_lifetime(15.0)
        t_post = t_ms * (0.10 + 0.15 * 0.75)
        age0 = t_ms + 0.5 * t_post
        span = 0.45 * t_post
        interp = run(self._system(age0, 1000) +
                     "let m0 = mass(Star)\nlet a0 = semimajor(P)\n"
                     "simulate %r yr using ias15 sample %r yr\n" % (span, span / 50))
        m0 = run_value(interp, "m0")
        m1 = run_value(interp, "mass(Star)")
        self.assertAlmostEqual(m0, evolve_at(15.0, age0)[0], places=9)
        self.assertLess(m1, 0.85 * m0)
        a_ratio = run_value(interp, "semimajor(P) / a0")
        self.assertAlmostEqual(a_ratio, m0 / m1, delta=0.01 * m0 / m1)
        self.assertLess(run_value(interp, "eccentricity(P)"), 0.02)
        # the star's radius follows the track too
        self.assertGreater(run_value(interp, "mass(Star)"), 10)

    def test_supernova_unbinds_planets(self):
        from ibscript.physics.stellar import ms_lifetime
        t_ms = ms_lifetime(15.0)
        t_end = t_ms * (1 + 0.10 + 0.15 * 0.75)
        interp = run(self._system(t_end - 100, 50) + "simulate 300 yr using ias15\n")
        self.assertAlmostEqual(run_value(interp, "mass(Star)"), 1.4, places=6)
        self.assertEqual(run_value(interp, "unbound(P)"), 1.0)

    def test_whfast_follows_the_mass(self):
        from ibscript.physics.stellar import ms_lifetime
        t_ms = ms_lifetime(15.0)
        t_post = t_ms * (0.10 + 0.15 * 0.75)
        age0 = t_ms + 0.5 * t_post
        span = 0.45 * t_post
        src = self._system(age0, 1000) + "let m0 = mass(Star)\nlet a0 = semimajor(P)\n"
        a = run(src + "simulate %r yr using ias15\n" % span)
        b = run(src + "simulate %r yr step 300 yr using whfast\n" % span)
        self.assertAlmostEqual(run_value(a, "semimajor(P)") / run_value(b, "semimajor(P)"),
                               1.0, delta=2e-3)

    def test_needs_a_mass(self):
        with self.assertRaises(IBScriptError) as cm:
            run('system "S" { body Star { age 1 Gyr } }\n')
        self.assertIn("born with", str(cm.exception))


class TestGalaxy(unittest.TestCase):
    """The galactic tide, passing field stars and flybys."""

    def test_tide_obeys_poisson(self):
        from ibscript.physics.galactic import GalacticTide, PC
        t = GalacticTide(0)
        trace = t.kx + t.ky + t.kz
        self.assertAlmostEqual(trace / (-4 * math.pi * units.G * t.rho0), 1.0, places=9)
        period = 2 * math.pi / math.sqrt(4 * math.pi * units.G * 0.1 / PC ** 3) / 1e6
        self.assertAlmostEqual(period, 83.9, delta=0.5)      # Myr, vertical oscillation

    def test_vertical_tide_keeps_galactic_lz(self):
        from ibscript.physics.galactic import galactic_axes
        interp = run('''system "O" {
  galactic_tide { A 0 km/s/kpc; B 0 km/s/kpc }
  body Sun   { mass 1 Msun }
  body Comet { mass 0 kg; orbit Sun { a 30000 AU; e 0.3; i 50 deg } }
}
simulate 30 Myr using ias15 tolerance 1e-11 sample 1 Myr
''')
        tr = interp.run
        z = galactic_axes()[2]

        def lz(k):
            r = [tr.pos[k][1][i] - tr.pos[k][0][i] for i in range(3)]
            v = [tr.vel[k][1][i] - tr.vel[k][0][i] for i in range(3)]
            h = (r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2],
                 r[0] * v[1] - r[1] * v[0])
            return sum(a * b for a, b in zip(h, z)), math.sqrt(sum(c * c for c in h))
        l0, h0 = lz(0)
        l1, h1 = lz(-1)
        self.assertAlmostEqual(l1 / l0, 1.0, delta=1e-7)
        self.assertGreater(abs(h1 / h0 - 1), 1e-3)        # but the orbit does change

    def test_flyby_gives_the_impulse_approximation_kick(self):
        # a fast, distant star kicks each body by 2 G M / (b v), toward its path
        interp = run('''system "F" {
  flyby { mass 1 Msun; closest 1000 AU; speed 50 km/s; at 10000 yr
          from (0, -1, 0); side (1, 0, 0) }
  body Sun  { mass 1e-12 Msun }
  body Dust { mass 0 kg; at (10 AU, 0 AU, 0 AU); velocity (0 AU/yr, 0 AU/yr, 0 AU/yr) }
}
simulate 20000 yr using ias15 tolerance 1e-12 sample 1000 yr
''')
        tr = interp.run
        v = 50 * 1000 * units.YR_S / units.AU_M
        for k, b in ((0, 1000.0), (1, 990.0)):
            kick = tr.vel[-1][k][0]
            self.assertAlmostEqual(kick / (2 * units.G / (b * v)), 1.0, delta=2e-3)
            self.assertLess(abs(tr.vel[-1][k][1]) / kick, 1e-3)

    def test_field_stars_come_at_the_expected_rate(self):
        import random
        from ibscript.physics.galactic import sample_encounters, PC, STAR_DENSITY
        counts = [len(sample_encounters(0, 1e6, PC, random.Random(s))) for s in range(200)]
        mean = sum(counts) / len(counts)
        self.assertTrue(10 < mean < 20)          # about a dozen a Myr within 1 pc
        a = sample_encounters(0, 1e6, PC, random.Random(7))
        b = sample_encounters(0, 1e6, PC, random.Random(7))
        self.assertEqual(a, b)
        for m, bb, vv, t0 in a:
            self.assertLessEqual(math.sqrt(sum(c * c for c in bb)), PC)
            self.assertAlmostEqual(sum(x * y for x, y in zip(bb, vv)), 0.0, delta=1e-6 * PC)
            self.assertTrue(0.08 <= m <= 3.0 and 0 <= t0 <= 1e6)

    def test_whfast_restarts_a_moving_system_in_place(self):
        # a system drifting through space, continued after a while: WHFast
        # used to put it back where its centre of mass had been at t = 0
        src = '''system "Drift" {
  frame origin
  body Sun { mass 1 Msun; at (0 AU, 0 AU, 0 AU); velocity (3 AU/yr, 0 AU/yr, 0 AU/yr) }
  body P   { mass 1e-3 Msun; orbit Sun { a 1 AU } }
}
'''
        one = run(src + "simulate 2 yr step 0.001 yr using whfast\n").run
        two = run(src + "simulate 1 yr step 0.001 yr using whfast\ncontinue 1 yr\n").run
        for a, b in zip(one.pos[-1], two.pos[-1]):
            for x, y in zip(a, b):
                self.assertAlmostEqual(x, y, delta=1e-6)

    def test_whfast_feels_outside_forces_as_differences(self):
        # a star passing the Sun and a comet pulls on both; what counts is the
        # difference, and WHFast (with instant kicks) must agree with IAS15
        # (which follows the passage as a force)
        src = '''system "F" {
  flyby { mass 1 Msun; closest 5000 AU; speed 20 km/s; at 50 kyr; side (0, 1, 0) }
  body Sun   { mass 1 Msun }
  body Comet { mass 0 kg; orbit Sun { a 3000 AU; e 0.3 } }
}
'''
        ias = run(src + "simulate 100 kyr using ias15 tolerance 1e-11\n")
        wh = run(src + "simulate 100 kyr step 100 yr using whfast\n")
        self.assertIn("instant kick", wh.run.force.describe())
        for f in ("semimajor(Comet)", "eccentricity(Comet)"):
            self.assertAlmostEqual(run_value(wh, f) / run_value(ias, f), 1.0, delta=0.01)
        # the kick really changed the orbit
        self.assertGreater(abs(run_value(ias, "eccentricity(Comet)") - 0.3), 0.01)

    def test_runs_are_reproducible_and_checked(self):
        src = '''system "O" {
  passing_stars { within 0.5 pc; seed 11 }
  body Sun   { mass 1 Msun }
  body Comet { mass 0 kg; orbit Sun { a 20000 AU; e 0.5 } }
}
simulate 1 Myr using ias15 sample 100 kyr
'''
        a, b = run(src), run(src)
        self.assertEqual(a.run.pos[-1], b.run.pos[-1])
        self.assertIn("passing star", a.run.force.describe())
        with self.assertRaises(IBScriptError) as cm:
            run('system "O" { flyby { mass 1 Msun; closest 1 pc } body Sun { mass 1 Msun } }\n')
        self.assertIn("needs mass, closest, speed and at", str(cm.exception))
        with self.assertRaises(IBScriptError) as cm:
            run('system "O" { galactic_tide { wobble 3 } body Sun { mass 1 Msun } }\n')
        self.assertIn("no setting", str(cm.exception))


class TestStrongGravity(unittest.TestCase):
    """Gravitational-wave inspiral and Lense-Thirring frame dragging."""

    def _binary(self, a, e, extra="", m1=10, m2=9):
        return ('system "B" {\n  gravitational_waves\n%s'
                '  body A { mass %s Msun }\n'
                '  body B { mass %s Msun; orbit A { a %r AU; e %r } }\n}\n'
                % (extra, m1, m2, a, e))

    def test_orbit_decays_at_peters_rate(self):
        from ibscript.physics.pn import peters_rates
        from ibscript.units import G
        a, e = 1e-4, 0.5
        period = 2 * math.pi * math.sqrt(a ** 3 / (G * 19.0))
        span = 30 * period
        interp = run(self._binary(a, e) +
                     "let a0 = semimajor(B)\nlet e0 = eccentricity(B)\n"
                     "simulate %r yr using ias15 sample %r yr\n" % (span, span / 10))
        dadt, dedt = peters_rates(10.0, 9.0, a, e)
        da = run_value(interp, "semimajor(B) - a0")
        de = run_value(interp, "eccentricity(B) - e0")
        self.assertAlmostEqual(da / (dadt * span), 1.0, delta=0.02)
        self.assertAlmostEqual(de / (dedt * span), 1.0, delta=0.02)
        self.assertAlmostEqual(run_value(interp, "merger_time(B)"),
                               run_value(interp, "merger_time(B, A)"), places=12)

    def test_periastron_advance_of_equal_masses(self):
        # the Hulse-Taylor pulsar turns 4.2266 deg/yr (Weisberg & Huang 2016);
        # 1PN from the pulsar alone, treating its twin as a test mass, gave 5.6
        from ibscript.physics import kepler
        from ibscript.units import G
        interp = run('system "HT" {\n  relativity\n'
                     '  body Pulsar { mass 1.438 Msun }\n'
                     '  body Companion { mass 1.390 Msun; orbit Pulsar '
                     '{ period 7.751938773864 hr; e 0.6171334 } }\n}\n'
                     'simulate 0.05 yr using ias15 sample 0.05 yr\n')
        tr = interp.run
        mu = G * sum(tr.masses)

        def peri(k):
            p, v = tr.pos[k], tr.vel[k]
            el = kepler.state_to_elements(mu, [p[1][j] - p[0][j] for j in range(3)],
                                          [v[1][j] - v[0][j] for j in range(3)])
            return el["node"] + el["peri"]
        rate = math.degrees(peri(-1) - peri(0)) / (tr.times[-1] - tr.times[0])
        self.assertAlmostEqual(rate, 4.2266, delta=0.01)

    def test_merger_time(self):
        from ibscript.physics.pn import merger_time, peters_rates
        # circular: exactly Peters' (5/256) c^5 a^4 / (G^3 m1 m2 M)
        from ibscript.units import C, G
        self.assertAlmostEqual(merger_time(1.4, 1.3, 0.01) /
                               (5 / 256 * C ** 5 * 1e-8 / (G ** 3 * 1.4 * 1.3 * 2.7)), 1.0,
                               places=12)
        # eccentric: the fit against Peters' equations integrated directly
        for e0 in (0.3, 0.6171, 0.9):
            a, e, t = 1.0, e0, 0.0
            while a > 1e-3:
                dadt, dedt = peters_rates(1.0, 1.0, a, e)
                dt = -0.002 * a / dadt
                a2, e2 = a + 0.5 * dt * dadt, max(0.0, e + 0.5 * dt * dedt)
                dadt, dedt = peters_rates(1.0, 1.0, a2, e2)
                a, e, t = a + dt * dadt, max(0.0, e + dt * dedt), t + dt
            self.assertAlmostEqual(merger_time(1.0, 1.0, 1.0, e0) / t, 1.0, delta=0.05)

    def test_black_holes_merge_on_time(self):
        # two 30 Msun black holes 4500 km apart, as GW150914 was a few minutes out
        from ibscript.physics.pn import merger_time
        from ibscript.units import C, G
        a = 3e-5
        rs = 2 * G * 30.0 / C ** 2
        src = ('system "BH" {\n  gravitational_waves\n'
               '  body A { mass 30 Msun; radius %r AU }\n'
               '  body B { mass 30 Msun; radius %r AU; orbit A { a %r AU } }\n}\n'
               % (rs, rs, a))
        t_gw = merger_time(30.0, 30.0, a)
        interp = run(src + "simulate %r yr using ias15 collisions merge\n" % (1.5 * t_gw))
        self.assertEqual(run_value(interp, "collisions()"), 1.0)
        t_hit = interp.run.collisions[0]["time"]
        self.assertAlmostEqual(t_hit / t_gw, 1.0, delta=0.02)

    def test_node_advances_at_lense_thirring_rate(self):
        from ibscript.units import C, G
        m, chi, e, inc = 1e6, 0.9, 0.3, 30.0
        a = 100 * G * m / C ** 2            # 100 gravitational radii
        period = 2 * math.pi * math.sqrt(a ** 3 / (G * m))
        span = 10 * period
        src = ('system "S" {\n  body BH { mass %r Msun; kerr %r }\n'
               '  body Star { mass 0 kg; orbit BH { a %r AU; e %r; i %r deg; node 40 deg } }\n}\n'
               % (m, chi, a, e, inc))
        interp = run(src + "let n0 = node(Star)\nlet i0 = inclination(Star)\n"
                     "simulate %r yr using ias15\n" % span)
        j = chi * G * m * m / C
        rate = 2 * G * j / (C ** 2 * a ** 3 * (1 - e * e) ** 1.5)
        dn = run_value(interp, "node(Star) - n0")
        self.assertAlmostEqual(dn / (rate * span), 1.0, delta=0.01)
        # the inclination to the spin only wobbles (by about the size of one
        # orbit's precession), it does not drift
        self.assertLess(abs(run_value(interp, "inclination(Star) - i0")), 0.03 * abs(dn))
        # with no spin, the node stays put
        still = run(src.replace("kerr %r" % chi, "kerr 0") +
                    "let n0 = node(Star)\nsimulate %r yr using ias15\n" % span)
        self.assertAlmostEqual(run_value(still, "node(Star) - n0"), 0.0, delta=1e-9)

    def test_momentum_is_kept(self):
        from ibscript.physics.pn import FrameDragging, RadiationReaction
        pos = [[0.0, 0.0, 0.0], [1e-4, 2e-5, -1e-5], [-3e-4, 1e-4, 2e-5]]
        vel = [[1.0, 0.0, 0.5], [-30.0, 400.0, 20.0], [100.0, -200.0, 5.0]]
        masses = [10.0, 3.0, 1e-3]
        for force in (RadiationReaction([(0, 1), (0, 2), (1, 2)]),
                      FrameDragging([(0, (0.1, -0.2, 3.0))])):
            acc = [[0.0] * 3 for _ in masses]
            force.apply(pos, vel, 0.0, masses, acc)
            for k in range(3):
                total = sum(m * a[k] for m, a in zip(masses, acc))
                scale = max(abs(m * a[k]) for m, a in zip(masses, acc))
                self.assertLess(abs(total), 1e-12 * scale)
            self.assertIsNone(force.remap({}))

    def test_solid_spin(self):
        # the Earth: J = 0.3307 M R^2 omega = 5.86e33 kg m^2 / s
        from ibscript.physics.pn import solid_spin
        from ibscript.units import AU_M, MSUN_KG, YR_S
        jz = solid_spin(3.0035e-6, 6371e3 / AU_M, 0.99727 / 365.25, 0.3307, (0, 0, 1))[2]
        self.assertAlmostEqual(jz * MSUN_KG * AU_M ** 2 / YR_S / 5.86e33, 1.0, delta=0.01)
        interp = run('system "E" {\n  frame_dragging\n'
                     '  body Earth { preset earth }\n'
                     '  body Probe { mass 0 kg; orbit Earth { a 12270 km; i 109.8 deg } }\n}\n'
                     'simulate 1 day using ias15\n')
        self.assertIn("Lense-Thirring frame dragging by Earth",
                      interp.run.force.describe())

    def test_errors(self):
        for src, msg in (
                ('system "S" { body A { mass 1 Msun; kerr 1.2 } }\n', "between 0 and 1"),
                ('system "S" { frame_dragging\n body A { mass 1 Msun }\n'
                 ' body B { mass 0 kg; orbit A { a 1 AU } } }\nsimulate 1 yr\n',
                 "needs a spinning body"),
                ('system "S" { gravitational_waves\n body A { mass 1 Msun }\n'
                 ' body B { mass 0 kg; orbit A { a 1 AU } } }\nsimulate 1 yr\n',
                 "two bodies with mass"),
                ('system "S" { body B { mass 1 Msun }\n'
                 ' body A { mass 0 kg; kerr 0.5; orbit B { a 1 AU } } }\nsimulate 1 yr\n',
                 "no mass")):
            with self.assertRaises(IBScriptError) as cm:
                run(src)
            self.assertIn(msg, str(cm.exception))


class TestUncertainties(unittest.TestCase):
    """`x +- sigma`, drawn in `repeat` trials and in a body's clones."""

    def test_nominal_outside_a_trial(self):
        i = run('let a = 2.5 AU +- 0.1 AU\nlet b = 3 ± 0.5\nlet c = 1 + 2 +- 0.5 * 2')
        self.assertAlmostEqual(run_value(i, "a / 1 AU"), 2.5)
        self.assertEqual(run_value(i, "b"), 3.0)
        self.assertEqual(run_value(i, "c"), 3.0)          # +- binds loosest
        # comparisons still work around it
        self.assertEqual(run_value(i, "a > 2 AU +- 1 AU"), 1.0)

    def test_drawn_in_each_trial(self):
        with tempfile.TemporaryDirectory() as d:
            run('seed 3\nrepeat 2000 {\n  collect 10 +- 2 into "x.csv"\n}\n', out_dir=d)
            with open(os.path.join(d, "x.csv")) as fh:
                xs = [float(r[0]) for r in list(csv_reader(fh))[1:]]
        mean = sum(xs) / len(xs)
        sd = math.sqrt(sum((x - mean) ** 2 for x in xs) / (len(xs) - 1))
        self.assertAlmostEqual(mean / 10, 1.0, delta=0.01)
        self.assertAlmostEqual(sd / 2, 1.0, delta=0.05)

    def test_masses_and_eccentricities_stay_positive(self):
        # 2 +- 3: a third of a plain normal draw would be negative
        src = ('seed 1\nrepeat 60 {\n  system "S" {\n    body Star { mass 1 Msun }\n'
               '    body P { mass 2 Mearth +- 3 Mearth; radius 1 Rearth +- 2 Rearth\n'
               '             orbit Star { a 1 AU +- 2 AU; e 0.05 +- 0.2 } }\n  }\n'
               '  collect mass(P) / 1 Mearth, eccentricity(P) into "m.csv"\n}\n'
               'let x = -1 +- 5\n')
        with tempfile.TemporaryDirectory() as d:
            run(src, out_dir=d)
            with open(os.path.join(d, "m.csv")) as fh:
                rows = [[float(x) for x in r] for r in list(csv_reader(fh))[1:]]
        self.assertEqual(len(rows), 60)
        self.assertTrue(all(m >= 0 and e >= 0 for m, e in rows))
        # elsewhere a draw may be negative
        with tempfile.TemporaryDirectory() as d:
            run('seed 1\nrepeat 200 {\n  collect 0.5 +- 1 into "x.csv"\n}\n', out_dir=d)
            with open(os.path.join(d, "x.csv")) as fh:
                xs = [float(r[0]) for r in list(csv_reader(fh))[1:]]
        self.assertTrue(any(x < 0 for x in xs))

    def test_trials_reproducible_across_processes(self):
        body = ' {\n  collect trial, 5 +- 1 into "%s"\n}\n'
        with tempfile.TemporaryDirectory() as d:
            run('seed 9\nrepeat 8 parallel 3' + body % "p.csv" + 'repeat 8' + body % "s.csv",
                out_dir=d)
            with open(os.path.join(d, "p.csv")) as a, open(os.path.join(d, "s.csv")) as b:
                self.assertEqual(a.read(), b.read())

    def test_errors(self):
        for src, msg in (('let x = 1 AU +- 1 s', "different units"),
                         ('let x = 1 +- -1', "zero or more"),
                         ('let x = 1 +- 1 +- 1', "one uncertainty"),
                         ('let x = "a" +- 1', "two numbers")):
            with self.assertRaises(IBScriptError, msg=src) as cm:
                run(src)
            self.assertIn(msg, str(cm.exception))

    def _clones(self, n, extra=""):
        return ('seed 11\nsystem "S" {\n  body Sun { mass 1 Msun }\n'
                '  body Rock { mass 1e-12 Msun; clones %d; orbit Sun { a 1.5 AU +- 0.001 AU; '
                'e 0.2 +- 0.01%s } }\n}\n' % (n, extra))

    def test_clones(self):
        i = run(self._clones(50))
        names = [b.name for b in i.system.bodies]
        self.assertEqual(names[:4], ["Sun", "Rock", "Rock_1", "Rock_2"])
        self.assertEqual(len(names), 52)
        rock = i.system.by_name("Rock")
        self.assertGreater(rock.mass, 0)
        self.assertTrue(all(i.system.by_name("Rock_%d" % k).mass == 0 for k in range(1, 51)))
        self.assertEqual(run_value(i, "len(clones(Rock))"), 50.0)
        # the nominal body sits at the nominal values; the clones spread around them
        a = [run_value(i, 'semimajor("%s")' % n) for n in names[2:]]
        self.assertAlmostEqual(run_value(i, "semimajor(Rock)"), 1.5, places=9)
        mean = sum(a) / len(a)
        sd = math.sqrt(sum((x - mean) ** 2 for x in a) / (len(a) - 1))
        self.assertAlmostEqual(mean, 1.5, delta=0.0006)
        self.assertAlmostEqual(sd / 0.001, 1.0, delta=0.3)
        # the same seed makes the same clones
        j = run(self._clones(50))
        self.assertEqual([b.position for b in i.system.bodies],
                         [b.position for b in j.system.bodies])

    def test_clones_spread_along_the_orbit(self):
        # an error in a puts each clone on a slightly different period, so the
        # cloud stretches along the orbit in proportion to time
        i = run(self._clones(30) + 'simulate 50 yr using ias15 sample 10 yr\n'
                'let far = 0 AU\nfor c in clones(Rock) {\n'
                '  let far = max(far, separation(c, Rock))\n}\n')
        # da = 1e-3 AU -> dn/n = 1e-3; 27 orbits -> about 0.17 rad * a for 1 sigma
        self.assertGreater(run_value(i, "far / 1 AU"), 0.1)

    def test_clone_errors(self):
        for src, msg in (
                ('system "S" { body Sun { mass 1 Msun }\n body R { mass 0 kg; clones 3; '
                 'orbit Sun { a 1 AU } } }', "no uncertain value"),
                ('system "S" { body Sun { mass 1 Msun }\n body R { mass 0 kg; clones 0; '
                 'orbit Sun { a 1 AU +- 0.1 AU } } }', "at least 1"),
                ('system "S" { body Sun { mass 1 Msun }\n body R { mass 0 kg; clones 2; '
                 'orbit Sun { a 1 AU +- 0.1 AU } }\n body R_1 { mass 0 kg; '
                 'orbit Sun { a 2 AU } } }', "taken"),
                ('system "S" { body Sun { mass 1 Msun } }\nlet x = clones(Sun)', "no clones")):
            with self.assertRaises(IBScriptError, msg=src) as cm:
                run(src)
            self.assertIn(msg, str(cm.exception))

    def test_closest_approach_between_samples(self):
        # two massless bodies pass 1000 km apart at 10 km/s; samples a day
        # apart straddle the moment without coming near it
        i = run('system "S" {\n  frame origin\n'
                '  body A { mass 1 kg; at (0 km, 0 km, 0 km); velocity (0 km/s, 0 km/s, 0 km/s) }\n'
                '  body B { mass 0 kg; at (-3.3e6 km, 1000 km, 0 km); '
                'velocity (10 km/s, 0 km/s, 0 km/s) }\n}\n'
                'simulate 8 day using rk4 step 1 hr sample 1 day\n')
        self.assertAlmostEqual(run_value(i, "min_separation(A, B) / 1 km"), 1000.0, delta=1.0)
        self.assertGreater(run_value(i, "separation(A, B) / 1 km"), 3e6)

    def test_archive_cache_without_error_bars_still_works_offline(self):
        from ibscript import archive
        import json as _json
        with tempfile.TemporaryDirectory() as d:
            saved = {k: os.environ.get(k) for k in ("IBSCRIPT_CACHE", "IBSCRIPT_OFFLINE")}
            os.environ["IBSCRIPT_CACHE"] = d
            os.environ["IBSCRIPT_OFFLINE"] = "1"
            try:
                old = [{"pl_name": "Q b", "pl_letter": "b", "pl_orbper": 3.0}]
                with open(os.path.join(archive.cache_dir(), "q_1.json"), "w") as fh:
                    _json.dump(old, fh)
                rows, cached = archive.fetch("Q-1")
                self.assertEqual((rows, cached), (old, True))
                newer = [dict(old[0], pl_orbpererr1=0.1)]
                with open(os.path.join(archive.cache_dir(), "q_1.v2.json"), "w") as fh:
                    _json.dump(newer, fh)
                self.assertEqual(archive.fetch("Q-1")[0], newer)
            finally:
                for k, v in saved.items():
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v

    def test_archive_draws(self):
        from ibscript import archive
        import random
        rows = [{"pl_name": "X b", "pl_letter": "b", "pl_orbper": 10.0, "pl_orbpererr1": 0.1,
                 "pl_orbpererr2": -0.1, "pl_orbeccen": 0.01, "pl_orbeccenerr1": 0.05,
                 "pl_orbeccenerr2": -0.05, "pl_bmasse": 5.0, "pl_bmasseerr1": 1.0,
                 "pl_bmasseerr2": -1.0, "st_mass": 0.5, "st_masserr1": 0.05,
                 "st_masserr2": -0.05, "pl_orbincl": 89.9, "pl_orbinclerr1": 0.5,
                 "pl_orbinclerr2": -0.5},
                {"pl_name": "X c", "pl_letter": "c", "pl_orbper": 20.0, "st_mass": 0.5,
                 "st_masserr1": 0.05, "st_masserr2": -0.05}]
        rng = random.Random(1)
        es, ms = [], []
        for _ in range(500):
            out, count = archive.draw(rows, rng)
            self.assertEqual(out[0]["st_mass"], out[1]["st_mass"])
            self.assertEqual(out[1]["pl_orbper"], 20.0)      # no error bar: kept
            self.assertTrue(0.0 <= out[0]["pl_orbeccen"] <= 0.99)
            self.assertLessEqual(out[0]["pl_orbincl"], 180.0)
            es.append(out[0]["pl_orbeccen"])
            ms.append(out[0]["pl_bmasse"])
            self.assertEqual(count, 5)
        self.assertAlmostEqual(sum(ms) / len(ms), 5.0, delta=0.15)
        # a semi-major axis with a period follows it and the star's mass by
        # Kepler's third law, rather than being drawn on its own
        rows[0].update({"pl_orbsmax": 0.07, "pl_orbsmaxerr1": 0.01, "pl_orbsmaxerr2": -0.01})
        out, _ = archive.draw(rows, rng)
        m = lambda r: r["st_mass"] + r["pl_bmasse"] * 3.00349e-6
        self.assertAlmostEqual(out[0]["pl_orbsmax"] ** 3 / (m(out[0]) * out[0]["pl_orbper"] ** 2),
                               0.07 ** 3 / (m(rows[0]) * 100.0), places=12)
        self.assertEqual(rows[0]["pl_orbper"], 10.0)         # the input is untouched
        star, planets, notes = archive.build("X", rows, random.Random(2))
        self.assertEqual(len(planets), 2)
        _, _, notes = archive.build("X", [{"pl_name": "X b", "pl_letter": "b",
                                           "pl_orbper": 3.0}], random.Random(2))
        self.assertTrue(any("no error bars" in n for n in notes))


class TestSurveys(unittest.TestCase):
    """Noise, cadence, gaps and light travel time in `observe`."""

    SYS = ('system "S" {\n  body Star { mass 1 Msun; radius 1 Rsun }\n'
           '  body P { mass 1 Mjup; radius 1 Rjup; orbit Star { period 4 day } }\n}\n'
           'observer { toward (0, -1, 0) }\n')

    def _csv(self, d, name):
        with open(os.path.join(d, name)) as fh:
            rows = list(csv_reader(fh))
        return rows[0], [[float(x) if x[:1] in "-.0123456789" else x for x in r]
                         for r in rows[1:]]

    def test_rv_noise_and_epochs(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SYS + 'simulate 1 yr using ias15 sample 0.1 day\n'
                'observe rv of Star epochs 300 noise 3 m/s seed 4 into "n.csv"\n'
                'observe rv of Star epochs 300 seed 4 into "c.csv"\n', out_dir=d)
            head, noisy = self._csv(d, "n.csv")
            _, clean = self._csv(d, "c.csv")
        self.assertEqual(head, ["time[yr]", "rv[m/s]", "error[m/s]"])
        self.assertEqual(len(noisy), 300)
        self.assertEqual([r[0] for r in noisy], [r[0] for r in clean])
        self.assertEqual([r[0] for r in noisy], sorted(r[0] for r in noisy))
        res = [a[1] - b[1] for a, b in zip(noisy, clean)]
        sd = math.sqrt(sum(x * x for x in res) / len(res))
        self.assertAlmostEqual(sd / 3.0, 1.0, delta=0.12)
        self.assertTrue(all(r[2] == 3.0 for r in noisy))

    def test_cadence_is_exact_between_snapshots(self):
        # a circular orbit: RV = -K cos(n t) (seen along -y, starting at +x);
        # the run is sampled daily, the observations every 0.37 days
        from ibscript.physics.observe import rv_semi_amplitude, to_m_per_s
        from ibscript.units import G, MSUN_KG
        mj = 1.89813e27 / MSUN_KG
        k = to_m_per_s(rv_semi_amplitude(1.0, mj, (G * (1 + mj) * (4 / 365.25 / (2 * math.pi)) ** 2) ** (1 / 3)))
        with tempfile.TemporaryDirectory() as d:
            run(self.SYS + 'simulate 40 day using ias15 sample 1 day\n'
                'observe rv of Star every 0.37 day into "rv.csv"\n', out_dir=d)
            _, rows = self._csv(d, "rv.csv")
        self.assertEqual(len(rows), int(40 / 0.37) + 1)
        self.assertAlmostEqual(rows[1][0] - rows[0][0], 0.37 / 365.25, places=12)
        n = 2 * math.pi / (4 / 365.25)
        worst = max(abs(v - (-k) * math.sin(n * t + math.pi / 2)) for t, v in rows)
        # a quintic interpolation of a 4-day orbit sampled daily
        self.assertLess(worst, 1e-3 * k)

    def test_transit_survives_a_fine_cadence(self):
        with tempfile.TemporaryDirectory() as d:
            run(self.SYS + 'simulate 5 day using ias15 sample 30 min\n'
                'observe light curve every 2 min into "lc.csv"\n', out_dir=d)
            _, rows = self._csv(d, "lc.csv")
        rp_rs = 69911.0 / 695700.0          # IBScript's Rjup is the mean radius
        self.assertAlmostEqual(1 - min(r[1] for r in rows), rp_rs ** 2, delta=2e-4)

    def test_nights_and_seasons(self):
        with tempfile.TemporaryDirectory() as d:
            # a period of a whole number of days would bring every transit at
            # the same time of day
            run(self.SYS.replace("period 4 day", "period 4.37 day") +
                'simulate 2 yr using ias15 sample 0.25 day\n'
                'observe rv of Star every 1 hr nights season 0.25 yr into "rv.csv"\n'
                'observe transits nights into "tr.csv"\n'
                'observe transits into "all.csv"\n', out_dir=d)
            _, rows = self._csv(d, "rv.csv")
            _, seen = self._csv(d, "tr.csv")
            _, every = self._csv(d, "all.csv")
        self.assertTrue(rows)
        for t, *_ in rows:
            day = (t * 365.25) % 1.0
            self.assertTrue(day < 8 / 24 + 1e-6 or day > 1 - 1e-6, t)
            self.assertLess(t % 1.0, 0.25 + 1e-9)
        # random epochs are all placed inside the windows
        with tempfile.TemporaryDirectory() as d:
            run(self.SYS + 'simulate 2 yr using ias15 sample 0.25 day\n'
                'observe rv of Star epochs 50 nights season 0.25 yr into "e.csv"\n', out_dir=d)
            _, ep = self._csv(d, "e.csv")
        self.assertEqual(len(ep), 50)
        # a third of the transits fall at night (give or take the luck of the period)
        self.assertAlmostEqual(len(seen) / len(every), 1 / 3, delta=0.12)

    def test_light_travel_time(self):
        # equal stars 1 AU apart, seen edge-on: each is up to 0.5 AU nearer or
        # further than the barycentre, 249.5 s of light time
        src = ('system "B" {\n  body A { mass 1 Msun }\n'
               '  body B { mass 1 Msun; orbit A { a 1 AU } }\n}\n'
               'observer { toward (0, -1, 0) }\n'
               'simulate 1 yr using ias15 sample 1 day\n')
        i = run(src + 'observe rv of A with light_time\n')
        t_obs = i.obs["rv"][0]
        t = list(i.run.times)
        shifts = [(a - b) * 365.25 * 86400 for a, b in zip(t_obs, t)]
        self.assertAlmostEqual(max(shifts), 249.5, delta=1.0)
        self.assertAlmostEqual(min(shifts), -249.5, delta=1.0)
        j = run(src + 'observe rv of A\n')
        self.assertEqual(j.obs["rv"][0], t)

    def test_transit_times_do_not_depend_on_sampling(self):
        # a lone planet keeps perfect time; sampled every 37 minutes, the
        # transit mid-times used to be quantised to that, a 10-minute scatter
        src = self.SYS.replace("period 4 day", "period 4.37 day")
        i = run(src + 'simulate 0.5 yr using ias15 sample 37 min\nobserve transit timing\n'
                'observe transits\n')
        self.assertLess(i.obs["ttv"]["P"]["rms_minutes"], 0.01)
        ev = i.obs["transits"][0]
        # an edge-on transit lasts P/pi * asin((Rs + Rp) / a)
        from ibscript.units import G, RSUN
        a = (G * (1 + 1.898e27 / 1.98847e30) * (4.37 / 365.25 / (2 * math.pi)) ** 2) ** (1 / 3)
        rjup = 69911e3 / 1.495978707e11
        dur = 4.37 / math.pi * math.asin((RSUN + rjup) / a)
        self.assertAlmostEqual(ev["duration"] * 365.25 / dur, 1.0, delta=2e-3)
        self.assertLess(ev["impact_parameter"], 1e-3)

    def test_transit_timing_noise(self):
        with tempfile.TemporaryDirectory() as d:
            i = run(self.SYS + 'simulate 1 yr using ias15 sample 10 min\n'
                    'observe transit timing noise 1 min seed 2\n'
                    'observe transits noise 1 min seed 2 into "t.csv"\n', out_dir=d)
            head, rows = self._csv(d, "t.csv")
        self.assertIn("mid_error[min]", head)
        rms = i.obs["ttv"]["P"]["rms_minutes"]
        self.assertAlmostEqual(rms, 1.0, delta=0.3)

    def test_errors(self):
        base = self.SYS + 'simulate 10 day using ias15 sample 1 hr\n'
        for tail, msg in (
                ('observe sky track of P from Star noise 1 mas', "noise"),
                ('observe rv every 1 day epochs 5', "not both"),
                ('observe rv season 2 yr', "at most 1 yr"),
                ('observe rv with nonsense', "unknown `with"),
                ('observe rv noise 1 km', "noise"),
                ('observe rv noise -1 m/s', "zero or more"),
                ('observe transits every 1 day', "found wherever"),
                ('observe periodogram noise 1 m/s', "put the noise"),
                ('observe rv every 0 day', "positive")):
            with self.assertRaises(IBScriptError, msg=tail) as cm:
                run(base + tail + "\n")
            self.assertIn(msg, str(cm.exception), tail)


class TestShortTransits(unittest.TestCase):
    """A transit shorter than the sample spacing falls between snapshots."""

    def test_every_transit_is_found_whatever_the_sampling(self):
        src = ('observer { toward (0, -1, 0) }\n'
               'system "S" {\n  body Star { mass 1 Msun; radius 1 Rsun }\n'
               '  body b { mass 0.1 Mjup; radius 0.8 Rjup; orbit Star { period 10 day } }\n}\n'
               'simulate 200 day using ias15 sample %s\nobserve transits of b\n')
        found = []
        for sample in ("0.3 day", "1 hr"):        # the transit lasts 4.2 hours
            i = run(src % sample)
            found.append([e["mid"] for e in i.obs["transits"]])
        self.assertEqual(len(found[0]), 20)
        self.assertEqual(len(found[0]), len(found[1]))
        for a, b in zip(*found):
            self.assertLess(abs(a - b) * 525960, 0.01)     # minutes


class TestFitting(unittest.TestCase):
    """`fit`: Bayesian parameter estimation with an ensemble sampler."""

    def test_sampler_recovers_a_correlated_gaussian(self):
        import random
        from ibscript.physics import mcmc

        def lp(t):
            x, y = t[0], t[1] / 1000.0
            return -0.5 * (x * x + y * y - 1.6 * x * y) / 0.36
        rng = random.Random(1)
        start = [[rng.gauss(0, 0.1), rng.gauss(0, 100)] for _ in range(20)]
        chain, _, acc = mcmc.stretch_sample(lp, start, 2500, rng)
        xs = [w[0] for s in chain[500:] for w in s]
        ys = [w[1] for s in chain[500:] for w in s]
        sx = math.sqrt(sum(v * v for v in xs) / len(xs))
        sy = math.sqrt(sum(v * v for v in ys) / len(ys))
        rho = sum(a * b for a, b in zip(xs, ys)) / len(xs) / (sx * sy)
        self.assertAlmostEqual(sx, 1.0, delta=0.1)
        self.assertAlmostEqual(sy / 1000, 1.0, delta=0.1)
        self.assertAlmostEqual(rho, 0.8, delta=0.05)
        self.assertTrue(0.2 < acc < 0.9)
        self.assertLess(mcmc.autocorrelation_time(chain[500:], 0), 100)
        self.assertEqual(mcmc.quantiles([1, 2, 3, 4, 5], (0.5,)), [3])

    MODEL = ('  system "M" {\n    body Star { mass 1 Msun }\n'
             '    body P { mass m; orbit Star { period per } }\n  }\n'
             '  simulate 12 day using ias15 sample 0.25 day\n')

    def test_recovers_a_planet_from_noisy_velocities(self):
        truth = ('system "T" {\n  body Star { mass 1 Msun }\n'
                 '  body P { mass 1 Mjup; orbit Star { period 4 day } }\n}\n'
                 'observer { toward (0, -1, 0) }\n'
                 'simulate 12 day using ias15 sample 0.25 day\n'
                 'observe rv of Star epochs 30 noise 5 m/s seed 3 into "rv.csv"\n')
        with tempfile.TemporaryDirectory() as d:
            i = run(truth + 'fit m = 0.2 Mjup to 3 Mjup, per = 4 day +- 0.05 day\n'
                    '    walkers 12 steps 120 burn 40 parallel 4 seed 5 into "post.csv" {\n'
                    + self.MODEL + '  likelihood rv of Star against "rv.csv"\n}\n'
                    'let m_fit = m\n', out_dir=d)
            with open(os.path.join(d, "post.csv")) as fh:
                rows = list(csv_reader(fh))
        self.assertEqual(rows[0], ["step", "walker", "m[Mjup]", "per[day]", "log_posterior"])
        self.assertEqual(len(rows) - 1, 12 * 80)
        mj = run_value(i, "1 Mjup")
        m = [q.value / mj for q in i.posteriors["m"]]
        from ibscript.physics import mcmc
        med = mcmc.quantiles(m, (0.5,))[0]
        sd = math.sqrt(sum((x - med) ** 2 for x in m) / len(m))
        # K = 128 m/s from 30 points of 5 m/s: sigma_K / K = sqrt(2/30) 5/128 = 1.0%
        self.assertLess(abs(med - 1.0), 4 * 0.010)
        self.assertAlmostEqual(sd / 0.010, 1.0, delta=0.6)
        self.assertAlmostEqual(run_value(i, "m_fit / 1 Mjup"), med, places=9)
        self.assertEqual(run_value(i, 'len(posterior("m"))'), 12 * 80)
        # afterwards the model is left at the medians
        self.assertAlmostEqual(run_value(i, "mass(P) / 1 Mjup"), med, places=6)

    def test_transit_times(self):
        src = ('system "T" {\n  body Star { mass 1 Msun; radius 1 Rsun }\n'
               '  body P { mass 1 Mjup; radius 1 Rjup; orbit Star { period 3.7 day } }\n}\n'
               'observer { toward (0, -1, 0) }\n'
               'simulate 40 day using ias15 sample 1 hr\n'
               'observe transits noise 2 min seed 1 into "t.csv"\n'
               'fit per = 3.69 day to 3.71 day walkers 8 steps 60 burn 20 seed 2 {\n'
               '  system "M" {\n    body Star { mass 1 Msun; radius 1 Rsun }\n'
               '    body P { mass 1 Mjup; radius 1 Rjup; orbit Star { period per } }\n  }\n'
               '  simulate 40 day using ias15 sample 1 hr\n'
               '  likelihood transits of P against "t.csv"\n}\n')
        with tempfile.TemporaryDirectory() as d:
            i = run(src, out_dir=d)
        per = [q.value * 365.25 for q in i.posteriors["per"]]
        med = sorted(per)[len(per) // 2]
        # ten transits timed to 2 min: the period to about 2 min / (sqrt(10) * 4.5) ~ 10 s
        self.assertAlmostEqual(med, 3.7, delta=5e-4)

    def test_a_plain_log_likelihood(self):
        # a Gaussian likelihood in x and a uniform prior: the posterior is the Gaussian
        i = run('fit x = -10 to 10 walkers 16 steps 1500 burn 300 seed 1 {\n'
                '  likelihood -0.5 * ((x - 2) / 0.5)^2\n}\n')
        xs = [q.value for q in i.posteriors["x"]]
        mean = sum(xs) / len(xs)
        sd = math.sqrt(sum((v - mean) ** 2 for v in xs) / len(xs))
        self.assertAlmostEqual(mean, 2.0, delta=0.08)
        self.assertAlmostEqual(sd, 0.5, delta=0.06)
        # a log range: the posterior stays inside it
        j = run('fit s = 1 to 100 log walkers 6 steps 50 seed 1 {\n  likelihood 0\n}\n')
        self.assertTrue(all(1 <= q.value <= 100 for q in j.posteriors["s"]))

    def test_errors(self):
        for src, msg in (
                ('likelihood 1', "inside a `fit`"),
                ('fit x = 1 { likelihood 0 }', "a range"),
                ('fit x = 2 to 1 { likelihood 0 }', "empty"),
                ('fit x = 1 AU to 2 s { likelihood 0 }', "mixes units"),
                ('fit x = 0 to 1 log { likelihood 0 }', "above zero"),
                ('fit x = 0 to 1, x = 0 to 2 { likelihood 0 }', "fitted twice"),
                ('fit x = 0 to 1 steps 10 burn 10 { likelihood 0 }', "less than"),
                ('fit x = 0 to 1 walkers 2 { likelihood 0 }', "at least"),
                ('fit x = 0 to 1 { likelihood 1 AU }', "plain number"),
                ('fit x = 0 to 1 { let y = no_such_thing }', "no starting point"),
                ('fit x = 0 to 1 { fit y = 0 to 1 { likelihood 0 } }', "inside another"),
                ('system "S" { body A { mass 1 Msun } body B { mass 0 kg; orbit A { a 1 AU } } }\n'
                 'simulate 1 yr\nfit x = 0 to 1 { likelihood rv against "nofile.csv" }',
                 "cannot read"),
                ('let y = posterior("q")', "no fitted parameter"),
                ('fit x = 0 to 1 start 2 { likelihood 0 }', "outside its prior"),
                ('fit x = 0 AU to 1 AU start 0.5 s { likelihood 0 }', "same units"),
                ('fit x = 1 to 2 log start -1 { likelihood 0 }', "above zero"),
                ('fit x = 0 to 1\n  walkers 8\n  frobnicate 3 { likelihood 0 }', "")):
            with self.assertRaises(IBScriptError, msg=src) as cm:
                run(src)
            self.assertIn(msg, str(cm.exception), src)

    def test_start_finds_a_needle(self):
        # a posterior a millionth the width of the prior: draws from the prior
        # would never land on it, but walkers started near a guess do
        i = run('fit x = -1000 to 1000 start 2.9 walkers 8 steps 400 burn 150 seed 3 {\n'
                '  likelihood -0.5 * ((x - 3) / 0.001)^2\n}\n')
        xs = [q.value for q in i.posteriors["x"]]
        mean = sum(xs) / len(xs)
        sd = math.sqrt(sum((v - mean) ** 2 for v in xs) / len(xs))
        self.assertAlmostEqual(mean, 3.0, delta=0.0003)
        self.assertAlmostEqual(sd / 0.001, 1.0, delta=0.25)

    def test_options_may_continue_on_the_next_line(self):
        i = run('fit x = 0 to 1\n    walkers 8 steps 20 burn 5 seed 1\n{\n  likelihood 0\n}\n')
        self.assertEqual(len(i.posteriors["x"]), 8 * 15)

    def test_thin_keeps_every_nth_step(self):
        with tempfile.TemporaryDirectory() as d:
            i = run('fit x = 0 to 1 walkers 8 steps 20 burn 5 thin 5 seed 1 into "c.csv" '
                    '{ likelihood 0 }\n', out_dir=d)
            with open(os.path.join(d, "c.csv")) as fh:
                rows = list(csv_reader(fh))
        self.assertEqual(len(i.posteriors["x"]), 8 * 3)
        self.assertEqual(sorted({r[0] for r in rows[1:]}, key=int), ["6", "11", "16"])


def run_value(interp, expr):
    from ibscript.parser import Parser
    return interp.eval(Parser(expr).expression()).value


def csv_reader(fh):
    import csv
    return csv.reader(fh)


class TestHierarchicalOrbits(unittest.TestCase):
    """`orbit A + B { }`, reports measured from the declared parent, ring edges."""

    BINARY = """
    system "K" {
      body A { mass 0.69 Msun; radius 0.65 Rsun }
      body B { mass 0.2 Msun; radius 0.23 Rsun
               orbit A { a 0.224 AU; e 0.16 } }
      body P { mass 0.3 Mjup; radius 0.75 Rjup
               orbit A + B { a 1.4 AU; i 20 deg; node 40 deg } }
      body Moon { mass 1e-9 Msun; orbit P { a 0.003 AU } }
    }
    simulate %s step 0.05 day using yoshida sample 0.5 day
    """

    def test_a_circumbinary_planet_starts_on_its_orbit_about_the_pair(self):
        i = run(self.BINARY % "0.01 yr")
        traj = i.run
        m = traj.masses
        a, b, p = (traj.body_index(n) for n in ("A", "B", "P"))
        cm = [(m[a] * traj.pos[0][a][j] + m[b] * traj.pos[0][b][j]) / (m[a] + m[b])
              for j in range(3)]
        r = math.sqrt(sum((traj.pos[0][p][j] - cm[j]) ** 2 for j in range(3)))
        self.assertAlmostEqual(r, 1.4, places=9)
        cv = [(m[a] * traj.vel[0][a][j] + m[b] * traj.vel[0][b][j]) / (m[a] + m[b])
              for j in range(3)]
        v = math.sqrt(sum((traj.vel[0][p][j] - cv[j]) ** 2 for j in range(3)))
        self.assertAlmostEqual(v, math.sqrt(units.G * (m[a] + m[b] + m[p]) / 1.4), places=9)

    def test_reports_measure_from_the_declared_parent(self):
        i = run(self.BINARY % "40 yr" + "report elements\nreport inclinations\n")
        text = "\n".join(i.lines)
        self.assertRegex(text, r"P\s+A \+ B\s+1\.(39|40)")      # about the pair, bound
        self.assertRegex(text, r"Moon\s+P\s+0\.00(29|30)")      # about its planet
        # the tilted orbit's node regresses at the analytic circumbinary rate
        node, _ = i.element_series(i.run, "P", "node", unwrap=True)
        incl, _ = i.element_series(i.run, "P", "i")
        rate = (node[-1] - node[0]) / (math.pi / 180) / 40
        mt, mb, ab = 0.89, 0.69 * 0.2 / 0.89 ** 2, 0.224
        n = 2 * math.pi / math.sqrt(1.4 ** 3 / mt)
        expect = -0.75 * n * mb * (ab / 1.4) ** 2 * math.cos(20 * (math.pi / 180)) \
            * (1 + 1.5 * 0.16 ** 2) / (math.pi / 180)
        self.assertAlmostEqual(rate / expect, 1.0, delta=0.03)
        self.assertAlmostEqual(incl[-1] / (math.pi / 180), 20.0, delta=0.5)

    def test_circular_velocity_about_a_pair_and_errors(self):
        i = run("""
        system "K" {
          body A { mass 1 Msun }
          body B { mass 1 Msun; orbit A { a 0.1 AU } }
          body P { mass 1e-9 Msun; at (1 AU, 0, 0); velocity circular around A and B }
        }
        simulate 0.01 yr
        report elements of P
        """)
        self.assertRegex("\n".join(i.lines), r"P\s+A \+ B")
        for bad, msg in [("orbit A + Nope { a 1 AU }", "not defined"),
                         ("orbit A + A { a 1 AU }", "appear once"),
                         ("orbit A + P { a 1 AU }", "not defined")]:
            with self.assertRaises(IBScriptError) as ctx:
                run('system "K" {\n body A { mass 1 Msun }\n body P { mass 1e-9 Msun; %s }\n}\n'
                    % bad)
            self.assertIn(msg, str(ctx.exception))

    def test_a_transit_cut_off_by_the_run_has_no_duration(self):
        from ibscript.physics import observe as obsmod
        src = ('system "T" {\n body S { mass 1 Msun; radius 1 Rsun }\n'
               ' body P { mass 1 Mjup; radius 1 Rjup; orbit S { period 3 day; i 90 deg } }\n}\n'
               'simulate %s step 0.01 day sample 0.02 day\n')
        full = run(src % "4 day")
        evs = obsmod.find_transits(full.run, "P", "S", (0, 0, 1))
        self.assertTrue(evs and not any(e.get("partial") for e in evs[1:-1]))
        mid = evs[0]["mid"] if not evs[0].get("partial") else evs[1]["mid"]
        cut = run(src % ("%.9f yr" % mid) + 'observe transits into "%s"\n'
                  % os.path.join(tempfile.mkdtemp(), "t.csv").replace("\\", "/"))
        last = cut.obs["transits"][-1]
        self.assertTrue(last.get("partial"))
        self.assertTrue(math.isnan(last["duration"]))
        self.assertIn("cut off", "\n".join(cut.lines))

    def test_ring_edges(self):
        src = ('system "R" {\n body S { mass 1 Msun }\n body G { mass 1 Mjup; radius 1 Rjup; '
               'rings %s; orbit S { a 5 AU } }\n}\n')
        i = run(src % "(1.3, 2.4)")
        self.assertEqual(i.system.by_name("G").rings, (1.3, 2.4))
        for bad in ("(2.4, 1.3)", "(0, 2)"):
            with self.assertRaises(IBScriptError):
                run(src % bad)


if __name__ == "__main__":
    unittest.main(verbosity=2)
