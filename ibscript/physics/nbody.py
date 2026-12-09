"""Running a simulation: build the force model, drive an integrator, keep the
trajectory, and handle collisions.
"""
from __future__ import annotations

import json
import math
import os
import time as _time

from ..errors import IBScriptError, PhysicsError
from ..units import C as C_LIGHT, G, LSUN, RSUN
from . import integrators as _int
from .forces import (ForceModel, NUMPY_MIN_BODIES, newtonian_potential)
from .spacecraft import flattened, G0, Drag, Thrust
from .harmonics import Harmonics

try:                                        # pragma: no cover
    import numpy as _np
except Exception:                           # pragma: no cover
    _np = None

INTEGRATOR_NAMES = tuple(sorted(k for k, v in _int.SCHEMES.items() if v))


# --- conserved quantities -------------------------------------------------
def kinetic_energy(vel, masses):
    return sum(0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
               for m, v in zip(masses, vel))


def potential_energy(pos, masses, soft2=0.0):
    return newtonian_potential(pos, masses, soft2)


def total_energy(pos, vel, masses, soft2=0.0, oblate=()):
    from .forces import j2_potential
    e = kinetic_energy(vel, masses) + newtonian_potential(pos, masses, soft2)
    if oblate:
        e += j2_potential(pos, masses, oblate)
    return e


def angular_momentum(pos, vel, masses):
    lx = ly = lz = 0.0
    for m, r, v in zip(masses, pos, vel):
        lx += m * (r[1] * v[2] - r[2] * v[1])
        ly += m * (r[2] * v[0] - r[0] * v[2])
        lz += m * (r[0] * v[1] - r[1] * v[0])
    return (lx, ly, lz)


def linear_momentum(vel, masses):
    px = py = pz = 0.0
    for m, v in zip(masses, vel):
        px += m * v[0]
        py += m * v[1]
        pz += m * v[2]
    return (px, py, pz)


# --- trajectory -----------------------------------------------------------
class Trajectory:
    """Sampled output of one `simulate` statement."""

    def __init__(self, system, integrator, dt, duration, softening):
        self.system = system
        self.names = [b.name for b in system.bodies]
        self.index = {n.lower(): i for i, n in enumerate(self.names)}
        self.masses = [b.mass for b in system.bodies]
        self.radii = [b.radius for b in system.bodies]
        self.colors = [b.color for b in system.bodies]
        self.integrator = integrator
        self.dt = dt
        self.duration = duration
        self.softening = softening
        self.times = []
        self.pos = []
        self.vel = []
        self.energy = []
        self.steps = 0
        self.wall_seconds = 0.0
        self.oblate = []
        self.force = None
        self.tolerance = None
        self.rejected = 0
        self.evaluations = 0
        self.collisions = []
        self.encounter_steps = 0
        self.encounters = 0
        self.closest_hill = float("inf")
        self.checkpoints = 0
        self.resumed_from = None
        self.merger_energy_change = 0.0
        self.megno = None
        self.lyapunov = None
        self.notes = []
        self.stopped_at = None       # set when an `until` condition ended the run
        self.requested_duration = duration
        self.energy_breaks = []      # snapshots where a burn changed the energy
        # Every snapshot holds every body, so an index means the same body all
        # the way through. `active` lists the bodies still being integrated,
        # in the integrator's order; a body absorbed in a merger is in `gone`
        # and from then on sits at the position of the body that took it in.
        self.active = list(range(len(self.names)))
        self.gone = {}               # index -> {"time", "snapshot", "into"}
        # (first snapshot, masses) each time a merger changed them; a body
        # that no longer exists has mass 0 there
        self.mass_history = [(0, tuple(self.masses))]
        # bodies made during the run (collision fragments): index -> {"time",
        # "snapshot", "from"}. Before it existed a fragment sits on its parent.
        self.born = {}
        # collision bookkeeping: when each body's (or pair's) present motion
        # began, pairs still passing through each other, bounces per pair
        self.since = {}
        self.passing = {}
        self.bounces = {}
        self.now = 0.0
        # stars that evolve during the run: (index, birth mass, age at t = 0)
        self.evolving = [(k, b.initial_mass, b.age) for k, b in enumerate(system.bodies)
                         if getattr(b, "age", None) is not None
                         and getattr(b, "initial_mass", None)]
        self._evolve_mark = {}

    def add_body(self, name, mass, radius, color, parent, t):
        """A new body, born from `parent` at time t; every earlier snapshot
        gets a copy of the parent's row so that indices stay aligned."""
        k = len(self.names)
        self.names.append(name)
        self.index[name.lower()] = k
        self.masses.append(mass)
        self.radii.append(radius)
        self.colors.append(color)
        self.pos[:] = [row + (row[parent],) for row in self.pos]
        self.vel[:] = [row + (row[parent],) for row in self.vel]
        self.born[k] = {"time": t, "snapshot": len(self.times), "from": parent}
        return k

    def born_at(self, k):
        """The first snapshot in which body k exists."""
        b = self.born.get(k)
        return b["snapshot"] if b else 0

    def __len__(self):
        return len(self.times)

    def expand(self, rows):
        """Integrator rows (active bodies only) -> one row per body."""
        if len(rows) == len(self.names) and not self.gone:
            return tuple(tuple(float(c) for c in r) for r in rows)
        full = [None] * len(self.names)
        for slot, k in enumerate(self.active):
            full[k] = tuple(float(c) for c in rows[slot])
        for k in range(len(full)):
            j = k
            while full[j] is None:
                j = self.gone[j]["into"]
            full[k] = full[j]
        return tuple(full)

    def alive_until(self, k):
        """The first snapshot in which body k no longer exists (or the end)."""
        g = self.gone.get(k)
        return g["snapshot"] if g else len(self.times)

    def masses_at(self, i):
        """Every body's mass as it was at snapshot i."""
        if i < 0:
            i += len(self.times)
        current = self.mass_history[0][1]
        for start, masses in self.mass_history:
            if start > i:
                break
            current = masses
        if len(current) < len(self.names):     # bodies not born yet
            current = tuple(current) + (0.0,) * (len(self.names) - len(current))
        return current

    def active_rows(self, rows):
        return [rows[k] for k in self.active]

    @property
    def sample_dt(self):
        if len(self.times) > 1:
            return self.times[1] - self.times[0]
        return self.dt

    @property
    def adaptive(self):
        return self.tolerance is not None

    def body_index(self, name):
        try:
            return self.index[name.lower()]
        except KeyError:
            raise PhysicsError("no body named %r in this simulation (have: %s)"
                               % (name, ", ".join(self.names))) from None

    def positions_of(self, name):
        k = self.body_index(name)
        return [p[k] for p in self.pos]

    def velocities_of(self, name):
        k = self.body_index(name)
        return [v[k] for v in self.vel]

    def energy_drift(self):
        """Worst relative energy error, measured between collisions.

        Merging conserves mass and momentum exactly but not energy: the
        relative kinetic energy is lost inelastically, while collapsing two
        bodies onto their centre of mass shifts the potential, because gravity
        is not linear in position.  Those steps are excluded here and reported
        separately as `merger_energy_change`.
        """
        if not self.energy:
            return 0.0
        breaks = sorted({0} | {c["snapshot"] for c in self.collisions
                               if c.get("snapshot") is not None}
                        | set(self.energy_breaks) | {len(self.energy)})
        worst = 0.0
        for a, b in zip(breaks, breaks[1:]):
            seg = self.energy[a:b]
            if len(seg) < 2:
                continue
            e0 = seg[0]
            scale = abs(e0) if e0 else 1.0
            worst = max(worst, max(abs(e - e0) for e in seg) / scale)
        return worst

    def sample_indices(self, every):
        if every is None or every <= 0 or len(self.times) < 2:
            return list(range(len(self.times)))
        out = []
        nxt = self.times[0]
        for i, t in enumerate(self.times):
            if t >= nxt - 1e-12:
                out.append(i)
                nxt += every
        if out and out[-1] != len(self.times) - 1:
            out.append(len(self.times) - 1)
        return out


class LiveState:
    """The system as it stands mid-run, shaped like a one-snapshot Trajectory so
    a stop condition can measure it with the same code as a finished run."""

    def __init__(self, traj, stepper, force):
        self._traj = traj
        self._stepper = stepper
        self._force = force
        self._state = None
        self.times = [stepper.t]

    def _get(self):
        if self._state is None:          # only pay for it if the condition asks
            p, v = self._stepper.state()
            self._raw = (p, v)
            self._state = ([self._traj.expand(p)], [self._traj.expand(v)])
        return self._state

    @property
    def pos(self):
        return self._get()[0]

    @property
    def vel(self):
        return self._get()[1]

    def __getattr__(self, name):
        return getattr(self._traj, name)

    def current_energy(self):
        self._get()
        return self._force.energy(*self._raw)

    def set_body(self, k, position=None, velocity=None):
        """Change one body's position or velocity mid-run (a burn from an `on`
        block) and restart the integrator from there. k counts every body."""
        k = self._traj.active.index(k)
        p, v = self._stepper.state()
        p = [list(row) for row in p]
        v = [list(row) for row in v]
        if position is not None:
            p[k] = list(position)
        if velocity is not None:
            v[k] = list(velocity)
        restart_stepper(self._stepper, self._force, p, v, self._stepper.t)
        self._traj.energy_breaks.append(len(self._traj.energy))
        self._state = None


def restart_stepper(stepper, force, pos, vel, t):
    """Start an integrator again from a new state, keeping its running totals."""
    keep = {k: getattr(stepper, k) for k in ("rejected", "closest_hill", "encounter_steps",
                                             "encounters") if hasattr(stepper, k)}
    stepper.__init__(force, dt=stepper.dt, tolerance=stepper.tolerance)
    for k, val in keep.items():
        setattr(stepper, k, val)
    stepper.begin(pos, vel, t)


# --- the driver -----------------------------------------------------------
from . import fast as _fast


def _private_copy(system):
    import copy
    mine = copy.copy(system)
    mine.bodies = [copy.copy(b) for b in system.bodies]
    return mine


def _check_distinct(bodies):
    """Two bodies at the same point make gravity infinite; say so clearly."""
    seen = {}
    for b in bodies:
        key = tuple(round(c, 15) for c in b.position)
        if key in seen:
            raise PhysicsError(
                "%s and %s start at the same position %s"
                % (seen[key], b.name, tuple(round(c, 6) for c in b.position)),
                hint="give each body an `at` or an `orbit` block - a body that "
                     "gets neither stays at the origin. Softening also avoids "
                     "the singularity if you meant them to overlap.")
        seen[key] = b.name


def _gas_disc(spec, bodies, masses):
    from .disc import GasDisc
    names = [b.name.lower() for b in bodies]
    if spec.get("star"):
        if spec["star"].lower() not in names:
            raise PhysicsError("the gas disc is around %r, which is not in the system"
                               % spec["star"])
        s = names.index(spec["star"].lower())
    else:
        s = max(range(len(bodies)), key=lambda i: masses[i])
    drag = {}
    if spec.get("drag", True):
        for i, b in enumerate(bodies):
            if i != s and b.radius and masses[i] > 0:
                drag[i] = (b.radius, masses[i] / (4.0 / 3.0 * math.pi * b.radius ** 3))
    return GasDisc(s, spec["sigma0"], spec["r0"], spec["p"], spec["h0"], spec["f"],
                   spec["alpha"], spec["tau"], spec["r_in"], spec["r_out"], spec["pole"],
                   spec["migration"], spec["damping"], drag, bodies[s].name)


def _nongrav(bodies, masses):
    """Comet outgassing and Yarkovsky drift, about the luminous body (or the
    heaviest, if none shines)."""
    from .nongrav import NonGrav, a2_from_drift
    lum = [(getattr(b, "luminosity", None) or 0.0) for b in bodies]
    if max(lum) > 0:
        s = max(range(len(bodies)), key=lambda i: lum[i])
    else:
        s = max(range(len(bodies)), key=lambda i: masses[i])
    entries = {}
    for i, b in enumerate(bodies):
        ng, yk = getattr(b, "nongrav", None), getattr(b, "yarkovsky", None)
        if not (ng or yk):
            continue
        if i == s:
            raise PhysicsError("%s carries a non-gravitational force, but it is the "
                               "body that drives it" % b.name)
        if ng and yk:
            raise PhysicsError("%s has both comet parameters (A1-A3) and a "
                               "`yarkovsky` drift" % b.name,
                               hint="for an active comet give A2 alone; `yarkovsky` "
                                    "is the r^-2 law of asteroids")
        if ng:
            entries[i] = (ng[0], ng[1], ng[2], "comet")
            continue
        kind, value = yk
        if kind == "A2":
            entries[i] = (0.0, value, 0.0, "r2")
            continue
        rel = [b.position[k] - bodies[s].position[k] for k in range(3)]
        vrel = [b.velocity[k] - bodies[s].velocity[k] for k in range(3)]
        mu = G * (masses[s] + masses[i])
        r = math.sqrt(sum(c * c for c in rel))
        v2 = sum(c * c for c in vrel)
        inv_a = 2.0 / r - v2 / mu if r > 0 else 0.0
        if not inv_a > 0:
            raise PhysicsError("%s's `yarkovsky` drift is a rate of change of the "
                               "semi-major axis, but it is not on a bound orbit "
                               "around %s" % (b.name, bodies[s].name),
                               hint="give the drift as an A2 acceleration instead")
        a = 1.0 / inv_a
        hx = rel[1] * vrel[2] - rel[2] * vrel[1]
        hy = rel[2] * vrel[0] - rel[0] * vrel[2]
        hz = rel[0] * vrel[1] - rel[1] * vrel[0]
        e2 = max(0.0, 1.0 - (hx * hx + hy * hy + hz * hz) / (mu * a))
        entries[i] = (0.0, a2_from_drift(value, mu, a, math.sqrt(e2)), 0.0, "r2")
    return NonGrav(s, entries, bodies[s].name)


def build_force(system, softening=0.0, relativity=False, potentials=(),
                use_tree=False, theta=0.5, thrusters=(), t0=0.0):
    """The force model for `system`. `thrusters` are dicts with body, force
    (Msun AU/yr^2), direction, ref (body index), isp (s, or None) and dry
    (Msun), for engines that fire throughout the run starting at t0."""
    bodies = system.bodies
    masses = [b.mass for b in bodies]
    frozen = [bool(getattr(b, "fixed", False)) for b in bodies]
    oblate = []
    for i, b in enumerate(bodies):
        if getattr(b, "j2", None) and b.radius:
            pole = getattr(b, "pole", None) or (0.0, 0.0, 1.0)
            norm = math.sqrt(sum(c * c for c in pole)) or 1.0
            oblate.append((i, b.j2, b.radius, tuple(c / norm for c in pole)))

    gr_sources = []
    if relativity:
        if isinstance(relativity, (list, tuple)):
            gr_sources = list(relativity)
        else:
            gr_sources = [max(range(len(masses)), key=lambda i: masses[i])]

    betas, light = {}, []
    for i, b in enumerate(bodies):
        beta = getattr(b, "beta", 0.0)
        if beta:
            betas[i] = beta
    sails = [i for i, b in enumerate(bodies)
             if getattr(b, "reflectivity", 0.0) and getattr(b, "area", 0.0)]
    if betas or sails:
        lum = [(getattr(b, "luminosity", None) or 0.0) for b in bodies]
        if max(lum) > 0:
            light = [max(range(len(lum)), key=lambda i: lum[i])]
        else:
            light = [max(range(len(masses)), key=lambda i: masses[i])]
    for i in sails:
        # radiation pressure on a flat area: a = Cr L A / (4 pi c r^2 m), which
        # is beta G M / r^2 with this beta
        s = light[0]
        if s == i:
            continue
        L = (bodies[s].luminosity if bodies[s].luminosity else masses[s] ** 4) * LSUN
        if not masses[i] > 0:
            raise PhysicsError("%s has a `reflectivity` but no mass: radiation "
                               "pressure needs the mass it pushes" % bodies[i].name)
        betas[i] = (betas.get(i, 0.0) + bodies[i].reflectivity * bodies[i].area * L
                    / (4.0 * math.pi * C_LIGHT * G * masses[s] * masses[i]))
    occulters, source_radii = [], {}
    if betas:
        occulters = [(i, b.radius) for i, b in enumerate(bodies)
                     if b.radius and i not in light and masses[i] > 0]
        source_radii = {s: (bodies[s].radius or 0.0) for s in light}

    extras = []
    craft = [(i, (getattr(b, "drag_coefficient", 0.0) or 2.2) * b.area)
             for i, b in enumerate(bodies) if getattr(b, "area", 0.0)]
    airs = []
    for i, b in enumerate(bodies):
        model = getattr(b, "air", None)
        if model is None or not b.radius:
            continue
        pole = getattr(b, "pole", None) or (0.0, 0.0, 1.0)
        norm = math.sqrt(sum(c * c for c in pole)) or 1.0
        period = getattr(b, "rotation", 0.0)
        rate = (2.0 * math.pi / period) if period else 0.0
        model = flattened(model, getattr(b, "flattening", 0.0))
        airs.append((i, model, b.radius, tuple(rate * c / norm for c in pole)))
    if craft and airs:
        extras.append(Drag(craft, airs))
    disc = getattr(system, "gas_disc", None)
    if disc:
        extras.append(_gas_disc(disc, bodies, masses))
    tide = getattr(system, "galactic_tide", None)
    passing = getattr(system, "passing_stars", None)
    flybys = getattr(system, "flybys", None) or []
    if tide or passing or flybys:
        from .galactic import GalacticTide, PassingStars

        def reference(name, what):
            if name is None:
                return max(range(len(bodies)), key=lambda i: masses[i])
            names = [b.name.lower() for b in bodies]
            if name.lower() not in names:
                raise PhysicsError("%s is around %r, which is not in the system"
                                   % (what, name))
            return names.index(name.lower())
        if tide:
            s = reference(tide["star"], "the galactic tide")
            extras.append(GalacticTide(s, tide["rho0"], tide["A"], tide["B"],
                                       label=bodies[s].name))
        groups = {}
        if passing:
            s = reference(passing["star"], "passing_stars")
            groups.setdefault(s, [passing["reach"], []])[1].extend(
                getattr(system, "encounters", None) or [])
        for fb in flybys:
            s = reference(fb["star"], "a flyby")
            m, b, v, t0 = fb["flyby"]
            bb = math.sqrt(sum(c * c for c in b))
            # felt from well before to well after: until its pull has fallen
            # to a ten-thousandth of what it is at closest approach
            reach = 100.0 * bb
            g = groups.setdefault(s, [0.0, []])
            g[0] = max(g[0], reach)
            g[1].append(fb["flyby"])
        for s, (reach, stars) in groups.items():
            extras.append(PassingStars(s, stars, reach, bodies[s].position,
                                       bodies[s].name))
    if getattr(system, "gravitational_waves", False):
        from .pn import RadiationReaction
        heavy = [i for i, m in enumerate(masses) if m > 0.0]
        pairs = [(i, j) for a, i in enumerate(heavy) for j in heavy[a + 1:]]
        if not pairs:
            raise PhysicsError("`gravitational_waves` needs two bodies with mass")
        extras.append(RadiationReaction(
            pairs, "%s and %s" % (bodies[pairs[0][0]].name, bodies[pairs[0][1]].name)))
    spinners, spin_names = [], []
    want_lt = getattr(system, "frame_dragging", False)
    for i, b in enumerate(bodies):
        from .pn import kerr_spin, solid_spin
        pole = getattr(b, "pole", None) or (0.0, 0.0, 1.0)
        norm = math.sqrt(sum(c * c for c in pole)) or 1.0
        pole = tuple(c / norm for c in pole)
        if getattr(b, "kerr", None):
            if not masses[i] > 0.0:
                raise PhysicsError("%s has a `kerr` spin but no mass" % b.name)
            spinners.append((i, kerr_spin(masses[i], b.kerr, pole)))
        elif want_lt and getattr(b, "rotation", 0.0) and b.radius and masses[i] > 0.0:
            spinners.append((i, solid_spin(masses[i], b.radius, b.rotation,
                                           getattr(b, "inertia_factor", 0.33), pole)))
        else:
            continue
        spin_names.append(b.name)
    if want_lt and not spinners:
        raise PhysicsError("`frame_dragging` needs a spinning body",
                           hint="give a black hole a `kerr` spin (0 to 1), or a body "
                                "a rotation period and a radius")
    if spinners:
        from .pn import FrameDragging
        extras.append(FrameDragging(spinners, spin_names))
    if any(getattr(b, "nongrav", None) or getattr(b, "yarkovsky", None) for b in bodies):
        extras.append(_nongrav(bodies, masses))
    for i, b in enumerate(bodies):
        zonal = getattr(b, "zonal", None) or {}
        c22, s22 = getattr(b, "c22", 0.0), getattr(b, "s22", 0.0)
        if not (zonal or c22 or s22):
            continue
        if not b.radius or not masses[i] > 0:
            raise PhysicsError("%s has gravity harmonics but no %s" % (
                b.name, "radius" if not b.radius else "mass"),
                hint="harmonics are referred to the body's radius")
        pole = getattr(b, "pole", None) or (0.0, 0.0, 1.0)
        norm = math.sqrt(sum(c * c for c in pole)) or 1.0
        period = getattr(b, "rotation", 0.0)
        extras.append(Harmonics(i, b.radius, tuple(c / norm for c in pole), zonal,
                                c22, s22, getattr(b, "xaxis", None),
                                (2.0 * math.pi / period) if period else 0.0,
                                getattr(b, "phase0", 0.0) or 0.0, label=b.name))
    for th in thrusters or ():
        k = th["body"]
        isp = th.get("isp")
        extras.append(Thrust(k, th["force"], th["direction"], th["ref"], t0,
                             masses[k], ve=(isp * G0 if isp else None),
                             dry=th.get("dry") or 0.0, label=bodies[k].name))

    tidal, spins = [], []
    for i, b in enumerate(bodies):
        k2 = getattr(b, "k2", 0.0)
        if not k2 or not b.radius:
            continue
        lag = getattr(b, "tidal_lag", 0.0)
        quality = getattr(b, "tidal_q", 0.0)
        if not lag and not quality:
            continue
        alpha = getattr(b, "inertia_factor", 0.33)
        tidal.append((i, k2, b.radius, lag, quality, alpha))
        pole = getattr(b, "pole", None) or (0.0, 0.0, 1.0)
        norm = math.sqrt(sum(c * c for c in pole)) or 1.0
        period = getattr(b, "rotation", 0.0)
        rate = (2.0 * math.pi / period) if period else 0.0
        spins.append([rate * c / norm for c in pole])

    tree = None
    if use_tree:
        from .tree import BarnesHut
        tree = BarnesHut(theta=theta)

    return ForceModel(masses, softening=softening, oblate=oblate,
                      gr_sources=gr_sources, potentials=list(potentials),
                      betas=betas, light_sources=light, frozen=frozen, tree=tree,
                      tidal=tidal, spins=spins, extras=extras, occulters=occulters,
                      source_radii=source_radii)


def save_checkpoint(path, system, force, t, integrator, dt):
    """Write enough state to resume exactly where a run left off."""
    tmp = path + ".part"
    data = {
        "format": "ibscript-checkpoint-1",
        "time": t, "integrator": integrator, "dt": dt,
        "system": system.name,
        "bodies": [{"name": b.name, "mass": b.mass, "radius": b.radius,
                    "position": list(b.position), "velocity": list(b.velocity)}
                   for b in system.bodies],
        "spins": [list(s) for s in getattr(force, "spins", [])],
    }
    d = os.path.dirname(os.path.abspath(path))
    if d and not os.path.isdir(d):
        os.makedirs(d, exist_ok=True)
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(data, fh)
    os.replace(tmp, path)            # atomic, so a kill mid-write cannot corrupt it
    return path


def load_checkpoint(path, system):
    """Restore a saved state onto `system`; returns the time it was saved at."""
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    if data.get("format") != "ibscript-checkpoint-1":
        raise PhysicsError("%r is not an IBScript checkpoint" % path)
    saved = data["bodies"]
    if len(saved) != len(system.bodies):
        raise PhysicsError(
            "the checkpoint has %d bodies but this system has %d"
            % (len(saved), len(system.bodies)),
            hint="a checkpoint only resumes the system it was written from")
    for body, row in zip(system.bodies, saved):
        if body.name != row["name"]:
            raise PhysicsError("the checkpoint expects %r where this system has %r"
                               % (row["name"], body.name))
        body.mass = row["mass"]
        body.radius = row["radius"]
        body.position = tuple(row["position"])
        body.velocity = tuple(row["velocity"])
    return data["time"], data.get("spins") or []


def simulate(system, duration, dt=None, integrator="leapfrog", sample_dt=None,
             softening=0.0, max_snapshots=4000, tolerance=None,
             relativity=False, potentials=(), collisions=False,
             collision_factor=1.0, use_tree=False, theta=0.5, megno=False,
             progress=None, checkpoint=None, checkpoint_every=None, resume=False,
             stop=None, check_every=None, start_time=0.0, initial_spins=None,
             thrusters=None):
    """Integrate `system` forward and return a :class:`Trajectory`.

    `stop`, if given, is called with a :class:`LiveState` after every step; when
    it returns true the run ends there, that moment is stored as a final
    snapshot, and `traj.stopped_at` records the time. `check_every` spaces the
    checks out in time, for conditions too costly to test every step.

    `start_time` starts the clock somewhere other than zero, for continuing an
    earlier run; `duration` is then the time to stop at, not the length.
    """
    system = _private_copy(system)    # mergers and checkpoints change it
    bodies = system.bodies
    n = len(bodies)
    if n == 0:
        raise PhysicsError("cannot simulate a system with no bodies")
    if duration - start_time <= 0:
        raise PhysicsError("simulation duration must be positive")
    span = duration - start_time
    spec = getattr(system, "passing_stars", None)
    if spec:
        # field stars for this stretch of time: the same ones every time the
        # same run is made, and different ones for each `continue`
        import random as _random
        from .galactic import sample_encounters
        rng = _random.Random(spec["seed"] * 1000003 + int(round(start_time * 1e6)))
        system.encounters = sample_encounters(start_time, duration, spec["reach"], rng,
                                              spec["density"], spec["sigma"])

    key = integrator.lower()
    factory = _int.SCHEMES.get(key)
    if factory is None:
        raise PhysicsError("unknown integrator %r" % integrator)
    adaptive = key in _int.ADAPTIVE

    if adaptive:
        tolerance = tolerance or (1e-9 if key == "ias15" else 1e-11)
        if dt is None:
            dt = span / 1000.0
    else:
        if dt is None:
            raise PhysicsError("this integrator needs a `step`")
        if dt <= 0:
            raise PhysicsError("time step must be positive")
        if dt > span * (1 + 1e-9):
            raise PhysicsError("time step (%g yr) is longer than the run (%g yr)"
                               % (dt, span))

    for b in bodies:
        values = [b.mass] + list(b.position) + list(b.velocity)
        if not all(math.isfinite(x) for x in values):
            raise PhysicsError("%s has a mass, position or velocity that is infinite "
                               "or undefined" % b.name)
        if b.mass < 0:
            raise PhysicsError("%s has a negative mass" % b.name)
        if getattr(b, "j2", None) and b.mass <= 0:
            raise PhysicsError("%s has a `j2` but no mass; oblateness needs a massive "
                               "body" % b.name)
        if (b.radius or 0.0) < 0 or not math.isfinite(b.radius or 0.0):
            raise PhysicsError("%s has a negative or undefined radius" % b.name)
    if not sum(b.mass for b in bodies) > 0:
        raise PhysicsError("every body is massless, so there is no gravity to follow",
                           hint="give at least one body a mass")
    if not softening:
        _check_distinct(bodies)
    start_t = start_time
    saved_spins = list(initial_spins or [])
    resumed = False
    if resume and checkpoint and os.path.exists(checkpoint):
        resumed = True
        start_t, saved_spins = load_checkpoint(checkpoint, system)
        if start_t >= duration - 1e-12 * max(duration, 1.0):
            raise PhysicsError(
                "the checkpoint is already at t = %g yr, past this run's %g yr"
                % (start_t, duration),
                hint="ask for a longer duration, or delete the checkpoint to "
                     "start over")

    for th in thrusters or ():
        if not bodies[th["body"]].mass > 0:
            raise PhysicsError("%s has no mass, so a thrust would give it infinite "
                               "acceleration" % bodies[th["body"]].name,
                               hint="give the spacecraft a mass, e.g. `mass 500 kg`")
    force = build_force(system, softening, relativity, potentials, use_tree, theta,
                        thrusters=thrusters, t0=start_time)
    if saved_spins and len(saved_spins) == len(force.spins):
        force.spins = [list(v) for v in saved_spins]
    stepper = factory(force, dt=dt, tolerance=tolerance)

    traj = Trajectory(system, key, dt, duration, softening)
    traj.oblate = force.oblate
    traj.force = force
    traj.tolerance = tolerance if adaptive else None
    if getattr(stepper, "warning", None):
        traj.notes.append(stepper.warning)
    if force.velocity_dependent and stepper.symplectic:
        traj.notes.append("velocity-dependent forces make %s only approximately "
                          "symplectic" % key)

    traj.resumed_from = start_t if resumed else None
    pos = [list(b.position) for b in bodies]
    vel = [list(b.velocity) for b in bodies]
    stepper.begin(pos, vel, start_t)

    if sample_dt and sample_dt > 0:
        sample = sample_dt
    elif adaptive:
        sample = span / min(max_snapshots, 2000)
    else:
        nsteps = max(1, int(round(span / dt)))
        sample = dt * max(1, nsteps // max_snapshots)

    def snapshot():
        p, v = stepper.state()
        energy = force.energy(p, v)
        if not math.isfinite(energy):
            raise PhysicsError(
                "the integration broke down at t = %g yr: positions or velocities "
                "became infinite or undefined" % stepper.t,
                hint="usually a close encounter the step cannot resolve; use a "
                     "smaller `step`, `softening`, or `using bs tolerance 1e-12`")
        if thrusters:
            _burn_fuel(traj, force, stepper.t)
        traj.times.append(stepper.t)
        traj.pos.append(traj.expand(p))
        traj.vel.append(traj.expand(v))
        traj.energy.append(energy)

    try:
        return _integrate(traj, stepper, force, system, duration, dt, adaptive,
                          start_t, sample, collisions, collision_factor, progress,
                          checkpoint, checkpoint_every, key, stop, check_every,
                          snapshot)
    except (OverflowError, ZeroDivisionError, ValueError) as exc:
        raise PhysicsError(
            "the integration broke down at t = %g yr (%s)" % (stepper.t, exc),
            hint="usually two bodies got too close for the step; use a smaller "
                 "`step`, `softening`, or `using bs tolerance 1e-12`") from None


def _evolve_stars(traj, stepper, force, t):
    """Set each evolving star's mass and radius to its track at time t.

    The mass is lost isotropically from the star, so its own velocity is
    unchanged and the planets simply feel a weaker pull: when that is slow
    compared with an orbit, the orbit widens as 1/M (adiabatic); when fast, it
    turns eccentric or unbinds. An integrator that keeps the central mass
    (WHFast, hybrid) is restarted whenever the mass has changed by 1e-7, any
    other after a change of 1e-3.
    """
    from .stellar import evolve_at
    changed = restart = False
    if getattr(stepper, "_mass_at_start", None) is None:
        stepper._mass_at_start = {full: traj.masses[full] for full, _, _ in traj.evolving}
    keeps_mass = hasattr(stepper, "mu") or hasattr(stepper, "wh")
    for full, m0, age0 in traj.evolving:
        if full in traj.gone:
            continue
        slot = traj.active.index(full)
        mass, rad, lum = evolve_at(m0, age0 + t)
        rad *= RSUN
        body = traj.system.bodies[slot]
        body.radius = traj.radii[full] = rad
        body.luminosity = lum * LSUN
        if mass == force.masses[slot]:
            continue
        force.masses[slot] = mass
        if getattr(force, "_use_np", False):
            force._m[slot] = mass
        traj.masses[full] = body.mass = mass
        last = traj._evolve_mark.get(full)
        if last is None or abs(mass - last) > 1e-4 * last:
            traj._evolve_mark[full] = mass
            changed = True
        # WHFast keeps the central mass, so it must start again on any change;
        # the others read the masses afresh, but a sudden jump (a supernova)
        # would mislead IAS15's predictor, so they start again on large ones
        ref = stepper._mass_at_start.get(full, mass)
        if abs(mass - ref) > (1e-7 if keeps_mass else 1e-3) * ref:
            restart = True
    if changed:
        traj.mass_history.append((len(traj.times), tuple(
            0.0 if k in traj.gone else traj.masses[k] for k in range(len(traj.names)))))
    if restart:
        p, v = stepper.state()
        restart_stepper(stepper, force, [list(r) for r in p], [list(r) for r in v], t)
        stepper._mass_at_start = {full: traj.masses[full] for full, _, _ in traj.evolving}


def _burn_fuel(traj, force, t):
    """Book the mass an engine has burned by time t: in the masses that
    `mass()` and the momentum reports read, and in the system that a
    `continue` starts from. Gravity keeps the starting mass for the rest of
    the run; a spacecraft's own pull on anything is negligible."""
    changed = False
    for th in force.extras:
        if not isinstance(th, Thrust):
            continue
        full = traj.index[th.label.lower()]
        m = th.mass(t)
        if traj.masses[full] != m:
            traj.masses[full] = m
            slot = traj.active.index(full)
            traj.system.bodies[slot].mass = m
            changed = True
        if t >= th.t_out and not getattr(th, "noted", False):
            th.noted = True
            traj.notes.append("%s ran out of fuel at t = %.6g yr; the engine stopped"
                              % (th.label, th.t_out))
    if changed:
        traj.mass_history.append((len(traj.times), tuple(
            0.0 if k in traj.gone else traj.masses[k] for k in range(len(traj.names)))))


def _integrate(traj, stepper, force, system, duration, dt, adaptive, start_t, sample,
               collisions, collision_factor, progress, checkpoint, checkpoint_every,
               key, stop, check_every, snapshot):
    t0 = _time.perf_counter()
    snapshot()
    eps = 1e-12 * max(duration, 1.0)
    next_sample = start_t + sample
    dt_next = getattr(stepper, "_planned", None) or dt
    steps = 0
    next_checkpoint = (start_t + checkpoint_every) if (checkpoint and checkpoint_every) \
        else None

    next_check = start_t

    def should_stop():
        nonlocal next_check
        if check_every:
            if stepper.t < next_check - eps:
                return False
            next_check += check_every
        if not stop(LiveState(traj, stepper, force)):
            return False
        traj.stopped_at = stepper.t
        if traj.times[-1] < stepper.t:
            snapshot()
        return True

    def maybe_checkpoint():
        nonlocal next_checkpoint
        if next_checkpoint is None or stepper.t < next_checkpoint - eps:
            return
        p_, v_ = stepper.state()
        for b, q, w in zip(system.bodies, p_, v_):
            b.position, b.velocity = tuple(q), tuple(w)
        save_checkpoint(checkpoint, system, force, stepper.t, key, dt)
        traj.checkpoints += 1
        next_checkpoint += checkpoint_every

    compiled = (adaptive and stop is None and not collisions and force.pure
                and not traj.evolving
                and hasattr(stepper, "run_until") and _fast.available())
    traj.compiled = compiled
    if compiled:
        while stepper.t < duration - eps:
            target = min(duration, next_sample)
            before = stepper.accepted
            stepper.run_until(target)
            steps += stepper.accepted - before
            if stepper.t >= next_sample - eps:
                snapshot()
                next_sample += sample
            maybe_checkpoint()
            if progress:
                progress(stepper.t / duration)
        if traj.times[-1] < stepper.t - eps:
            snapshot()
    elif adaptive:
        # forces that switch at known times (an engine running dry): a step
        # must end there, since no adaptive step can straddle a jump
        breaks = sorted(b for b in (getattr(e, "t_out", None) for e in force.extras)
                        if b is not None and start_t < b < duration)
        while stepper.t < duration - eps:
            limit = min(duration, next_sample)
            while breaks and breaks[0] <= stepper.t + eps:
                breaks.pop(0)
            if breaks:
                limit = min(limit, breaks[0])
            dt_try = min(dt_next, limit - stepper.t)
            if dt_try <= 0:
                break
            if traj.evolving:
                _evolve_stars(traj, stepper, force, stepper.t)
            used, dt_next = stepper.step(dt_try)
            steps += 1
            if force.tidal:
                p_, v_ = stepper.state()
                force.advance_spin(p_, v_, used)
            if collisions:
                _resolve(traj, stepper, force, collision_factor, used, collisions)
            if stepper.t >= next_sample - eps:
                snapshot()
                next_sample += sample
            if stop is not None and should_stop():
                break
            maybe_checkpoint()
            if progress and steps % 512 == 0:
                progress(stepper.t / duration)
        # a run that is not a whole number of samples long still ends with
        # its final state
        if traj.times[-1] < stepper.t - eps:
            snapshot()
    else:
        nsteps = max(1, int(round((duration - start_t) / dt)))
        dt = (duration - start_t) / nsteps
        traj.dt = dt
        every = max(1, int(round(sample / dt)))
        # Between two snapshots nothing looks at the system, so a run of pure
        # point-mass gravity can hand that whole stretch to the compiled core.
        compiled = (stop is None and not collisions and force.pure
                    and not traj.evolving
                    and hasattr(stepper, "run_fast") and _fast.available())
        traj.compiled = compiled
        step = 0
        while compiled and step < nsteps:
            k = min(every - step % every, nsteps - step)
            try:
                stepper.run_fast(dt, k)
            except FloatingPointError:
                closest = getattr(stepper, "closest_hill", float("inf"))
                if closest < 3.0:
                    hint = ("two bodies came within %.2f mutual Hill radii, where the "
                            "Wisdom-Holman split into Kepler orbits fails: use "
                            "`using hybrid`, or `using ias15`" % closest)
                else:
                    hint = ("usually a close encounter the step cannot resolve; use a "
                            "smaller `step`, `softening`, or `using ias15`")
                raise PhysicsError(
                    "the integration broke down near t = %g yr: positions or "
                    "velocities became infinite or undefined" % stepper.t, hint=hint)
            step += k
            steps += k
            if step % every == 0 or step == nsteps:
                snapshot()
            maybe_checkpoint()
            if progress:
                progress(step / nsteps)
        from .galactic import PassingStars
        passing = [e for e in force.extras if isinstance(e, PassingStars)]
        for e in passing:
            e.make_impulsive(dt)
        for step in range(step + 1, nsteps + 1):
            if traj.evolving:
                _evolve_stars(traj, stepper, force, stepper.t)
            t_before = stepper.t
            stepper.step(dt)
            steps += 1
            for e in passing:
                p_, v_ = stepper.state()
                dv = e.kicks(t_before, stepper.t, p_)
                if dv:
                    v_ = [[v_[j][i] + dv[j][i] for i in range(3)] for j in range(len(v_))]
                    restart_stepper(stepper, force, [list(r) for r in p_], v_, stepper.t)
            if force.tidal:
                p_, v_ = stepper.state()
                force.advance_spin(p_, v_, dt)
            if collisions:
                _resolve(traj, stepper, force, collision_factor, dt, collisions)
            if step % every == 0 or step == nsteps:
                snapshot()
            if stop is not None and should_stop():
                break
            maybe_checkpoint()
            if progress and step % 4096 == 0:
                progress(step / nsteps)

    traj.steps = steps
    if traj.stopped_at is not None:
        traj.duration = traj.stopped_at
    closest = getattr(stepper, "closest_hill", float("inf"))
    if closest < 3.0:
        traj.notes.append(
            "two bodies came within %.2f mutual Hill radii, where the "
            "Wisdom-Holman assumption of clean Kepler orbits breaks down - "
            "the result above is not trustworthy. Use `using hybrid`."
            % closest)
    traj.closest_hill = closest
    traj.encounter_steps = getattr(stepper, "encounter_steps", 0)
    traj.encounters = getattr(stepper, "encounters", 0)
    traj.rejected = stepper.rejected
    traj.evaluations = force.evaluations
    traj.wall_seconds = _time.perf_counter() - t0
    if checkpoint:
        p_, v_ = stepper.state()
        for b, q, w in zip(system.bodies, p_, v_):
            b.position, b.velocity = tuple(q), tuple(w)
        save_checkpoint(checkpoint, system, force, stepper.t, key, dt)
        traj.checkpoints += 1
    return traj


def _find_contact(traj, pos, vel, factor, dt):
    """The first pair of integrator slots whose bodies touch at some moment
    of the step just taken, or None.

    The test sweeps the step rather than sampling its endpoints, so a fast
    encounter cannot pass clean through the other body between checks. It
    looks back no further than the moment a body's present motion began (its
    birth as a fragment, or its last bounce), and it leaves alone a pair
    still passing through each other after a hit-and-run.
    """
    radii = [traj.radii[k] for k in traj.active]
    since = traj.since
    t = traj.now
    n = len(pos)
    for i in range(n):
        ri = radii[i]
        if not ri:
            continue
        fi = traj.active[i]
        for j in range(i + 1, n):
            rj = radii[j]
            if not rj:
                continue
            fj = traj.active[j]
            reach = factor * (ri + rj)
            dx0 = pos[i][0] - pos[j][0]
            dx1 = pos[i][1] - pos[j][1]
            dx2 = pos[i][2] - pos[j][2]
            d2 = dx0 * dx0 + dx1 * dx1 + dx2 * dx2
            dv0 = vel[i][0] - vel[j][0]
            dv1 = vel[i][1] - vel[j][1]
            dv2 = vel[i][2] - vel[j][2]
            rv = dx0 * dv0 + dx1 * dv1 + dx2 * dv2
            pair = (fi, fj) if fi < fj else (fj, fi)
            if pair in traj.passing:
                if d2 > reach * reach and rv >= 0.0:
                    del traj.passing[pair]       # clear of each other again
                    since[pair] = t
                continue
            if d2 <= reach * reach:
                return i, j
            if dt > 0.0:
                v2 = dv0 * dv0 + dv1 * dv1 + dv2 * dv2
                if v2 > 0.0:
                    # closest approach of two points moving in straight lines,
                    # looking both one step back and one step forward
                    lo = max(-dt, max(since.get(fi, -1e300), since.get(fj, -1e300),
                                      since.get(pair, -1e300)) - t)
                    tau = -rv / v2
                    if lo < tau < dt:
                        m2 = ((dx0 + dv0 * tau) ** 2 + (dx1 + dv1 * tau) ** 2
                              + (dx2 + dv2 * tau) ** 2)
                        if m2 <= reach * reach:
                            return i, j
    return None


def _resolve(traj, stepper, force, factor, dt=0.0, spec=None):
    """Settle any bodies that have touched: merge them, bounce them apart, or
    work out from impact scaling laws what is left of them (see collide.py)."""
    pos, vel = stepper.state()
    traj.now = stepper.t
    hit = _find_contact(traj, pos, vel, factor, dt)
    if hit is None:
        return
    i, j = hit
    fi, fj = traj.active[i], traj.active[j]
    if traj.masses[fj] > traj.masses[fi]:
        i, j, fi, fj = j, i, fj, fi
    mode = (spec or {}).get("mode", "merge") if isinstance(spec, dict) else "merge"
    pos = [list(p) for p in pos]
    vel = [list(v) for v in vel]
    # bring the pair back to the moment they touched, so that the outcome
    # sees the impact geometry rather than wherever the step left them
    _to_contact(traj, pos, vel, i, j, factor)
    if mode == "bounce":
        _bounce(traj, stepper, force, pos, vel, i, j, factor, spec)
        return
    if mode == "fragment":
        from .collide import outcome
        dr = [pos[j][k] - pos[i][k] for k in range(3)]
        dv = [vel[j][k] - vel[i][k] for k in range(3)]
        res = outcome(traj.masses[fi], traj.masses[fj], traj.radii[fi],
                      traj.radii[fj], dr, dv)
        if res["type"] not in ("merge", "graze_merge"):
            _fragment(traj, stepper, force, pos, vel, i, j, res, spec)
            return
        _merge(traj, stepper, force, pos, vel, i, j, kind=res["type"])
        return
    _merge(traj, stepper, force, pos, vel, i, j)


def _to_contact(traj, pos, vel, i, j, factor):
    """Move bodies i and j along their relative straight-line path to where
    they first touch, keeping their centre of mass where it is."""
    fi, fj = traj.active[i], traj.active[j]
    reach = factor * (traj.radii[fi] + traj.radii[fj])
    dx = [pos[j][k] - pos[i][k] for k in range(3)]
    dv = [vel[j][k] - vel[i][k] for k in range(3)]
    v2 = sum(c * c for c in dv)
    if v2 == 0.0:
        return
    b = sum(dx[k] * dv[k] for k in range(3))
    c = sum(c * c for c in dx) - reach * reach
    disc = b * b - v2 * c
    if disc < 0.0:
        # they never quite meet on straight lines (the sweep caught a
        # graze): put them at the closest point
        s = -b / v2
    else:
        s = (-b - math.sqrt(disc)) / v2
    mi, mj = traj.masses[fi], traj.masses[fj]
    m = mi + mj
    if m <= 0.0:
        return
    for k in range(3):
        pos[i][k] -= mj / m * dv[k] * s
        pos[j][k] += mi / m * dv[k] * s
        # (the relative shift is dv * s: j moves by +mi/m of it, i by -mj/m)


def _record(traj, stepper, kind, kept, other, mass, speed, extra=None):
    entry = {"time": stepper.t, "kept": traj.names[kept], "absorbed": traj.names[other],
             "mass": mass, "speed": speed, "snapshot": len(traj.energy),
             "energy_change": 0.0, "type": kind}
    if extra:
        entry.update(extra)
    traj.collisions.append(entry)
    return entry


def _note_masses(traj):
    traj.mass_history.append((len(traj.energy), tuple(
        0.0 if k in traj.gone else traj.masses[k] for k in range(len(traj.names)))))


def subset_force(force, keep):
    """The force model restricted to the bodies `keep` (indices, in order),
    renumbered 0, 1, ... in that order. Returns None if a force cannot be
    carried over (an extra whose source was left out)."""
    index = {k: j for j, k in enumerate(keep)}
    kept = set(keep)
    extras = []
    for e in force.extras:
        r = e.remap(index)
        if r is None:
            return None
        extras.append(r)
    tidal, spins = [], []
    for entry, spin in zip(force.tidal, force.spins):
        if entry[0] in kept:
            tidal.append((index[entry[0]],) + tuple(entry[1:]))
            spins.append(list(spin))
    return ForceModel([force.masses[k] for k in keep], softening=force.softening,
                      oblate=[(index[e[0]],) + tuple(e[1:]) for e in force.oblate
                              if e[0] in kept],
                      gr_sources=[index[s] for s in force.gr_sources if s in kept],
                      potentials=force.potentials,
                      betas={index[k]: v for k, v in force.betas.items() if k in kept},
                      light_sources=[index[s] for s in force.light_sources if s in kept],
                      frozen=[force.frozen[k] for k in keep],
                      tree=force.tree, tidal=tidal, spins=spins, extras=extras,
                      occulters=[(index[o], r) for o, r in force.occulters if o in kept],
                      source_radii={index[s]: r for s, r in force.source_radii.items()
                                    if s in kept})


def _rebuild(traj, stepper, force, newp, newv, removed=None, added=0):
    """Rebuild the forces and restart the integrator after bodies were
    removed (slot `removed`) or `added` at the end."""
    n_old = len(newp) - added + (1 if removed is not None else 0)

    def shift(k):
        return k if removed is None or k < removed else k - 1

    keep = [k for k in range(n_old) if k != removed]
    index = {k: shift(k) for k in keep}
    for k, b in enumerate(traj.system.bodies):
        b.position = tuple(newp[k])
        b.velocity = tuple(newv[k])
    tidal, spins = [], []
    for entry, spin in zip(force.tidal, force.spins):
        if entry[0] != removed:
            tidal.append((shift(entry[0]),) + tuple(entry[1:]))
            spins.append(spin)
    force.__init__([traj.masses[k] for k in traj.active], softening=force.softening,
                   oblate=[(shift(e[0]),) + tuple(e[1:]) for e in force.oblate
                           if e[0] != removed],
                   gr_sources=[shift(s) for s in force.gr_sources if s != removed],
                   potentials=force.potentials,
                   betas={shift(k): v for k, v in force.betas.items() if k != removed},
                   light_sources=[shift(s) for s in force.light_sources if s != removed],
                   frozen=[f for k, f in enumerate(force.frozen) if k != removed]
                   + [False] * added,
                   tree=force.tree, tidal=tidal, spins=spins,
                   extras=[e.remap(index) for e in force.extras],
                   occulters=[(shift(o), r) for o, r in force.occulters if o != removed],
                   source_radii={shift(s): r for s, r in force.source_radii.items()
                                 if s != removed})
    traj.oblate = force.oblate
    restart_stepper(stepper, force, newp, newv, stepper.t)


def _merge(traj, stepper, force, pos, vel, i, j, kind="merge"):
    """Body j joins body i, conserving mass and momentum."""
    fi, fj = traj.active[i], traj.active[j]
    mi, mj = traj.masses[fi], traj.masses[fj]
    m = mi + mj
    newpos = [(mi * pos[i][k] + mj * pos[j][k]) / m for k in range(3)]
    newvel = [(mi * vel[i][k] + mj * vel[j][k]) / m for k in range(3)]
    before = force.energy(pos, vel)
    entry = _record(traj, stepper, kind, fi, fj, m,
                    math.sqrt(sum((vel[i][k] - vel[j][k]) ** 2 for k in range(3))))
    body_i = traj.system.bodies[i]
    ri, rj = traj.radii[fi], traj.radii[fj]
    body_i.mass = m
    if ri and rj:
        body_i.radius = (ri ** 3 + rj ** 3) ** (1.0 / 3.0)
    del traj.system.bodies[j]
    traj.masses[fi] = m
    traj.radii[fi] = body_i.radius
    traj.gone[fj] = {"time": stepper.t, "snapshot": len(traj.energy), "into": fi}
    _note_masses(traj)
    del traj.active[j]
    pos[i], vel[i] = newpos, newvel
    newp = [p for k, p in enumerate(pos) if k != j]
    newv = [v for k, v in enumerate(vel) if k != j]
    traj.since[fi] = stepper.t
    _rebuild(traj, stepper, force, newp, newv, removed=j)
    lost = before - force.energy(newp, newv)
    entry["energy_change"] = -lost
    traj.merger_energy_change += -lost


def _bounce(traj, stepper, force, pos, vel, i, j, factor, spec):
    """Hard spheres: the approaching part of the relative velocity along the
    line of centres is reversed and scaled by the coefficient of restitution."""
    fi, fj = traj.active[i], traj.active[j]
    eps = float(spec.get("restitution", 1.0))
    mi, mj = traj.masses[fi], traj.masses[fj]
    m = mi + mj
    dx = [pos[j][k] - pos[i][k] for k in range(3)]
    d = math.sqrt(sum(c * c for c in dx))
    dv = [vel[j][k] - vel[i][k] for k in range(3)]
    if d == 0.0 or m <= 0.0:
        _merge(traj, stepper, force, pos, vel, i, j)
        return
    nrm = [c / d for c in dx]
    vn = sum(dv[k] * nrm[k] for k in range(3))
    pair = (fi, fj) if fi < fj else (fj, fi)
    count = traj.bounces.get(pair, 0) + 1
    traj.bounces[pair] = count
    reach = factor * (traj.radii[fi] + traj.radii[fj])
    v_esc = math.sqrt(2.0 * G * m / reach) if reach > 0 else 0.0
    # Two bodies settling onto each other bounce ever lower and faster. A
    # bounce lifts them apart by (eps v_n / v_esc)^2 of their contact distance;
    # once that is under 1% (or after a hundred bounces) they are resting on
    # one another and become one body.
    if count > 100 or (vn < 0.0 and eps * -vn < 0.1 * v_esc):
        _merge(traj, stepper, force, pos, vel, i, j, kind="merge")
        return
    before = force.energy(pos, vel)
    if vn < 0.0:
        jn = (1.0 + eps) * vn             # change in the relative normal speed
        for k in range(3):
            vel[i][k] += mj / m * jn * nrm[k]
            vel[j][k] -= mi / m * jn * nrm[k]
    # set them just apart, so the touch is not seen again
    gap = reach * (1.0 + 1e-9) - d
    if gap > 0.0:
        for k in range(3):
            pos[i][k] -= mj / m * gap * nrm[k]
            pos[j][k] += mi / m * gap * nrm[k]
    entry = _record(traj, stepper, "bounce", fi, fj, mi,
                    math.sqrt(sum(c * c for c in dv)))
    traj.since[fi] = traj.since[fj] = stepper.t
    _rebuild(traj, stepper, force, pos, vel)
    change = force.energy(pos, vel) - before
    entry["energy_change"] = change
    traj.merger_energy_change += change


def _fragment(traj, stepper, force, pos, vel, i, j, res, spec):
    """A destructive impact: target i and projectile j become the largest
    remnant, perhaps a second remnant, and debris in equal fragments."""
    fi, fj = traj.active[i], traj.active[j]
    mi, mj = traj.masses[fi], traj.masses[fj]
    ri, rj = traj.radii[fi], traj.radii[fj]
    m = mi + mj
    m_lr, m_slr = res["m_lr"], res["m_slr"]
    min_frag = spec.get("min_fragment") or 0.0
    if min_frag <= 0.0:
        min_frag = mj / 10.0
    debris = max(0.0, m - m_lr - m_slr)
    n = min(30, int(debris / min_frag)) if debris > 0.0 else 0
    if n == 0:                     # nothing worth following: it stays on the remnant
        m_lr += debris
        debris = 0.0
    before = force.energy(pos, vel)
    cm = [(mi * pos[i][k] + mj * pos[j][k]) / m for k in range(3)]
    cv = [(mi * vel[i][k] + mj * vel[j][k]) / m for k in range(3)]
    rho_i = mi / (4.0 / 3.0 * math.pi * ri ** 3)
    rho_j = mj / (4.0 / 3.0 * math.pi * rj ** 3)

    def radius(mass, rho):
        return (3.0 * mass / (4.0 * math.pi * rho)) ** (1.0 / 3.0)

    from .collide import plane, ring
    dr = [pos[j][k] - pos[i][k] for k in range(3)]
    dv = [vel[j][k] - vel[i][k] for k in range(3)]
    nrm, e = plane(dr, dv)
    # debris leaves a little faster than it could fall back, from four
    # contact distances out, round the plane of the impact
    v_frag = 1.05 * res["v_esc"]
    pieces = ring(n, 4.0 * (ri + rj), v_frag, nrm, e) if n else []
    m_frag = debris / n if n else 0.0

    hit_and_run = res["type"] == "hit_and_run"
    # the remnants: in a hit-and-run both bodies carry on as they were;
    # otherwise one body is left at the centre of mass
    remnants = []
    if hit_and_run:
        remnants.append([i, m_lr, list(pos[i]), list(vel[i])])
        if m_slr > 0.0:
            remnants.append([j, m_slr, list(pos[j]), list(vel[j])])
    else:
        remnants.append([i, m_lr, list(cm), list(cv)])
    frags = [[m_frag, [cm[k] + p[k] for k in range(3)], [cv[k] + w[k] for k in range(3)]]
             for p, w in pieces]
    # the remnants absorb whatever keeps the centre of mass and the momentum
    # where they were
    m_rem = sum(r[1] for r in remnants)
    for k in range(3):
        p_now = sum(r[1] * r[2][k] for r in remnants) + sum(f[0] * f[1][k] for f in frags)
        v_now = sum(r[1] * r[3][k] for r in remnants) + sum(f[0] * f[2][k] for f in frags)
        for r in remnants:
            r[2][k] += (m * cm[k] - p_now) / m_rem
            r[3][k] += (m * cv[k] - v_now) / m_rem

    entry = _record(traj, stepper, res["type"], fi, fj, m_lr, res["speed"],
                    {"remnant": m_lr, "second": m_slr, "fragments": n,
                     "fragment_mass": m_frag, "impact_parameter": res["b"],
                     "escape_speed": res["v_esc"]})
    t = stepper.t
    # the target and the projectile in their new state
    body_i = traj.system.bodies[i]
    body_i.mass = traj.masses[fi] = m_lr
    body_i.radius = traj.radii[fi] = radius(m_lr, rho_i)
    pos[i], vel[i] = remnants[0][2], remnants[0][3]
    traj.since[fi] = t
    removed = None
    if hit_and_run and m_slr > 0.0:
        body_j = traj.system.bodies[j]
        body_j.mass = traj.masses[fj] = m_slr
        body_j.radius = traj.radii[fj] = radius(m_slr, rho_j)
        pos[j], vel[j] = remnants[1][2], remnants[1][3]
        traj.since[fj] = t
        pair = (fi, fj) if fi < fj else (fj, fi)
        if sum((pos[i][k] - pos[j][k]) ** 2 for k in range(3)) <= (ri + rj) ** 2 * 1.0001:
            traj.passing[pair] = t         # they carry on through each other
    else:
        traj.gone[fj] = {"time": t, "snapshot": len(traj.energy), "into": fi}
        del traj.system.bodies[j]
        del traj.active[j]
        del pos[j], vel[j]
        removed = j
    # the fragments, named after the target and numbered
    parent = traj.system.bodies[i if removed is None or i < removed else i - 1]
    rho_f = (mi * rho_i + mj * rho_j) / m
    for mass, p, w in frags:
        full = traj.add_body(_fragment_name(traj, traj.names[fi]), mass,
                             radius(mass, rho_f), traj.colors[fi], fi, t)
        body = type(parent)(traj.names[full])
        body.mass, body.radius, body.color = mass, traj.radii[full], traj.colors[fi]
        traj.system.bodies.append(body)
        traj.active.append(full)
        pos.append(p)
        vel.append(w)
        traj.since[full] = t
    _note_masses(traj)
    _rebuild(traj, stepper, force, pos, vel, removed=removed, added=len(frags))
    change = force.energy(pos, vel) - before
    entry["energy_change"] = change
    traj.merger_energy_change += change


def _fragment_name(traj, parent):
    k = 1
    while (parent + "_f%d" % k).lower() in traj.index:
        k += 1
    return parent + "_f%d" % k
