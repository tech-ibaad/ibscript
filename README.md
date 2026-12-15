# IBScript

[![CI](https://github.com/tech-ibaad/ibscript/actions/workflows/ci.yml/badge.svg)](https://github.com/tech-ibaad/ibscript/actions/workflows/ci.yml)
[![Python 3.8+](https://img.shields.io/badge/python-3.8%2B-blue.svg)](pyproject.toml)
[![No dependencies](https://img.shields.io/badge/dependencies-none-brightgreen.svg)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

A small, readable language for astronomical simulations. You describe a system
in physical units; IBScript integrates it, measures it, and writes the CSVs and
figures.

```ibscript
system "Inner Solar System" {
  units { length: AU, time: yr, mass: Msun }

  body Sun   { preset sun }
  body Earth { mass 3.0e-6 Msun; at (1 AU, 0, 0); velocity circular around Sun }
  body Mars  { mass 3.2e-7 Msun; orbit Sun { a 1.524 AU; e 0.0934; i 1.85 deg } }
}

simulate 10 yr step 0.001 yr using leapfrog
record Earth.position every 0.1 yr into "earth.csv"
plot orbits into "orbits.svg"
report energy drift
```

```
$ ibs run inner.ibs
simulated Inner Solar System: 3 bodies, 10 yr in 10000 steps (leapfrog), 5001 snapshots, 0.19s
wrote earth.csv  (101 rows x 4 columns)
wrote orbits.svg
energy [leapfrog, dt = 0.001 yr]
  initial      -6.336199781e-05 Msun AU^2/yr^2
  final        -6.336199388e-05 Msun AU^2/yr^2
  max drift    7.270e-08  (relative)
  final drift  6.202e-08
```

## Why it exists

Writing an N-body script by hand means re-deriving the same things every time:
converting AU to metres, turning orbital elements into state vectors, picking an
integrator, remembering that `G` is `4*pi^2` in the sensible unit system, and
building the plotting scaffolding. IBScript makes those the *language*, so a
simulation is the ten lines that are actually about your problem.

Every number carries a unit, and the units are checked before anything runs:

```
model.ibs:4:20: unit error: mass of Sun must be a mass, got length
   4 |   body Sun { mass 1 AU }
                         ^
```

## Install

No dependencies are required. Python 3.8+.

```bash
git clone https://github.com/tech-ibaad/ibscript.git && cd ibscript
./ibs run examples/01_solar_system.ibs
```

or install it properly, which gives you the `ibs` command:

```bash
pip install git+https://github.com/tech-ibaad/ibscript.git
pip install "ibscript[plots] @ git+https://github.com/tech-ibaad/ibscript.git"   # adds matplotlib, for .png
```

or, from a clone, `pip install .` (and `pip install '.[plots]'`). Then
`ibs examples --copy my_examples` puts the 33 examples somewhere you can run
them.

If a C compiler is present, the first run builds a small compiled core into
`~/.cache/ibscript` (a thousand years of the Sun and three planets: 0.12 s against 7.4 s); without one,
everything still works in pure Python.

The force loop picks its own backend — pure Python below 12 bodies, NumPy above,
which is where the crossover actually sits — and works fine with no NumPy at all. Plots are
written as SVG by the built-in renderer, so figures work in a bare Python.

## What it can do

| | |
|---|---|
| **Gravity** | direct N-body in full 3D or Barnes–Hut; nine integrators including Wisdom–Holman, a close-encounter hybrid, and two adaptive schemes; softening, collisions and merging |
| **Forces** | J2 oblateness with an arbitrary spin pole, 1PN relativity, gravitational-wave inspirals and Lense–Thirring frame dragging, equilibrium tides with spin evolution, radiation pressure with Poynting–Robertson drag, and smooth external potentials up to a full Milky Way |
| **Long runs** | `checkpoint "run.ckpt" every 1 Myr resume` — atomic saves, and re-running the script continues instead of starting over |
| **Sweeps** | `for a = ..., e = ...` runs a grid of initial conditions and `collect` writes one row each; `plot heatmap` draws the map; add `parallel 8` and it uses your cores |
| **Stopping early** | `simulate 1 Myr ... until separation(A, B) < 0.05 AU` checks every step and ends the run there, so `stop_time()` gives a time-to-instability map |
| **Events and manoeuvres** | `on distance(Probe) > 42000 km { burn Probe 1.4 km/s }` runs a block mid-run without stopping it; `burn`, `set Body.velocity` and `continue 10 yr` change a run and carry it on |
| **Monte Carlo** | `uniform`, `normal`, `loguniform` and friends, `repeat 500 parallel 8 { }`, and `seed` — each trial has its own random stream, so serial and parallel runs agree, and an unseeded script prints the seed it used |
| **Scripting** | `fn hill(a: length, m: mass) -> length = ...` with checked units, `system template Pair(a, e) { }`, lists with statistics, `"{x in km:.1f}"` formatting, `assert`, `if`/`else`, and `include "lib.ibs" as lib` with its own namespace |
| **Analysis** | MEGNO chaos indicator and Lyapunov times, resonance identification with libration amplitudes, Hill and AMD stability, transit timing variations, Lomb–Scargle periodograms, cluster virial and segregation statistics |
| **Planets** | design a world by its layers, air and surface — `interior { core alloy 32 percent; mantle silicate rest }` — and get its radius, pressures and temperatures to the centre, C/MR², k2, J2, atmosphere structure and escape, ice caps, magnetosphere and habitability; fit a composition to a measured radius; the model feeds the N-body run and the renderer |
| **Orbits** | full Keplerian elements in, osculating elements out, `period`/`a`/`q` interchangeable, parabolic and hyperbolic flybys with `since_periapsis`, `velocity circular around X` |
| **Presets** | every solar-system planet at J2000 — elements, masses, radii, IAU rotation poles and rates, rings, atmospheres, real surface maps — plus Moon, Ceres, Halley and a handful of stars |
| **Real data** | JPL Horizons state vectors, the NASA Exoplanet Archive (~6000 planets by host name), IAU/WGCCRE rotation elements, the Yale Bright Star Catalogue, IAU constellation figures, NASA and Solar System Scope surface maps — see [docs/DATA.md](docs/DATA.md) |
| **Observation** | transits, limb-darkened light curves, radial velocities, sky tracks, angular separations; give the observer a `distance` for astrometric wobble and direct-imaging separations in mas |
| **Fitting** | `fit m = 0.1 Mjup to 5 Mjup, per = 6.31 day +- 0.01 day { ... likelihood rv against "rv.csv" }` measures a model's parameters from radial velocities, transit times or any likelihood, with an ensemble MCMC sampler (emcee's), in parallel; medians, error bars, convergence checks and the chain |
| **Stars** | main-sequence fits, giant branch, remnants, evolutionary tracks |
| **Populations** | Salpeter / Kroupa / Chabrier IMFs, Plummer and uniform spheres, handed straight to the N-body integrator |
| **Output** | CSV via `record` and `observe`, SVG (always) or PNG (with matplotlib) via `plot`, animated SVG via `animate` |
| **3D** | `projection 3d` perspective plots with floor grid, shadows and axis triad; `view` writes a self-contained WebGL scene — ray-traced planets, procedural surfaces, clouds, rings, eclipse shadows, starfield, auto-exposure |

## Commands

```bash
ibs run model.ibs          # run it; files land next to the script
ibs run model.ibs -o out/  # ...or wherever you like
ibs run model.ibs --set a=1.3AU   # override a `let` without editing
ibs check model.ibs        # parse only
ibs examples               # list the bundled examples
ibs examples transit       # print one
ibs repl                   # try statements interactively
ibs validate               # check this install against classic problems
```

## The examples

| file | what it shows |
|---|---|
| `01_solar_system.ibs` | presets, recording, orbit and energy plots, animation |
| `02_exoplanet_transit.ibs` | transits, limb-darkened light curve, 128 m/s stellar wobble |
| `03_star_cluster.ibs` | IMF sampling, HR diagram, then 250 stars under their own gravity |
| `04_figure_eight.ibs` | the three-body choreography, integrated to 1 part in 10^13 |
| `05_stellar_lives.ibs` | main-sequence lifetimes and HR tracks |
| `06_integrators.ibs` | the same eccentric orbit through four integrators |
| `07_retrograde_mars.ibs` | why Mars loops backwards, straight from the ephemeris |
| `08_kozai_lidov.ibs` | an inclined triple trading inclination for eccentricity — 3D plots and an interactive scene |
| `09_satellite_j2.ibs` | Earth's bulge dragging a satellite's orbit plane around the pole |
| `10_solar_system_3d.ibs` | the whole solar system, 30 years, as a place you can fly around |
| `11_real_ephemeris.ibs` | the same, but started from where the planets actually were on 1 January 2026 |
| `12_relativity.ibs` | Mercury's perihelion, with and without the 1PN term — 42.99 vs 42.98 ″/century |
| `13_galaxy.ibs` | the Sun's orbit in the Milky Way, and a globular cluster being tidally stripped |
| `14_resonance_and_chaos.ibs` | the Galilean 2:1 chain, then a packed pair that goes chaotic |
| `15_dust_and_collisions.ibs` | Poynting–Robertson decay, and bodies merging when they touch |
| `16_stability_map.ibs` | a 40-trial parallel sweep that finds the Hill-stability boundary without being told about it |
| `17_tides.ibs` | the Moon receding at 3.87 cm/yr, and a hot Jupiter circularising |
| `18_real_exoplanets.ibs` | TRAPPIST-1 pulled from the NASA archive, its resonant chain and its transit timing |
| `19_planet_designer.ibs` | an ocean world designed layer by layer — interior, air, magnetosphere — placed in orbit, rendered, and compared with every known exoplanet |
| `20_instability_map.ibs` | a 10 × 7 grid where every run stops the moment the planets meet; `fn`, `until`, `if` and a heatmap of the survival time |
| `21_orbit_transfer.ibs` | a Hohmann transfer to geostationary radius with `burn`, `continue` and an `on` block, then a seeded Monte Carlo of engine errors with `repeat`; typed `fn`, a system template, `series` and `assert` |
| `22_spacecraft.ibs` | drag on a satellite at 400 km and how long it lasts from 250 km, time in the Earth's shadow, and an ion engine spiralling out to geostationary height with `thrust`, checked against Edelbaum's formula |
| `23_satellites.ibs` | a satellite from a two-line element set on a real date: SGP4 to start, then the full gravity field, the air, the Sun and the Moon; its ground track, and how far the air lowers it in a day |
| `24_gas_disc.ibs` | planets in a protoplanetary disc: two super-Earths migrate into a 3:2 resonance at the disc's inner edge, and the headwind that makes centimetre pebbles drift fastest |
| `25_giant_impacts.ibs` | when planets collide: one impact merged, bounced and fragmented; how a faster blow turns accretion into erosion; and a grazing hit-and-run |
| `26_small_bodies.ibs` | forces that are not gravity: a century of Bennu's Yarkovsky drift, and an outgassing comet, each against a gravity-only shadow |
| `27_dying_star.ibs` | planets around a star turning into a white dwarf: inner orbits widen as the star loses mass, outer ones turn eccentric |
| `28_oort_cloud.ibs` | the Galaxy's tide and passing stars stir the Oort cloud over 30 Myr; Gliese 710's coming flyby |
| `29_black_holes.ibs` | strong gravity: two black holes inspiral and merge on time, the Hulse–Taylor pulsar's 3.5 m/yr decay, and Lense–Thirring precession round a spinning hole |
| `30_uncertainty.ibs` | error bars carried into predictions: 100 virtual asteroids at a close approach to the Earth, and a Monte Carlo over planet masses |
| `31_survey.ibs` | what a telescope would see: a noisy radial-velocity campaign scheduled at night, a ground-based transit survey, a 500 ppm light curve, and the light-travel-time effect of a hidden third star |
| `32_fitting.ibs` | fitting models to data: a planet's mass and period from 25 noisy radial velocities, and a joint fit of velocities and transit times, with error bars from an ensemble MCMC sampler |
| `33_kepler16.ibs` | a real planet with two suns, built from its published parameters with `orbit A + B`: eclipses, transits that wander by days, and the precession that ended Kepler-16b's transits of the bigger star in 2018 |

## Three dimensions

```ibscript
view orbits into "solar_system.html" trail 900
```

<p align="center">
  <img src="docs/preview/earth.png" width="49%" alt="Earth from close orbit">
  <img src="docs/preview/saturn.png" width="49%" alt="Saturn and its rings">
  <img src="docs/preview/jupiter.png" width="49%" alt="Jupiter's cloud bands">
  <img src="docs/preview/system.png" width="49%" alt="the whole system">
  <img src="docs/preview/sky.png" width="49%" alt="Earth against the real constellations">
</p>

That is one HTML file with no dependencies: the trajectory plus a WebGL2
renderer. Bodies are ray-traced sphere impostors wearing **real surface maps**
(NASA Blue Marble, LROC, and the Solar System Scope set), lit by the system's
own stars, turning on their **real IAU rotation poles** at their real sidereal
rates, against **5,080 real stars** from the Yale Bright Star Catalogue with the
89 IAU constellation figures and the Milky Way on its true galactic pole. Plus
atmospheric scattering, cloud decks, ring systems that shadow their planet and
are shadowed by it, eclipse shadows between every pair of bodies, and
**auto-exposure** because Saturn really does get 1/90 of Earth's sunlight.

And the orbits can be real too:

```ibscript
system "Solar System" {
  ephemeris horizons at "2026-01-01"     # actual state vectors from NASA/JPL
  body Earth { preset earth }
  ...
}
```

Integrate those forward, read the osculating elements back out, and you get
a = 0.38709, 0.72331, 1.00050, 1.52362, 5.2035, 9.5242, 19.2249, 30.0084 AU for
Mercury through Neptune. [docs/DATA.md](docs/DATA.md) lists every dataset, its
source and its licence.

Scale is honest: at true scale a distant planet is a point of reflected
sunlight, exactly as it should be, and becomes a globe as you fly in. Drag to
orbit, wheel to zoom, pick any body to fly to, scrub through time. Views are
linkable: `solar_system.html#focus=Saturn&frame=300&dist=5`.

Static 3D works too, with no browser at all:

```ibscript
plot orbits into "scene.svg" projection 3d azimuth 55 deg elevation 24 deg
animate orbits into "movie.svg" projection 3d frames 300
```

The **dynamics** were always three-dimensional — `examples/08_kozai_lidov.ibs`
reproduces an effect that cannot happen in a plane (e swings to 0.878 and i
falls to 39.5°, against analytic values of 0.875 and 39.2°). And real 3D physics
came with it: give a body a `j2` and a `pole` and its equatorial bulge drags
other orbits' nodes around the spin axis, matching the analytic
nodal-regression rate to 0.3%.

## Using it from Python

```python
import ibscript

result = ibscript.run_source(open("model.ibs").read(), "model.ibs")
traj = result.run                      # a Trajectory
print(traj.energy_drift())
print(traj.positions_of("Earth")[-1])
```

## Physics

```ibscript
system "Mercury" {
  relativity                              # 1PN correction
  body Sun     { mass 1 Msun }
  body Mercury { mass 1.66012e-7 Msun
                 orbit Sun { a 0.38709893 AU; e 0.20563069 } }
}
simulate 300 yr step 2 day using whfast
```

gives Mercury's perihelion advance as **42.99 arcseconds per century**, against
Einstein's 42.98 — and exactly zero with the `relativity` line removed. Turn on
tides instead and the Moon recedes at **3.87 cm/yr**, against the 3.830 cm/yr
that lunar laser ranging has measured since 1969.

Everything is checked that way. The integrators reproduce their nominal
convergence orders (2.00, 3.99, 4.00), Barnes–Hut at θ = 0 matches direct
summation to 5e-16, MEGNO returns 2.0 for regular orbits and detects chaos
exactly where Hill instability predicts it, and the AMD criterion reproduces
Laskar & Petit's published finding that the *inner* solar system is the unstable
part. [`docs/PHYSICS.md`](docs/PHYSICS.md) is the full table, including what is
approximate and why.

## Documentation

[`docs/LANGUAGE.md`](docs/LANGUAGE.md) is the complete reference: every
statement, every property, every unit.
[`docs/PHYSICS.md`](docs/PHYSICS.md) covers the forces, integrators and
analysis, with the validation for each.

## Tests

```bash
python3 -m unittest discover -s tests          # or: python3 -m pytest tests
IBSCRIPT_NO_FAST=1 python3 -m unittest discover -s tests   # without the compiled core
ibs validate                                    # classic problems with known answers
```

CI runs the suite on Linux, macOS and Windows, Python 3.8 to 3.13.

## Accuracy, honestly

The gravity is exact direct summation and the integrators are standard, so the
dynamics are as good as your time step — the figure-eight example holds energy
to 7×10⁻¹⁴ over six periods. The **stellar** side is different: broken power-law
main-sequence fits, a parametrised giant branch and standard remnant
prescriptions. They give an HR diagram the right shape and a cluster the right
turn-off mass, and they are labelled *approximate analytic tracks* wherever they
appear. Do not put them in a paper.

## Contributing and support

Bug reports, physics corrections and new examples are welcome: see
[CONTRIBUTING.md](CONTRIBUTING.md). Please read [SECURITY.md](SECURITY.md)
before running scripts from people you do not know, since a script can write
files and fetch data from the network.

## Licence

MIT, see [LICENSE](LICENSE). The bundled surface maps and star catalogue have
their own licences, listed in [docs/DATA.md](docs/DATA.md).
