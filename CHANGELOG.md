# Changelog

All notable changes to IBScript. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/): a script that runs under 1.x keeps
running under every later 1.x.

## [Unreleased]

## [1.0.0] - 2026-12-15

First public release.

### Added
- `orbit A + B { ... }` places a body about the centre of mass of several
  bodies, as a planet around a binary star; `velocity circular around A + B`
  likewise. `examples/33_kepler16.ibs` builds Kepler-16 from its published
  parameters this way.
- `fit`: Bayesian parameter estimation. Parameters take uniform,
  log-uniform or Gaussian priors; the model block is any simulation; each
  `likelihood` compares it with radial velocities or transit times (as
  `observe ... noise` writes them) or adds any log-likelihood. Sampled with
  the affine-invariant ensemble of Goodman & Weare (emcee's), in parallel,
  with medians, error bars, autocorrelation times and a convergence warning;
  the chain goes to a CSV file and `posterior("name")`. `start` begins the
  walkers near a guess, for many-peaked likelihoods.
  `examples/32_fitting.ibs`.
- `observe transit timing ... noise` writes each time's error bar.
- Realistic observations: `observe` takes `noise`, a cadence (`every 2 day`,
  or `epochs 60` at random times), observing windows (`nights`, `season
  6 month`) and `with light_time` (the Rømer delay). Series are computed at
  the observing times from a quintic interpolation of the run, so a cadence
  finer than `sample` is exact. Measurements with noise are written with an
  `error` column. `examples/31_survey.ibs`.
- `week` and `month` (a twelfth of a Julian year) as units of time.
- Measured values: `x +- sigma` (or `x ± sigma`) is `x`, except in a
  `repeat` trial or a body's clones, where it is drawn from a normal
  distribution (cut off at zero for masses, radii, eccentricities, semi-major
  axes and periods). `clones N` on a body adds N massless "virtual" copies
  with their own draws, listed by `clones(Body)`. `from archive "X" with
  uncertainties` draws from the archive's published error bars, keeping each
  semi-major axis consistent with its period. `examples/30_uncertainty.ibs`.
- Strong gravity: `gravitational_waves` in a system adds 2.5PN radiation
  reaction between every massive pair, so binaries shrink and merge at
  Peters' rate; `kerr` on a body (a black hole's spin) and `frame_dragging`
  (any spinning body) add Lense–Thirring precession. New state functions
  `merger_time(A [, B])` and `node(A [, B])`. `examples/29_black_holes.ibs`:
  a black-hole merger, the Hulse–Taylor pulsar's 3.5 m/yr decay, and a node
  turned by a spinning hole.
- The Galaxy: `galactic_tide`, `passing_stars { }` (field stars drawn from the
  local density, velocities and mass function) and `flyby { }` (one star by
  design) in a system. WHFast gives passing stars as instant kicks (impulse
  approximation), adaptive integrators as forces.
  `examples/28_oort_cloud.ibs`: the tide and passing stars stir the Oort
  cloud; Gliese 710's coming passage.
- Evolving stars: `age` on a star makes it follow its track through the run,
  losing mass in a Reimers wind calibrated to the white-dwarf mass (or in a
  supernova), so planets' orbits widen adiabatically, turn eccentric or come
  unbound; the giant's radius grows for `collisions` to swallow planets.
  `radius()` and `luminosity()` read a body's current values.
  `examples/27_dying_star.ibs`.
- Non-gravitational forces on small bodies: a comet's `A1`, `A2`, `A3` with
  Marsden's water-ice law, and an asteroid's `yarkovsky` drift (as da/dt, or as
  A2 with the r^-2 law), as JPL's orbit solutions give them.
  `examples/26_small_bodies.ibs`: a century of Bennu's Yarkovsky drift, and a
  comet pulled off its gravity-only orbit.
- Collision outcomes: `collisions bounce [restitution E]` for hard spheres,
  and `collisions fragment [min_fragment M]` for the impact scaling laws of
  Leinhardt & Stewart (2012): merger, graze-and-merge, hit-and-run, partial
  accretion, erosion and super-catastrophic disruption, with the debris as
  new bodies (`Earth_f1`, ...) that conserve mass, momentum and the centre of
  mass. `fragments()` counts them. `examples/25_giant_impacts.ibs`.
- Gas discs: `gas_disc { }` in a system gives Type I migration with
  eccentricity and inclination damping (Cresswell & Nelson 2008), slower
  migration for gap-opening planets (Kanagawa et al. 2018), an inner edge,
  dispersal, and Epstein/Stokes gas drag on solids. Empty, it is the
  minimum-mass solar nebula. `examples/24_gas_disc.ibs`: migration into a
  3:2 resonance, and the drift of pebbles.
- Length units `mm`, `um` (`micron`) and `nm`.
- Dates: `epoch "2026-12-06 14:30 UTC"` in a system (UTC, TT, TAI, TDB or GPS;
  leap seconds counted). Catalogue planets, the Moon and the Earth's rotation
  are set to that date. `date()` and `jd()` read the clock.
- Satellites from two-line element sets: `tle "LINE1" "LINE2"` or
  `tle file "stations.txt" [entry NAME|NUMBER]`, propagated by a built-in
  SGP4/SDP4 that matches the reference implementation to 1e-7 km, turned from
  TEME into the integration frame. Drag from the set's B* when no `area` is
  given.
- `latitude(A [, B])` and `longitude(A [, B])` over a body's turning surface;
  `flattening` on a body, with WGS84 for the Earth, so `altitude()`, latitude
  and the air density are measured over the ellipsoid.
- `plot ground track of SAT`.
- `examples/23_satellites.ibs`.
- The state functions (`distance()`, `altitude()`, `date()`, ...) can be used
  before any `simulate`, on the system as declared.
- Gravity beyond J2: `j3`…`j6`, `c22` and `s22` on a body, or a published
  field with `gravity earth|moon|mars|jupiter|saturn`. C22 turns with the
  body, so geostationary satellites drift toward 75° E and 105° W.
- Spacecraft: `thrust BODY FORCE for DURATION [direction] [isp T]` (also a
  clause of `simulate` and `continue`) fires an engine with real fuel use and
  a `dry_mass` cutoff. `area`, `drag_coefficient` and `air_density` give
  atmospheric drag; the Earth (tabulated to 1000 km), Mars, Venus and Titan
  presets bring their atmospheres. `reflectivity` gives radiation pressure,
  and every body with a radius casts a shadow with umbra and penumbra.
- `mass(A)`, `altitude(A [, B])`, `air_density(A)` and `sunlit(A)`; the
  element functions take an optional reference body: `semimajor(Sat, Earth)`.
- Force units `N mN uN kN MN` and the mass unit `tonne`.
- `examples/22_spacecraft.ibs`: a decaying satellite, eclipses, and an ion
  engine spiralling out to geostationary height.
- `ibs validate`: seven classic problems with known answers (Pythagorean
  three-body, figure-eight, Routh's Trojan criterion, Kozai-Lidov, Mercury,
  lunar recession, e = 0.999 Kepler), checked on this install in seconds.
- `tools/compare_rebound.py` and a table in docs/PHYSICS.md: IBScript agrees
  with REBOUND to 1e-9 AU or better wherever the system is not chaotic.
- `using ias15`: the 15th-order adaptive IAS15 integrator (Rein & Spiegel
  2015), accurate to machine precision through close encounters and at
  eccentricities up to 0.999 with no step or tolerance to choose. Runs in the
  compiled core for point-mass gravity. A collision between point masses ends
  the run with an error instead of an endless loop.
- A compiled core, built on first use when a C compiler is available:
  WHFast runs about 35 times faster, the fixed-step symplectic schemes 25-45
  times, and large-N force sums about 3 times. Without a compiler, or with
  `IBSCRIPT_NO_FAST=1`, everything runs in Python as before.
- `simulate ... until COND` (also `stop when COND`): end a run the moment a
  condition holds, checked after every step; `checking every DT` to test it
  less often. `stopped()` and `stop_time()` report what happened.
- Functions that read the current state, inside `until` or after a run:
  `time`, `separation`, `distance`, `speed`, `eccentricity`, `semimajor`,
  `inclination`, `bound`, `unbound`, `energy_error`, `collisions`.
- `fn name(params) = expression` for user-defined functions, and a lazy
  `if(cond, a, b)` that makes recursion possible.
- `if / else if / else` blocks; `and`, `or`, `not` (also `&&`, `||`, `!`).
- `include "file.ibs"` (also `import`, `use`), checked by `ibs check` too.
- Grid sweeps: `for a = ..., e = ... parallel N { }` runs every combination as
  one sweep.
- `plot heatmap` draws a collected CSV as a colour map with a colour bar and
  per-cell tooltips.
- Parabolic orbits (`e 1` with `q`), `q` for hyperbolic orbits, and the
  `since_periapsis` element for setting up flybys.
- The observer's `distance` is now used: `observe astrometry`,
  `observe separation of Planet` (direct-imaging separation in mas),
  `plot astrometry`, `angular()`, and the angular scale in `report observer`.
- `ibs run --set NAME=VALUE` overrides a `let` from the command line.
- `ibs --debug` shows Python's traceback when IBScript itself fails.
- `ibs examples --copy DIR` copies the bundled examples somewhere writable.
- `IBSCRIPT_OFFLINE=1` now forbids the network in every data fetcher.
- Body names may be written without quotes in measurement functions:
  `max_e(Inner)`.
- `plot`, `record`, `observe`, `report`, `animate`, `view` and `collect` may
  continue onto the next line when it begins with one of their clause words.
- `assert COND [, "message"]` stops a script with a clear report when a
  check fails; `ibs run` prints how many checks passed.
- `{expr}` and `{expr:fmt}` inside strings, titles and file names.
- Lists: `[1, 2, 3]`, indexing, element-wise arithmetic, `len`, `sum`,
  `mean`, `median`, `std`, `sort`, `linspace`, `logspace`, `range` and more;
  `for x in LIST`.
- `record` takes any expression as a column, with `in UNIT` and `as "label"`.
- `series(EXPR [, FROM, TO])` and `times()` turn a run into lists.
- Random numbers: `random`, `uniform`, `normal`, `loguniform`, `lognormal`,
  `randint`, `choice`, `shuffle`; `seed N`; an unseeded script prints the seed
  it chose. `repeat N [parallel M] { }` for Monte Carlo runs, with a separate
  stream per trial so serial and parallel runs agree.
- `continue DURATION [clauses]` carries the last run on, keeping its
  settings unless new ones are given.
- `burn Body DV [prograde|retrograde|radial|inward|normal|antinormal]
  [relative to Body]`, and `set Body.velocity = ...` / `set Body.position =
  ...`, before a run, after one, or inside an `on` block.
- `simulate ... on COND { ... }` runs a block each time a condition becomes
  true during a run, without stopping it; `once`; `stop` inside the block
  ends the run.
- `include "lib.ibs" as lib` keeps a library's variables, functions and
  templates in their own namespace: `lib.f(x)`, `lib.x`, `system lib.Pair(...)`.
- System templates: `system template Pair(a: length, e) { ... }`, built with
  `system Pair(2 AU, 0.1) { extra bodies }`.
- Function parameters and results may name their kind: `fn f(a: length, v: km/s) -> time`.
  Wrong arguments are reported at the call; unit mistakes in the body at the `fn`.
- Examples `20_instability_map.ibs` and `21_orbit_transfer.ibs`.

### Changed
- G M☉ is now the IAU 2015 nominal value exactly; the solar mass in kg is
  derived from it. It was 3e-5 too large, which made every period 1.5e-5
  short (eight minutes a year). Results of chaotic runs move accordingly.
- WHFast that breaks down at a close encounter says to use `hybrid` or
  `ias15`.
- Errors that used to escape as Python tracebacks are now IBScript errors
  with a line number: maths outside a function's domain (`sqrt(-1)`,
  `log(0)`), text used as a number, ordering vectors, results that overflow to
  infinity, numbers too large to write, unit powers out of range, deeply
  nested brackets, unwritable output paths, orbital elements of a body with
  nothing to orbit, closed orbits with a non-positive `a`, massless systems,
  negative masses or radii, a `j2` on a massless body, and numerical
  breakdown during an integration.
- An integration whose state becomes infinite or NaN stops with a physics
  error at that time instead of writing NaN into the output.
- Anything else that goes wrong inside IBScript prints a one-line "internal
  error while running line N" report and exits with status 70.
- A failed sweep trial now writes its row for `collect` statements inside
  `if` blocks too, with `survived()` as 0.
- User functions may recurse at most 100 deep.

### Fixed
- A backslash in a string before anything but `n`, `t`, `\\` or a quote was
  dropped, so a Windows path such as `"C:\Users\me\data.csv"` became
  `C:Usersmedata.csv`. It is now kept; the docs recommend forward slashes.
- On a console that cannot show ±, ° or ☉ (cp1252 on Windows), printing a
  report crashed with UnicodeEncodeError; such characters are now replaced.
- Orbit reports measured every body from the heaviest other one, so a moon
  came out on a hyperbola about its star and a circumbinary planet's
  elements wobbled with one star. `report elements`, `report inclinations`,
  element plots and records, and `semimajor(X)`-style functions now measure
  from the body or bodies it was declared to orbit.
- `rings (inner, outer)`, as documented, was a syntax error (a vector needs
  three components).
- A transit under way at the start of a run, or at its end, was reported
  with a duration of the snapshots it spanned (zero at t = 0) and a middle
  pinned to the edge. It is now marked as cut off, with no duration, and kept
  out of transit timing and fits.
- A transit shorter than the `sample` interval could fall between two
  snapshots and be missed (seven of twenty four-hour transits at a 0.3-day
  sampling). Each gap between snapshots is now checked on the interpolated
  path.
- Run times were measured with the wall clock, which can step backwards (on
  WSL a run once reported -0.71 s).
- Transit mid-times, contacts and durations were the nearest snapshots, so
  transit timing variations had a floor of the sampling interval over √12
  (six minutes at a 20-minute `sample`). They are now found on the
  interpolated path between snapshots.
- The periodogram of unevenly timed data (a radial-velocity campaign) did
  not look below the average spacing, so it missed short-period planets. It
  now searches down to a day, on a grid fine enough to resolve each peak.
- `min_separation` took the closest snapshot, which could miss a close
  approach by far more than its size (a day's sampling at 10 km/s is
  900,000 km). It now interpolates between snapshots and integrates the
  system again around each candidate: the result no longer depends on
  `sample`.
- `relativity` treated every body as a test mass of the heaviest one, which
  is right for planets but overstated the periastron advance of two
  comparable masses (5.6 instead of 4.23 deg/yr for the Hulse–Taylor
  pulsar). It is now the two-body 1PN acceleration for any mass ratio;
  planetary results move by about their mass ratio to the star.
- WHFast ignored what an outside force (a galactic `potential`, passing
  stars) does to the centre of mass: every body felt the whole outside pull
  rather than its difference from the star's, and the system's centre of mass
  moved on a straight line.
- WHFast restarted at a time other than zero (after a merger, a burn, a
  `continue`) put a moving system back by its velocity times that time.
- After a run, declaring another system and asking `semimajor(...)` (or any
  state function) of its bodies said there was no such body: they read the
  end of the earlier run. They now read the newest system until it runs.
- Body names could be looked up in a previous run's list when a new run's
  system happened to reuse a freed object's id, making a body "unknown".
- A `for` loop over a list of text values crashed while announcing itself.
- `hybrid` (and `bs`) at a tolerance near 1e-13 no longer stalls in a deep
  encounter: differences at rounding level no longer count as error, and a
  step at the rounding floor is accepted.
- IAS15 no longer stalls on a body pulled equally every way (the remnant at
  the centre of a ring of debris): a body whose acceleration is 1e10 times
  below the strongest no longer sets the step.
- IAS15 chooses its steps by the Pham, Rein & Spiegel (2024) timescale rule,
  as REBOUND now does. The older |b6| rule stalled on rounding for a
  satellite near a planet far from the origin.
- PEFRL evaluated every force stage at the start of the step, and WHFast's
  kick at the start rather than the middle; this mattered only for forces
  that change in time.
- WHFast now steps drift-kick-drift, like REBOUND: half the error at the same
  step, and one force evaluation per step instead of two (faster too).
- Adaptive runs (`bs`, `dp54`) whose length was not a whole number of `sample`
  intervals ended without storing the final state.
- Orbital elements to position and velocity lost about five digits near
  e = 1; at e = 0.999 that was a 3e-11 error in the semi-major axis.
- After a merger, `record`, `plot` and the measurement functions read the
  wrong body for every snapshot before the merger, because the body list
  shrank. Every snapshot now holds every body; a merged-away body's `record`
  cells are empty from the merger on, and momentum, barycentres and radial
  velocities use the masses as they were at each snapshot.
- A run with `collisions` changed the declared system, so a second
  `simulate` started from the merged, moved bodies.
- A merger reset the integrator's clock to the last snapshot, dropped tides
  and spin, and left `j2` pointing at the wrong body.
- In `record`, a column label `as "x"` at the end of a line, with `every` or
  `into` on the next, was taken for the file name.
- Parallel sweeps printed every `print` line twice.
- A close encounter under `whfast` could crash with `OverflowError` instead
  of the usual advice to switch integrators.
- A `collect` outside a sweep never closed its file.
- `pip install` did not include the examples, so `ibs examples` found none.

[Unreleased]: https://github.com/tech-ibaad/ibscript/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/tech-ibaad/ibscript/releases/tag/v1.0.0
