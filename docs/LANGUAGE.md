# The IBScript language

A complete reference. Everything here is implemented; nothing is aspirational.

- [Shape of a program](#shape-of-a-program)
- [Numbers, units and expressions](#numbers-units-and-expressions)
- [`system` — describing what exists](#system--describing-what-exists)
- [`planet` — designing a world from the inside out](#planet--designing-a-world-from-the-inside-out)
- [`star` and `population` — stellar objects](#star-and-population--stellar-objects)
- [`observer` — where you are standing](#observer--where-you-are-standing)
- [`simulate` — integrating](#simulate--integrating)
- [`record` — writing numbers out](#record--writing-numbers-out)
- [`observe` — measuring what you would see](#observe--measuring-what-you-would-see)
- [`plot`, `animate` and `view` — figures and 3D scenes](#plot-animate-and-view--figures-and-3d-scenes)
- [`report` — printing to the terminal](#report--printing-to-the-terminal)
- [`for` and `collect` — parameter sweeps](#for-and-collect--parameter-sweeps)
- [`let` and `print`](#let-and-print)
- [Reference tables](#reference-tables)

---

## Shape of a program

A program is a list of statements, one per line. Newlines and `;` both separate
statements; inside `{ }` blocks, `,` works too. Comments are `#` or `//` to the
end of the line, or `/* ... */` across lines. Nothing is indentation-sensitive.

There are no reserved words: `body`, `mass` and `simulate` are ordinary
identifiers, so a body may be called `Step` or `Energy` without trouble.

Statements run top to bottom and share state. Most of them refer implicitly to
the most recent thing of the right kind — `simulate` uses the last `system`
declared, `plot` and `record` use the last `simulate`.

```ibscript
system "Two body" {
  body Sun   { mass 1 Msun }
  body Earth { mass 3e-6 Msun; orbit Sun { a 1 AU } }
}
simulate 5 yr step 1 day
report elements of Earth
```

---

## Numbers, units and expressions

A unit follows its number directly. Compound units use `/`, `*` and `^`:

```ibscript
1.5 AU        3e-6 Msun       0.001 yr
30 km/s       9.8 m/s^2       1 Msun*AU^2/yr^2
```

Dimensions are checked. `mass 1 AU` is an error before anything runs. **Zero
needs no unit** — `(0, 0, 0)` and `at (1 AU, 0, 0)` are both fine.

Vectors are three components in parentheses: `(1 AU, 0, 0)`. They must share a
unit (zeros excepted).

Arithmetic works as expected, with `+ - * /`, `^` for powers, comparisons, and
parentheses. A bare unit name in an expression means one of that unit, so
`2 * pi * AU/yr` is a velocity.

**Constants:** `pi`, `tau`, `e`, `origin` (the zero vector), `g_const`,
`c_light`.

**Functions:** `sqrt abs mag norm dot cross sin cos tan asin acos atan atan2
deg rad exp log log10 min max round vec period_of ms_luminosity ms_lifetime`.

Angles: `sin`/`cos`/`tan` take an angle (or a plain number as radians);
`asin`/`acos`/`atan`/`atan2` return angles. `deg(x)` and `rad(x)` convert.

Inside an `orbit { }` block a bare number where an angle belongs is read as
**degrees**, because that is what everyone means: `i 1.85` = `i 1.85 deg`.

---

## `system` — describing what exists

```ibscript
system "Name" {
  units { length: AU, time: yr, mass: Msun }
  frame barycentre

  body Sun   { mass 1 Msun; radius 1 Rsun; color yellow }
  body Earth { preset earth }
  body Comet { mass 1e-16 Msun; orbit Sun { q 0.6 AU; e 0.967; i 162 deg } }
}
```

The name is optional. Declaring a new `system` makes it the current one.

### System settings

| setting | meaning |
|---|---|
| `units { length: X, time: X, mass: X, angle: X, velocity: X }` | units used in CSV headers and plot axes. Purely cosmetic — the physics is always done in AU, Msun, yr. |
| `frame barycentre` | *(default)* shift everything so the centre of mass is at rest at the origin |
| `frame origin` | leave the coordinates exactly as written |
| `relativity` | switch on the 1PN correction from the dominant mass |
| `potential NAME { ... }` | add a smooth external field; see below. Declaring one moves the default frame to `origin` |
| `ephemeris horizons at "2026-01-01"` | fetch real state vectors from JPL Horizons for that instant and use them as the initial conditions (`now` for today). Cached in `~/.cache/ibscript`; falls back to the mean elements, with a warning, if JPL is unreachable and nothing is cached |
| `from population NAME` | fill the system with the stars of a `population` (see below) |
| `from archive "TRAPPIST-1"` | build the host star and every confirmed planet from the NASA Exoplanet Archive; cached, and it tells you which values it had to fill in |

If any body is `fixed`, the frame becomes `origin` automatically.

### Body properties

Properties may appear in any order, separated by `;`, `,` or newlines.

| property | meaning |
|---|---|
| `mass 1 Msun` | required unless a preset supplies it |
| `radius 1 Rsun` | needed for transits and light curves; also sizes the dot in animations |
| `at (x, y, z)` | position (aliases: `position`, `pos`) |
| `velocity (vx, vy, vz)` | velocity (aliases: `v`, `vel`) |
| `velocity circular around Sun` | the speed that makes the current position a circular orbit |
| `orbit Sun { ... }` | place the body by orbital elements relative to an already-declared body |
| `preset earth` | load a catalogue body (see [presets](#presets)); explicit properties still win |
| `color "#ff8800"` | or a name: red, blue, green, orange, yellow, purple, grey, white, black, cyan, pink |
| `fixed` | hold the body still (an anchored central mass) |
| `j2 1.08263e-3` | oblateness coefficient (alias `oblateness`); needs `radius`, and drags other orbits' nodes around the pole |
| `beta 0.05` | ratio of radiation force to gravity, which brings Poynting–Robertson drag with it (alias `radiation`) |
| `k2 0.299` | tidal Love number; with a `q` or a `tidal_lag` it raises equilibrium tides (alias `love`) |
| `q 12` | tidal quality factor (alias `quality`). Or give `tidal_lag 600 s` for a constant time lag |
| `inertia 0.3307` | moment-of-inertia factor, I = α m R², which sets how fast the spin responds (alias `moment`) |
| `pole (0, 0, 1)` | spin axis for `j2` (aliases `spin_axis`, `axis`); normalised for you, defaults to +z |
| `appearance rocky` | how the 3D renderer should draw it: `star`, `rocky`, `gas`, `ice`, `moon` (aliases `look`, `type`). Inferred from mass and luminosity when omitted |
| `surface "#4e7a3a"` | primary surface colour — land on a rocky world, the light bands on a gas giant, the photosphere on a star |
| `surface2 "#0f3566"` | secondary colour — ocean, dark bands, limb (alias `shade`) |
| `atmosphere 0.026` | atmosphere depth as a fraction of the radius; also drives cloud cover (aliases `atmo`, `clouds`) |
| `rings 2.27` | ring system out to 2.27 body radii (inner edge 1.25), or `rings (1.24, 2.27)` for both edges |
| `rotation 24 hour` | spin period; negative means retrograde (aliases `spin`, `day`) |
| `tilt 23.4 deg` | axial tilt, which also sets the spin pole (alias `obliquity`) |
| `map "mars"` | which bundled surface map to wear, or `map none` (alias `texture`). Catalogue bodies pick their own |
| `horizons "499"` | the Horizons object id, for bodies whose name IBScript does not recognise |
| `luminosity 1 Lsun`, `temperature 5772 K` | carried through to reports |

A body whose name matches a catalogue entry (`body Earth { }`) picks up that
preset automatically. Anything you write explicitly overrides it.

### Orbital elements

Inside `orbit Parent { ... }`:

| element | aliases | notes |
|---|---|---|
| `a` | `semimajor`, `sma`, `axis` | semi-major axis |
| `period` | `p` | use instead of `a` |
| `q` | `periapsis_distance` | use instead of `a`, with `e` |
| `apo` | `apoapsis` | use instead of `a`, with `e` |
| `e` | `eccentricity`, `ecc` | 0 by default; `e > 1` gives a hyperbolic orbit |
| `i` | `inc`, `inclination` | measured from the *x–y plane*, which is the plane of the sky |
| `node` | `raan` | longitude of the ascending node |
| `periapsis` | `peri`, `omega`, `argument` | argument of periapsis |
| `anomaly` | `M`, `mean_anomaly` | mean anomaly at t = 0 |
| `true_anomaly` | `nu` | use instead of `anomaly` |
| `phase` | | fraction of an orbit, 0 to 1 — sugar for `anomaly` |

`mu = G(M_parent + m_body)`, so the elements are the usual osculating ones.

> **Geometry convention.** The x–y plane is the plane of the sky and **+z points
> at the observer**. An orbit with `i 90 deg` is edge-on and transits; `i 0 deg`
> is face-on and never does. The solar-system presets use the ecliptic, so the
> planets sit near the x–y plane and `plot orbits` shows them from above.

### External potentials

```ibscript
system "Solar neighbourhood" {
  units { length: pc, time: Myr }
  potential milkyway
  body Sun { mass 1 Msun; at (8200 pc, 0, 0); velocity (-11 km/s, 232 km/s, 20 km/s) }
}
```

| potential | settings | what it is |
|---|---|---|
| `milkyway` | — | Hernquist bulge + Miyamoto–Nagai disc + logarithmic halo (Johnston, Spergel & Hernquist 1995); v_circ ≈ 211 km/s at 8.2 kpc |
| `point` | `mass` | a Kepler field with no body there |
| `plummer` | `mass`, `scale` | softened sphere |
| `hernquist` | `mass`, `scale` | cuspy bulge or halo |
| `nfw` | `mass`, `scale` | dark-matter halo; `mass` is 4πρ_s r_s³ |
| `disc` | `mass`, `scale`, `height` | Miyamoto–Nagai flattened disc |
| `logarithmic` | `speed`, `scale`, `flattening` | flat rotation curve |
| `isothermal` | `speed`, `core` | singular isothermal sphere |

Stack as many as you like; they add. `plot rotation curve into "rc.svg"` draws
the circular speed of each component and of the total.

### Real orientation

A catalogue body takes its rotation from the IAU/WGCCRE 2015 elements: the pole
direction (α₀, δ₀) rotated into ecliptic J2000, the sidereal rotation rate, and
the prime-meridian angle W advanced to the scene's epoch. Earth's axis points at
Polaris, Uranus lies on its side, Venus turns backwards, and the day lengths are
the sidereal ones. Writing `tilt` or `rotation` yourself replaces it.

### Oblateness (J2)

Give a body a `j2` and a `radius` and it stops being a point mass: every other
body feels

    a = -(3 J2 G M R²) / (2 r⁴) · [ (1 − 5s²) r̂ + 2s p̂ ],   s = r̂ · p̂

with the reaction applied back on the oblate body, so momentum is still
conserved, and the J2 energy folded into `report energy`. This is the classic
three-dimensional perturbation: the orbit keeps its shape and its mean
inclination while its node rotates about the pole at

    dΩ/dt = −(3/2) n J2 (R/a)² cos i / (1 − e²)²

which IBScript reproduces to within 0.3% — see `examples/09_satellite_j2.ibs`.

---

## `planet` — designing a world from the inside out

A `planet` is described by what it is made of. IBScript solves for the rest:
radius, gravity, pressure and temperature down to the centre, moment of
inertia, tidal Love number, rotational bulge, the structure of the air, what
the air can hold on to, ice caps, magnetosphere and habitability.

```ibscript
planet Thalassa {
  mass 1.6 Mearth
  rotation 19 hour
  tilt 31 deg
  insolation 0.95                     # in units of Earth's; or `distance 0.9 AU`
  star temperature 5480 K             # the host, for the habitable-zone limits

  interior {
    core   alloy    28 percent        # iron with light elements
    mantle silicate 64 percent        # olivine over perovskite
    ocean  water    rest              # whatever mass is left
    rigidity 70 GPa                   # optional: the tidal stiffness
    potential temperature 1700 K      # optional: the mantle adiabat
  }

  atmosphere {
    pressure 1.8 bar
    N2 74 percent; O2 18 percent; Ar 1 percent; CO2 0.6 percent
    greenhouse 1.1                    # grey optical depth, or `temperature 295 K`
    lapse 6.5 K/km                    # optional: otherwise the dry adiabat g/cp
    clouds 55 percent
    exosphere 1000 K                  # optional, for Jeans escape
  }

  surface {
    albedo 0.32
    ocean 92 percent
    magnetic field 0.45 gauss
    color "#7a8a55"; sea color "#1f4f8a"
  }
}
report planet Thalassa
```

### Planet properties

| property | meaning |
|---|---|
| `mass` | required (unless a preset or the archive supplies it) |
| `radius` | an *observed* radius: reported against the model, and the target for a `fit` layer |
| `rotation`, `tilt` | sidereal period (negative for retrograde) and obliquity; rotation sets J2 and the flattening |
| `insolation` | stellar flux, as a plain multiple of Earth's (`1`) or in `W/m^2` / `Searth` |
| `distance` | orbital distance; turns the host's luminosity into insolation |
| `star temperature` / `luminosity` / `radius` | the host star (default: the Sun) |
| `albedo`, `color` | Bond albedo and surface colour (also settable in `surface`) |
| `preset NAME` | start from a Solar System model: `earth venus mars mercury moon titan jupiter saturn uranus neptune`. A planet *named* after one of these starts from it automatically |
| `from archive "TRAPPIST-1 e"` | start from the NASA Exoplanet Archive: mass, radius, orbit and host |

Anything written after a preset or archive entry overrides it:
`planet Mars { tilt 60 deg }` is Mars with a different obliquity.

### `interior { }`

Each layer is `NAME MATERIAL FRACTION [light F]`, innermost first. The fraction
is of the planet's mass; one layer may be `rest` (whatever is left), and one
may be `fit` — solved for so the model reproduces the observed `radius`.

| material | equation of state |
|---|---|
| `iron` | ε-iron, Seager et al. (2007) |
| `alloy` (also `core`) | iron with 5% light elements — what real cores are |
| `silicate` (`rock`, `mantle`) | olivine (3rd-order Birch–Murnaghan) above 23.8 GPa, perovskite below |
| `perovskite` | MgSiO₃ perovskite throughout |
| `water` (`ice`, `ocean`) | ice VII / water, Seager et al. (2007) |
| `hhe` (`hydrogen`, `gas`, `envelope`) | H/He, an n = 1 polytrope calibrated to Jupiter and scaled with the 1-bar temperature |

`light 12 percent` makes a layer 12% less dense — sulphur and oxygen in a core
(Mars needs about that). `rigidity`, `potential temperature` and `boundary
jump` (the temperature step across each layer boundary, default 1000 K) are
optional. With no `interior` at all, a planet is Earth-like; given only a mass
and a radius, IBScript tries rock, then a water world, then a gas envelope,
and fits whichever reproduces the radius.

### `atmosphere { }`

Gases are listed by formula with any amount (they are normalised): `N2 O2 Ar
CO2 H2O CH4 H2 He H NH3 SO2 CO O3 N2O H2S HCN Ne Kr Xe Na K` — `gas X 3 percent` also works. You
need a `pressure`; the surface temperature comes from `greenhouse` (a grey
optical depth; Earth ≈ 0.83) or is given directly with `temperature`. For a
giant, `pressure` is the reference level (1 bar by default) and its
temperature defaults to the equilibrium temperature plus the heat of
formation.

### `surface { }`

`albedo`, `ocean` (fraction covered), `magnetic field` (equatorial, in
`gauss`, `uT`, `nT` or `tesla`), `color`, `sea color`, `temperature`.

### Using a model in a system

```ibscript
system "Pelagia" {
  body Pelagia  { mass 0.92 Msun; luminosity 0.78 Lsun; temperature 5480 K }
  body Thalassa { model Thalassa; orbit Pelagia { a 0.93 AU } }
  body Ember {                                  # or design it right here
    mass 0.3 Mearth; rotation 400 hour
    orbit Pelagia { a 0.31 AU }
    interior { core iron 45 percent; mantle silicate rest }
    atmosphere { pressure 0.02 bar; CO2 96 percent; N2 4 percent }
  }
}
```

A body with `model NAME`, or with its own `interior`/`atmosphere`/`surface`
blocks, is solved where it stands: its insolation comes from the brightest
star in the system at its actual distance, and the model's **radius, J2, k2,
tidal Q and moment of inertia** become the body's — so J2 precession and
equilibrium tides need no extra typing. Properties written on the body itself
(`radius`, `j2`, `k2`, `q`, ...) still win. The model also sets the renderer:
the ocean fraction floods the terrain, the ice caps start at the computed ice
line, cloud cover and sky colour follow the atmosphere, and a surface above
~900 K glows.

### Reports, plots and functions

```ibscript
report planet Thalassa, Ember
plot interior of Thalassa into "interior.svg"      # density, pressure, g, T vs radius
plot structure of Thalassa into "cutaway.svg"      # layers to scale, annotated
plot atmosphere of Thalassa, Ember into "air.svg"  # T-P profiles
plot mass radius of Thalassa into "mr.svg" with archive
view planet Thalassa into "globe.html"             # the interactive renderer
print gravity_of("Thalassa") in m/s^2, density_of("Thalassa") in g/cm^3
```

`plot mass radius` draws composition curves (pure iron, Earth-like, rock, 50%
water, water) from the same solver; `with archive` adds every planet in the
NASA archive with a measured mass and radius (cached after the first run).

The functions `radius_of`, `gravity_of`, `density_of`, `escape_speed_of`,
`surface_temperature_of`, `equilibrium_temperature_of`, `central_pressure_of`,
`central_temperature_of`, `core_radius_of`, `scale_height_of`,
`insolation_of`, `j2_of`, `k2_of` and `inertia_of` take a planet name in
quotes and return a quantity, so a `for` sweep can `collect` them.

---

## `star` and `population` — stellar objects

### A single star

```ibscript
star Vega { mass 2.135 Msun; age 455 Myr }
star Sirius { preset sirius }
```

| property | meaning |
|---|---|
| `mass` | required unless a preset supplies it |
| `age` | used by `report star` and drawn along `plot evolution` |
| `preset` | `sun proxima sirius vega rigel betelgeuse alpha_centauri_a alpha_centauri_b` |

### A population

```ibscript
population Pleiades {
  count 250
  imf kroupa between 0.15 Msun and 40 Msun
  profile plummer radius 1.2 pc
  age 120 Myr
  seed 20260912
}
```

| property | meaning |
|---|---|
| `count N` | number of stars (aliases `n`, `stars`, `number`) |
| `imf NAME [between LO and HI] [slope S]` | `kroupa` (default), `salpeter`, `chabrier`, `flat` |
| `profile NAME [radius R]` | `plummer` or `uniform`; without a radius every star sits at the origin |
| `radius R` | same as the profile radius |
| `age T` | used for the HR diagram and the phase census |
| `seed N` | makes the draw reproducible |
| `at (x, y, z)` | move the whole population there |
| `velocity (vx, vy, vz)` | give the whole population a bulk velocity, e.g. to put a cluster on a galactic orbit |

Feed it to the integrator with `system "..." { from population Pleiades }`.
Each star becomes a body named `Pleiades_001`, `Pleiades_002`, … coloured by
effective temperature.

---

## `observer` — where you are standing

```ibscript
observer {
  toward (0, 0, 1)     # line of sight; the default
  inclination 87 deg   # alternative: tilt the line of sight off +z
  u1 0.39              # quadratic limb darkening
  u2 0.26
  distance 40 pc       # recorded, not yet used in the geometry
}
```

`toward` is the direction from the system to you. With `u1 = u2 = 0` the star is
a uniform disk and transit depths are exactly the area ratio; with limb
darkening the overlap is integrated numerically.

---

## `simulate` — integrating

```ibscript
simulate 12 yr step 0.5 day using yoshida sample 2 day
simulate 1.5 Myr step 500 yr using leapfrog softening 2000 AU
simulate system Pleiades 10 Myr step 1000 yr
```

| clause | meaning |
|---|---|
| *(duration)* | required, first |
| `step DT` | time step. Omitted, it defaults to duration/20000 and says so |
| `using NAME` | see the table below |
| `sample DT` | how often to store a snapshot. Default: about 4000 snapshots over the run |
| `softening L` | Plummer softening, for clusters where close passes would otherwise blow up |
| `system NAME` | simulate a named system rather than the most recent one |
| `tolerance 1e-12` | for `bs` and `dp54`: the accuracy to hold, instead of a fixed step |
| `collisions` | merge bodies that touch, conserving mass and momentum |
| `tree` + `theta 0.5` | Barnes–Hut gravity instead of direct summation |
| `relativity` | 1PN correction for this run only |
| `checkpoint "run.ckpt" every 1 Myr` | save the state periodically; the file is replaced atomically, so a kill mid-write cannot corrupt it |
| `resume` | if that checkpoint exists, start from it and integrate only what is left |

Which integrator? `leapfrog` and `yoshida` are symplectic: their energy error
oscillates but does not grow, which is what you want for long orbital runs.
`rk4` is more accurate per step over short spans but drifts secularly.
`euler` is there to show you why the others exist — `examples/06_integrators.ibs`
runs the same eccentric orbit through all four.

After the run, `simulate` prints a one-line summary and warns if the energy
drifted by more than 0.1%.

---

## `record` — writing numbers out

```ibscript
record Earth.position every 5 day into "traj.csv"
record Earth.position, Mars.velocity, energy every 0.1 yr into "mixed.csv"
record all positions every 1 yr into "everything.csv"
record Mercury.elements every 30 day into "elements.csv"
```

The first column is always time. Values are written in the system's display
units, and each header says which.

| target | columns |
|---|---|
| `X.position` | `X.x`, `X.y`, `X.z` |
| `X.velocity` | `X.vx`, `X.vy`, `X.vz` |
| `X.x` / `X.y` / `X.z` | one component |
| `X.speed` | \|v\| |
| `X.distance` | \|r\| from the origin |
| `X.elements` | `a`, `e`, `i`, `node`, `peri`, `anomaly` about the most massive other body |
| `all positions` / `all.velocity` / … | that field for every body |
| `energy` | total energy |
| `momentum` | `px`, `py`, `pz` |
| `angular momentum` | `Lx`, `Ly`, `Lz` |

`every` selects from the stored snapshots. Asking for finer spacing than the run
stored prints a note telling you to add `sample` to the `simulate` statement.

---

## `observe` — measuring what you would see

Each `observe` writes an optional CSV *and* keeps the result for `plot` and
`report`.

```ibscript
observe transits into "transits.csv"
observe transits of Planet_b across Star
observe light curve into "lc.csv"
observe radial velocity of Star into "rv.csv"
observe sky track of Mars from Earth into "sky.csv"
observe separation of Mars, Sun from Earth into "elongation.csv"
```

| form | produces | needs |
|---|---|---|
| `observe transits [of P...] [across S]` | one row per transit: mid-time, duration, depth, impact parameter | radii on both bodies |
| `observe light curve [of P...] [across S]` | normalised flux against time | radii; uses the observer's limb darkening |
| `observe radial velocity [of BODY]` | line-of-sight velocity in m/s, relative to the barycentre, positive = receding | — |
| `observe sky track of TARGET [from BODY]` | longitude, latitude and distance seen from another body | — |
| `observe separation of A, B from OBSERVER` | angular separation in degrees | — |
| `observe periodogram [of BODY]` | Lomb–Scargle search of the radial velocities, with a false-alarm probability | — |
| `observe transit timing [of P...]` | fits T(n) = T₀ + nP to the transits and reports the O−C residuals — the variations caused by the other planets | radii |

Defaults: the star is the most massive body, the planets are everything else.

---

## `plot`, `animate` and `view` — figures and 3D scenes

```ibscript
plot orbits into "orbits.svg" title "Twelve years" projection xy
plot energy into "energy.svg"
plot separation of Earth, Mars into "sep.svg"
plot light curve into "lc.svg"
plot radial velocity into "rv.svg"
plot sky into "retrograde.svg"
plot hr diagram of Pleiades into "hr.svg"
plot mass function of Pleiades into "imf.svg"
plot cluster of Pleiades into "xy.svg"
plot evolution of Sun, Rigel into "tracks.svg" until 13 Gyr

plot eccentricity of Planet into "e.svg"
plot inclination of Planet into "i.svg"
plot node of Satellite into "node.svg"

plot orbits into "scene.svg" projection 3d azimuth 55 deg elevation 24 deg
animate orbits into "movie.svg" frames 400
animate orbits into "movie3d.svg" projection 3d frames 300
view orbits into "scene.html" trail 400
```

| kind | aliases | source |
|---|---|---|
| `orbits` | `orbit`, `trajectory` | last `simulate` |
| `energy` | | last `simulate` |
| `separation` | `distance` | last `simulate`; two subjects gives their separation, more gives each one's distance from the origin |
| `speed` | | last `simulate` |
| `light curve` | `lightcurve` | last `observe light curve` |
| `radial velocity` | `rv` | last `observe radial velocity` |
| `sky` | `sky track` | last `observe sky track` |
| `hr diagram` | `hr` | a `population` |
| `mass function` | `imf` | a `population` |
| `cluster` | | a `population` |
| `evolution` | `track` | one or more `star`s |
| `megno` | `chaos` | last `report chaos` |
| `periodogram` | `power` | last `observe periodogram` |
| `rotation curve` | `rotation` | the system's `potential`s |
| `ttv` | | last `observe transit timing` |
| `semimajor` | `a` | osculating element against time |
| `eccentricity` | `ecc` | osculating element against time |
| `inclination` | | osculating element against time |
| `node` | | longitude of the ascending node, unwrapped so precession is a straight line |
| `periapsis` | | argument of periapsis, unwrapped |

Options: `title "..."`, `projection xy|xz|yz|3d`, `width N`, `height N`,
`until T` (evolution), `limit N` (mass-function bins). `animate` also takes
`frames N`.

### Three dimensions

`projection 3d` (also spelled `xyz` or `perspective`) swaps the flat axes for a
real perspective camera, with a floor grid, ground shadows, drop lines and a
corner axis triad so a projected curve reads unambiguously as 3D. It works on
`plot orbits`, `plot cluster` and `animate orbits`.

| option | meaning |
|---|---|
| `azimuth A` | camera bearing around z, default `45 deg` |
| `elevation A` | camera height above the x–y plane, default `25 deg`, clamped to ±89° |
| `zoom Z` | 1 fits the scene; larger moves in |
| `style dark` \| `light` | default `dark` |

### `view` — the real-time renderer

`view` writes a **self-contained interactive scene**: one HTML file holding the
trajectory and a WebGL2 renderer.

```ibscript
view orbits into "scene.html" trail 900
view cluster of Pleiades into "cluster.html"
```

Bodies are **ray-traced sphere impostors**, so they are perfectly round at any
zoom, with:

- **real surface maps** for the Sun, Mercury, Venus, Earth, the Moon, Mars,
  Jupiter, Saturn, Uranus and Neptune, sampled in each body's own IAU frame and
  converted from sRGB to linear before lighting (see `docs/DATA.md`)
- **5,080 real stars** to V = 6.0 from the Yale Bright Star Catalogue with their
  real colours, the 89 IAU constellation figures, 68 named stars, and the Milky
  Way on its true galactic pole
- procedurally generated surfaces, for anything without a map, per `appearance` — continents, oceans,
  coastal shallows and polar caps on rocky worlds; zonal cloud bands and storms
  on gas giants; cratered regoliths on moons; granulation, limb darkening and
  starspots on stars
- **cloud decks** whose coverage follows the body's `atmosphere`
- **atmospheric scattering**: a blue limb on the day side warming to orange at
  the terminator, and a halo outside the disc
- **ring systems** with banding, the planet's shadow falling across them, and
  their shadow falling back on the planet
- **eclipse shadows** — every body tests the light path against every other, so
  moons really do darken when they pass into a planet's shadow
- **axial tilt and rotation** from `tilt` and `rotation`, so surfaces turn
- a procedural **starfield and Milky Way**, and additive glare for stars
- **auto-exposure**, like a camera. Saturn genuinely receives 1/90 of Earth's
  sunlight; without this it would render nearly black. The readout shows the
  factor being applied, and the exposure slider multiplies it.

Scale is handled the way it actually works in space: at **true scale** (the
default) anything under a couple of pixels is drawn as a point of *reflected
sunlight*, with a brightness computed from the body's albedo, size and distance
— which is exactly what a planet looks like from across a solar system. Zoom in
and the globe takes over seamlessly. The size slider exaggerates small bodies
along a power curve if you would rather have an orrery.

Controls: drag to orbit, wheel to zoom, space to pause, arrow keys to step,
a focus selector to fly to any body, toggles for orbits, labels, stars and
constellations, and sliders for time, exaggeration and exposure. A view can be linked to with a URL fragment:

    scene.html#focus=Saturn&frame=300&dist=5&el=14&play=0

It takes the same camera options as `projection 3d`, plus `trail N` and
`frames N` (frames are subsampled automatically to keep the file reasonable).
Everything is offline — no network, no libraries. It needs WebGL2, and says so
plainly if the browser will not provide it.

**File formats.** `.svg` always works — IBScript has its own renderer and no
dependencies. `.png`, `.pdf`, `.jpg` go through matplotlib if it is installed,
and produce a clear error if it is not. `animate` writes an animated SVG that
plays in any browser; `view` writes `.html`.

---

## `report` — printing to the terminal

```ibscript
report summary
report energy drift
report momentum
report elements of Earth, Mars
report elements of Earth at 3 yr
report inclinations
report transits
report star
report star Sun at 11 Gyr
report population Pleiades
report planet Thalassa
report observer
```

| report | shows |
|---|---|
| `summary` | the bodies, their state, and a line about the last run |
| `energy drift` / `energy` | initial, final, worst-case and final relative energy error |
| `momentum` | linear and angular momentum, and how much the latter moved |
| `elements [of ...] [at T]` | osculating elements about each body's primary |
| `inclinations` | inclination, node and orbit-normal vector per body, plus the pairwise mutual-inclination matrix |
| `chaos [over T] [step DT]` | MEGNO and the Lyapunov time, from the linearised equations (aliases `megno`, `lyapunov`) |
| `resonances` | integer period commensurabilities, with the resonant argument's libration amplitude |
| `stability` | Hill separations and the Laskar–Petit AMD criterion for each neighbouring pair |
| `cluster` | virial ratio, Lagrangian radii, mass segregation, unbound fraction, relaxation time |
| `tides` | spin period and its drift; orbit-averaged da/dt and de/dt (Hut 1981) with their timescales for the tide raised on each body, beside the drift measured in the run |
| `planet [NAMES]` | a modelled planet: bulk properties, the layer table, centre, C/MR², k2, J2, energy balance, atmosphere structure and escape, ice caps, magnetosphere, habitable zone |
| `forces` | what is actually in the force model, and the integrator's step statistics |
| `transits` | the table from the last `observe transits` |
| `star [NAMES] [at AGE]` | mass, phase, L, R, Teff, spectral type, main-sequence lifetime |
| `population [NAME]` | mass function statistics, phase census, turn-off mass, half-mass radius, crossing and relaxation times |
| `observer` | the current line of sight and limb darkening |

---

## `for` and `collect` — parameter sweeps

A stability map is the same run repeated across a grid of initial conditions,
so that is what `for` does. `collect` appends one row per iteration to a CSV.

```ibscript
for a = 1.12 AU to 1.60 AU in 25 steps {
  system "trial" {
    body Star  { mass 1 Msun }
    body Inner { mass 1e-3 Msun; orbit Star { a 1.0 AU; e 0.02 } }
    body Outer { mass 1e-3 Msun; orbit Star { a a; e 0.02; anomaly 40 deg } }
  }
  simulate 3000 yr step 1 day using whfast
  collect a as "a_outer", survived(), max_e("Inner"), drift() into "map.csv"
}
```

Three forms of range, and `scan` and `sweep` are accepted as synonyms of `for`:

```ibscript
for a = 1 AU to 2 AU in 20 steps { ... }
for a = 1 AU to 2 AU step 0.05 AU { ... }
for m in 1 Mearth, 10 Mearth, 1 Mjup   { ... }
```

Add `parallel N` and the trials run in N processes. They are independent, so it
is close to linear in the number of cores, and the rows come out in the same
order with the same values as a serial run:

```ibscript
for a = 1.1 AU to 1.6 AU in 200 steps parallel 8 { ... }
```

Output inside a sweep is suppressed so it does not drown you — only `print`,
the sweep header and the final tally come through. A run that blows up (a close
encounter under `whfast`, say) is still written as a row, marked as not
surviving, so the map has no holes in it.

### Measuring a run

These functions read whatever the last `simulate` produced, which is what makes
a `collect` row worth having:

| function | gives |
|---|---|
| `drift()` | worst relative energy error |
| `survived()` | 1 if nothing merged, was ejected, or moved far from where it started |
| `max_e(N)`, `min_e(N)`, `final_e(N)` | eccentricity extremes of body N over the run |
| `max_a(N)`, `min_a(N)`, `final_a(N)` | semi-major axis extremes |
| `max_i(N)`, `final_i(N)` | inclination extremes |
| `min_separation(A, B)`, `max_separation(A, B)` | closest and furthest approach |
| `megno()`, `lyapunov_time()` | after a `report chaos` |
| `steps()`, `evaluations()`, `wall()` | how much work the integrator did |

## `let` and `print`

```ibscript
let P = 4 day
let v_esc = sqrt(2 * g_const * 1 Msun / 1 AU)
print "escape velocity:", v_esc
print "the Sun lives", ms_lifetime(1 Msun)
```

`let` (also spelled `set` or `define`) binds a name to any value — number,
quantity or vector. `print` (also `say`) writes them out with their units;
`in UNIT` shows a value in the unit you want:

```ibscript
print v_esc in km/s, 1 AU in km
```

---

## Reference tables

### Units

| dimension | units |
|---|---|
| length | `m cm km AU Rsun Rearth Rjup pc kpc Mpc ly` |
| mass | `kg g Msun Mearth Mjup Mmoon` |
| time | `s min h day yr kyr Myr Gyr` |
| angle | `rad deg arcmin arcsec mas turn` |
| temperature | `K` |
| luminosity | `Lsun W` |
| pressure | `Pa hPa kPa MPa GPa TPa bar mbar atm` |
| flux | `Searth`, or compounds like `W/m^2` |
| magnetic field | `gauss mG tesla mT uT nT` |
| plain | `percent ppm` |

Common plurals and spellings are accepted (`meters`, `days`, `years`, `parsec`,
`solar_mass`, `degrees`). Internally everything is AU, Msun, yr, rad, K — which
is why the energy columns are labelled `Msun AU^2/yr^2`.

### Presets

**Bodies:** `sun mercury venus earth mars jupiter saturn uranus neptune pluto
moon ceres halley` — J2000 mean elements, masses and radii, plus rotation
period, axial tilt, ring geometry, atmosphere depth and surface colours for the
renderer.

**Stars:** `sun proxima sirius vega rigel betelgeuse alpha_centauri_a
alpha_centauri_b`.

### Integrators

| name | order | symplectic | force evaluations per step |
|---|---|---|---|
| `euler` | 1 | yes (semi-implicit) | 1 |
| `leapfrog` | 2 | yes | 1 |
| `yoshida` | 4 | yes | 3 |
| `pefrl` | 4 | yes | 4 |
| `rk4` | 4 | no | 4 |

### Physical model

- `docs/PHYSICS.md` lists every force, every integrator and the analytic or
  published result each one is checked against.
- Gravity is exact direct summation, O(N²) per step, optionally Plummer-softened,
  in three dimensions throughout — positions, velocities and every orbital
  element are full 3-vectors, never a projected plane.
- Oblateness enters through the J2 zonal term with an arbitrary spin pole,
  reaction included, so nodal regression and apsidal precession come out right.
- The force loop picks its own backend: pure Python below 12 bodies (where
  NumPy's array overhead loses to a handful of pairs) and NumPy above it.
- Surface maps, star positions, orbits, rotation poles and rates all come from
  published catalogues; `docs/DATA.md` lists every source and licence. Clouds,
  the Milky Way's dust structure and the surfaces of bodies with no map are
  procedural.
- Orbital elements use the standard osculating definitions with
  `mu = G(M_primary + m)`.
- Transit depths are exact circle overlap for a uniform disk; limb-darkened
  depths integrate a quadratic law over the planet's disk.
- Radial velocities are relative to the system barycentre, positive for
  recession.
- **Stellar structure and evolution are analytic approximations** — a broken
  power-law main sequence, a parametrised giant branch and standard remnant
  prescriptions. Right shape, wrong third digit. Every report that uses them
  says so.
