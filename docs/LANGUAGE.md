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
- [`fn` — your own functions](#fn--your-own-functions)
- [`if` — conditions](#if--conditions)
- [`include` — sharing definitions between scripts](#include--sharing-definitions-between-scripts)
- [`assert` — checks that stop the run](#assert--checks-that-stop-the-run)
- [Text and formatting](#text-and-formatting)
- [Lists](#lists)
- [Randomness and Monte Carlo](#randomness-and-monte-carlo)
- [`fit` — fitting a model to data](#fit--fitting-a-model-to-data)
- [Reference tables](#reference-tables)

---

## Shape of a program

A program is a list of statements, one per line. Newlines and `;` both separate
statements; inside `{ }` blocks, `,` works too. Comments are `#` or `//` to the
end of the line, or `/* ... */` across lines. Nothing is indentation-sensitive.

A statement may continue onto the next line when that line begins with one of
its own clause words — `into`, `every`, `title`, `of`, `projection` and so on
for `record`, `plot`, `animate`, `view`, `observe`, `report` and `collect`, and
`step`, `using`, `until` and the rest for `simulate`:

```ibscript
plot heatmap x a_outer y e_outer value survival_yr log
  title "Years until the planets meet"
  into "map.svg"
```

A line that begins with a statement word (`plot`, `let`, `if`...) always starts
a new statement. A `\` at the end of a line joins it to the next one anywhere.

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
parentheses. Comparisons give 1 or 0, and combine with `and`, `or` and `not`
(or `&&`, `||`, `!`), which short-circuit: `0 and drift() > 1` never asks for
`drift()`. Any non-zero number counts as true. A bare unit name in an expression means one of that unit, so
`2 * pi * AU/yr` is a velocity.

**Constants:** `pi`, `tau`, `e`, `origin` (the zero vector), `g_const`,
`c_light`.

**Functions:** `sqrt abs mag norm dot cross sin cos tan asin acos atan atan2
deg rad exp log log10 min max round vec period_of ms_luminosity ms_lifetime`,
plus `if(cond, a, b)`, which evaluates only the branch it picks, and
`angular(L)`, the angle a length subtends at the observer's `distance`. The
functions that measure a simulation are listed under
[Measuring a run](#measuring-a-run), and you can write your own with
[`fn`](#fn--your-own-functions).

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
| `relativity` | switch on the 1PN correction between the dominant mass and each body |
| `gravitational_waves` | 2.5PN radiation reaction between every pair of bodies with mass: binaries shrink and circularise as gravitational waves carry energy off. See [Strong gravity](#strong-gravity-inspirals-and-frame-dragging) |
| `frame_dragging` | Lense–Thirring dragging about every spinning body with a `rotation` and `radius` (a body with `kerr` drags without it) |
| `potential NAME { ... }` | add a smooth external field; see below. Declaring one moves the default frame to `origin` |
| `ephemeris horizons at "2026-01-01"` | fetch real state vectors from JPL Horizons for that instant and use them as the initial conditions (`now` for today). Cached in `~/.cache/ibscript`; falls back to the mean elements, with a warning, if JPL is unreachable and nothing is cached |
| `epoch "2026-12-06 14:30 UTC"` | the date at t = 0 (or `epoch now`). Catalogue planets and the Moon are put where they were then, and the Earth is turned to that day's sidereal time; see [Dates and satellites](#dates-and-satellites). Without one, the epoch is J2000 |
| `gas_disc { ... }` | a protoplanetary gas disc: migration, damping and gas drag; see [Gas discs](#gas-discs) |
| `from population NAME` | fill the system with the stars of a `population` (see below) |
| `from archive "TRAPPIST-1"` | build the host star and every confirmed planet from the NASA Exoplanet Archive; cached, and it tells you which values it had to fill in. Add `with uncertainties` to draw them from their error bars in each `repeat` trial |

If any body is `fixed`, the frame becomes `origin` automatically.

### Body properties

Properties may appear in any order, separated by `;`, `,` or newlines.

| property | meaning |
|---|---|
| `mass 1 Msun` | required unless a preset supplies it |
| `radius 1 Rsun` | needed for transits and light curves; also sizes the dot in animations |
| `at (x, y, z)` | position (aliases: `position`, `pos`) |
| `velocity (vx, vy, vz)` | velocity (aliases: `v`, `vel`) |
| `velocity circular around Sun` | the speed that makes the current position a circular orbit; `around A + B` uses the centre of mass of A and B |
| `orbit Sun { ... }` | place the body by orbital elements relative to an already-declared body; `orbit A + B { ... }` (or `A and B`) orbits the centre of mass of several, as a planet circles a binary star |
| `preset earth` | load a catalogue body (see [presets](#presets)); explicit properties still win |
| `color "#ff8800"` | or a name: red, blue, green, orange, yellow, purple, grey, white, black, cyan, pink |
| `fixed` | hold the body still (an anchored central mass) |
| `j2 1.08263e-3` | oblateness coefficient (alias `oblateness`); needs `radius`, and drags other orbits' nodes around the pole |
| `beta 0.05` | ratio of radiation force to gravity, which brings Poynting–Robertson drag with it (alias `radiation`) |
| `age 4.6 Gyr` | the star evolves through the run on its track; `mass` is then its birth mass. See [Evolving stars](#evolving-stars) |
| `A1`, `A2`, `A3` | a comet's non-gravitational parameters (radial, transverse, normal), as JPL publishes them, e.g. `A2 1.5e-10 AU/day^2`. See [Comets and asteroids](#comets-and-asteroids) |
| `yarkovsky -284 m/yr` | an asteroid's Yarkovsky drift in semi-major axis; or its `A2` as an acceleration (`yarkovsky -4.6e-14 AU/day^2`) |
| `k2 0.299` | tidal Love number; with a `q` or a `tidal_lag` it raises equilibrium tides (alias `love`) |
| `q 12` | tidal quality factor (alias `quality`). Or give `tidal_lag 600 s` for a constant time lag |
| `inertia 0.3307` | moment-of-inertia factor, I = α m R², which sets how fast the spin responds (alias `moment`) |
| `j3` … `j6` | higher zonal harmonics, unnormalised and referred to the body's `radius`; `j3` makes a field pear-shaped, north against south |
| `c22`, `s22` | the sectoral harmonic: the equator is an ellipse, not a circle. It turns with the body's `rotation` from its prime meridian |
| `gravity earth` | load a published field — `earth` (EGM2008, J2–J6, C22, S22), `moon` (GRAIL), `mars` (GMM-3), `jupiter` (Juno), `saturn` (Cassini) — rescaled to the body's `radius`, which must come first. Explicit `j2`… after it still win |
| `clones 100` | add 100 massless copies, `Name_1`…, each with its own draw of every `x +- sigma` in the body. See [Measured values](#measured-values-x---sigma) |
| `kerr 0.9` | a black hole's dimensionless spin χ = Jc / (GM²), 0 to 1, about its `pole`; it drags the frames round it (aliases `chi`, `spin_parameter`) |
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
| `area 4 m^2` | a spacecraft's cross-section, for drag and radiation pressure (alias `cross_section`) |
| `drag_coefficient 2.2` | C_D; 2.2 if left out, the usual value for a satellite (alias `cd`) |
| `reflectivity 1.3` | radiation-pressure coefficient C_R, from 1 (absorbs everything) to 2 (a mirror); with an `area`, sunlight pushes the body and planets shade it (alias `cr`) |
| `tle "1 25544U ..." "2 25544 ..."` | place a satellite from a two-line element set (or `tle file "stations.txt" [entry "ISS (ZARYA)" \| entry 25544]`); see [Dates and satellites](#dates-and-satellites) |
| `flattening 0.00335` | (equatorial − polar) / equatorial radius; altitude and latitude are then measured over the ellipsoid. The Earth (WGS84), Mars and the giant planets have theirs |
| `dry_mass 600 kg` | an engine stops when the body's mass falls to this (alias `dry`) |
| `air_density earth` | the atmosphere that drags on anything with an `area`: `earth` (tabulated to 1000 km), `mars`, `venus`, `titan`, `none`, or `air_density 1.2 kg/m^3 scale 8.5 km` for an exponential. Presets of those planets bring theirs; the air turns with the planet's `rotation` |

A body whose name matches a catalogue entry (`body Earth { }`) picks up that
preset automatically. Anything you write explicitly overrides it.

### Orbital elements

Inside `orbit Parent { ... }`:

| element | aliases | notes |
|---|---|---|
| `a` | `semimajor`, `sma`, `axis` | semi-major axis |
| `period` | `p` | use instead of `a` |
| `q` | `periapsis_distance` | use instead of `a`, with `e`; the only choice for `e 1` |
| `apo` | `apoapsis` | use instead of `a`, with `e` |
| `e` | `eccentricity`, `ecc` | 0 by default; `e 1` is a parabola, `e > 1` a hyperbola |
| `i` | `inc`, `inclination` | measured from the *x–y plane*, which is the plane of the sky |
| `node` | `raan` | longitude of the ascending node |
| `periapsis` | `peri`, `omega`, `argument` | argument of periapsis |
| `anomaly` | `M`, `mean_anomaly` | mean anomaly at t = 0 |
| `true_anomaly` | `nu` | use instead of `anomaly` |
| `phase` | | fraction of an orbit, 0 to 1 — sugar for `anomaly` |
| `since_periapsis` | `tp`, `time_from_periapsis` | where the body is that long after periapsis; negative means still on its way in. Use instead of `anomaly`; works for any `e` |

`mu = G(M_parent + m_body)`, so the elements are the usual osculating ones.

**Orbiting more than one body.** `orbit A + B { ... }` places the body about
the centre of mass of A and B, with `mu = G(M_A + M_B + m_body)`: the Jacobi
elements a planet around a binary star is described by.

```ibscript
body B { mass 0.2 Msun; orbit A { period 41.08 day; e 0.16 } }
body Planet { mass 0.33 Mjup; orbit A + B { period 228.8 day } }
```

**Reports measure from the declared parent.** `report elements`, `report
inclinations`, `plot eccentricity` and the other element plots, `record
X.elements` and the one-body `semimajor(X)`-style functions measure a body's
orbit from what it was declared to orbit (with `orbit` or `velocity circular
around`), so a moon is reported about its planet and a circumbinary planet
about the pair. A body placed by explicit vectors is measured from the
heaviest other body, as before.

The osculating elements of a planet around a binary are not constant even
when nothing is wrong: the pair is not a point mass, so a and e oscillate on
the binary's period and the orbit precesses. Published elements of such
planets are averages or fits, and a run started from them will not report
them back exactly.

**Unbound orbits.** A hyperbola takes `a` (either sign) or `q` with `e > 1`. A
parabola, `e 1`, has no semi-major axis, so it takes `q`; its `anomaly` is the
parabolic mean anomaly of Barker's equation, √(μ/2q³)·(t − T). For flybys,
`since_periapsis` is usually what you want:

```ibscript
body Comet { mass 0; orbit Sun { e 1; q 0.3 AU; i 40; since_periapsis -60 day } }
```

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

### Beyond J2

`j3` to `j6`, `c22` and `s22`, or a whole published field with `gravity earth`,
add the next terms of the expansion:

    Φ = −GM/r [ 1 − Σₙ Jₙ (R/r)ⁿ Pₙ(r̂·p̂) ] − 3GMR²/r⁵ [ C22 (x′² − y′²) + 2 S22 x′y′ ]

where x′, y′ are measured in the body's own turning frame. The zonal terms
matter for frozen orbits and for how fast a low lunar orbit crashes; C22 is
why a geostationary satellite drifts toward 75° E or 105° W unless it burns
fuel to stay put.

```
body Earth { preset earth; gravity earth }
body Moon  { preset moon;  gravity moon }
```

The reaction acts back on the body that owns the field, and the energy goes
into `report energy`.

### Templates

A template is a system with parameters. Define it once, then build it as often
as you like, typically once per sweep trial:

```ibscript
system template Pair(a2: length, e2: number) {
  body Star  { mass 1 Msun }
  body Inner { mass 1 Mjup; orbit Star { a 1 AU; e 0.05 } }
  body Outer { mass 1 Mjup; orbit Star { a a2; e e2 } }
}

for a = 2 AU to 4 AU in 20 steps {
  system Pair(a, 0.1)
  simulate 1e4 yr using hybrid
  collect a, survived() into "pairs.csv"
}
```

`system template` defines a template and builds nothing. `system Pair(...)` builds
one; its name is the template's. Parameters may name their kind, as for
[functions](#saying-what-a-function-takes), and are visible only inside the
template.

A block after the arguments adds to what the template builds. A body with the
same name as one of the template's replaces it, and any other body is added
after the template's own:

```ibscript
system Pair(3 AU, 0) {
  body Moon  { mass 1e-8 Msun; orbit Outer { a 0.01 AU } }
  body Inner { mass 2 Mjup; orbit Star { a 0.5 AU } }   # replaces Inner
}
```

An error inside a template points at the template's line, and the hint names
the line that built it.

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
  distance 40 pc       # for angles on the sky: astrometry, imaging, angular()
}
```

`toward` is the direction from the system to you. With `u1 = u2 = 0` the star is
a uniform disk and transit depths are exactly the area ratio; with limb
darkening the overlap is integrated numerically.

`distance` turns lengths in the system into angles on your sky. It is what
`observe astrometry`, `observe separation` without `from`, and `angular()` use,
and `report observer` prints the scale (1 AU subtends 100 mas at 10 pc). The
system is treated as far away, so every body is seen along the same line of
sight.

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
| `tolerance 1e-12` | for `ias15`, `bs` and `dp54`: the accuracy to hold, instead of a fixed step |
| `collisions` | merge bodies that touch, conserving mass and momentum. `collisions bounce` and `collisions fragment` instead: see [Collisions](#collisions) |
| `tree` + `theta 0.5` | Barnes–Hut gravity instead of direct summation |
| `relativity` | 1PN correction for this run only |
| `checkpoint "run.ckpt" every 1 Myr` | save the state periodically; the file is replaced atomically, so a kill mid-write cannot corrupt it |
| `resume` | if that checkpoint exists, start from it and integrate only what is left |
| `until COND` | stop as soon as COND is true. Also spelled `stop when COND` |
| `checking every DT` | test the `until` condition at this interval instead of every step |

### Collisions

Bodies with a `radius` can touch. What happens then is up to the run:

```ibscript
simulate 10 kyr using ias15 collisions                       # merge (the default)
simulate 10 kyr using ias15 collisions bounce restitution 0.5
simulate 10 kyr using ias15 collisions fragment min_fragment 0.01 Mearth
```

- **`merge`**: the two become one body, keeping mass and momentum and adding
  volumes. Right for slow impacts and for anything where the details do not
  matter.
- **`bounce`**: hard spheres. The part of their relative velocity along the
  line of centres is reversed and multiplied by `restitution` (1, the default,
  is perfectly elastic; 0 a dead stop). A pair that keeps falling back onto
  itself, bouncing ever lower, comes to rest and is merged. For rubble,
  ring particles and billiards.
- **`fragment`**: what the impact speed, angle and mass ratio say would happen,
  from the scaling laws of Leinhardt & Stewart (2012) fitted to
  hydrodynamical simulations: a merger, a graze-and-merge, a **hit-and-run**
  (the target unharmed, the projectile perhaps stripped), **partial accretion**,
  **erosion**, or **super-catastrophic** disruption. Debris becomes fragments of
  at least `min_fragment` (default: a tenth of the projectile; at most 30 per
  impact), named after the target - `Earth_f1`, `Earth_f2`, ... - and thrown
  out a little faster than escape speed. Debris too light to follow stays on
  the largest remnant.

Every collision is listed after the run, with its outcome, the impact speed
in escape speeds, and what is left:

```
  collision at t = 0.00294 yr: Earth was eroded by Theia (Earth left with 2.37e-06 Msun, 30 fragments of 3.11e-08 Msun; impact speed 8.202 AU/yr = 4.1 v_esc)
```

Fragments are bodies like any other: `distance(Earth_f3, Earth)`,
`mass(Earth_f3)`, plots and `record` all see them. Before it was made, a
fragment sits on its parent and weighs nothing, so every snapshot still holds
every body. `collisions()` counts every event, bounces included.

### Stopping early

```ibscript
simulate 1 Myr step 2 day using hybrid
  until separation(Inner, Outer) < 0.05 AU or unbound(Outer)
```

The condition is checked after **every step**, so a fast close encounter cannot
slip between two checks, and the run ends on the first step where it holds.
That moment is kept as the last snapshot, the trajectory's length becomes the
time it stopped, and `simulate` says so. Inside the condition, the functions
that read the current state (`separation`, `distance`, `speed`, `eccentricity`,
`semimajor`, `inclination`, `bound`, `unbound`, `energy_error`, `collisions`,
`time`) see the system as it stands at that step. See
[Measuring a run](#measuring-a-run).

Evaluating the condition costs about as much as a step of a small WHFast run,
so for a few bodies it can nearly double the run time. If that matters, add
`checking every 10 day`: the condition is then tested at that interval instead.

In a sweep, `stop_time()` turns this into a time-to-instability map:

```ibscript
for a = 1.1 AU to 1.6 AU in 30 steps parallel 8 {
  system "trial" { ... }
  simulate 100 kyr step 1 day using hybrid until separation(Inner, Outer) < 0.05 AU
  collect a, stop_time(), stopped() into "instability.csv"
}
```

### Events: `on` blocks

An `on COND { ... }` clause runs its block at the step where the condition
becomes true. The run then carries on, so one simulation can note every close
approach, every periapsis passage or the moment an orbit opens up:

```ibscript
let passes = 0
simulate 100 yr step 1 day using leapfrog
  on distance(Comet) < 0.6 AU {
    let passes = passes + 1
    print "passage {passes}: inside 0.6 AU at t = {time():.2f}"
    collect time(), speed(Comet) into "perihelia.csv"
  }
  on unbound(Comet) once {
    print "ejected at {time()}"
    stop
  }
```

- A block fires each time its condition goes from false to true, not on every
  step while it stays true. A condition already true at the first check fires
  once there. `once` after the condition fires the block at most one time.
- Inside the block, the [current-state functions](#measuring-a-run) such as
  `time()` and `distance(A)` read the step being checked.
- A block may use `let`, `print`, `assert`, `if`, `collect`, `burn` (see
  [Changing a run](#changing-a-run)) and `stop`, which ends the run there just
  as `until` would. Statements that would start another run or write a file
  from the whole run (`simulate`, `system`, `record`, `plot` and so on) are
  refused before the run starts.
- A `simulate` may have any number of `on` clauses as well as an `until`.
  `checking every DT` spaces out the checks of all of them.
- Output printed by a block appears before the `simulated ...` summary line,
  because the run has not finished when it is printed.

### Changing a run

`continue DURATION` carries the last run on from where it ended. The new
snapshots are added to the same run, so `record`, `plot` and the measurement
functions see one run from the start:

```ibscript
simulate 1000 yr step 1 day using whfast
report summary
continue 9000 yr                      # same integrator, step and sampling
continue 100 yr using bs until separation(A, B) < 0.01 AU
```

Every clause `simulate` takes can be given again; anything left out keeps the
value of the run being continued. `extend` is a synonym. (There is no loop
`continue`: a bare `continue` inside a `for` is a syntax error that says so.)

`burn` changes a body's velocity, like an engine firing for an instant:

```ibscript
burn Probe 0.5 km/s prograde                 # along its velocity
burn Probe 0.2 km/s radial relative to Earth
burn Probe (0, 0, 1 km/s)                    # a vector: no direction word
```

| direction | along |
|---|---|
| `prograde` (the default), `retrograde` | the velocity relative to the reference body |
| `radial` (or `outward`), `inward` | the line from the reference body |
| `normal`, `antinormal` | the orbit's angular momentum |

The reference body is the most massive other body unless `relative to NAME`
says otherwise.

`set Body.velocity = VECTOR` and `set Body.position = VECTOR` replace the
value outright. Masses cannot be changed this way.

Where these apply depends on when they run:

- Before any `simulate`, they change the system as declared, so every run
  starts from the changed state.
- After a run, they change the state the run ended in, which is what `continue`
  starts from and what `eccentricity(Probe)` and the like now report. The
  system itself is unchanged, so a fresh `simulate` starts from the original
  state.
- Inside an `on` block, they change the run there and then, and the
  integration carries on from the new state:

```ibscript
simulate 2 day step 10 s
  on distance(Probe) > 42000 km once {
    burn Probe 1.4 km/s                     # circularise at apogee
  }
```

An instantaneous burn changes the energy on purpose, so `drift()` and
`energy_error()` measure from the last burn, not across it.

### Spacecraft: engines, air and sunlight

`thrust` fires an engine for a while instead of an instant. It carries the
last run on, like `continue`, with a constant force steered along one of the
`burn` directions:

```ibscript
system {
  body Earth { preset earth }
  body Probe { mass 1000 kg; dry_mass 700 kg; orbit Earth { a 7000 km } }
}
simulate 1 hour step 30 s using rk4
thrust Probe 0.5 N for 200 day prograde isp 3000 s
  until semimajor(Probe, Earth) > 42164 km
```

With an `isp` the engine burns fuel at F / (Isp g₀), so the acceleration grows
as the craft gets lighter, and it stops when the mass reaches `dry_mass`. A
line after the run says how long it fired, how much it burned and the Δv it
gave. `mass(Probe)` reads the mass at any moment, and `continue` starts from
the lighter craft. Without an `isp` no fuel is used. Every `simulate` and
`continue` clause can follow, and the same engine can fire through a whole run
as a clause: `simulate 30 day step 30 s thrust Probe 0.1 N retrograde isp 1600 s`.
Several `thrust` clauses may fire at once.

A body with an `area` feels **drag** from any body with `air_density`
(presets of the Earth, Mars, Venus and Titan have theirs). The density at
400 km is about 4 × 10⁻¹² kg/m³ at mean solar activity; real values swing by a
factor of several with the Sun's cycle, so treat a lifetime as good to that
factor. Give the craft a `radius` and run with `collisions` to have it hit
the ground, or stop at an altitude:

```ibscript
simulate 60 day step 10 s using rk4 until altitude(Sat) < 120 km
```

A body with an `area` and a `reflectivity` feels **radiation pressure** from
the brightest body, and any body with a radius in between casts a shadow with
a proper umbra and penumbra. The same shadows dim the `beta` force on dust.
`sunlit(Sat)` is the fraction of the Sun's disc in view, from 0 in the umbra
to 1 in full light:

```ibscript
let dark = 1 - mean(series(sunlit(Sat)))      # the fraction of time in shadow
simulate 10 day step 10 s on sunlit(Sat) < 0.5 { print "eclipse at {time() in hour:.2f}" }
```

Drag and an engine both change the energy on purpose, so a run with either
does not warn about energy drift. `examples/22_spacecraft.ibs` puts all three
together.

### The Galaxy: its tide and passing stars

Far from the Sun - the Oort cloud, wide binaries, a star's distant companions
- the Galaxy matters. Three system settings bring it in:

```ibscript
system "Oort cloud" {
  galactic_tide                                 # or galactic_tide { density 0.1 Msun/pc^3; A 15.3 km/s/kpc; B -11.9 km/s/kpc }
  passing_stars { within 1 pc; seed 7 }         # field stars, drawn at random
  flyby { mass 0.65 Msun; closest 10500 AU; speed 14 km/s; at 1.3 Myr
          from (0.3, -1, 0.2) }                 # one star, by design
  body Sun   { mass 1 Msun }
  body Comet { mass 0 kg; orbit Sun { a 30000 AU; e 0.7 } }
}
simulate 30 Myr step 10 kyr using whfast
```

- **`galactic_tide`** is the difference between the Galaxy's pull on a body and
  on the Sun, from the local density and the Oort constants (defaults:
  0.1 M☉/pc³, A = 15.3 and B = −11.9 km/s/kpc), with the Galactic plane where
  it really is relative to the ecliptic.
- **`passing_stars`** draws field stars passing within `within` (default 1 pc)
  during each run: about a dozen a million years, with a Kroupa mass function
  and the local velocities (`density`, `dispersion` to change them). `seed`
  fixes which; without it they follow the script's `seed`.
- **`flyby`** is one star: its `mass`, its `closest` approach to the Sun, its
  `speed`, the time it is closest (`at`), and optionally the direction it
  comes `from` and the `side` it passes on.

All three act around the heaviest body, or `around NAME`. With a fixed-step
integrator (WHFast) each passing star gives one instant kick at closest
approach - the impulse approximation, exact for passages much shorter than the
orbits they disturb, and independent of the step; adaptive integrators follow
the passage as a force. `report forces` lists the stars of the last run.

### Strong gravity: inspirals and frame dragging

Three relativistic effects, each switched on in the system:

```
system "Hulse-Taylor" {
  relativity                 # 1PN: periastron advance (4.2 deg/yr here)
  gravitational_waves        # 2.5PN: the orbit shrinks by 3.5 m a year
  body Pulsar    { mass 1.438 Msun }
  body Companion { mass 1.390 Msun; orbit Pulsar { period 7.752 hr; e 0.617 } }
}
print "merges in {merger_time(Companion) in Myr:.0f}"
```

`gravitational_waves` adds the radiation reaction of every pair of bodies
with mass. Give compact objects their real radii (a black hole's
Schwarzschild radius 2GM/c², 3 km per solar mass) and `collisions merge`, and
an inspiral ends in a merger; `until collisions() > 0` stops there. The
waves take energy away on purpose, so such a run does not warn about energy
drift.

A spinning body drags the orbits round it: their nodes advance about its
spin axis. A black hole's spin is `kerr` (χ, up to 1) about its `pole`; any
other body drags with `frame_dragging` in the system, from its `rotation`,
`radius` and `inertia` (J = α M R² 2π / P). Around the Earth this is the
31 mas/yr that LAGEOS measured; it is meant mostly for stars and pulsars
near black holes.

The post-Newtonian expansion assumes v ≪ c: it is excellent for Hulse-Taylor
(v/c ≈ 10⁻³) and fails in the last orbit or two before black holes touch, as
the impact speeds it reports show. `examples/29_black_holes.ibs` has all three.

### Evolving stars

A star with an `age` lives through the run. Its `mass` is the mass it was
born with; at the start of the run it has the mass, radius and luminosity of
its track at that age, and they follow the track as time passes:

```ibscript
system {
  body Star { mass 3 Msun; age 512 Myr }       # near the top of the giant branch
  body P    { mass 1 Mearth; orbit Star { a 100 AU } }
}
simulate 6 Myr step 30 yr using whfast
print "{mass(Star) in Msun:.2f}, {radius(Star) in Rsun:.0f}, {luminosity(Star) in Lsun:.0f}"
```

Mass blown off in the giant's wind weakens the star's pull on everything
around it: slowly lost, it widens orbits in proportion (a·M stays constant);
quickly lost compared with an orbit, it makes orbits eccentric or frees them.
A massive star's supernova throws off most of its mass at once. With
`collisions`, a planet the swelling giant reaches is swallowed. The tracks are
approximate (see PHYSICS.md); runs are slow when the inner orbits are short
compared with how long the mass loss takes, so start near the end of the
star's life.

### Comets and asteroids

Sunlight and outgassing push small bodies off the orbits gravity alone would
give them, slowly but measurably: orbit determination needs them to predict a
comet's return or an asteroid's close approach decades ahead. Both take the
parameters that the JPL Small-Body Database publishes:

```ibscript
system {
  body Sun   { mass 1 Msun; luminosity 1 Lsun }
  # an active comet: the jet of subliming ice, radial (A1), along-track (A2)
  # and out of the plane (A3), in units of acceleration at 1 AU
  body Encke { mass 1e13 kg; A1 -1.4e-10 AU/day^2; A2 -1.5e-12 AU/day^2
               orbit Sun { a 2.215 AU; e 0.848; i 11.8 deg } }
  # an asteroid's Yarkovsky drift: the measured da/dt, or its A2
  body Bennu { mass 7.3e10 kg; yarkovsky -284 m/yr
               orbit Sun { a 1.1264 AU; e 0.2037; i 6.03 deg } }
}
```

Comet forces fall off with distance as water ice stops subliming (Marsden's
law, a hundredth of the 1 AU value by 5 AU); the Yarkovsky force as the
sunlight, 1/r². A drift given as da/dt is turned into the A2 that produces it
on the orbit the body starts each run on. The force is about the luminous
body, or the heaviest if none shines. Values above are illustrative; take a
body's real ones from its JPL record.

### Gas discs

A young system still has the gas it formed from. `gas_disc { }` in a system
adds a smooth disc around its star (the most massive body, or `around NAME`):

```ibscript
system {
  gas_disc { surface_density 1700 g/cm^2 at 1 AU; slope 1.5
             aspect_ratio 0.05; flaring 0.25; alpha 1e-3
             inner_edge 0.1 AU; lifetime 3 Myr }
  body Star { mass 1 Msun }
  body b    { mass 10 Mearth; orbit Star { a 0.3 AU } }
}
```

| setting | default | meaning |
|---|---|---|
| `surface_density S at R` | 1700 g/cm² at 1 AU | gas surface density Σ at radius R |
| `slope p` | 1.5 (1 if a density is given) | Σ ∝ r^−p |
| `aspect_ratio h` | 0.05 | scale height over radius, H/r, at R |
| `flaring f` | 0.25 | h ∝ r^f |
| `alpha` | 1e-3 | viscosity; sets how deep a giant planet's gap is (0: no gaps) |
| `inner_edge`, `outer_edge` | none | the gas ends here, over a width H; migration stalls at the inner edge |
| `lifetime T` | forever | Σ falls as e^(−t/T) |
| `around NAME`, `pole (x, y, z)` | heaviest body, +z | the star, and the disc's axis |
| `migration`, `damping` | on | `off`, or a factor that scales the rate |
| `drag` | on | `off` to leave solid bodies alone |

Left empty, `gas_disc { }` is Hayashi's minimum-mass solar nebula.

**Planets** migrate inward and have their eccentricities and inclinations
damped, at the rates fitted to hydrodynamical simulations by Cresswell &
Nelson (2008). Two planets migrating at different speeds end up in a mean-motion
resonance, as in `examples/24_gas_disc.ibs`. A planet massive enough to open a
gap migrates more slowly (Kanagawa et al. 2018).

**Solid bodies** with a `radius` (and a mass, which sets their density) feel a
headwind from gas that orbits slightly slower than Kepler, and spiral inward;
the drift is fastest where the stopping time equals the orbital period
(Stokes number 1). Their osculating `semimajor` is then smaller than their
actual distance, because the gas holds them on a sub-Keplerian orbit, so measure
drift with `distance()`.

Migration takes 10⁴–10⁵ years for an Earth-mass planet in the minimum-mass
nebula, which is a long run. A denser disc makes everything faster in
proportion; what happens depends on how the timescales compare, not on their
size. Neither force acts back on the star, and energy is not conserved, so the
drift warning stays quiet.

### Dates and satellites

A system can start on a date. Dates are UTC unless they name another scale
(`TT`, `TAI`, `TDB`, `GPS`), and leap seconds are counted:

```ibscript
system {
  epoch "2026-12-06 14:30 UTC"        # or "2026-12-06", "JD 2461381.1", "J2000", now
  body Sun   { preset sun }
  body Earth { preset earth; gravity earth }
  body Moon  { preset moon }
}
```

With an epoch, the catalogue planets follow JPL's mean elements and their rates
to that date (good to arcminutes from 1800 to 2050), the Moon the main terms of
its lunar theory (0.1°), and the Earth turns from that day's true pole and
Greenwich sidereal time, so `longitude()` and `latitude()` are geographic.
Without an epoch everything stays as it was at J2000, as before.

A satellite can be placed from a **two-line element set** as CelesTrak or
Space-Track publish them:

```ibscript
body ISS { tle "1 25544U 98067A   26339.50000000  .00016717  00000-0  30000-3 0  9996"
               "2 25544  51.6400 200.0000 0005000  90.0000 270.0000 15.50000000400008" }
body GPS { tle file "gps-ops.txt" entry "GPS BIIR-2  (PRN 13)" }
```

SGP4 (Vallado et al. 2006, deep-space terms included) gives the state at the
system's epoch, which the first TLE sets if the system has none; it is turned
from TEME into the integration frame about the Earth, and from there the
integrator takes over with whatever forces you gave. A TLE does not say how
heavy a satellite is: give `mass` (1 tonne if left out). Without an `area` the
drag comes from the set's B\* drag term. Checksums are checked.

```ibscript
simulate 3 hour using ias15 sample 20 s
print "{date()}: {latitude(ISS) in deg:.2f}, {longitude(ISS) in deg:.2f}"
plot ground track of ISS into "track.svg"
```

`examples/23_satellites.ibs` follows the station for a day.

Which integrator? For planetary systems, `whfast`; if planets may come close
to each other, `hybrid`; for close encounters or very high eccentricity where
you want accuracy to the last digit, `ias15` (no step or tolerance needed), or
`bs` with a `tolerance`. Away from planetary
systems, `leapfrog` and `yoshida` are symplectic: their energy error
oscillates but does not grow, which is what you want for long orbital runs.
`rk4` is more accurate per step over short spans but drifts secularly.
`euler` is there to show you why the others exist — `examples/06_integrators.ibs`
runs the same eccentric orbit through several of them. The full list is in
[Integrators](#integrators).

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

### Expressions as columns

Any expression can be a column. It is worked out at every recorded snapshot, so
the current-state functions (see [Measuring a run](#measuring-a-run)) give their
value at that moment:

```ibscript
record separation(Earth, Moon) in km as "sep", energy_error(),
       eccentricity(Mars), speed(Earth) every 10 day into "watch.csv"
```

`in UNIT` chooses the unit, and `as "label"` names the column; otherwise the
header is the expression as written. A vector expression gives three columns.
Every value of one column must have the same dimensions. `record X as "f.csv"`
at the end of the statement still names the file.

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
observe separation of Planet_b into "imaging.csv"      # needs an observer distance
observe astrometry of Star into "wobble.csv"           # needs an observer distance
```

| form | produces | needs |
|---|---|---|
| `observe transits [of P...] [across S]` | one row per transit: mid-time, duration, depth, impact parameter | radii on both bodies |
| `observe light curve [of P...] [across S]` | normalised flux against time | radii; uses the observer's limb darkening |
| `observe radial velocity [of BODY]` | line-of-sight velocity in m/s, relative to the barycentre, positive = receding | — |
| `observe sky track of TARGET [from BODY]` | longitude, latitude and distance seen from another body | — |
| `observe separation of A, B from OBSERVER` | angular separation in degrees | — |
| `observe separation of A [, B]` | projected angular separation of A from B (default: the body A orbits) and its position angle, in mas — what a direct image shows | observer `distance` |
| `observe astrometry [of BODY]` | the body's offset on the sky from the system's barycentre, in mas — the astrometric wobble | observer `distance` |
| `observe periodogram [of BODY]` | Lomb–Scargle search of the radial velocities, with a false-alarm probability | — |
| `observe transit timing [of P...]` | fits T(n) = T₀ + nP to the transits and reports the O−C residuals — the variations caused by the other planets | radii |

Defaults: the star is the most massive body, the planets are everything else.

A transit already under way when the run starts, or still going when it ends,
is listed with no duration (`nan`) and counted in the message; `transit
timing` and `fit` leave it out, since its middle may lie outside the run.

Transit mid-times, contacts and durations are found between snapshots, on the
planet's interpolated path, so they are exact whatever `sample` was: a
planet with no neighbours keeps time to well under a second.

### What a telescope would see

A simulation knows every position exactly. A survey sees less, and four
clauses on `observe` say how much less:

```ibscript
observe radial velocity of Star epochs 60 noise 3 m/s nights season 6 month into "rv.csv"
observe light curve every 2 min noise 500 ppm into "lc.csv"
observe transits of b nights noise 1 min into "ground.csv"
observe transit timing of B across A with light_time
```

| clause | meaning | for |
|---|---|---|
| `noise 3 m/s` | a Gaussian error of that size on each measurement, written in an `error` column. Its units say what it is: a speed for radial velocities, a fraction (`ppm`) for light curves, an angle (`mas`) for astrometry and images, a time for transits | radial velocity, light curve, astrometry, separation (image), transits, transit timing |
| `every 2 day` | observe at that cadence, from the start of the run | series |
| `epochs 60` | 60 observations at random times, all within the windows below | series |
| `nights` | only in an eight-hour night each day (the first eight hours of each day of the run); transits outside it are missed | all of the above |
| `season 6 month` | only during that part of each year, from the start of the run | all of the above |
| `with light_time` | each measurement is stamped when its light reaches us: a body nearer than the barycentre along the line of sight is seen earlier by its distance over c (the Rømer delay) | all but sky tracks and separations from a body |
| `seed 4` | its own random stream, so the same plan picks the same times | any |

The series are computed at the observing times themselves: between
snapshots the bodies follow a quintic curve through their positions,
velocities and accelerations, so a cadence finer than `sample` (a light curve
every two minutes from a run sampled hourly) is still exact. The periodogram
of irregularly timed data looks for periods down to a day, well below the
average spacing, as such data allow.

`examples/31_survey.ibs` runs a radial-velocity campaign, a ground-based
transit survey, a noisy light curve and the light-travel-time effect of a
hidden third star on an eclipsing binary.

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
plot astrometry into "wobble.svg"
plot heatmap x a_outer y e_outer value survived into "map.svg"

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
| `ground track` | `groundtrack` | last `simulate`: latitude against longitude of each body named with `of`, over the surface it circles |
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
| `astrometry` | `wobble` | last `observe astrometry` |
| `heatmap` | `map` | a CSV, normally the one a two-variable sweep collected — see below |

Options: `title "..."`, `projection xy|xz|yz|3d`, `width N`, `height N`,
`until T` (evolution), `limit N` (mass-function bins). `animate` also takes
`frames N`.

### Heatmaps

`plot heatmap` colours a grid of cells from a CSV, which is what a
[two-variable sweep](#grids) writes:

```ibscript
plot heatmap into "map.svg"                                   # last collected file
plot heatmap x a_outer y e_outer value t_stop log into "map.svg"
plot heatmap of "old_run.csv" x a y e value "max_e(Inner)" into "map.svg"
```

With no columns named it uses the first two as x and y and the third as the
value. Columns are matched by name; quote one whose name has punctuation in
it. `log` puts the colour scale on a logarithmic axis. The grid need not be
complete or evenly spaced; a cell whose value is `nan` is drawn grey, and every
cell has a tooltip with its numbers.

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

### Grids

Separate loop variables with commas and the sweep runs every combination,
first variable outermost:

```ibscript
for a = 1.1 AU to 1.6 AU in 25 steps, e = 0 to 0.3 in 13 steps parallel 8 {
  ...
  collect a as "a_outer", e as "e_outer", stop_time() as "t_stop" into "map.csv"
}
plot heatmap value t_stop log into "map.svg"
```

Each variable takes any of the three forms. A grid is one sweep of
25 × 13 = 325 trials, so `parallel` spreads all of them across the processes.
`for` loops can also be nested, but then only the outer one runs in parallel.

### Parallel

Add `parallel N` and the trials run in N processes. They are independent, so it
is close to linear in the number of cores, and the rows come out in the same
order with the same values as a serial run:

```ibscript
for a = 1.1 AU to 1.6 AU in 200 steps parallel 8 { ... }
```

Output inside a sweep is suppressed so it does not drown you — only `print`,
the sweep header and the final tally come through. A run that blows up (a close
encounter under `whfast`, say) is still written as a row, marked as not
surviving, so the map has no holes in it. That includes a `collect` inside an
`if`: for a failed trial `survived()` is 0, and any other condition that needs
the lost run counts as false, so `if survived() { ... } else { ... }` writes the
`else` branch's row.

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
| `min_separation(A, B)`, `max_separation(A, B)` | closest and furthest approach over the run, between snapshots too: the closest is found by integrating again around each candidate, so it does not depend on `sample` |
| `megno()`, `lyapunov_time()` | after a `report chaos` |
| `steps()`, `evaluations()`, `wall()` | how much work the integrator did |
| `stopped()` | 1 if an `until` condition ended the run early |
| `stop_time()` | when the run ended: the moment `until` fired, or the full duration if it never did |

These read the **current state**: the last step of the finished run, inside
an `until` condition the step being checked, or before any run the system as
declared:

| function | gives |
|---|---|
| `time()` | the time |
| `separation(A, B)` | distance between two bodies |
| `distance(A [, B])`, `speed(A [, B])` | distance and speed relative to B, by default the most massive other body |
| `eccentricity(A [, B])`, `semimajor(A [, B])`, `inclination(A [, B])` | osculating elements about B, by default the most massive other body (aliases `ecc`, `sma`, `inc`). Give B for a satellite of a planet in a system with a star |
| `bound(A [, B])`, `unbound(A [, B])` | whether that orbit is closed (`escaped` = `unbound`) |
| `mass(A)` | the mass now, after any fuel an engine has burned |
| `altitude(A [, B])` | height above B's surface, by default the nearest surface; over its ellipsoid if it has a `flattening` |
| `latitude(A [, B])`, `longitude(A [, B])` | where A is over B's turning surface: geodetic latitude, east longitude from B's prime meridian |
| `date()` | the date and time now, as text in UTC: `"2026-12-06 14:30:00 UTC"` |
| `jd()` | the Julian date now (TDB) |
| `air_density(A)` | the density of the air around A, from every body with `air_density` |
| `sunlit(A)` | how much of the brightest body's disc A sees, 0 to 1 |
| `energy_error()` | relative energy error so far |
| `collisions()` | how many collisions (mergers, bounces, impacts) have happened |
| `fragments()` | how many bodies collisions have made |
| `radius(A)`, `luminosity(A)` | a body's radius and luminosity now (they change for an evolving star) |
| `node(A [, B])` | the longitude of A's ascending node about B |
| `clones(A)` | the names of A's clones still in the system, as a list |
| `merger_time(A [, B])` | how long gravitational waves take to bring A and B together from their orbit now (Peters 1964); infinite if unbound |

Body names may be written bare, `max_e(Inner)`, or quoted, `max_e("Inner")`. A
variable of the same name wins over the bare body name.

`series(EXPR [, FROM [, TO]])` evaluates a current-state expression at every
stored snapshot of the last run and returns a [list](#lists); `times(...)` gives
the matching times. A negative `FROM` counts back from the end:

```ibscript
let e = series(eccentricity(Mars))
print "mean e = {mean(e):.4f}, scatter {std(e):.2e}"
let late = series(separation(A, B), -100 yr)        # the last 100 years
let window = series(time(), 10 yr, 20 yr)
```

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

A `let` can be overridden from the command line without editing the script,
which makes the script's own value a default:

```bash
ibs run model.ibs --set a=1.3AU --set "m=2 Mjup"
```

The value is an IBScript expression, so it carries its unit and is checked like
anything else. A bare word that is not a known name becomes a string. A `--set`
that the script never uses is reported at the end.

---

## `fn` — your own functions

```ibscript
fn hill(a, m, M) = a * (m / (3 * M))^(1/3)
fn mutual_hill(a1, a2, m1, m2, M) = (a1 + a2) / 2 * ((m1 + m2) / (3 * M))^(1/3)
fn fact(n) = if(n <= 1, 1, n * fact(n - 1))

print hill(1 AU, 1 Mjup, 1 Msun) in AU
```

A function is one expression. Its parameters are local and hide any variable of
the same name; everything else it mentions is looked up when it is called, so it
sees the latest `let`s and the last simulation. Units flow through as usual.
`fn` is also spelled `function` or `def`, and the `=` may be `is`.

`if(cond, a, b)` evaluates only the branch it picks, which is what lets a
function call itself. Recursion deeper than 100 calls is reported as an error.
A function with the same name as a built-in replaces it, and says so once.

### Saying what a function takes

A parameter may name the kind of value it takes, and the function what it gives
back:

```ibscript
fn hill(a: length, m: mass, M: mass) -> length = a * (m / (3 * M))^(1/3)
fn crossing(v: km/s, d: AU) -> time = d / v
fn tag(b: body, note: text) -> text = "{b}: {note}"
```

A call with the wrong kind of value stops at that call, saying which parameter
was wrong: `hill() expects a to be a length, got 1 yr (time)`. When every
parameter names its dimensions, the body is also tried once where the `fn` is
written, so `fn bad(a: length, t: time) = a + t` is reported at its own line
rather than at the first call, perhaps deep inside a sweep.

| kind | accepts |
|---|---|
| `length`, `mass`, `time`, `angle`, `temperature`, `velocity`, `acceleration`, `energy`, `momentum`, `luminosity`, `pressure`, `density`, `flux`, `frequency` | a quantity with those dimensions (also `distance`, `duration`, `speed`, `power`, `irradiance`) |
| a unit, such as `km/s` or `AU` | a quantity with that unit's dimensions, in any unit |
| `number` | a plain number (also `dimensionless`, `ratio`, `count`) |
| `text`, `body`, `list`, `any` | text; a body name, which may be written bare; a list; anything |

A list passed to a dimension kind must hold only values of that kind. Typed and
untyped parameters can be mixed.

---

## `if` — conditions

```ibscript
if survived() and max_e("Inner") < 0.3 {
  report resonances
  collect a, megno() into "stable.csv"
} else if survived() {
  print "survived, but eccentric:", a
} else {
  print "lost at", a
}
```

`else if` may also be spelled `elif`, and `else` may start a new line. Blocks
hold any statements, including `simulate`, `for` and other `if`s.

---

## `include` — sharing definitions between scripts

```ibscript
include "systems/common.ibs"
```

Runs another file's statements as though they were written here: its systems,
functions, `let`s and `planet`s become available. The path is relative to the
file that includes it, and `.ibs` may be left off. `import` and `use` are
synonyms. Errors point at the line in the included file, a file that ends up
including itself is reported rather than looping, and `ibs check` checks the
included files too. Output files still land next to the main script.

### Libraries with their own names

```ibscript
include "orbits.ibs" as orb

print orb.period(1 AU, 1 Msun) in day
print orb.G4
system orb.Pair(2 AU)
```

With `as NAME`, whatever the file defines (variables, functions and system
templates) is reached through `NAME.` and stays out of the script's own names.
Neither side can overwrite the other: if the script and the library both define
`x`, the script's `x` is still its own after the `include`, and the library's
functions keep using the library's `x`. Inside the library, functions and
templates call each other by their bare names as usual.

Asking for something a library does not have lists what it does have:

```
main.ibs:8:7: runtime error: orb has no function nope()
hint: orbits.ibs defines functions: orb.half(), orb.period(); templates: orb.Pair; variables: orb.G4, orb.x
```

A file may be included under two names; each is independent. Systems and
planets a library builds are not namespaced.

---

## `assert` — checks that stop the run

```ibscript
assert drift() < 1e-8, "energy not conserved"
assert semimajor(Earth) > 0.99 AU and semimajor(Earth) < 1.01 AU
```

An `assert` that holds does nothing; one that fails stops the script with exit
status 1 and says what the two sides of the comparison were:

```
model.ibs:7:1: assertion failed: drift() < 1e-08 (drift() is 3.2e-06): energy not conserved
```

That makes a science script its own regression test: run it in CI and a change
that breaks the physics fails the build. At the end of a run that had any,
`all N checks passed` is printed. Inside a sweep a failing `assert` fails that
trial only, like any other error. `require` is a synonym.

---

## Text and formatting

Strings are written in double or single quotes. `+` joins two strings, and
`==` / `!=` compare them.

Inside any string, `{...}` is filled in with a value:

```ibscript
print "Mars is at {a in AU:.3f} and moving at {v in km/s:.1f}"
print "{n:d} trials, drift {drift():.1e}"
plot orbits title "a = {a in AU:.2f}" into "orbit_{a / AU:.2f}.svg"
```

| written | gives |
|---|---|
| `{x}` | the value as `print` shows it, with its unit |
| `{x in km}` | in the unit you name, with it |
| `{x:.3f}`, `{x in km:.2e}` | with a Python format: `.3f`, `.2e`, `8.1f`, `d` for a whole number |
| `{{` and `}}` | literal braces |

This works in `print`, in `let`, in titles, and in output file names, so each
trial of a sweep can write its own file. A unit is part of the text, so for a
file name divide it out — `{a / AU:.2f}` gives `1.52`, where
`{a in AU:.2f}` gives `1.52 AU`.

Inside a string, `\n` is a new line, `\t` a tab, `\\` a backslash and `\"` or `\'` a
quote; a backslash before anything else is kept as it is. **Write file paths
with forward slashes**, which work on Windows too: `"C:/Users/me/data.csv"`. A
Windows path written with backslashes breaks wherever it contains `\n` or `\t`
(`"C:\new\temp.csv"`).

---

## Lists

```ibscript
let masses = [1, 2, 5] * Mearth          # a list, scaled element by element
let radii  = linspace(0.5 AU, 2 AU, 7)
print mean(masses) in Mearth, masses[0], masses[-1]
for m in masses { ... }                   # loop over a list
```

Lists are written in square brackets and may hold numbers with units, vectors,
text, or other lists. Indices count from 0, and negative indices count from the
end; vectors and text can be indexed too, so `(1 AU, 2 AU, 0)[1]` is `2 AU`.

Arithmetic and comparisons work element by element: a list with a single value
(`[1, 2] * AU`), or two lists of the same length (`[1, 2] + [10, 20]`).
One-argument maths functions apply to each element, so `sqrt([1, 4, 9])` is
`[1, 2, 3]`. A list is not true or false by itself: use `any`, `all` or `len`.

| function | gives |
|---|---|
| `len(xs)` | number of elements (also the length of text) |
| `sum`, `mean`, `median`, `std` | the usual statistics; `std` is the population standard deviation |
| `min(xs)`, `max(xs)` | smallest and largest (they still take several arguments too) |
| `any(xs)`, `all(xs)` | whether any or every element is true |
| `sort(xs)`, `reverse(xs)` | a sorted or reversed copy |
| `linspace(a, b, n)` | n evenly spaced values from a to b |
| `logspace(a, b, n)` | n values from a to b with an even ratio between them |
| `range(n)`, `range(a, b [, step])` | 0, 1, … n−1; or a, a+step, … up to but not including b |
| `append(xs, v, ...)`, `concat(xs, ys, ...)` | a longer copy |

`print` shows a list in brackets, `in UNIT` converts every element, and
`collect` writes it into one cell separated by semicolons. A list holds at most
a million values.

---

## Randomness and Monte Carlo

```ibscript
seed 42

repeat 500 parallel 8 {
  let a2 = uniform(1.5 AU, 4 AU)
  let e2 = loguniform(0.001, 0.3)
  system {
    body Star  { mass 1 Msun }
    body Inner { mass 1 Mjup; orbit Star { a 1 AU; e 0.05 } }
    body Outer { mass 1 Mjup; orbit Star { a a2; e e2; i uniform(0 deg, 3 deg) } }
  }
  simulate 10000 yr using hybrid until unbound(Outer)
  collect trial, a2, e2, survived() into "mc.csv"
}
```

| function | draws |
|---|---|
| `random()` | a number in [0, 1) |
| `uniform(low, high)` | evenly between two values in the same units |
| `normal(mean, sigma)` | from a Gaussian (also `gaussian`) |
| `loguniform(low, high)` | evenly in the logarithm, for quantities spread over decades |
| `lognormal(median, sigma)` | a positive value whose logarithm is Gaussian; `sigma` is a plain number |
| `randint(low, high)` | a whole number, both ends included |
| `choice(list)` | one element of a list |
| `shuffle(list)` | the list in a random order |

Every one but `choice` and `shuffle` takes an optional last argument, how many,
and then returns a list: `normal(0, 1, 1000)`.

`repeat N { }` runs its block N times with `trial` set to 1, 2, …, N; write
`repeat N as k` to use another name. It is a sweep, so it takes `parallel`,
`collect` and everything else that works in a `for`.

**Repeating a run exactly.** `seed N` fixes every random number that follows.
Without one, the script picks a seed the first time it needs a random number
and prints it, so a surprising result can always be reproduced:

```
random seed 2254444676 (add `seed 2254444676` to repeat this run exactly)
```

Each sweep trial draws from its own stream, worked out from the seed and the
trial number. A trial therefore gets the same numbers whether the sweep runs in
one process or in many, whatever order the trials finish in, and however many
random numbers the trials before it used. Randomness inside a sweep does not
disturb the numbers drawn after it. A `population` with no `seed` of its own
takes one from the script's seed, if there is one.

### Measured values: `x +- sigma`

A value with an error bar is written `x +- sigma` (or `x ± sigma`):

```ibscript
body b { mass 1.27 Mjup +- 0.09 Mjup; orbit Star { period 4.2308 day +- 4e-5 day; e 0.013 +- 0.012 } }
```

Outside a trial it is just `x`, so the script runs on the measured values as
before. In a `repeat` trial, or while a body's `clones` are being made, every
`x +- sigma` is drawn afresh from a normal distribution of that width: the
spread of what the trials find is the uncertainty that the error bars put on
the answer. The two sides must have the same units. `+-` binds more loosely
than `+` and `-`, so `1 + 2 +- 0.5` is 3 ± 0.5 (write `a + -b`, with a space,
for a plus followed by a minus).

Masses, radii, eccentricities, semi-major axes and periods cannot be negative:
for those, the draw is cut off at zero, so `e 0.01 +- 0.05` never gives an
impossible orbit. A mass or eccentricity drawn this way is no longer centred
exactly on `x`; if that matters, the error bar is too wide for a Gaussian.

**Clones.** `clones N` on a body adds N massless copies of it, `Name_1` to
`Name_N`, each with its own draw of every `x +- sigma` in the body. They feel
everything and pull on nothing, as impact monitoring follows the "virtual
asteroids" spread over an orbit's uncertainty. `clones(Name)` is the list of
their names (without any that have since merged), to loop over:

```ibscript
body Rock { mass 0 kg; clones 100
            orbit Sun { a 1.12 AU +- 2e-5 AU; e 0.11 +- 1e-5; anomaly 135 deg } }
...
for c in clones(Rock) {
  collect c, min_separation(c, Earth) into "virtual.csv"
}
```

**Real error bars.** `from archive "TRAPPIST-1" with uncertainties` draws the
star's mass and each planet's period, eccentricity, inclination, argument of
periastron, transit time, mass and radius from the archive's own error bars
in each trial (and is the published system outside one). A semi-major axis is
not drawn by itself: it follows the drawn period and star mass by Kepler's
third law, since that is how it was measured, and drawing the two separately
would scramble the periods and every resonance between them.
`examples/30_uncertainty.ibs` has virtual asteroids and a Monte Carlo over
masses.

---

## `fit` — fitting a model to data

`fit` measures the parameters of a model from data: it runs the model block
thousands of times and keeps parameter values in proportion to how well they
explain the measurements (Bayesian inference, sampled with Markov chain Monte
Carlo).

```ibscript
fit m = 0.05 Mjup to 2 Mjup, per = 6 day to 6.6 day
    walkers 16 steps 300 parallel 4 into "chain.csv" {
  system "Model" {
    body Star { mass 1 Msun }
    body b    { mass m; orbit Star { period per } }
  }
  simulate 60 day using ias15 sample 0.25 day
  likelihood radial velocity of Star against "rv.csv"
}
print "m sin i = {m in Mjup:.3f}"
```

**Parameters and priors.** Each parameter is a name and what is known about
it before the data, its *prior*:

| prior | means |
|---|---|
| `m = 0.1 Mjup to 5 Mjup` | uniform between the two |
| `a = 0.01 AU to 10 AU log` | uniform in the logarithm: every factor of ten equally likely |
| `per = 3.524 day +- 0.002 day` | a Gaussian: a value already measured |

Any of them may end in `start GUESS` (below). Inside the block, each name is
an ordinary variable with units, used wherever a number may go.

**What the data are.** Each `likelihood` in the block adds a term to the log
likelihood. A fit may have several, to fit several data sets at once.

| statement | compares |
|---|---|
| `likelihood radial velocity [of Star] against "rv.csv"` | the model's line-of-sight velocity at each time with the measured one; a constant offset (the systemic velocity) is fitted away |
| `likelihood transits [of b] [across Star] against "t.csv"` | each measured transit time with the model's nearest one |
| `likelihood EXPR` | adds EXPR, a plain number, to the log likelihood: for anything else |

Data files are CSV with the columns `observe ... noise` writes: `time` (in
yr, or a unit in brackets: `time[day]`), `rv[m/s]` and `error[m/s]` for
velocities; `planet`, `mid[yr]` (or `observed[yr]`) and `mid_error[min]` (or
`error[min]`) for transit times. Every measurement needs its error bar. Times
are measured from the start of the run, so the model block must simulate
across all of them.

`likelihood EXPR` is the general form. A Gaussian measurement `x ± s` of
some quantity the model computes is `likelihood -0.5 * ((q - x) / s)^2`.

**The sampler** is the affine-invariant ensemble ("stretch move") of Goodman
and Weare (2010), the method of `emcee`. A set of walkers move together, each
proposing a step along the line to another, so a posterior that is long and
narrow, or whose parameters are strongly correlated, is sampled as easily as
a round one.

| option | default | |
|---|---|---|
| `walkers N` | 16, or 2 × parameters + 2 | an even number, at least 2 × parameters + 2 |
| `steps N` | 300 | steps of every walker: model runs = walkers × steps |
| `burn N` | steps / 3 | steps discarded at the start, while the walkers find the posterior |
| `thin N` | 1 | keep every Nth step |
| `parallel N` | 1 | model runs in N processes at once |
| `seed N` | | its own random sequence, independent of the script's `seed` |
| `into "file.csv"` | | the chain: step, walker, every parameter, log posterior |

The options may continue on the line after the parameters. A model that
cannot run for some values (an orbit that cannot be built, a run that ends in
an error) has likelihood zero there; the walkers simply stay away.

**What comes out.** A table of each parameter's median and the distance to
the 16th and 84th percentiles (one sigma for a Gaussian), and its
autocorrelation time: the number of steps over which a walker forgets where
it was. The posterior is trustworthy when the chain after burn-in is many
autocorrelation times long; `fit` warns when it is under ten, or when there
are fewer than a hundred independent samples. After the fit, each parameter
is its median, the model block has run once more with the medians (so `plot`
and `report` show the best model), and `posterior("m")` is the list of
samples, for `mean`, `std`, `median` or a histogram.

```
fit: 2 parameters (m, per), 16 walkers, 300 steps across 4 processes
  acceptance 0.67; posterior from 3200 samples after 100 burn-in steps
  parameter  median  -1 sigma  +1 sigma  unit  autocorr
  m          0.4475  -0.0119   +0.0095   Mjup  15
  per        6.3102  -0.0041   +0.0046   day   13
```

**Hard posteriors.** Walkers start at draws from the priors. A likelihood
that is far narrower than the prior, or has many peaks — transit-timing
variations are the classic case — can leave them stranded on the wrong peak.
`start GUESS` begins a parameter's walkers in a tiny ball (a ten-thousandth
of the prior's width) around a guess, as one would start `emcee` around the
result of an optimiser:

```ibscript
fit mc = 0.01 Mjup to 3 Mjup log start 0.3 Mjup, pb = 9.9 day to 10.1 day start 10 day { ... }
```

The prior is unchanged. A guess on the wrong peak gives a confident wrong
answer, so compare starts, or look at the chain.

`examples/32_fitting.ibs` recovers a planet from 25 noisy velocities, and fits
radial velocities and transit times together.

## Reference tables

### Units

| dimension | units |
|---|---|
| length | `nm um mm cm m km AU Rsun Rearth Rjup pc kpc Mpc ly` (`um` = `micron`) |
| mass | `kg g tonne Msun Mearth Mjup Mmoon` |
| time | `s min h day week month yr kyr Myr Gyr` (a `month` is a twelfth of a Julian year) |
| angle | `rad deg arcmin arcsec mas turn` |
| temperature | `K` |
| luminosity | `Lsun W` |
| force | `N mN uN kN MN` |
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

| name | aliases | order | symplectic | step | use it for |
|---|---|---|---|---|---|
| `euler` | | 1 | yes (semi-implicit) | fixed | showing why the others exist |
| `leapfrog` | `verlet`, `kdk` | 2 | yes | fixed | the cheap default |
| `yoshida` | `yoshida4` | 4 | yes | fixed | long runs that need more accuracy |
| `pefrl` | | 4 | yes | fixed | the most accurate fixed-step symplectic scheme here |
| `rk4` | | 4 | no | fixed | short, smooth problems |
| `whfast` | `wh` | 2 | yes | fixed | **planetary systems**, million-year spans |
| `hybrid` | `mercurius` | 2 | yes | fixed | planetary systems **with close encounters** |
| `ias15` | | 15 | no | adaptive | **close encounters, high eccentricity**: machine precision, no settings |
| `bs` | `bulirsch` | adaptive | no | adaptive | close encounters, high eccentricity, guaranteed accuracy |
| `dp54` | `rk45` | 5(4) | no | adaptive | general-purpose tolerance control |

The adaptive three take `tolerance` instead of `step` (`ias15` defaults to 1e-9, which already gives machine precision). `whfast` and `hybrid`
split the motion into Kepler orbits about the dominant mass plus the small
interactions between the others, which is why they need one body much more
massive than the rest. `docs/PHYSICS.md` gives each one's measured error on a
test orbit and the reasoning behind it.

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
