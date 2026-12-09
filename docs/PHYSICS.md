# The physics, and how it is checked

Every capability below is verified against an analytic result or a published
number, by a test in `tests/test_ibscript.py`. Where IBScript approximates, it
says so here and in the report that uses it.

## Check your own install: `ibs validate`

`ibs validate` runs seven classic problems in about three seconds and checks
each against its known answer. Run it after installing or upgrading, and on
any new machine before a long job. `ibs validate kozai` runs only the cases
whose name matches; `ibs validate --list` lists them.

| case | IBScript | reference |
|---|---|---|
| Kepler orbit at e = 0.999, 20 periods, `ias15` | closes to 5e-9 AU | exactly periodic |
| Figure-eight choreography, one period | returns to 5e-6 AU | periodic, T = 6.32591 (Chenciner & Montgomery 2000) |
| Pythagorean three-body problem to t = 70 | mass 3 escapes, 4 + 5 form a binary | Szebehely & Peters (1967) |
| Trojans at L4 | μ = 0.035 librates ±7°, μ = 0.042 escapes | stable only for μ < 0.0385 (Routh 1875) |
| Kozai–Lidov at i₀ = 65° | e_max = 0.8406 | √(1 − 5/3 cos² i₀) = 0.8380 |
| Mercury's perihelion advance | 42.98 ″/century | 42.98 ″/century |
| Tidal recession of the Moon | 3.87 cm/yr | 3.83 cm/yr (lunar laser ranging) |

## Agreement with REBOUND

REBOUND (Rein & Liu 2012) is the reference N-body code in planetary
dynamics. `tools/compare_rebound.py` starts it from IBScript's own initial
state and integrates the same span, so any difference comes from the
integration alone (REBOUND 5.2.3, same G):

| system | integrator | largest position difference | energy error, IBScript / REBOUND |
|---|---|---|---|
| Sun + four giants, 10,000 yr | `whfast`, 0.5 yr step | 1.0e-9 AU | 2.2e-7 / 2.2e-7 |
| Sun + four giants, 10,000 yr | `ias15` | 2.5e-10 AU | 1.4e-15 / 4.6e-15 |
| Kepler orbit, e = 0.999, 50 orbits | `ias15` | 1.7e-10 AU | 8e-13 / 2e-14 |
| Kozai cycle in a wide binary, 3,000 yr | `ias15` | 2.5e-10 AU | 6e-16 / 2e-16 |
| Pythagorean problem to t = 10 | `ias15` | 1.9e-12 AU | 2e-13 / 0 |
| Two Jupiters through a 0.033 AU encounter | `ias15` | 5e-5 AU | 1.7e-15 / 2.1e-15 |

The last row is chaos, not disagreement: nudging IBScript's own starting
position by 10⁻¹⁵ AU moves its result by 10⁻³ AU. Building this comparison
found and fixed four problems: WHFast used kick–drift–kick, with twice the
error of REBOUND's drift–kick–drift; IAS15 could take a ruinous first step on
a near-radial orbit; orbital elements lost digits near e = 1; and adaptive
runs whose length was not a whole number of samples did not store their final
state.

## Validation summary

| what | IBScript | reference |
|---|---|---|
| Mercury's perihelion advance (1PN) | **42.99 ″/century** | 42.98 ″/century (Einstein 1915) |
| ...with relativity off | 0.000 ″/century | exactly zero in Newtonian gravity |
| Universal Kepler propagation, e = 0 → 4 | rel. error < 1e-13 | exact two-body solution |
| Parabolic comet started 60 d before periapsis, `bs` | q = 0.3000000 AU, e = 1 − 1e-15 | q = 0.3 AU, e = 1 |
| Barker's equation vs universal propagation | 2e-16 AU | identical |
| Sun's astrometric wobble from Jupiter at 10 pc | 0.496 mas | 5.2 AU · M_J/M_☉ = 0.4956 mas |
| Integrator convergence orders | 2.00, 3.99, 4.00, 4.75 | leapfrog 2, yoshida 4, PEFRL 4, RK4 4 |
| Barnes–Hut at θ = 0 | 5e-16 force error | identical to direct summation |
| Poynting–Robertson decay | da/dt within 12% | −2βGM/(ca), i.e. 400a²/β yr |
| MEGNO, two-body orbit | 1.99 | 2 for a regular orbit |
| MEGNO, Jupiter + Saturn | 2.02 | regular on this timescale |
| MEGNO, pair at 3.4 Hill radii | 291, t_λ = 0.66 yr | chaotic below ~2√3 Hill radii |
| AMD stability of the solar system | inner unstable, giants stable | Laskar & Petit (2017) |
| Jupiter–Saturn separation | 7.9 mutual Hill radii | ≈ 8 |
| Jupiter–Saturn commensurability | 5:2 found, circulating | the Great Inequality |
| Milky Way v_circ at 8.2 kpc | 211 km/s, period 239 Myr | 220 ± 20 km/s, ~230 Myr |
| Plummer sphere virial ratio | 1.0 ± 0.25 | 1 by construction |
| Plummer half-mass radius | 1.30 a | 1.305 a analytically |
| Lomb–Scargle on 150 noisy points | P = 4.230 d | injected 4.23 d |
| Horizons round trip, 8 planets | a = 0.38709 … 30.008 AU | the published elements |
| **Lunar recession under tides** | **3.87 cm/yr** | **3.830 cm/yr (lunar laser ranging)** |
| Recession scaling with Q | exactly 1/Q | analytic |
| Hot-Jupiter circularisation | 0.15 Gyr | 0.18 Gyr from (2/21)(Q/k₂)(m/M)(a/R)⁵/n |
| Hybrid through a scattering | ΔE = 3e-7 | WHFast alone gives 2.7 |
| TRAPPIST-1 from the archive | 3:2, 5:3, 8:5, 4:3 chain | the published resonances |
| TRAPPIST-1 transit periods | 1.5111, 6.0976 d | 1.5108, 6.1010 d (archive) |
| Parallel sweep vs serial | byte-identical | — |
| **Planet radii from composition** | Earth −0.9%, Venus −1.1%, Mars 0.0%, Mercury −0.9%, Moon +0.4% | measured radii |
| Giant radii at 1 bar | Jupiter −1.8%, Saturn −0.5%, Uranus +1.6%, Neptune +2.0% | measured radii |
| Earth's core–mantle boundary | 3500 km, 139 GPa | 3480 km, 136 GPa (PREM) |
| Earth's central pressure | 352 GPa | 364 GPa (PREM) |
| Earth C/MR² | 0.3325 | 0.3307 |
| Earth J2 from k2 and spin | 1.058 × 10⁻³ | 1.0826 × 10⁻³ |
| Earth Love number k2 | 0.307 | 0.299 |
| Moon, Mars, Jupiter C/MR² | 0.395, 0.357, 0.252 | 0.393, 0.3645, 0.254 |
| Earth's atmosphere | 287 K, H = 8.2 km, 5.0 × 10¹⁸ kg | 288 K, 8.5 km, 5.15 × 10¹⁸ kg |
| Earth's magnetopause | 9.6 R⊕ | ≈ 10 R⊕ |
| TRAPPIST-1 e, core fitted to radius | 16% iron | ~20% (Agol et al. 2021) |
| Kepler-11 f, envelope fitted | 2.4% H/He | a few percent (Lissauer et al. 2013) |

## Integrators

| name | order | symplectic | step | use it for |
|---|---|---|---|---|
| `euler` | 1 | yes | fixed | showing why the others exist |
| `leapfrog` | 2 | yes | fixed | the cheap default |
| `yoshida` | 4 | yes | fixed | long runs needing more accuracy |
| `pefrl` | 4 | yes | fixed | the best fixed-step symplectic here |
| `rk4` | 4 | no | fixed | short, smooth problems |
| `whfast` | 2 | yes | fixed | **planetary systems**, million-year spans |
| `hybrid` | 2 | yes | fixed | planetary systems **with close encounters** |
| `ias15` | 15 | no | adaptive | **close encounters, high eccentricity**, machine precision |
| `bs` | adaptive | no | adaptive | close encounters, high eccentricity |
| `dp54` | 5(4) | no | adaptive | general-purpose tolerance control |

The same e = 0.7 orbit, 200 years, 2-day step (or the stated tolerance):

```
euler     3.0e-01      yoshida   3.6e-04      whfast    2.0e-13
leapfrog  3.1e-02      pefrl     5.9e-05      ias15     5.5e-15  (default)
                                              bs        4.1e-11  (tol 1e-12)
rk4       2.6e-02                             dp54      2.1e-08  (tol 1e-10)
```

The number that matters for a long integration is not the size of the error but
its **shape**. A symplectic scheme's error oscillates inside a fixed envelope
forever; `rk4`, `bs` and `dp54` ratchet upward. `report energy drift` prints the
worst and the final error precisely so you can tell which you are looking at.

**Wisdom–Holman** (`whfast`) splits the Hamiltonian into exact Kepler motion
about the dominant mass, the small mutual interactions, and the central body's
momentum coupling, using democratic heliocentric coordinates (Duncan, Levison &
Lee 1998). Each step is half a Kepler drift, the interaction kick, and another
half drift, as in REBOUND, whose results it reproduces to 10⁻⁹ AU. Kepler motion is advanced with a universal-variable propagator, exact
to machine precision for any eccentricity including hyperbolic. This is what
makes million-year planetary integrations affordable — but it assumes
well-separated orbits, and it will tell you plainly when a close encounter
breaks that assumption. Use `bs` there instead.

**Bulirsch–Stoer** (`bs`) is modified-midpoint plus Richardson extrapolation, so
its order rises with the smoothness of the solution. Ask for a tolerance and it
finds the step, shortening it automatically through perihelion and close
encounters.

**IAS15** (`ias15`, Rein & Spiegel 2015) is a 15th-order implicit
Runge–Kutta scheme on Gauss–Radau spacings, solved by predictor–corrector
iteration. The next step comes from each body's timescale,
τ² = 2|a|² / (|a′|² + |a||a″|), from the acceleration and its first two
derivatives at the end of the step (Pham, Rein & Spiegel 2024, REBOUND's
default), times (7! ε)^(1/7) with ε = 1e-9. That keeps the truncation error
below double-precision rounding for any orbit. Where a body's acceleration
passes through zero, as for the middle body of the figure-eight, τ is never
allowed below |a′|/|a″|. The original rule, |b₆|/|a| < ε, is not used: for a
satellite near a planet an AU from the origin, rounding holds it near 1e-9
and the step shrinks without end (REBOUND's `adaptive_mode 0` stalls the same
way). Positions and velocities
are summed with Kahan compensation, so the remaining error is unbiased
rounding that grows only as the square root of the number of steps (Brouwer's
law). Measured energy errors: 4e-16 on Earth's orbit over 100 years, 1e-15 at
e = 0.9, 1e-13 at e = 0.999 over 50 orbits, 3e-15 across a 0.033 AU
Jupiter–Jupiter encounter. When two point masses fall into each other the
step would shrink below 10⁻¹⁴ yr; IAS15 stops there with an error suggesting
`collisions` or `softening`, rather than grinding on. A force that switches
at a known time (an engine running dry) ends a step exactly there, since no
adaptive step can straddle a jump. With point-mass gravity
and no `until`, `on` or `collisions`, IAS15 runs in the compiled core.

## Forces

| force | how to ask for it | notes |
|---|---|---|
| Newtonian point masses | always on | direct summation, or `tree` |
| Softening | `softening 100 AU` | Plummer softening |
| Oblateness | `j2 1.08e-3` on a body | zonal J2 with an arbitrary spin pole, reaction included |
| Gas disc | `gas_disc { }` in the system | Type I migration and damping (Cresswell & Nelson 2008), gap depth (Kanagawa et al. 2018), Epstein/Stokes drag |
| Planets on a date | `epoch "2026-12-06"` | JPL mean elements with rates; Meeus' lunar terms for the Moon |
| Satellites | `tle "..." "..."` on a body | SGP4/SDP4 at the epoch, then integrated |
| Higher harmonics | `j3`…`j6`, `c22`, `s22`, or `gravity earth` | zonal terms by Legendre recurrence; C22/S22 in the body-fixed frame turning with the body |
| Relativity | `relativity` in the system | two-body 1PN between the dominant mass and each body (Kidder 1995), any mass ratio |
| Gravitational waves | `gravitational_waves` in the system | 2.5PN radiation reaction for every massive pair (Kidder 1995) |
| Frame dragging | `kerr 0.9` on a body, or `frame_dragging` | Lense–Thirring about each spinning body, with back-reaction |
| Radiation + PR drag | `beta 0.05` on a body | Burns, Lamy & Soter (1979) |
| External potential | `potential milkyway` | see below |
| Equilibrium tides | `k2` + `q` on a body | Mignard/Hut constant-lag, with spin evolution |

**Harmonics** are tested two ways: the acceleration matches a finite-difference
gradient of the potential to 1e-5 relative (the limit of the difference itself), and a geostationary satellite
started 35° either side of the stable longitudes drifts toward 75° E and
255° E (105° W), as the C22 and S22 of EGM2008 require. The published fields
are EGM2008 (Pavlis et al. 2012), GRAIL GL0660B (Konopliv et al. 2013), GMM-3
(Genova et al. 2016), Juno (Durante et al. 2020) and Cassini (Iess et al.
2019), rescaled from their reference radius to the body's. Only degree 2 is
tesseral; nothing here resolves mascons.

**Potentials**: `point`, `plummer`, `hernquist`, `nfw`, `disc`
(Miyamoto–Nagai), `logarithmic`, `isothermal`, and `milkyway` — a Hernquist
bulge plus a Miyamoto–Nagai disc plus a logarithmic halo with the parameters of
Johnston, Spergel & Hernquist (1995). Declaring a potential moves the default
frame to `origin`, because the field, not the bodies, now defines where the
centre is.

Velocity-dependent forces (relativity, radiation) make the symplectic
integrators only approximately symplectic. `simulate` says so when it applies.

## Tides

`k2` plus `q` (or `tidal_lag`) raises a lagged equilibrium bulge:

    F_c = -3 k2 G m_j² R⁵ / r⁷ · r̂                        the static bulge
    F_d = -(3 k2 Δt G m_j² R⁵ / r¹⁰)
          · [ 2 r (r·v) + r² ( r × Ω + v ) ]                the lag

The reaction torque drives the spin, so angular momentum is conserved between
spin and orbit. With a quality factor the lag is Δt = 1/(Q·f), where f is the
tidal frequency 2|Ω − n| **floored at n**: the semidiurnal frequency vanishes at
synchronous rotation and would otherwise send the lag to infinity, while the
eccentricity tides still run at about n. For a fast rotator like the Earth the
floor never binds.

This is the equilibrium tide only — no dynamical tides, no inertial waves, no
frequency-dependent Q.

## Analysis

**Chaos.** `report chaos` integrates the linearised (tangent) equations
alongside the orbit and forms MEGNO (Cincotta & Simó 2000). A quasi-periodic
orbit converges to 2; a chaotic one grows linearly, and the growth rate gives
the Lyapunov time.

**Resonances.** `report resonances` finds integer period commensurabilities
from the integration itself, then tracks the resonant argument
φ = pλ_out − qλ_in − (p−q)ϖ_in and reports whether it librates or circulates.
Only *pairwise* arguments are tested: a three-body Laplace resonance like
Io–Europa–Ganymede will show its pairwise 2:1 pairs, but the librating
combination λ₁ − 3λ₂ + 2λ₃ is not among them. The report also refuses to call
libration when the run is shorter than a few resonant periods.

**Stability.** `report stability` gives two independent answers. The *Hill
separation* is geometric: a pair needs about 2√3 ≈ 3.46 mutual Hill radii to be
Hill stable and roughly 10 to survive indefinitely. The *AMD criterion* (Laskar
& Petit 2017) is secular: below β = 1 no redistribution of the system's angular
momentum deficit can bring the pair to crossing orbits. They answer different
questions and can disagree — a tightly packed pair can be AMD stable and still
go chaotic through resonance overlap, which is exactly what
`examples/14_resonance_and_chaos.ibs` shows.

**Periods.** `observe periodogram` runs a Lomb–Scargle search over unevenly
sampled data with the standard [0, 1] normalisation, plus an analytic
false-alarm probability. Treat the FAP as a sanity threshold, not a substitute
for a bootstrap.

**Transit timing.** `observe transit timing` fits T(n) = T₀ + nP by least
squares and reports the residuals in minutes. Note that a system built with
`from archive` uses the archive's *composite* parameters, compiled from
different papers rather than fitted as one dynamical solution, so it starts a
little off its true configuration and its timing variations come out larger
than the published ones.

**Clusters.** `report cluster` gives the virial ratio measured in the
centre-of-mass frame (so a cluster orbiting inside a galaxy is judged on its own
internal state), Lagrangian radii, mass segregation by shell, the unbound
fraction, and the half-mass relaxation time.

## Spacecraft

**Drag** is a = −½ ρ (C_D A / m) |v_rel| v_rel, with v_rel the velocity
relative to air that turns with the planet (its `rotation` about its pole).
The Earth's density is Vallado's (2013, Table 8-4) fit to the CIRA-72
atmosphere at mean solar activity, 0 to 1000 km. The published bands do not
quite meet, so IBScript interpolates the logarithm of the density between
the tabulated altitudes: it passes through every tabulated value and never
jumps, which an adaptive integrator needs. Mars, Venus and Titan are single
exponentials from the NASA fact sheets. Real thermospheric density changes by
a factor of 2 to 10 over the solar cycle, so a predicted lifetime is good to
about that factor, which is also true of every operational model.

**Radiation pressure** on a flat plate is a = C_R L A / (4π c r² m), applied
as an equivalent β = C_R L A / (4π c G M m), so it brings its tiny
Poynting–Robertson terms with it. A source without a `luminosity` is taken to
shine as M⁴.

**Shadows** use the conical model of Montenbruck & Gill (2000, §3.4.2): from
the craft, the source and each body with a radius are two discs on the sky,
and the force is scaled by the fraction of the source's disc still visible.
That gives umbra, penumbra and annular eclipses, and works for any body,
including a moon shading a planet's satellite. The same factor dims `beta`
forces on dust.

**Thrust** is a constant force F along a direction taken afresh at every force
evaluation, relative to the reference body. With a specific impulse the mass
falls at F/(Isp g₀) (g₀ = 9.80665 m/s²) and the acceleration is F/m(t), exact
in time rather than updated once per step; the engine stops at the dry mass,
and an adaptive integrator ends a step exactly at that moment. The craft's
own gravity keeps its starting mass for the rest of the run, which matters
only if the craft is massive enough to pull on something.

| check | IBScript | reference |
|---|---|---|
| Low-thrust spiral, 0.5 N for 20 days, rk4 | Δv from the orbits = Δv burned to 0.05% | Edelbaum (1961): Δv = v₀ − v₁ |
| Ion engine 7000 km → 42164 km, 0.5 N, Isp 3000 s | 4.471 km/s, 141 kg, 96 days | 4.471 km/s by Edelbaum |
| Uniform air, 1 day at 400 km | da/dt within 2% | −ρ (C_D A/m) √(μa) |
| Density at 400 km | 3.73 × 10⁻¹² kg/m³ | 3.725 × 10⁻¹² (Vallado) |
| Time in shadow, 400 km circular orbit, Sun in plane | 0.3900 | asin(R/r)/π = 0.3900 |
| Radiation pressure at 1 AU, 1 m²/kg, C_R = 1 | 4.54 × 10⁻⁶ m/s² | L/(4π AU² c) |

## Gas discs

The disc is a fixed background: Σ(r, t) = Σ₀ (r/r₀)^−p e^(−t/τ) between its edges
(tanh tapers of width H), h = H/r = h₀ (r/r₀)^f. It is not evolved and has no
self-gravity.

**Planets** feel the accelerations of Cresswell & Nelson (2008):
a = −v/t_m − 2(v·r)r/(r² t_e) − 2(v·n)n/t_i, with t_wave = (M/m)(M/Σa²) h⁴/Ω
(Tanaka & Ward 2004) and their fitted dependence on e/h and i/h. The vertical
term is twice theirs: −v_z/t_i damps the vertical velocity at 1/t_i, so the
inclination only at 1/(2t_i), while Tanaka & Ward's t_i is the inclination's
own timescale (REBOUNDx makes the same choice). A planet that opens a gap sees
Σ/(1 + 0.04K), K = q²h⁻⁵/α (Kanagawa et al. 2018). This is the locally
isothermal torque: there are no corotation or thermal torques, so migration is
always inward and there are no planet traps other than the inner edge.

**Solids** feel drag against gas at v_K(1 − η), η = ½h²(p + 2 − f), in the
Epstein regime below 9/4 of the mean free path and with Weidenschilling's (1977)
drag coefficient above it. The gas does not feel the solids back (no streaming
instability, no dust-to-gas feedback).

Checked: a 10 M⊕ planet migrates at Tanaka, Takeuchi & Ward's (2002) rate to
1%; eccentricity and inclination decay at t_e and t_i to 2–3%; a Jupiter's
migration is slowed by exactly the Kanagawa factor; a 0.5 m rock at 30 AU
(St ≈ 1.4) drifts at Nakagawa et al.'s (1986) −2ηv_K St/(1 + St²) to 1%; and
two super-Earths migrating onto the inner edge lock into 3:2 resonance and stay
there (example 24).

## The Galaxy

The **galactic tide** acting on a body at r from the Sun, in axes toward the
Galactic centre (x), along the rotation (y) and to the north Galactic pole
(z), turning at Ω = A − B with the Sun's orbit (Heisler & Tremaine 1986):

    a_x = (A − B)(3A + B) x,   a_y = −(A − B)² y,   a_z = −[4πGρ₀ + 2(A² − B²)] z

The trace is −4πGρ₀, as Poisson's equation requires (tested), and with
ρ₀ = 0.1 M☉/pc³ the vertical period is 84 Myr. The axes come from the J2000
positions of the Galactic centre and north pole, turned into the ecliptic.
With A = B = 0 only the vertical tide is left, which conserves the angular
momentum about the Galactic pole: tested to 10⁻⁷ over 30 Myr while the orbit
itself changes.

**Passing stars** move on straight lines, which is exact enough for the
distant, fast passages that matter. Field stars are drawn as a Poisson process
at the rate n π R² ⟨v⟩ at which they cross a sphere of radius R (`within`):
n = 0.1 pc⁻³, Gaussian velocities of 30 km/s per component less the Sun's
18 km/s, speeds weighted by v (faster stars come by more often), masses from a
Kroupa IMF between 0.08 and 3 M☉, closest approaches uniform over the disc of
radius R. That gives about 15 a Myr within 1 pc; published estimates run from
about 12 (García-Sánchez et al. 2001) to about 20 (Bailer-Jones et al. 2018,
from Gaia). Adaptive integrators feel each star as a force while it
is inside the sphere, fading in and out smoothly over the outer fifth of its
passage. Fixed-step integrators give instead the impulse approximation,
Δv = 2GM/(b v) toward the star's path for each body at its own closest
approach, integrated over the whole line; a flyby test reproduces it to
2 × 10⁻³ with IAS15, and WHFast with kicks agrees with IAS15 following the
passage to 1%.

The Galaxy acts on the Sun too, so what moves a comet is the difference. That
needed two fixes in WHFast, whose democratic heliocentric coordinates assumed
the centre of mass drifts uniformly: an outside acceleration now moves the
centre of mass and only its difference reaches each body (before, a passing
star pulled a comet with its full force, and a system in a galactic
`potential` kept its centre of mass on a straight line); and a restart at
t > 0 now leaves a moving system where it is (it used to jump back by its
velocity times t).

## Strong gravity

**Radiation reaction** is the 2.5PN term of the relative acceleration in
harmonic gauge (Kidder 1995, PRD 52, 821, eq. 2.2c), with M = m₁ + m₂,
η = m₁m₂/M², n = r/r and ṙ = n·v:

    a = (8/5) η (GM)² / (c⁵ r³) [ (18v² + ⅔ GM/r − 25ṙ²) ṙ n − (6v² − 2GM/r − 15ṙ²) v ]

applied to each pair and shared between the two in inverse proportion to
their masses, so momentum is kept exactly. Averaged over an orbit it is
Peters' (1964) decay,

    da/dt = −(64/5) G³ m₁m₂M / (c⁵ a³ (1−e²)^{7/2}) (1 + 73/24 e² + 37/96 e⁴)
    de/dt = −(304/15) e G³ m₁m₂M / (c⁵ a⁴ (1−e²)^{5/2}) (1 + 121/304 e²)

`merger_time` is (5/256) c⁵a⁴ / (G³m₁m₂M) for a circular orbit, times
Mandel's (2021) fit for an eccentric one (within 2% of Peters' equations
integrated directly, for e up to 0.9).

**Frame dragging** (Lense & Thirring 1918) about a body with spin angular
momentum J, on a body at r moving at v relative to it:

    a = 2G / (c² r³) [ 3 (J·r)(r × v) / r² + v × J ]

which turns an orbit's node at 2GJ / (c² a³ (1−e²)^{3/2}). A black hole's
J is χGM²/c; a solid body's is αMR²·2π/P.

| check | IBScript | expected |
|---|---|---|
| da/dt and de/dt, 10 + 9 M☉ at a = 10⁻⁴ AU, e = 0.5, over 30 orbits | within 2% | Peters (1964) |
| Two 30 M☉ black holes from 4500 km, e = 0.2: time to contact | 132.5 s | 133 s (Peters, to the 89 km radii) |
| Hulse–Taylor periastron advance (`relativity`) | 4.224 °/yr | 4.2266 °/yr (Weisberg & Huang 2016) |
| Hulse–Taylor (PSR B1913+16) orbital decay | 3.53 m/yr | 3.5 m/yr (Peters; observed Ṗ agrees to 0.2%) |
| Node of a star at 100 GM/c² round a χ = 0.9 hole, 10 orbits | within 1% | 2GJ / (c² a³ (1−e²)^{3/2}) |
| Momentum, both forces, three bodies | kept to 10⁻¹² | exact |

Only radiation reaction is added at 2.5PN; the conservative part is the 1PN
`relativity` term, and there is no 2PN or spin–orbit
coupling beyond Lense–Thirring, and no spin precession. That is right for a
pulsar or a star round a black hole; for two black holes of similar mass in
their final orbits (v/c above about 0.2) only numerical relativity will do.

## Evolving stars

A body with an `age` follows `stellar.state_at`'s track (the same analytic
fits behind `star` and the HR diagrams: broken power-law main sequence, a
giant branch climbing toward the Hayashi line, standard remnants), with mass
lost on the giant branch by a Reimers wind, dM/dt = −η 4×10⁻¹³ L R / M. That
integrates exactly to

    M² = M₀² − (M₀² − M_end²) I(t) / I(t_end),     I = ∫ L R dt

with η fixed so that the star ends at its remnant mass (initial-final mass
relation 0.109 M + 0.394 for white dwarfs): most of the mass goes near the
tip, where the star is largest and brightest. A star that ends as a neutron
star or black hole loses winds down to 70% of its birth mass and the rest at
once, in its supernova; no natal kick is applied.

Before every step each evolving star's mass, radius and luminosity are set to
the track. The wind leaves isotropically, so the star's velocity is
unchanged and only its pull weakens. WHFast and hybrid, which hold the central
mass, start again whenever it has changed by 10⁻⁷; the other integrators read
masses afresh at every evaluation and start again only after a change of
10⁻³ (a supernova would otherwise mislead IAS15's predictor). Changes in
luminosity do not yet alter radiation forces set up at the start of a run.

Checks (tests): through 45% of a 15 M☉ star's giant branch a planet at
1000 AU keeps a·M constant to 1% and its orbit round, and WHFast agrees with
IAS15 to 0.2%; the supernova that takes it from 10.5 to 1.4 M☉ unbinds a
planet at 50 AU, as losing more than half the mass at once must. Example 27
shows both regimes around one star: a·M constant to 4 digits at 100 AU, an
orbit of e = 0.74 at 30,000 AU. The tracks themselves are approximate: the
Sun's giant radius peaks at 77 R☉ here, against about 200 on the real
red-giant branch.

## Comets and asteroids

Non-gravitational forces follow the model of JPL's orbit determination, in
the body's radial, transverse and normal directions about the Sun (n̂ along the
orbital angular momentum, t̂ = n̂ × r̂):

    a = g(r) (A1 r̂ + A2 t̂ + A3 n̂)

For comets, g is Marsden, Sekanina & Yeomans's (1973) water-ice law,
g(r) = α (r/r₀)^-2.15 (1 + (r/r₀)^5.093)^-4.6142 with r₀ = 2.808 AU and α
normalising g(1 AU) to 1. For asteroids' Yarkovsky effect (Farnocchia et al.
2013) only A2 acts, with g = (1 AU/r)². Averaged over an orbit, that drifts
the semi-major axis at

    da/dt = 2 A2 (1 AU)² / (√(μa) (1 − e²))

which is how a drift given as da/dt becomes an A2. The asymmetric-outgassing
time offset (JPL's DT) is not modelled.

Checks (tests): Bennu with JPL's A2 = −4.6 × 10⁻¹⁴ AU/day² drifts at −287 m/yr
(JPL: −284.6, from the unrounded A2); a drift given as −284 m/yr comes out at
−284.0; a comet's change in semi-major axis over three orbits matches the
orbit-averaged Gauss equations, computed independently by quadrature, to 1%.

## Time and the Earth

Dates are held as TDB Julian dates. UTC → TAI uses the IERS leap-second table
(37 s since 2017); TT = TAI + 32.184 s; TDB − TT is the leading
Fairhead–Bretagnon term (under 2 ms). UT1 is taken equal to UTC, which is off by
under 0.9 s: up to 400 m along the equator.

The Earth's orientation on a date is IAU 1976 precession, the four largest terms
of IAU 1980 nutation, and Greenwich sidereal time. Turning a TEME vector into
J2000 this way matches Vallado's worked example (2013, ex. 3-15) to 0.5 m. Over
a run the pole is held fixed: it precesses 50″ a year.

**SGP4** is a port of the reference implementation (Vallado, Crawford, Hujsak
& Kelso 2006), with the deep-space and resonance terms. Over the 33 element sets
of Vallado's verification file, at 1357 times between −1440 and +1440 minutes
and the published end points, it agrees with the C++ reference to 3.5 × 10⁻⁸ km,
and the error codes (decay, eccentricity out of range) agree at every point.

**Handing over to the integrator.** A TLE's state carried on by IBScript with
SGP4's own J2–J4 and nothing else stays within 0.4 km of SGP4 after a day
(an independent fourth-order integration of the same problem: 0.9 km). With the
full EGM2008 field, the Sun, the Moon and the air it parts from SGP4 by a few
km a day, which is about how far SGP4 itself is from the truth.

**The Sun's GM.** Masses are in solar masses, so the force constant is
G M☉. It is fixed by the IAU 2015 nominal GM☉ = 1.32712440041 × 10²⁰ m³/s²,
with the solar mass in kilograms derived from it and G. Taking G and M☉ in
kilograms separately, as versions before this one did, made G M☉ 3 × 10⁻⁵ too
large: every period was 1.5 × 10⁻⁵ short, eight minutes a year, and a
satellite drifted 0.25° along its orbit in a day.

## Collisions

`simulate ... collisions` sweeps every step for overlapping pairs, testing the
closest approach *within* the step rather than sampling its endpoints, so a fast
encounter cannot pass straight through another body between checks. A merger
conserves mass and momentum exactly and sums volumes. It does not conserve
energy: the relative kinetic energy is lost inelastically, and collapsing two
bodies onto their centre of mass shifts the potential because gravity is not
linear in position. `report energy drift` measures the integration error
*between* mergers and reports the merger bookkeeping separately, so the two are
never confused.

Before deciding what happens, the pair is wound back along its relative
straight-line path to the moment of contact, so the outcome sees the impact
geometry rather than however far the step carried them into each other.

**Bounces** (`collisions bounce`) treat bodies as hard spheres: the
approaching normal relative velocity v_n becomes -ε v_n, which conserves
momentum and loses a fraction 1 - ε² of the normal kinetic energy. The pair is
set just apart, so the same touch is not seen twice. A pair that keeps falling
back onto itself is resting and is merged: when a bounce would lift the pair
apart by less than 1% of their contact distance (ε v_n < 0.1 v_esc, since the
rise is (ε v_n / v_esc)² of it), or after 100 bounces.

**Fragmentation** (`collisions fragment`) follows Leinhardt & Stewart (2012,
ApJ 745, 79) as Childs & Steffen (2022, MNRAS 511, 3814) implement it for
N-body work. With M_tot the total mass, γ = M_p/M_t, μ the reduced mass, b the
impact parameter (sine of the impact angle) and v_esc the mutual escape speed
at contact:

1. v ≤ v_esc: a **merger**.
2. A grazing impact, b > R_t/(R_t+R_p), merges if it is slower than Genda et
   al.'s (2012) critical speed (c₁Γ²Θ^2.5 + c₂Γ² + c₃Θ^2.5 + c₄) v_esc with
   Γ = (M_t-M_p)/M_tot and Θ = 1-b. Faster, it is a **hit-and-run**: the target
   keeps its mass, and the projectile loses what the reverse impact (the
   projectile struck by the slice of target in its path) says it does.
3. Otherwise the specific impact energy Q_R = μv²/(2M_tot) is compared with the
   catastrophic disruption threshold

       Q*_RD = c* (4/5) π ρ₁ G R_C1²     (c* = 1.9, ρ₁ = 1 g/cm³, R_C1 the radius of M_tot at ρ₁)

   corrected by ((1+γ)²/4γ)^(2/3μ̄ - 1) for unequal masses and by
   (μ/μ_α)^(2 - 3μ̄/2) for the fraction α of the projectile that actually
   hits (μ̄ = 0.36). The largest remnant is M_lr = M_tot(1 - Q_R/2Q'*_RD), or
   0.1 M_tot (Q_R/1.8Q'*_RD)^-1.5 beyond Q_R = 1.8Q'*_RD (**super-catastrophic**);
   **partial accretion** if M_lr exceeds the target, **erosion** if not.

The debris, M_tot - M_lr - M_slr, is cut into equal fragments no lighter than
`min_fragment`, at most 30, placed evenly round a circle of four contact
distances in the plane of the impact and moving straight out at 1.05 v_esc.
The remnants take up whatever keeps the centre of mass and the total momentum
exactly where they were; the energy change is reported with the mergers'.
Remnants and fragments have the density of what they came from.

Equal-mass bodies hitting head-on lose half their mass at about 2 v_esc.
Fragments do not feel a gas disc's drag, and they are point masses for any
J2 or tide their parent had.

## Speed: the compiled core

IBScript runs without a compiler, but uses one when it can. On the first run it
builds a small C library (`ibscript/physics/_fast.c`) into
`~/.cache/ibscript` and loads it with ctypes; if there is no compiler, the
build fails, or `IBSCRIPT_NO_FAST=1` is set, everything stays in Python and
gives the same answers more slowly.

The compiled core takes over the stretch of steps between two snapshots when
nothing needs to look at the system in between: `euler`, `leapfrog`,
`yoshida`, `pefrl`, `whfast` and `ias15` with point-mass gravity (softening and `fixed`
bodies are fine), and no `until`, `on`, `collisions` or extra forces. Large-N
force evaluations for every other integrator also use it. A run that used it
says `compiled` in its summary line. Store fewer snapshots (`sample`) for the
biggest gain.

| run | pure Python | compiled | speed-up |
|---|---|---|---|
| WHFast, four giant planets, 0.5 yr step | 30,000 steps/s | 1,060,000 steps/s | 35× |
| Yoshida, same | 79,000 steps/s | 3,500,000 steps/s | 44× |
| Leapfrog, same | 217,000 steps/s | 5,900,000 steps/s | 27× |
| Leapfrog, N = 1000 cluster | 51 ms/step | 16 ms/step | 3× |

The C loops mirror the Python ones operation for operation. Leapfrog and the
other fixed-step schemes agree to the last digit printed; WHFast's Kepler
solver agrees to about 10⁻⁹ AU after 40,000 steps, which is rounding. The test
suite runs both paths against each other.

## Scaling

Direct summation is O(N²) and vectorised through NumPy in row blocks, so memory
stays bounded (~67 MB) no matter how large N gets. Below 12 bodies plain Python
is faster than NumPy and is used instead. `tree` switches to Barnes–Hut,
O(N log N), with `theta` controlling the accuracy trade (θ = 0 is exact,
θ = 0.5 costs about 0.4% force error). The tree walk is pure Python, so it only
wins over the vectorised direct sum at large N; its real use is problems too big
for an N² pair array.

## Planet interiors and atmospheres

`planet` declarations are solved by `ibscript/physics/planet.py`, in SI.

**Structure.** Hydrostatic equilibrium and mass continuity,
dP/dr = −G m ρ / r², dm/dr = 4π r² ρ, integrated outward with RK4 from a
trial central pressure; the layer changes where the enclosed mass crosses its
share, and the integration lands exactly on the surface pressure (zero for a
rocky body, 1 bar for a giant). The central pressure is found by bisection in
log P until the enclosed mass matches to 10⁻⁷. Step sizes are fixed for the
whole bisection — letting them depend on the previous trial made the
bisection chase a moving target in puffy envelopes.

**Equations of state.** Iron, perovskite and water use the modified
polytropes of Seager et al. (2007), ρ = ρ₀ + c Pⁿ. The upper mantle is
olivine, a third-order Birch–Murnaghan fit (ρ₀ 3350, K₀ 130 GPa, K′ 4.3),
switching to perovskite at 23.8 GPa — without that phase, Earth came out 4%
small. `alloy` is iron 5% lighter, since real cores contain S, O and Si.
Thermal expansion: ρ(P,T) = ρ_cold / (1 + α(T − 300 K)), with α falling with
compression as α₀(ρ₀/ρ)^δ; the structure and the temperature profile are
iterated three times. H/He is P = K ρ² with K calibrated on Jupiter and scaled
in proportion to the 1-bar temperature, which brings the ice giants within
2%.

**Temperature.** An adiabat from the surface down, dT/dP = α T / (ρ c_p), with
a step (default 1000 K) at each layer boundary for the thermal boundary layer,
or the `potential temperature` of the mantle if given. A giant's 1-bar
temperature is 1.35 (T_eq⁴ + T_int⁴)^¼ with T_int ≈ 100 K (M/M_J)^0.3,
roughly the internal heat left after 4.5 Gyr.

**Shape and response.** C/MR² is integrated from the profile. The fluid Love
number comes from Radau's equation, dη/dr solved outward through the density
profile; J2 = k2,fluid q / 3 with q = Ω²R³/GM, and the flattening
f = 3/2 J2 + q/2. The tidal k2 is the fluid value reduced by the rigidity of
the outermost layer, k2 = k2,fluid / (1 + 19μ/(2ρgR)); a fluid envelope has
none. Q defaults to 12 for an ocean world (like the Earth, whose Q is set by
its oceans), 100 for rock or ice and 3 × 10⁴ for giants.

**Atmosphere.** A grey two-stream greenhouse, T_s⁴ = T_eq⁴ (1 + ¾τ), with
T_eq from the insolation and albedo (full redistribution). The troposphere
follows the dry adiabat g/c_p (or the `lapse` you give) up to the skin
temperature T_eq 2^−¼, isothermal above; the pressure profile integrates
hydrostatic balance with gravity falling off with height. Mean molecular
weight and c_p come from the gas mixture. Jeans escape compares the escape
speed with each gas's thermal speed at the exosphere (default five times the
skin temperature); a ratio above 6 keeps a gas for billions of years. The
transmission-spectrum feature is 2HR/R⋆² per scale height.

**Environment.** Water's phase uses the Clausius–Clapeyron boiling point at
the surface pressure. The ice line comes from an annual-mean latitude profile
T(φ) = T + 40 K (⅓ − sin²φ). The magnetopause stand-off is the
Chapman–Ferraro pressure balance, r/R = (2B²/(μ₀ p_wind))^⅙, with the wind
pressure scaled with the insolation. Habitable-zone limits are Kopparapu et
al. (2013).

## Uncertainties, observations and fitting

**Measured values.** In a trial, `x +- sigma` is a fresh normal draw;
masses, radii, eccentricities, semi-major axes and periods are cut off at
zero. `from archive ... with uncertainties` draws the star's mass once per
trial and derives each semi-major axis from the drawn period and mass by
Kepler's third law, as it was measured: drawing a and P independently
scatters the periods by the archive's error on a (8% for some planets) and
destroys resonant chains.

**Closest approaches.** `min_separation` first refines each local minimum
between snapshots on a Hermite interpolant, then integrates again with IAS15
around the best candidates, carrying only the massive bodies and the pair.
The nominal miss distance in `examples/30_uncertainty.ibs` agrees to 0.2 km
at samplings of 0.005, 0.01 and 0.02 yr; the snapshot minimum alone misses
by up to the distance covered in one sample.

**What a telescope sees.** Observing times (a cadence, random epochs, nights
and seasons) are generally not snapshot times. Positions there come from a
quintic Hermite interpolant through positions, velocities and the
accelerations of the run's own force model; velocities are its derivative.
Radial velocities agree with a run sampled at the observing times to 0.05%
of the semi-amplitude. Light travel time is the Rømer delay −r·d̂/c of each
body relative to the barycentre. Noise is Gaussian and independent.

**Transit times** are found on a cubic Hermite interpolant of the planet's
position relative to the star: the mid-time by golden-section search for the
least projected separation, the contacts by bisection. Each gap between
snapshots is checked too, with a bound on how far the interpolant can bow
from its chord (4/27 of the gap times the velocity change), so a transit
shorter than the sampling is not missed. A four-hour transit sampled every
0.3 days: 20 of 20 found (7 before this check), mid-times within 0.01
minutes of a run sampled hourly.

**Fitting.** `fit` samples the posterior with the affine-invariant ensemble
"stretch move" (Goodman & Weare 2010; Foreman-Mackey et al. 2013, `emcee`),
a = 2, updating the two halves of the ensemble in turn so that a half can be
evaluated in parallel. Log priors are applied in the parameter's own space
(the logarithm for `log` priors). The integrated autocorrelation time is
estimated per parameter from the walker-averaged autocorrelation function
with Sokal's automatic window (c = 5). The reported interval is the 16th to
84th percentile.

| test | result | expected |
|---|---|---|
| Correlated 2D Gaussian, ρ = 0.8, scales 1 and 1000 | σ within 10%, ρ within 0.05 | exact |
| `likelihood -0.5((x−2)/0.5)²` | mean 2, σ 0.5 | exact |
| Needle 10⁻⁶ of the prior's width, with `start` | mean within 0.3σ, σ within 25% | exact |
| 25 RVs at 4 m/s, K = 49 m/s | m sin i = 0.447 ± 0.011 Mjup, P = 6.3102 d | 0.45 Mjup, 6.31 d |
| 12 RVs and 8 transit times, jointly | 1.801 ± 0.033 Mjup, P to 5 s | 1.8 Mjup, 3.71 d |

## What is approximate

- Relativity is the two-body 1PN term between the dominant mass and each
  other body, not the full Einstein–Infeld–Hoffmann problem; radiation reaction is 2.5PN, with no
  2PN terms or spin precession (see Strong gravity).
- The IAU rotation model drops the small secular and periodic terms.
- Stellar structure and evolution are analytic fits (see `docs/LANGUAGE.md`).
- The logarithmic halo has no outer truncation, so escape speeds far from the
  centre come out high.
- Merger energy, as described above.
- `hybrid` switches method rather than smoothly changing the Hamiltonian, so
  each encounter costs a small energy jump; away from encounters the error
  stays bounded as under plain WHFast.
- Planet interiors are spherical, layered and adiabatic; the Love number uses
  the rigidity of the outermost layer only, so a thin shell over a liquid core
  (Mercury, k2 ≈ 0.5) or an ice shell over an ocean (Titan) comes out too
  stiff — set `rigidity` by hand. Uranus and Neptune's C/MR² come out low
  (0.17 vs 0.22), because real ice giants are not three clean layers. The
  atmosphere is grey and cloud-free in its radiative transfer; `clouds` only
  affects the rendering.
- `likelihood radial velocity` assumes the quoted errors are the whole
  scatter: there is no stellar jitter term, and the only offset fitted is one
  systemic velocity (no per-instrument offsets or trends).
  `likelihood transits` pairs each measured time with the nearest model
  transit, so a model whose period is off by more than half a period over
  the baseline matches the wrong transits; keep period priors honest.
- Transit-timing posteriors are sharp, curved and many-peaked. The stretch
  move samples them slowly, and walkers spread across a wide prior can stay
  on the wrong peak: use `start` and check the autocorrelation column.
- Tides are the equilibrium model with a single lag, and AMD stability ignores
  resonances, which can protect a chain it calls unstable (TRAPPIST-1 is the
  standard example).
