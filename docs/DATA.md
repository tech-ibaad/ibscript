# Where IBScript's data comes from

Everything below is real measured data from a published source. Nothing here is
invented, and nothing here is fitted by eye. Each item says what it is, where it
came from, how it is licensed, and what IBScript does to it.

| what | source | licence | used for |
|---|---|---|---|
| Planetary elements (J2000) | JPL approximate ephemerides (Standish) | public domain | default `preset` orbits |
| State vectors at a date | [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/) | public domain | `ephemeris horizons at "…"` |
| Rotation poles and prime meridians | IAU/WGCCRE 2015 report | public domain | axial tilt, spin rate, spin phase |
| Bright stars | Yale Bright Star Catalogue V/50 (Hoffleit & Warren 1991) via [VizieR/CDS](https://vizier.cds.unistra.fr/) | public domain | the starfield |
| Constellation figures | IAU figures via [d3-celestial](https://github.com/ofrohn/d3-celestial) (Olaf Frohn) | BSD | constellation lines |
| Earth surface map | NASA Earth Observatory, Blue Marble: Next Generation | public domain | Earth's globe |
| Moon surface map | NASA/GSFC/ASU, LROC WAC colour mosaic | public domain | the Moon's globe |
| Other planet maps, Sun, ring profile | [Solar System Scope](https://www.solarsystemscope.com/textures/) | **CC BY 4.0** | the other globes |

The two build scripts that fetch and prepare this are `tools/build_sky.py` and
`tools/build_textures.py`; both are re-runnable and record exactly what they did.

## Details

**Ephemeris.** `ephemeris horizons at "2026-01-01"` asks Horizons for each
body's heliocentric ecliptic J2000 position and velocity at that instant and
uses them as initial conditions. Replies are cached in `~/.cache/ibscript`
(override with `IBSCRIPT_CACHE`), so a script hits the network once and then
runs offline. If JPL cannot be reached and nothing is cached, IBScript says so
and falls back to the mean elements rather than failing.

Set `IBSCRIPT_OFFLINE=1` to forbid the network entirely, for CI or a machine
without access: cached replies are still used, Horizons falls back to the mean
elements as above, and `from archive` stops with a message naming the missing
system instead of waiting on a timeout.

Integrating the real 2026-01-01 vectors forward and reading the osculating
elements back out gives a = 0.38709, 0.72331, 1.00050, 1.52362, 5.2035, 9.5242,
19.2249, 30.0084 AU for Mercury to Neptune — the real values.

**Rotation.** Each preset carries the IAU pole right ascension and declination
(α₀, δ₀), the prime-meridian angle W₀ and its rate Ẇ. IBScript rotates the pole
into ecliptic J2000, takes the prime meridian from the ascending node of the
body's equator on the ICRF equator, and advances W to the scene's epoch. So
Earth's axis really points at Polaris, Uranus really lies on its side, Venus
really turns backwards, and a body's rotation rate is the sidereal one.
Small secular and periodic terms in the IAU model are dropped.

**Sky.** 8,751 stars to V = 6.6 with their B−V colours, rotated from equatorial
to ecliptic J2000 with the standard obliquity, 23.4392911°. `view` embeds those
brighter than V = 6.0 (5,080 stars) plus the 89 IAU constellation figures and 68
proper names. Star brightness on screen follows 10^(−0.4 V); colour follows B−V.
The faint wash behind them and the Milky Way band are procedural, but the band
is placed on the real galactic pole.

**Surface maps.** 1024 × 512 equirectangular, sampled by longitude and latitude
in each body's own IAU frame, converted from sRGB to linear before lighting.
The maps are real imagery; what IBScript adds on top — cloud decks, atmospheric
scattering, specular glint on water — is procedural.

## What is *not* real

- Surface maps have no meaningful registration to the prime meridian beyond
  each map's own convention, so the sub-solar longitude is approximate even
  though the rotation rate and pole are exact.
- Cloud patterns are procedural noise, not weather.
- Stellar structure and evolution (`star`, `population`) are analytic fits, as
  `docs/LANGUAGE.md` says at more length.
- The Milky Way's dust structure is noise; only its position is real.

## Attribution

The Solar System Scope textures are CC BY 4.0 and require attribution. Every
scene IBScript generates carries the credit line in its header panel, and
`ibscript/data/textures/CREDITS.md` lists every map with its source URL.
