# Contributing to IBScript

Thanks for helping. Bug reports, physics corrections, new examples and
documentation fixes are all welcome.

## Reporting a bug

Open an issue with:

- the smallest `.ibs` script that shows the problem,
- what you expected and what happened (paste the full output; run with
  `ibs --debug run script.ibs` if IBScript itself crashed),
- `ibs --version`, your Python version and your operating system.

A wrong *physical* answer is a bug too. Say what you compared against: an
analytic result, a paper, REBOUND, JPL Horizons.

## Setting up

```bash
git clone https://github.com/tech-ibaad/ibscript.git
cd ibscript
pip install -e '.[plots,fast]'      # editable install; both extras are optional
```

IBScript has no required dependencies, and it has to stay that way: it must
run in a bare Python 3.8 or newer.

## Before you open a pull request

```bash
python -m unittest discover -s tests                     # the whole suite
IBSCRIPT_NO_FAST=1 python -m unittest discover -s tests  # without the compiled core
ibs validate                                             # problems with known answers
for f in examples/*.ibs; do ibs check "$f"; done         # every example parses
```

CI runs these on Linux, macOS and Windows for Python 3.8 to 3.13, offline
(`IBSCRIPT_OFFLINE=1`), so tests must not need the network.

Please also:

- **add a test** for every fix and feature. For physics, test against a known
  answer (an analytic formula, a published value, another code), and put the
  source in a comment;
- **document** new syntax in `docs/LANGUAGE.md` and new physics, with how it
  was validated and what it leaves out, in `docs/PHYSICS.md`;
- **add a line to `CHANGELOG.md`** under *Unreleased*;
- keep scripts that run under 1.x running: the language follows semantic
  versioning, so changing what existing syntax means needs a major version;
- write error messages that say what is wrong and how to fix it, with the line
  and column, like the existing ones.

## Code layout

| path | what is there |
|---|---|
| `ibscript/lexer.py`, `parser.py`, `ast_nodes.py` | the language |
| `ibscript/interpreter.py`, `units.py` | runs statements, checks units, writes reports and files |
| `ibscript/charts.py`, `scene3d.py`, `render3d.py` | SVG plots, 3D projections and the WebGL viewer |
| `ibscript/horizons.py`, `archive.py`, `catalog.py` | JPL Horizons, the NASA Exoplanet Archive and the built-in presets |
| `ibscript/physics/` | integrators, forces, Kepler, observations, the sampler, the C core (`_fast.c`) |
| `ibscript/data/` | catalogues, surface maps and the star catalogue |
| `examples/` | the bundled examples, shipped inside the package |
| `tools/` | scripts that rebuild the data files and compare against REBOUND |
| `tests/test_ibscript.py` | the test suite |

## Licence

By contributing you agree that your contribution is licensed under the
project's MIT licence.
