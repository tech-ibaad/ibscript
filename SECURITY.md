# Security

## Running scripts you did not write

An IBScript script is a program. Treat one from a stranger like a shell
script:

- `into "..."` in `record`, `plot`, `observe`, `view` and the other output
  statements writes to whatever path it is given, overwriting files that
  are there;
- `include` reads other files, and `fit` and data statements read CSV files;
- `ephemeris horizons` and `from archive` fetch data from NASA/JPL Horizons
  (`ssd.jpl.nasa.gov`) and the NASA Exoplanet Archive
  (`exoplanetarchive.ipac.caltech.edu`), and cache the replies under
  `~/.cache/ibscript`. Set `IBSCRIPT_OFFLINE=1` to forbid network access;
- nothing limits how long a run takes or how much memory it uses: a tiny
  time step over a long span can run for hours.

Scripts cannot run shell commands or Python code.

If you run untrusted scripts, for example in a web service, run them in a
sandbox (a container with no network, a read-only file system apart from a
scratch directory, and CPU, memory and time limits).

## Reporting a vulnerability

Please report security problems privately, through GitHub's
[private vulnerability reporting](https://github.com/tech-ibaad/ibscript/security/advisories/new),
not in a public issue. Expect a reply within a week. Fixes go into the latest
1.x release.
