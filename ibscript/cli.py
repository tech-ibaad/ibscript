"""Command-line front end:  ibs run model.ibs"""
from __future__ import annotations

import argparse
import os
import sys

from . import __version__
from .errors import IBScriptError
from .interpreter import Interpreter, check_source, parse_override
from .parser import parse

_HERE = os.path.dirname(os.path.abspath(__file__))


def _examples_dir():
    """The repository's examples/ when running from a checkout, otherwise the
    copy installed inside the package."""
    for d in (os.path.join(os.path.dirname(_HERE), "examples"),
              os.path.join(_HERE, "examples")):
        if os.path.isdir(d) and any(f.endswith(".ibs") for f in os.listdir(d)):
            return d
    return None


def _read(path):
    if path == "-":
        return sys.stdin.read(), "<stdin>"
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read(), path


_ACTIVE = []           # the interpreter of the running script, for crash reports


def cmd_run(args):
    source, name = _read(args.file)
    out_dir = args.out or (os.path.dirname(os.path.abspath(name))
                           if name != "<stdin>" else os.getcwd())
    overrides = dict(parse_override(s) for s in (args.set or []))
    interp = Interpreter(source, name, out_dir, args.quiet, overrides=overrides)
    _ACTIVE.append(interp)
    interp.execute(parse(source, name))
    for unused in sorted(set(interp.overrides) - interp.overrides_used):
        interp.echo("note: --set %s was never used by the script" % unused, force=True)
    interp.report_checks()
    return 0


def cmd_check(args):
    source, name = _read(args.file)
    prog = check_source(source, name)
    print("%s: OK - %d statements" % (name, len(prog.statements)))
    return 0


def cmd_examples(args):
    import shutil
    EXAMPLES_DIR = _examples_dir()
    if EXAMPLES_DIR is None:
        print("no examples bundled with this install")
        return 1
    files = sorted(f for f in os.listdir(EXAMPLES_DIR) if f.endswith(".ibs"))
    if args.copy:
        os.makedirs(args.copy, exist_ok=True)
        chosen = [f for f in files if not args.name or args.name in f]
        for f in chosen:
            dest = os.path.join(args.copy, f)
            if os.path.exists(dest):
                print("  kept   %s (already there)" % dest)
                continue
            shutil.copyfile(os.path.join(EXAMPLES_DIR, f), dest)
            print("  copied %s" % dest)
        print("\nrun one with:  ibs run %s" % os.path.join(args.copy, chosen[0])
              if chosen else "no example matching %r" % args.name)
        return 0 if chosen else 1
    if args.name:
        matches = [f for f in files if args.name in f]
        if not matches:
            print("no example matching %r; available: %s" % (args.name, ", ".join(files)))
            return 1
        with open(os.path.join(EXAMPLES_DIR, matches[0]), encoding="utf-8") as fh:
            sys.stdout.write(fh.read())
        return 0
    for f in files:
        first = ""
        with open(os.path.join(EXAMPLES_DIR, f), encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    first = line.lstrip("# ").strip()
                    break
        print("  %-34s %s" % (f, first))
    if os.access(EXAMPLES_DIR, os.W_OK) and \
            os.path.dirname(EXAMPLES_DIR) == os.path.dirname(_HERE):
        print("\nrun one with:  ibs run %s/<name>.ibs" % EXAMPLES_DIR)
    else:
        print("\ncopy them somewhere to run them (they write their figures "
              "next to themselves):\n  ibs examples --copy my_examples")
    return 0


def cmd_validate(args):
    from . import validation
    if args.list:
        for c in validation.CASES:
            print("%-40s %s (%s)" % (c.name, c.reference, c.source))
        return 0
    return 1 if validation.run(args.names) else 0


def cmd_repl(args):
    interp = Interpreter("", None, args.out or os.getcwd())
    print("IBScript %s - type statements, or 'quit'. Blocks: keep typing until "
          "braces balance." % __version__)
    buf = []
    depth = 0
    while True:
        try:
            line = input("... " if buf else "ibs> ")
        except (EOFError, KeyboardInterrupt):
            print()
            return 0
        if not buf and line.strip() in ("quit", "exit", ":q"):
            return 0
        buf.append(line)
        depth += line.count("{") - line.count("}")
        if depth > 0:
            continue
        src = "\n".join(buf)
        buf = []
        depth = 0
        if not src.strip():
            continue
        try:
            interp.source = src
            for stmt in parse(src, "<repl>").statements:
                interp.exec_stmt(stmt)
        except IBScriptError as exc:
            print(exc.render(), file=sys.stderr)
        except Exception as exc:                      # pragma: no cover
            print("internal error: %s" % exc, file=sys.stderr)


def _safe_stdout():
    """Output uses ±, °, ☉ and box rules. A console or pipe that cannot encode
    them (cp1252 on Windows) gets a replacement character, not a crash."""
    for stream in (sys.stdout, sys.stderr):
        enc = (getattr(stream, "encoding", None) or "").lower().replace("-", "")
        if enc != "utf8" and hasattr(stream, "reconfigure"):
            try:
                stream.reconfigure(errors="replace")
            except (ValueError, OSError):
                pass


def main(argv=None):
    _safe_stdout()
    p = argparse.ArgumentParser(
        prog="ibs", description="IBScript - a small language for astronomical simulations")
    p.add_argument("--version", action="version", version="IBScript " + __version__)
    p.add_argument("--debug", action="store_true",
                   help="show Python's traceback when IBScript itself fails")
    sub = p.add_subparsers(dest="cmd")

    r = sub.add_parser("run", help="run a .ibs script")
    r.add_argument("file", help="script to run ('-' for stdin)")
    r.add_argument("-o", "--out", help="directory for generated files "
                                       "(default: next to the script)")
    r.add_argument("-q", "--quiet", action="store_true",
                   help="write the output files but print nothing")
    r.add_argument("-s", "--set", action="append", metavar="NAME=VALUE",
                   help="override a `let` in the script, e.g. --set a=1.2AU "
                        "(repeatable; the value is an IBScript expression)")
    r.set_defaults(func=cmd_run)

    c = sub.add_parser("check", help="parse a script without running it")
    c.add_argument("file")
    c.set_defaults(func=cmd_check)

    e = sub.add_parser("examples", help="list or print bundled examples")
    e.add_argument("name", nargs="?", help="print the example whose name contains this")
    e.add_argument("--copy", metavar="DIR",
                   help="copy the examples (or the one matching NAME) into DIR")
    e.set_defaults(func=cmd_examples)

    v = sub.add_parser("validate", help="run classic problems with known answers "
                                         "and check this install reproduces them")
    v.add_argument("names", nargs="*", help="run only the cases whose name contains one of these")
    v.add_argument("--list", action="store_true", help="list the cases without running them")
    v.set_defaults(func=cmd_validate)

    q = sub.add_parser("repl", help="interactive session")
    q.add_argument("-o", "--out")
    q.set_defaults(func=cmd_repl)

    args = p.parse_args(argv)
    if not getattr(args, "func", None):
        p.print_help()
        return 1
    try:
        return args.func(args)
    except IBScriptError as exc:
        print(exc.render(), file=sys.stderr)
        return 1
    except FileNotFoundError as exc:
        print("ibs: %s" % exc, file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("\nibs: interrupted", file=sys.stderr)
        return 130
    except Exception as exc:                       # a bug in IBScript, not the script
        if args.debug:
            raise
        where = ""
        node = getattr(_ACTIVE[-1], "current", None) if _ACTIVE else None
        if node is not None and getattr(node, "line", None):
            where = " while running line %d of %s" % (
                node.line, os.path.basename(_ACTIVE[-1].filename or "the script"))
        print("ibs: internal error%s: %s: %s\n"
              "This is a bug in IBScript, not in your script. Run again with "
              "`ibs --debug run ...` for the details, and please report it."
              % (where, type(exc).__name__, exc), file=sys.stderr)
        return 70


if __name__ == "__main__":
    sys.exit(main())
