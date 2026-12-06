"""Command-line front end:  ibs run model.ibs"""
from __future__ import annotations

import argparse
import os
import sys

from . import __version__
from .errors import IBScriptError
from .interpreter import Interpreter, run_source
from .parser import parse

EXAMPLES_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "examples")


def _read(path):
    if path == "-":
        return sys.stdin.read(), "<stdin>"
    with open(path, "r", encoding="utf-8") as fh:
        return fh.read(), path


def cmd_run(args):
    source, name = _read(args.file)
    out_dir = args.out or (os.path.dirname(os.path.abspath(name))
                           if name != "<stdin>" else os.getcwd())
    run_source(source, name, out_dir, quiet=args.quiet)
    return 0


def cmd_check(args):
    source, name = _read(args.file)
    prog = parse(source, name)
    print("%s: OK - %d statements" % (name, len(prog.statements)))
    return 0


def cmd_examples(args):
    if not os.path.isdir(EXAMPLES_DIR):
        print("no examples bundled with this install")
        return 1
    files = sorted(f for f in os.listdir(EXAMPLES_DIR) if f.endswith(".ibs"))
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
    print("\nrun one with:  ibs run %s/<name>.ibs" % EXAMPLES_DIR)
    return 0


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


def main(argv=None):
    p = argparse.ArgumentParser(
        prog="ibs", description="IBScript - a small language for astronomical simulations")
    p.add_argument("--version", action="version", version="IBScript " + __version__)
    sub = p.add_subparsers(dest="cmd")

    r = sub.add_parser("run", help="run a .ibs script")
    r.add_argument("file", help="script to run ('-' for stdin)")
    r.add_argument("-o", "--out", help="directory for generated files "
                                       "(default: next to the script)")
    r.add_argument("-q", "--quiet", action="store_true",
                   help="write the output files but print nothing")
    r.set_defaults(func=cmd_run)

    c = sub.add_parser("check", help="parse a script without running it")
    c.add_argument("file")
    c.set_defaults(func=cmd_check)

    e = sub.add_parser("examples", help="list or print bundled examples")
    e.add_argument("name", nargs="?", help="print the example whose name contains this")
    e.set_defaults(func=cmd_examples)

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


if __name__ == "__main__":
    sys.exit(main())
