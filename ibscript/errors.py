"""Error types for IBScript, with source-pointing messages."""
from __future__ import annotations


class IBScriptError(Exception):
    """Base class for every error raised by IBScript."""

    def __init__(self, message, line=None, col=None, source=None, filename=None, hint=None):
        super().__init__(message)
        self.message = message
        self.line = line
        self.col = col
        self.source = source
        self.filename = filename
        self.hint = hint

    # -- rendering ----------------------------------------------------
    def render(self):
        where = self.filename or "<ibscript>"
        if self.line is not None:
            where = "%s:%d:%d" % (where, self.line, self.col or 1)
        out = ["%s: %s: %s" % (where, self.kind(), self.message)]
        if self.source and self.line:
            lines = self.source.splitlines()
            if 0 < self.line <= len(lines):
                text = lines[self.line - 1]
                gutter = "%4d | " % self.line
                out.append(gutter + text)
                if self.col:
                    out.append(" " * len(gutter) + " " * (self.col - 1) + "^")
        if self.hint:
            out.append("hint: " + self.hint)
        return "\n".join(out)

    def kind(self):
        return "error"

    def __str__(self):
        return self.message


class LexError(IBScriptError):
    def kind(self):
        return "syntax error"


class ParseError(IBScriptError):
    def kind(self):
        return "syntax error"


class UnitError(IBScriptError):
    def kind(self):
        return "unit error"


class RuntimeError_(IBScriptError):
    def kind(self):
        return "runtime error"


class AssertionFailed(IBScriptError):
    """An `assert` in the script did not hold."""

    def kind(self):
        return "assertion failed"


class PhysicsError(IBScriptError):
    def kind(self):
        return "physics error"
