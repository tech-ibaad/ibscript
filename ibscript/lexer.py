"""Tokenizer for IBScript.

IBScript has no reserved words: every bare word is an IDENT and the parser
decides, from position, whether it is a keyword, a body name or a unit.  That
is what lets you write ``body Sun { mass 1 Msun }`` without quoting anything.
"""
from __future__ import annotations

from .errors import LexError

NUMBER = "NUMBER"
STRING = "STRING"
IDENT = "IDENT"
OP = "OP"
NEWLINE = "NEWLINE"
EOF = "EOF"

_OPS = ("**", "<=", ">=", "==", "!=", "->", "&&", "||", "+-", "\u00b1",
        "{", "}", "(", ")", "[", "]", ",", ":", ";", "=", "+", "-", "*", "/", "^",
        ".", "<", ">", "%", "!")


class Token:
    __slots__ = ("kind", "text", "value", "line", "col")

    def __init__(self, kind, text, value, line, col):
        self.kind = kind
        self.text = text
        self.value = value
        self.line = line
        self.col = col

    def is_op(self, *ops):
        return self.kind == OP and self.text in ops

    def is_word(self, *words):
        return self.kind == IDENT and self.text.lower() in words

    def __repr__(self):
        return "Token(%s, %r, %d:%d)" % (self.kind, self.text, self.line, self.col)


def _is_ident_start(c):
    return c.isalpha() or c == "_"


def _is_ident(c):
    return c.isalnum() or c == "_"


def tokenize(source, filename=None):
    toks = []
    i = 0
    line = 1
    col = 1
    n = len(source)

    def err(msg, hint=None):
        raise LexError(msg, line=line, col=col, source=source, filename=filename, hint=hint)

    while i < n:
        c = source[i]

        # line continuation
        if c == "\\" and i + 1 < n and source[i + 1] == "\n":
            i += 2
            line += 1
            col = 1
            continue

        if c == "\n":
            toks.append(Token(NEWLINE, "\\n", None, line, col))
            i += 1
            line += 1
            col = 1
            continue

        if c in " \t\r":
            i += 1
            col += 1
            continue

        # comments: # ... and // ...
        if c == "#" or (c == "/" and i + 1 < n and source[i + 1] == "/"):
            while i < n and source[i] != "\n":
                i += 1
            continue

        # block comment /* ... */
        if c == "/" and i + 1 < n and source[i + 1] == "*":
            depth = 1
            i += 2
            col += 2
            while i < n and depth:
                if source[i] == "\n":
                    line += 1
                    col = 1
                    i += 1
                    continue
                if source.startswith("*/", i):
                    depth -= 1
                    i += 2
                    col += 2
                    continue
                if source.startswith("/*", i):
                    depth += 1
                    i += 2
                    col += 2
                    continue
                i += 1
                col += 1
            continue

        start_line, start_col = line, col

        # string
        if c in "\"'":
            quote = c
            i += 1
            col += 1
            buf = []
            while True:
                if i >= n or source[i] == "\n":
                    line, col = start_line, start_col
                    err("unterminated string literal")
                if source[i] == "\\" and i + 1 < n:
                    esc = source[i + 1]
                    # a backslash before anything else is kept, so a Windows path such as
                    # "C:\Users\me\data.csv" survives (except where it spells \n or \t)
                    buf.append({"n": "\n", "t": "\t", "\\": "\\", '"': '"', "'": "'"}.get(esc, "\\" + esc))
                    i += 2
                    col += 2
                    continue
                if source[i] == quote:
                    i += 1
                    col += 1
                    break
                buf.append(source[i])
                i += 1
                col += 1
            toks.append(Token(STRING, "".join(buf), "".join(buf), start_line, start_col))
            continue

        # number
        if c.isdigit() or (c == "." and i + 1 < n and source[i + 1].isdigit()):
            j = i
            seen_dot = False
            while j < n and (source[j].isdigit() or (source[j] == "." and not seen_dot)):
                if source[j] == ".":
                    # a dot followed by a non-digit is member access, not a decimal point
                    if j + 1 < n and not source[j + 1].isdigit():
                        break
                    seen_dot = True
                j += 1
            if j < n and source[j] in "eE":
                k = j + 1
                if k < n and source[k] in "+-":
                    k += 1
                if k < n and source[k].isdigit():
                    while k < n and source[k].isdigit():
                        k += 1
                    j = k
            text = source[i:j]
            try:
                val = float(text)
            except ValueError:
                err("malformed number %r" % text)
            if val in (float("inf"), float("-inf")):
                err("the number %s is too large to represent" % text,
                    hint="the largest is about 1.8e308")
            toks.append(Token(NUMBER, text, val, start_line, start_col))
            col += j - i
            i = j
            continue

        # identifier
        if _is_ident_start(c):
            j = i
            while j < n and _is_ident(source[j]):
                j += 1
            text = source[i:j]
            toks.append(Token(IDENT, text, text, start_line, start_col))
            col += j - i
            i = j
            continue

        # operators
        for op in _OPS:
            if source.startswith(op, i):
                toks.append(Token(OP, op, op, start_line, start_col))
                i += len(op)
                col += len(op)
                break
        else:
            err("unexpected character %r" % c)

    toks.append(Token(NEWLINE, "\\n", None, line, col))
    toks.append(Token(EOF, "", None, line, col))
    return toks
