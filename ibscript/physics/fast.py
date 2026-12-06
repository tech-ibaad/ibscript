"""The optional compiled core (_fast.c), built on first use.

IBScript needs no compiler: if one is not available, or the build fails, or
IBSCRIPT_NO_FAST is set, every run takes the pure-Python path, which gives
the same answers more slowly. The library is built once per source version
into a per-user cache directory and loaded with ctypes.
"""
from __future__ import annotations

import ctypes
import hashlib
import math
import os
import shutil
import subprocess
import sys
import sysconfig
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_SOURCE = os.path.join(_HERE, "_fast.c")
_lib = None
_tried = False
why_not = None                    # the reason the compiled core is unavailable

_D = ctypes.POINTER(ctypes.c_double)
_I = ctypes.POINTER(ctypes.c_int)


def _cache_dir():
    base = os.environ.get("IBSCRIPT_CACHE") or os.environ.get("XDG_CACHE_HOME") \
        or os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(base, "ibscript")


def _build():
    global why_not
    if os.environ.get("IBSCRIPT_NO_FAST"):
        why_not = "IBSCRIPT_NO_FAST is set"
        return None
    try:
        with open(_SOURCE, "rb") as fh:
            source = fh.read()
    except OSError:
        why_not = "the C source is not installed"
        return None
    tag = hashlib.sha1(source + sys.platform.encode()).hexdigest()[:12]
    ext = ".dll" if sys.platform == "win32" else (".dylib" if sys.platform == "darwin"
                                                   else ".so")
    target = os.path.join(_cache_dir(), "ibsfast-%s%s" % (tag, ext))
    if not os.path.exists(target):
        cc = os.environ.get("CC") or sysconfig.get_config_var("CC") or "cc"
        cc = cc.split()[0]
        if not shutil.which(cc):
            cc = next((c for c in ("cc", "gcc", "clang") if shutil.which(c)), None)
        if cc is None:
            why_not = "no C compiler found"
            return None
        try:
            os.makedirs(_cache_dir(), exist_ok=True)
            fd, tmp = tempfile.mkstemp(suffix=ext, dir=_cache_dir())
            os.close(fd)
            cmd = [cc, "-O2", "-shared", "-o", tmp, _SOURCE, "-lm"]
            if sys.platform != "win32":
                cmd.insert(2, "-fPIC")
            done = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  timeout=120)
            if done.returncode != 0:
                os.unlink(tmp)
                why_not = "the C build failed: " + done.stderr.decode(errors="replace")[:200]
                return None
            os.replace(tmp, target)            # atomic: parallel builds cannot clash
        except (OSError, subprocess.SubprocessError) as exc:
            why_not = "could not build the C core (%s)" % exc
            return None
    try:
        lib = ctypes.CDLL(target)
    except OSError as exc:
        why_not = "could not load the C core (%s)" % exc
        return None
    lib.ibs_accel.argtypes = [ctypes.c_int, _D, _D, ctypes.c_double, ctypes.c_double, _I, _D]
    lib.ibs_accel.restype = None
    lib.ibs_symplectic.argtypes = [ctypes.c_int, _D, _D, _D, _D, ctypes.c_double,
                                   ctypes.c_double, _I, ctypes.c_int, ctypes.c_double,
                                   ctypes.c_long]
    lib.ibs_symplectic.restype = ctypes.c_int
    lib.ibs_whfast.argtypes = [ctypes.c_int, _D, ctypes.c_int, ctypes.c_double,
                               ctypes.c_double, _D, _D, _D, ctypes.c_double, ctypes.c_long,
                               _D, ctypes.POINTER(ctypes.c_long)]
    lib.ibs_whfast.restype = ctypes.c_int
    L = ctypes.POINTER(ctypes.c_long)
    lib.ibs_ias15.argtypes = [ctypes.c_int, _D, ctypes.c_double, ctypes.c_double, _I,
                              _D, _D, _D, _D, _D, _D, _D, ctypes.c_double, _D,
                              ctypes.c_double, _D, _D, L, L, L]
    lib.ibs_ias15.restype = ctypes.c_int
    return lib


def lib():
    """The loaded library, or None."""
    global _lib, _tried
    if not _tried:
        _tried = True
        _lib = _build()
    return _lib


def available():
    return lib() is not None


def _arr(values):
    return (ctypes.c_double * len(values))(*values)


def _flat(rows):
    return _arr([c for r in rows for c in r])


def _rows(buf, n):
    return [[buf[3 * i], buf[3 * i + 1], buf[3 * i + 2]] for i in range(n)]


def _frozen(flags):
    if not any(flags):
        return None
    return (ctypes.c_int * len(flags))(*[1 if f else 0 for f in flags])


SCHEMES = {"euler": 0, "leapfrog": 1, "yoshida": 2, "pefrl": 3}


def accel(pos, masses, soft2, G, frozen=None):
    n = len(masses)
    out = (ctypes.c_double * (3 * n))()
    lib().ibs_accel(n, _arr(masses), _flat(pos), soft2, G,
                    _frozen(frozen or [False] * n), out)
    return _rows(out, n)


def symplectic(scheme, pos, vel, acc, masses, soft2, G, frozen, dt, nsteps):
    """Advance in place; returns (pos, vel, acc) as lists of rows."""
    n = len(masses)
    p, v, a = _flat(pos), _flat(vel), _flat(acc)
    rc = lib().ibs_symplectic(n, _arr(masses), p, v, a, soft2, G, _frozen(frozen),
                              SCHEMES[scheme], dt, nsteps)
    if rc:
        raise FloatingPointError("the state became infinite or undefined")
    return _rows(p, n), _rows(v, n), _rows(a, n)


def ias15(st, t_end):
    """Advance an ias15.IAS15 stepper to t_end in the compiled core."""
    from .ias15 import H, C
    n, m = st.n, 3 * st.n
    x, v, cx, cv, a0 = (_arr(st.x), _arr(st.v), _arr(st.cx), _arr(st.cv), _arr(st.a0))
    B = _arr([c for row in st.b for c in row])
    t = ctypes.c_double(st.t)
    planned = ctypes.c_double(st._planned or 0.0)
    acc, rej, ev = ctypes.c_long(0), ctypes.c_long(0), ctypes.c_long(0)
    f = st.force
    rc = lib().ibs_ias15(n, _arr(f.masses), f.soft2, st.G, _frozen(f.frozen), x, v, cx, cv,
                         a0, B, ctypes.byref(t), t_end, ctypes.byref(planned),
                         st.tolerance, _arr(H), _arr([c for row in C for c in row]),
                         ctypes.byref(acc), ctypes.byref(rej), ctypes.byref(ev))
    st.x, st.v, st.cx, st.cv, st.a0 = list(x), list(v), list(cx), list(cv), list(a0)
    st.b = [list(B[k * m:(k + 1) * m]) for k in range(7)]
    st.t, st._planned = t.value, planned.value
    st.accepted += acc.value
    st.rejected += rej.value
    f.evaluations += ev.value
    return rc


def whfast(masses, centre, soft2, G, Q, V, chi, dt, nsteps, closest, checks):
    n = len(masses)
    q, v = _flat(Q), _flat(V)
    c = _arr([math.nan if x is None else x for x in chi])
    best = ctypes.c_double(closest)
    count = ctypes.c_long(checks)
    rc = lib().ibs_whfast(n, _arr(masses), centre, soft2, G, q, v, c, dt, nsteps,
                          ctypes.byref(best), ctypes.byref(count))
    if rc:
        raise FloatingPointError("the two-body propagation broke down")
    chi_out = [None if math.isnan(c[i]) else c[i] for i in range(n)]
    return _rows(q, n), _rows(v, n), chi_out, best.value, count.value
