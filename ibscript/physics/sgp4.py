"""SGP4/SDP4 propagation of NORAD two-line element sets (TLEs).

This is a self-contained, dependency-free implementation of the SGP4
near-earth and SDP4 deep-space models as revised in

    D. A. Vallado, P. Crawford, R. Hujsak and T. S. Kelso,
    "Revisiting Spacetrack Report #3", AIAA 2006-6753 (2006).

The code follows the structure and arithmetic of the public reference
implementation (Vallado's C++ ``sgp4unit``, as carried in Brandon Rhodes'
``sgp4`` Python package, MIT licence): the routines ``initl``, ``dscom``,
``dpper``, ``dsinit``, ``dspace``, ``sgp4init`` and ``sgp4`` appear here as
the initialisation in :class:`TLE` and the helpers ``_lunisolar_periodics``
and ``_resonance_update``.  Expressions are kept in the reference order so
that results agree with it to rounding.

Conventions: WGS-72 gravity constants, "improved" operation mode
(opsmode ``'i'``, the reference default).  Output is in the TEME frame,
position in km and velocity in km/s; time is minutes since the element
epoch.  Unlike the C++ code, propagation keeps no state between calls, so
a :class:`TLE` can be shared freely; the resonance integration restarts
from epoch each call, which yields the same numbers.
"""
from __future__ import annotations

from math import atan2, cos, fabs, fmod, pi, sin, sqrt

__all__ = ["TLE", "SGP4Error", "parse", "read_file", "checksum"]

TWO_PI = 2.0 * pi
_X2O3 = 2.0 / 3.0
_DEG2RAD = pi / 180.0
_XPDOTP = 1440.0 / (2.0 * pi)  # rev/day -> rad/min

# ---- WGS-72 constants (getgravconst 'wgs72') -------------------------------
MU = 398600.8                     # km^3/s^2
RADIUS_EARTH_KM = 6378.135        # km
XKE = 60.0 / sqrt(RADIUS_EARTH_KM * RADIUS_EARTH_KM * RADIUS_EARTH_KM / MU)
TUMIN = 1.0 / XKE
J2 = 0.001082616
J3 = -0.00000253881
J4 = -0.00000165597
J3OJ2 = J3 / J2

_ERROR_MESSAGES = {
    1: "mean eccentricity {0:f} is outside the range 0 <= e < 1",
    2: "mean motion {0:f} is not positive",
    3: "perturbed eccentricity {0:f} is outside the range 0 <= e <= 1",
    4: "semi-latus rectum {0:f} is negative",
    6: "satellite has decayed (radius {0:f} earth radii is below the surface)",
}


class SGP4Error(Exception):
    """Bad element set, or an SGP4 propagation failure.

    ``code`` carries the reference implementation's error number (1-6) for
    propagation failures, and ``None`` for parsing and format errors.
    """

    def __init__(self, message, code=None):
        Exception.__init__(self, message)
        self.code = code


# =============================================================================
#  Deep-space helpers
# =============================================================================

class _Lunisolar(object):
    """Lunar-solar long-period periodic coefficients (dscom outputs used by dpper)."""

    __slots__ = (
        "e3", "ee2", "se2", "se3", "sgh2", "sgh3", "sgh4", "sh2", "sh3",
        "si2", "si3", "sl2", "sl3", "sl4", "xgh2", "xgh3", "xgh4", "xh2",
        "xh3", "xi2", "xi3", "xl2", "xl3", "xl4", "zmol", "zmos",
    )


class _Resonance(object):
    """Deep-space secular rates and geopotential resonance terms (dsinit outputs)."""

    __slots__ = (
        "irez", "d2201", "d2211", "d3210", "d3222", "d4410", "d4422",
        "d5220", "d5232", "d5421", "d5433", "dedt", "didt", "dmdt", "dnodt",
        "domdt", "del1", "del2", "del3", "xfact", "xlamo",
    )


def _dscom(epoch, ep, argpp, tc, inclp, nodep, np):
    """Deep-space common terms.  Returns (lunisolar coefficients, dict of
    the intermediate quantities that dsinit needs)."""
    zes = 0.01675
    zel = 0.05490
    c1ss = 2.9864797e-6
    c1l = 4.7968065e-7
    zsinis = 0.39785416
    zcosis = 0.91744867
    zcosgs = 0.1945905
    zsings = -0.98088458

    nm = np
    em = ep
    snodm = sin(nodep)
    cnodm = cos(nodep)
    sinomm = sin(argpp)
    cosomm = cos(argpp)
    sinim = sin(inclp)
    cosim = cos(inclp)
    emsq = em * em
    betasq = 1.0 - emsq
    rtemsq = sqrt(betasq)

    # ---- initialise lunar-solar terms ----
    day = epoch + 18261.5 + tc / 1440.0
    xnodce = (4.5236020 - 9.2422029e-4 * day) % TWO_PI
    stem = sin(xnodce)
    ctem = cos(xnodce)
    zcosil = 0.91375164 - 0.03568096 * ctem
    zsinil = sqrt(1.0 - zcosil * zcosil)
    zsinhl = 0.089683511 * stem / zsinil
    zcoshl = sqrt(1.0 - zsinhl * zsinhl)
    gam = 5.8351514 + 0.0019443680 * day
    zx = 0.39785416 * stem / zsinil
    zy = zcoshl * ctem + 0.91744867 * zsinhl * stem
    zx = atan2(zx, zy)
    zx = gam + zx - xnodce
    zcosgl = cos(zx)
    zsingl = sin(zx)

    # ---- solar terms first, then lunar ----
    zcosg = zcosgs
    zsing = zsings
    zcosi = zcosis
    zsini = zsinis
    zcosh = cnodm
    zsinh = snodm
    cc = c1ss
    xnoi = 1.0 / nm

    solar = None
    for lsflg in (1, 2):
        a1 = zcosg * zcosh + zsing * zcosi * zsinh
        a3 = -zsing * zcosh + zcosg * zcosi * zsinh
        a7 = -zcosg * zsinh + zsing * zcosi * zcosh
        a8 = zsing * zsini
        a9 = zsing * zsinh + zcosg * zcosi * zcosh
        a10 = zcosg * zsini
        a2 = cosim * a7 + sinim * a8
        a4 = cosim * a9 + sinim * a10
        a5 = -sinim * a7 + cosim * a8
        a6 = -sinim * a9 + cosim * a10

        x1 = a1 * cosomm + a2 * sinomm
        x2 = a3 * cosomm + a4 * sinomm
        x3 = -a1 * sinomm + a2 * cosomm
        x4 = -a3 * sinomm + a4 * cosomm
        x5 = a5 * sinomm
        x6 = a6 * sinomm
        x7 = a5 * cosomm
        x8 = a6 * cosomm

        z31 = 12.0 * x1 * x1 - 3.0 * x3 * x3
        z32 = 24.0 * x1 * x2 - 6.0 * x3 * x4
        z33 = 12.0 * x2 * x2 - 3.0 * x4 * x4
        z1 = 3.0 * (a1 * a1 + a2 * a2) + z31 * emsq
        z2 = 6.0 * (a1 * a3 + a2 * a4) + z32 * emsq
        z3 = 3.0 * (a3 * a3 + a4 * a4) + z33 * emsq
        z11 = -6.0 * a1 * a5 + emsq * (-24.0 * x1 * x7 - 6.0 * x3 * x5)
        z12 = -6.0 * (a1 * a6 + a3 * a5) + emsq * \
            (-24.0 * (x2 * x7 + x1 * x8) - 6.0 * (x3 * x6 + x4 * x5))
        z13 = -6.0 * a3 * a6 + emsq * (-24.0 * x2 * x8 - 6.0 * x4 * x6)
        z21 = 6.0 * a2 * a5 + emsq * (24.0 * x1 * x5 - 6.0 * x3 * x7)
        z22 = 6.0 * (a4 * a5 + a2 * a6) + emsq * \
            (24.0 * (x2 * x5 + x1 * x6) - 6.0 * (x4 * x7 + x3 * x8))
        z23 = 6.0 * a4 * a6 + emsq * (24.0 * x2 * x6 - 6.0 * x4 * x8)
        z1 = z1 + z1 + betasq * z31
        z2 = z2 + z2 + betasq * z32
        z3 = z3 + z3 + betasq * z33
        s3 = cc * xnoi
        s2 = -0.5 * s3 / rtemsq
        s4 = s3 * rtemsq
        s1 = -15.0 * em * s4
        s5 = x1 * x3 + x2 * x4
        s6 = x2 * x3 + x1 * x4
        s7 = x2 * x4 - x1 * x3

        if lsflg == 1:
            solar = dict(
                ss1=s1, ss2=s2, ss3=s3, ss4=s4, ss5=s5, ss6=s6, ss7=s7,
                sz1=z1, sz2=z2, sz3=z3, sz11=z11, sz12=z12, sz13=z13,
                sz21=z21, sz22=z22, sz23=z23, sz31=z31, sz32=z32, sz33=z33,
            )
            zcosg = zcosgl
            zsing = zsingl
            zcosi = zcosil
            zsini = zsinil
            zcosh = zcoshl * cnodm + zsinhl * snodm
            zsinh = snodm * zcoshl - cnodm * zsinhl
            cc = c1l

    ss1 = solar["ss1"]; ss2 = solar["ss2"]; ss3 = solar["ss3"]; ss4 = solar["ss4"]
    ss6 = solar["ss6"]; ss7 = solar["ss7"]

    ls = _Lunisolar()
    ls.zmol = (4.7199672 + 0.22997150 * day - gam) % TWO_PI
    ls.zmos = (6.2565837 + 0.017201977 * day) % TWO_PI

    # ---- solar terms ----
    ls.se2 = 2.0 * ss1 * ss6
    ls.se3 = 2.0 * ss1 * ss7
    ls.si2 = 2.0 * ss2 * solar["sz12"]
    ls.si3 = 2.0 * ss2 * (solar["sz13"] - solar["sz11"])
    ls.sl2 = -2.0 * ss3 * solar["sz2"]
    ls.sl3 = -2.0 * ss3 * (solar["sz3"] - solar["sz1"])
    ls.sl4 = -2.0 * ss3 * (-21.0 - 9.0 * emsq) * zes
    ls.sgh2 = 2.0 * ss4 * solar["sz32"]
    ls.sgh3 = 2.0 * ss4 * (solar["sz33"] - solar["sz31"])
    ls.sgh4 = -18.0 * ss4 * zes
    ls.sh2 = -2.0 * ss2 * solar["sz22"]
    ls.sh3 = -2.0 * ss2 * (solar["sz23"] - solar["sz21"])

    # ---- lunar terms ----
    ls.ee2 = 2.0 * s1 * s6
    ls.e3 = 2.0 * s1 * s7
    ls.xi2 = 2.0 * s2 * z12
    ls.xi3 = 2.0 * s2 * (z13 - z11)
    ls.xl2 = -2.0 * s3 * z2
    ls.xl3 = -2.0 * s3 * (z3 - z1)
    ls.xl4 = -2.0 * s3 * (-21.0 - 9.0 * emsq) * zel
    ls.xgh2 = 2.0 * s4 * z32
    ls.xgh3 = 2.0 * s4 * (z33 - z31)
    ls.xgh4 = -18.0 * s4 * zel
    ls.xh2 = -2.0 * s2 * z22
    ls.xh3 = -2.0 * s2 * (z23 - z21)

    common = dict(solar)
    common.update(
        sinim=sinim, cosim=cosim, emsq=emsq, nm=nm, em=em,
        s1=s1, s2=s2, s3=s3, s4=s4, s5=s5,
        z1=z1, z3=z3, z11=z11, z13=z13, z21=z21, z23=z23, z31=z31, z33=z33,
    )
    return ls, common


def _lunisolar_periodics(ls, t, ep, inclp, nodep, argpp, mp):
    """dpper with init='n': add the lunar-solar periodics at time t (minutes).

    (The reference also calls dpper with init='y' during initialisation;
    that call leaves the elements unchanged, so it is omitted here.  The
    epoch offsets peo, pinco, plo, pgho, pho are always zero in the
    reference, so they are dropped from the subtraction too.)
    """
    zns = 1.19459e-5
    zes = 0.01675
    znl = 1.5835218e-4
    zel = 0.05490

    zm = ls.zmos + zns * t
    zf = zm + 2.0 * zes * sin(zm)
    sinzf = sin(zf)
    f2 = 0.5 * sinzf * sinzf - 0.25
    f3 = -0.5 * sinzf * cos(zf)
    ses = ls.se2 * f2 + ls.se3 * f3
    sis = ls.si2 * f2 + ls.si3 * f3
    sls = ls.sl2 * f2 + ls.sl3 * f3 + ls.sl4 * sinzf
    sghs = ls.sgh2 * f2 + ls.sgh3 * f3 + ls.sgh4 * sinzf
    shs = ls.sh2 * f2 + ls.sh3 * f3
    zm = ls.zmol + znl * t
    zf = zm + 2.0 * zel * sin(zm)
    sinzf = sin(zf)
    f2 = 0.5 * sinzf * sinzf - 0.25
    f3 = -0.5 * sinzf * cos(zf)
    sel = ls.ee2 * f2 + ls.e3 * f3
    sil = ls.xi2 * f2 + ls.xi3 * f3
    sll = ls.xl2 * f2 + ls.xl3 * f3 + ls.xl4 * sinzf
    sghl = ls.xgh2 * f2 + ls.xgh3 * f3 + ls.xgh4 * sinzf
    shll = ls.xh2 * f2 + ls.xh3 * f3
    pe = ses + sel
    pinc = sis + sil
    pl = sls + sll
    pgh = sghs + sghl
    ph = shs + shll

    # subtract the (zero) epoch values, as the reference does
    pe = pe - 0.0
    pinc = pinc - 0.0
    pl = pl - 0.0
    pgh = pgh - 0.0
    ph = ph - 0.0
    inclp = inclp + pinc
    ep = ep + pe
    sinip = sin(inclp)
    cosip = cos(inclp)

    # Lyddane choice: GSFC version, using the perturbed inclination.
    if inclp >= 0.2:
        ph /= sinip
        pgh -= cosip * ph
        argpp += pgh
        nodep += ph
        mp += pl
    else:
        # apply periodics with Lyddane modification
        sinop = sin(nodep)
        cosop = cos(nodep)
        alfdp = sinip * sinop
        betdp = sinip * cosop
        dalf = ph * cosop + pinc * cosip * sinop
        dbet = -ph * sinop + pinc * cosip * cosop
        alfdp = alfdp + dalf
        betdp = betdp + dbet
        nodep = fmod(nodep, TWO_PI)
        xls = mp + argpp + pl + pgh + (cosip - pinc * sinip) * nodep
        xnoh = nodep
        nodep = atan2(alfdp, betdp)
        if fabs(xnoh - nodep) > pi:
            if nodep < xnoh:
                nodep = nodep + TWO_PI
            else:
                nodep = nodep - TWO_PI
        mp += pl
        argpp = xls - mp - cosip * nodep

    return ep, inclp, nodep, argpp, mp


def _dsinit(c, argpo, tc, gsto, mo, mdot, no, nodeo, nodedot, xpidot,
            ecco, eccsq, inclm):
    """Deep-space secular rates and resonance initialisation."""
    q22 = 1.7891679e-6
    q31 = 2.1460748e-6
    q33 = 2.2123015e-7
    root22 = 1.7891679e-6
    root44 = 7.3636953e-9
    root54 = 2.1765803e-9
    rptim = 4.37526908801129966e-3  # 7.29211514668855e-5 rad/s in rad/min
    root32 = 3.7393792e-7
    root52 = 1.1428639e-7
    znl = 1.5835218e-4
    zns = 1.19459e-5

    cosim = c["cosim"]
    sinim = c["sinim"]
    emsq = c["emsq"]
    nm = c["nm"]
    em = c["em"]

    rs = _Resonance()
    for name in _Resonance.__slots__:
        setattr(rs, name, 0.0)

    irez = 0
    if 0.0034906585 < nm < 0.0052359877:
        irez = 1
    if 8.26e-3 <= nm <= 9.24e-3 and em >= 0.5:
        irez = 2
    rs.irez = irez

    # ---- solar terms ----
    ses = c["ss1"] * zns * c["ss5"]
    sis = c["ss2"] * zns * (c["sz11"] + c["sz13"])
    sls = -zns * c["ss3"] * (c["sz1"] + c["sz3"] - 14.0 - 6.0 * emsq)
    sghs = c["ss4"] * zns * (c["sz31"] + c["sz33"] - 6.0)
    shs = -zns * c["ss2"] * (c["sz21"] + c["sz23"])
    # sgp4fix for 180 deg incl
    if inclm < 5.2359877e-2 or inclm > pi - 5.2359877e-2:
        shs = 0.0
    if sinim != 0.0:
        shs = shs / sinim
    sgs = sghs - cosim * shs

    # ---- lunar terms ----
    rs.dedt = ses + c["s1"] * znl * c["s5"]
    rs.didt = sis + c["s2"] * znl * (c["z11"] + c["z13"])
    rs.dmdt = sls - znl * c["s3"] * (c["z1"] + c["z3"] - 14.0 - 6.0 * emsq)
    sghl = c["s4"] * znl * (c["z31"] + c["z33"] - 6.0)
    shll = -znl * c["s2"] * (c["z21"] + c["z23"])
    if inclm < 5.2359877e-2 or inclm > pi - 5.2359877e-2:
        shll = 0.0
    domdt = sgs + sghl
    dnodt = shs
    if sinim != 0.0:
        domdt = domdt - cosim / sinim * shll
        dnodt = dnodt + shll / sinim
    rs.domdt = domdt
    rs.dnodt = dnodt

    # ---- resonance terms ----
    theta = (gsto + tc * rptim) % TWO_PI
    if irez != 0:
        aonv = pow(nm / XKE, _X2O3)

        if irez == 2:  # geopotential resonance for 12-hour orbits
            cosisq = cosim * cosim
            em = ecco
            emsq = eccsq
            eoc = em * emsq
            g201 = -0.306 - (em - 0.64) * 0.440

            if em <= 0.65:
                g211 = 3.616 - 13.2470 * em + 16.2900 * emsq
                g310 = -19.302 + 117.3900 * em - 228.4190 * emsq + 156.5910 * eoc
                g322 = -18.9068 + 109.7927 * em - 214.6334 * emsq + 146.5816 * eoc
                g410 = -41.122 + 242.6940 * em - 471.0940 * emsq + 313.9530 * eoc
                g422 = -146.407 + 841.8800 * em - 1629.014 * emsq + 1083.4350 * eoc
                g520 = -532.114 + 3017.977 * em - 5740.032 * emsq + 3708.2760 * eoc
            else:
                g211 = -72.099 + 331.819 * em - 508.738 * emsq + 266.724 * eoc
                g310 = -346.844 + 1582.851 * em - 2415.925 * emsq + 1246.113 * eoc
                g322 = -342.585 + 1554.908 * em - 2366.899 * emsq + 1215.972 * eoc
                g410 = -1052.797 + 4758.686 * em - 7193.992 * emsq + 3651.957 * eoc
                g422 = -3581.690 + 16178.110 * em - 24462.770 * emsq + 12422.520 * eoc
                if em > 0.715:
                    g520 = -5149.66 + 29936.92 * em - 54087.36 * emsq + 31324.56 * eoc
                else:
                    g520 = 1464.74 - 4664.75 * em + 3763.64 * emsq

            if em < 0.7:
                g533 = -919.22770 + 4988.6100 * em - 9064.7700 * emsq + 5542.21 * eoc
                g521 = -822.71072 + 4568.6173 * em - 8491.4146 * emsq + 5337.524 * eoc
                g532 = -853.66600 + 4690.2500 * em - 8624.7700 * emsq + 5341.4 * eoc
            else:
                g533 = -37995.780 + 161616.52 * em - 229838.20 * emsq + 109377.94 * eoc
                g521 = -51752.104 + 218913.95 * em - 309468.16 * emsq + 146349.42 * eoc
                g532 = -40023.880 + 170470.89 * em - 242699.48 * emsq + 115605.82 * eoc

            sini2 = sinim * sinim
            f220 = 0.75 * (1.0 + 2.0 * cosim + cosisq)
            f221 = 1.5 * sini2
            f321 = 1.875 * sinim * (1.0 - 2.0 * cosim - 3.0 * cosisq)
            f322 = -1.875 * sinim * (1.0 + 2.0 * cosim - 3.0 * cosisq)
            f441 = 35.0 * sini2 * f220
            f442 = 39.3750 * sini2 * sini2
            f522 = 9.84375 * sinim * (sini2 * (1.0 - 2.0 * cosim - 5.0 * cosisq) +
                                      0.33333333 * (-2.0 + 4.0 * cosim + 6.0 * cosisq))
            f523 = sinim * (4.92187512 * sini2 * (-2.0 - 4.0 * cosim +
                            10.0 * cosisq) + 6.56250012 * (1.0 + 2.0 * cosim - 3.0 * cosisq))
            f542 = 29.53125 * sinim * (2.0 - 8.0 * cosim + cosisq *
                                       (-12.0 + 8.0 * cosim + 10.0 * cosisq))
            f543 = 29.53125 * sinim * (-2.0 - 8.0 * cosim + cosisq *
                                       (12.0 + 8.0 * cosim - 10.0 * cosisq))
            xno2 = nm * nm
            ainv2 = aonv * aonv
            temp1 = 3.0 * xno2 * ainv2
            temp = temp1 * root22
            rs.d2201 = temp * f220 * g201
            rs.d2211 = temp * f221 * g211
            temp1 = temp1 * aonv
            temp = temp1 * root32
            rs.d3210 = temp * f321 * g310
            rs.d3222 = temp * f322 * g322
            temp1 = temp1 * aonv
            temp = 2.0 * temp1 * root44
            rs.d4410 = temp * f441 * g410
            rs.d4422 = temp * f442 * g422
            temp1 = temp1 * aonv
            temp = temp1 * root52
            rs.d5220 = temp * f522 * g520
            rs.d5232 = temp * f523 * g532
            temp = 2.0 * temp1 * root54
            rs.d5421 = temp * f542 * g521
            rs.d5433 = temp * f543 * g533
            rs.xlamo = (mo + nodeo + nodeo - theta - theta) % TWO_PI
            rs.xfact = mdot + rs.dmdt + 2.0 * (nodedot + dnodt - rptim) - no
            emsq = c["emsq"]

        if irez == 1:  # synchronous resonance terms
            g200 = 1.0 + emsq * (-2.5 + 0.8125 * emsq)
            g310 = 1.0 + 2.0 * emsq
            g300 = 1.0 + emsq * (-6.0 + 6.60937 * emsq)
            f220 = 0.75 * (1.0 + cosim) * (1.0 + cosim)
            f311 = 0.9375 * sinim * sinim * (1.0 + 3.0 * cosim) - 0.75 * (1.0 + cosim)
            f330 = 1.0 + cosim
            f330 = 1.875 * f330 * f330 * f330
            del1 = 3.0 * nm * nm * aonv * aonv
            rs.del2 = 2.0 * del1 * f220 * g200 * q22
            rs.del3 = 3.0 * del1 * f330 * g300 * q33 * aonv
            rs.del1 = del1 * f311 * g310 * q31 * aonv
            rs.xlamo = (mo + nodeo + argpo - theta) % TWO_PI
            rs.xfact = mdot + xpidot - rptim + rs.dmdt + domdt + dnodt - no

    return rs


def _resonance_update(rs, argpo, argpdot, t, gsto, no, em, argpm, inclm,
                      mm, nodem, nm):
    """dspace: deep-space secular effects and resonance integration at t.

    Starts the Euler-Maclaurin integration from epoch on every call
    (the reference Python behaviour), so no state is carried between calls.
    """
    fasx2 = 0.13130908
    fasx4 = 2.8843198
    fasx6 = 0.37448087
    g22 = 5.7686396
    g32 = 0.95240898
    g44 = 1.8014998
    g52 = 1.0508330
    g54 = 4.4108898
    rptim = 4.37526908801129966e-3
    stepp = 720.0
    stepn = -720.0
    step2 = 259200.0

    tc = t
    theta = (gsto + tc * rptim) % TWO_PI
    em = em + rs.dedt * t
    inclm = inclm + rs.didt * t
    argpm = argpm + rs.domdt * t
    nodem = nodem + rs.dnodt * t
    mm = mm + rs.dmdt * t

    irez = rs.irez
    if irez != 0:
        ft = 0.0
        atime = 0.0
        xni = no
        xli = rs.xlamo
        delt = stepp if t > 0.0 else stepn

        d2201 = rs.d2201; d2211 = rs.d2211; d3210 = rs.d3210; d3222 = rs.d3222
        d4410 = rs.d4410; d4422 = rs.d4422; d5220 = rs.d5220; d5232 = rs.d5232
        d5421 = rs.d5421; d5433 = rs.d5433
        del1 = rs.del1; del2 = rs.del2; del3 = rs.del3
        xfact = rs.xfact

        while True:
            if irez != 2:
                # near-synchronous resonance terms
                xndt = del1 * sin(xli - fasx2) + del2 * sin(2.0 * (xli - fasx4)) + \
                    del3 * sin(3.0 * (xli - fasx6))
                xldot = xni + xfact
                xnddt = del1 * cos(xli - fasx2) + \
                    2.0 * del2 * cos(2.0 * (xli - fasx4)) + \
                    3.0 * del3 * cos(3.0 * (xli - fasx6))
                xnddt = xnddt * xldot
            else:
                # near-half-day resonance terms
                xomi = argpo + argpdot * atime
                x2omi = xomi + xomi
                x2li = xli + xli
                xndt = (d2201 * sin(x2omi + xli - g22) + d2211 * sin(xli - g22) +
                        d3210 * sin(xomi + xli - g32) + d3222 * sin(-xomi + xli - g32) +
                        d4410 * sin(x2omi + x2li - g44) + d4422 * sin(x2li - g44) +
                        d5220 * sin(xomi + xli - g52) + d5232 * sin(-xomi + xli - g52) +
                        d5421 * sin(xomi + x2li - g54) + d5433 * sin(-xomi + x2li - g54))
                xldot = xni + xfact
                xnddt = (d2201 * cos(x2omi + xli - g22) + d2211 * cos(xli - g22) +
                         d3210 * cos(xomi + xli - g32) + d3222 * cos(-xomi + xli - g32) +
                         d5220 * cos(xomi + xli - g52) + d5232 * cos(-xomi + xli - g52) +
                         2.0 * (d4410 * cos(x2omi + x2li - g44) +
                                d4422 * cos(x2li - g44) + d5421 * cos(xomi + x2li - g54) +
                                d5433 * cos(-xomi + x2li - g54)))
                xnddt = xnddt * xldot

            if fabs(t - atime) >= stepp:
                xli = xli + xldot * delt + xndt * step2
                xni = xni + xndt * delt + xnddt * step2
                atime = atime + delt
            else:
                ft = t - atime
                break

        nm = xni + xndt * ft + xnddt * ft * ft * 0.5
        xl = xli + xldot * ft + xndt * ft * ft * 0.5
        if irez != 1:
            mm = xl - 2.0 * nodem + 2.0 * theta
        else:
            mm = xl - nodem - argpm + theta
        dndt = nm - no
        nm = no + dndt

    return em, argpm, inclm, mm, nodem, nm


def gstime(jdut1):
    """Greenwich mean sidereal time (radians, 0..2pi) for a UT1 Julian date
    (IAU-82 expression, Vallado 2004 eq. 3-45)."""
    tut1 = (jdut1 - 2451545.0) / 36525.0
    temp = -6.2e-6 * tut1 * tut1 * tut1 + 0.093104 * tut1 * tut1 + \
        (876600.0 * 3600 + 8640184.812866) * tut1 + 67310.54841  # sec
    temp = (temp * _DEG2RAD / 240.0) % TWO_PI
    if temp < 0.0:
        temp += TWO_PI
    return temp


# =============================================================================
#  TLE parsing
# =============================================================================

def checksum(line):
    """TLE checksum of the first 68 columns: the sum of the digits, with
    each '-' counting 1 and every other character 0, modulo 10."""
    total = 0
    for ch in line[:68]:
        if "0" <= ch <= "9":
            total += ord(ch) - 48
        elif ch == "-":
            total += 1
    return total % 10


def _alpha5_to_int(s):
    """Catalogue number from a 5-character field, decoding Alpha-5
    (A0000 = 100000 ... Z9999 = 339999; letters I and O are not used)."""
    s = s.strip()
    if not s:
        raise SGP4Error("satellite number is blank")
    head = s[0]
    if head.isalpha():
        head = head.upper()
        if head in "IO" or len(s) != 5 or not s[1:].isdigit():
            raise SGP4Error("invalid Alpha-5 satellite number %r" % s)
        n = ord(head) - ord("A") + 10
        n -= head > "I"
        n -= head > "O"
        return n * 10000 + int(s[1:])
    if not s.isdigit():
        raise SGP4Error("invalid satellite number %r" % s)
    return int(s)


def _expfield(text, what, lineno):
    """Implied-decimal-point exponent field, e.g. ' 28098-4' -> 0.28098e-4."""
    mant, exp = text[0:6], text[6:8]
    try:
        return float(mant[0] + "." + mant[1:].replace(" ", "0")) * pow(10.0, int(exp))
    except ValueError:
        raise SGP4Error("line %d: cannot read %s from %r" % (lineno, what, text))


def _number(text, what, lineno, kind=float):
    try:
        return kind(text)
    except ValueError:
        raise SGP4Error("line %d: cannot read %s from %r" % (lineno, what, text))


_FORMAT = {
    1: (("1 NNNNNC NNNNNAAA NNNNN.NNNNNNNN +.NNNNNNNN +NNNNN-N +NNNNN-N N NNNNNC"),
        {1: " ", 8: " ", 23: ".", 32: " ", 34: ".", 43: " ", 52: " ", 61: " ", 63: " "}),
    2: (("2 NNNNN NNN.NNNN NNN.NNNN NNNNNNN NNN.NNNN NNN.NNNN NN.NNNNNNNNNNNNNNC"),
        {1: " ", 7: " ", 11: ".", 16: " ", 20: ".", 25: " ", 33: " ", 37: ".", 42: " ",
         46: ".", 51: " "}),
}


def _check_line(line, lineno):
    line = line.rstrip("\r\n").rstrip()
    try:
        line.encode("ascii")
    except UnicodeEncodeError:
        raise SGP4Error("line %d contains non-ASCII characters: %r" % (lineno, line))
    template, marks = _FORMAT[lineno]
    if len(line) != 69:
        raise SGP4Error(
            "line %d must be 69 characters long, got %d:\n%s\n%s"
            % (lineno, len(line), template, line))
    if line[0] != str(lineno):
        raise SGP4Error("line %d must start with '%d', got %r" % (lineno, lineno, line[0]))
    for col, ch in marks.items():
        if line[col] != ch:
            raise SGP4Error(
                "line %d: expected %r in column %d (format below):\n%s\n%s"
                % (lineno, ch, col + 1, template, line))
    if not line[68].isdigit():
        raise SGP4Error("line %d: checksum column is %r, not a digit" % (lineno, line[68]))
    want = checksum(line)
    if int(line[68]) != want:
        raise SGP4Error("line %d fails its checksum: says %s, tallies to %d:\n%s"
                        % (lineno, line[68], want, line))
    return line


# =============================================================================
#  The element set and its propagator
# =============================================================================

class TLE(object):
    """Parsed and initialised element set (WGS-72, opsmode 'i').

    Public attributes
    -----------------
    name, satnum (5-char field, Alpha-5 allowed), catalog_number (int),
    classification, intldesg, epoch_year (4-digit), epoch_days,
    jdsatepoch, jdsatepochF (whole/fraction UTC Julian date of epoch),
    epoch_jd (their sum), ndot (rev/day^2 / 2, as printed), nddot
    (rev/day^3 / 6), bstar (1/earth radii), ephemeris_type, element_number,
    inclination, raan, eccentricity, arg_perigee, mean_anomaly (radians),
    mean_motion (rev/day, Kozai, as printed), revolution_number,
    no_unkozai (rad/min, Brouwer), period_min, deep (period >= 225 min),
    gsto (radians, sidereal time at epoch).
    """

    def __init__(self, line1, line2, name=""):
        line1 = _check_line(line1, 1)
        line2 = _check_line(line2, 2)
        if line1[2:7] != line2[2:7]:
            raise SGP4Error("satellite numbers differ between line 1 (%r) and line 2 (%r)"
                            % (line1[2:7], line2[2:7]))

        self.line1 = line1
        self.line2 = line2
        self.name = name.strip()
        self.satnum = line1[2:7].strip()
        self.catalog_number = _alpha5_to_int(line1[2:7])
        self.classification = line1[7].strip() or "U"
        self.intldesg = line1[9:17].strip()

        two_digit_year = _number(line1[18:20], "epoch year", 1, int)
        self.epoch_days = _number(line1[20:32], "epoch day", 1)
        self.ndot = _number(line1[33:43], "first derivative of mean motion", 1)
        self.nddot = _expfield(line1[44:52], "second derivative of mean motion", 1)
        self.bstar = _expfield(line1[53:61], "BSTAR", 1)
        self.ephemeris_type = line1[62].strip() or "0"
        self.element_number = int(line1[64:68]) if line1[64:68].strip().isdigit() else 0

        self.inclination = _number(line2[8:16], "inclination", 2) * _DEG2RAD
        self.raan = _number(line2[17:25], "right ascension of node", 2) * _DEG2RAD
        self.eccentricity = _number("0." + line2[26:33].replace(" ", "0"), "eccentricity", 2)
        self.arg_perigee = _number(line2[34:42], "argument of perigee", 2) * _DEG2RAD
        self.mean_anomaly = _number(line2[43:51], "mean anomaly", 2) * _DEG2RAD
        self.mean_motion = _number(line2[52:63], "mean motion", 2)
        rev = line2[63:68].strip()
        self.revolution_number = int(rev) if rev.isdigit() else 0

        if not self.mean_motion > 0.0:
            raise SGP4Error("mean motion must be positive, got %r" % self.mean_motion)

        # ---- epoch: years 57-99 are 1900s, 00-56 are 2000s ----
        year = two_digit_year + (2000 if two_digit_year < 57 else 1900)
        self.epoch_year = year
        days, fraction = divmod(self.epoch_days, 1.0)
        self.jdsatepoch = year * 365 + (year - 1) // 4 + days + 1721044.5
        self.jdsatepochF = round(fraction, 8)  # TLE carries 8 decimals
        self.epoch_jd = self.jdsatepoch + self.jdsatepochF

        self._init(self.jdsatepoch + self.jdsatepochF - 2433281.5)

    # ------------------------------------------------------------------
    def _init(self, epoch):
        """sgp4init + initl: epoch is days since 1950 Jan 0.0 UTC."""
        ecco = self.eccentricity
        inclo = self.inclination
        argpo = self.arg_perigee
        mo = self.mean_anomaly
        nodeo = self.raan
        bstar = self.bstar
        no_kozai = self.mean_motion / _XPDOTP  # rad/min

        temp4 = 1.5e-12
        ss = 78.0 / RADIUS_EARTH_KM + 1.0
        qzms2ttemp = (120.0 - 78.0) / RADIUS_EARTH_KM
        qzms2t = qzms2ttemp * qzms2ttemp * qzms2ttemp * qzms2ttemp

        # ---- initl ----
        eccsq = ecco * ecco
        omeosq = 1.0 - eccsq
        rteosq = sqrt(omeosq)
        cosio = cos(inclo)
        cosio2 = cosio * cosio

        # un-Kozai the mean motion
        ak = pow(XKE / no_kozai, _X2O3)
        d1 = 0.75 * J2 * (3.0 * cosio2 - 1.0) / (rteosq * omeosq)
        del_ = d1 / (ak * ak)
        adel = ak * (1.0 - del_ * del_ - del_ *
                     (1.0 / 3.0 + 134.0 * del_ * del_ / 81.0))
        del_ = d1 / (adel * adel)
        no = no_kozai / (1.0 + del_)

        ao = pow(XKE / no, _X2O3)
        sinio = sin(inclo)
        po = ao * omeosq
        con42 = 1.0 - 5.0 * cosio2
        con41 = -con42 - cosio2 - cosio2
        posq = po * po
        rp = ao * (1.0 - ecco)
        gsto = gstime(epoch + 2433281.5)

        self.no_unkozai = no
        self.gsto = gsto
        self.a = pow(no * TUMIN, (-2.0 / 3.0))          # earth radii
        self.period_min = 2 * pi / no
        self.deep = self.period_min >= 225.0

        # ---- near-earth initialisation ----
        isimp = 0
        if rp < 220.0 / RADIUS_EARTH_KM + 1.0:
            isimp = 1
        sfour = ss
        qzms24 = qzms2t
        perige = (rp - 1.0) * RADIUS_EARTH_KM

        # for perigees below 156 km, s and qoms2t are altered
        if perige < 156.0:
            sfour = perige - 78.0
            if perige < 98.0:
                sfour = 20.0
            qzms24temp = (120.0 - sfour) / RADIUS_EARTH_KM
            qzms24 = qzms24temp * qzms24temp * qzms24temp * qzms24temp
            sfour = sfour / RADIUS_EARTH_KM + 1.0

        pinvsq = 1.0 / posq
        tsi = 1.0 / (ao - sfour)
        eta = ao * ecco * tsi
        etasq = eta * eta
        eeta = ecco * eta
        psisq = fabs(1.0 - etasq)
        coef = qzms24 * pow(tsi, 4.0)
        coef1 = coef / pow(psisq, 3.5)
        cc2 = coef1 * no * (ao * (1.0 + 1.5 * etasq + eeta *
                                  (4.0 + etasq)) + 0.375 * J2 * tsi / psisq * con41 *
                            (8.0 + 3.0 * etasq * (8.0 + etasq)))
        cc1 = bstar * cc2
        cc3 = 0.0
        if ecco > 1.0e-4:
            cc3 = -2.0 * coef * tsi * J3OJ2 * no * sinio / ecco
        x1mth2 = 1.0 - cosio2
        cc4 = 2.0 * no * coef1 * ao * omeosq * \
            (eta * (2.0 + 0.5 * etasq) + ecco *
             (0.5 + 2.0 * etasq) - J2 * tsi / (ao * psisq) *
             (-3.0 * con41 * (1.0 - 2.0 * eeta + etasq *
                              (1.5 - 0.5 * eeta)) + 0.75 * x1mth2 *
              (2.0 * etasq - eeta * (1.0 + etasq)) * cos(2.0 * argpo)))
        cc5 = 2.0 * coef1 * ao * omeosq * (1.0 + 2.75 *
                                          (etasq + eeta) + eeta * etasq)
        cosio4 = cosio2 * cosio2
        temp1 = 1.5 * J2 * pinvsq * no
        temp2 = 0.5 * temp1 * J2 * pinvsq
        temp3 = -0.46875 * J4 * pinvsq * pinvsq * no
        mdot = no + 0.5 * temp1 * rteosq * con41 + 0.0625 * \
            temp2 * rteosq * (13.0 - 78.0 * cosio2 + 137.0 * cosio4)
        argpdot = (-0.5 * temp1 * con42 + 0.0625 * temp2 *
                   (7.0 - 114.0 * cosio2 + 395.0 * cosio4) +
                   temp3 * (3.0 - 36.0 * cosio2 + 49.0 * cosio4))
        xhdot1 = -temp1 * cosio
        nodedot = xhdot1 + (0.5 * temp2 * (4.0 - 19.0 * cosio2) +
                            2.0 * temp3 * (3.0 - 7.0 * cosio2)) * cosio
        xpidot = argpdot + nodedot
        omgcof = bstar * cc3 * cos(argpo)
        xmcof = 0.0
        if ecco > 1.0e-4:
            xmcof = -_X2O3 * coef * bstar / eeta
        nodecf = 3.5 * omeosq * xhdot1 * cc1
        t2cof = 1.5 * cc1
        # sgp4fix for divide by zero with xinco = 180 deg
        if fabs(cosio + 1.0) > 1.5e-12:
            xlcof = -0.25 * J3OJ2 * sinio * (3.0 + 5.0 * cosio) / (1.0 + cosio)
        else:
            xlcof = -0.25 * J3OJ2 * sinio * (3.0 + 5.0 * cosio) / temp4
        aycof = -0.5 * J3OJ2 * sinio
        delmotemp = 1.0 + eta * cos(mo)
        delmo = delmotemp * delmotemp * delmotemp
        sinmao = sin(mo)
        x7thm1 = 7.0 * cosio2 - 1.0

        self._lunisolar = None
        self._resonance = None

        # ---- deep-space initialisation ----
        if self.deep:
            isimp = 1
            tc = 0.0
            inclm = inclo
            ls, common = _dscom(epoch, ecco, argpo, tc, inclo, nodeo, no)
            # (dpper with init='y' leaves the elements unchanged: omitted)
            self._lunisolar = ls
            self._resonance = _dsinit(common, argpo, tc, gsto, mo, mdot, no,
                                      nodeo, nodedot, xpidot, ecco, eccsq, inclm)

        d2 = d3 = d4 = t3cof = t4cof = t5cof = 0.0
        if isimp != 1:
            cc1sq = cc1 * cc1
            d2 = 4.0 * ao * tsi * cc1sq
            temp = d2 * tsi * cc1 / 3.0
            d3 = (17.0 * ao + sfour) * temp
            d4 = 0.5 * temp * ao * tsi * (221.0 * ao + 31.0 * sfour) * cc1
            t3cof = d2 + 2.0 * cc1sq
            t4cof = 0.25 * (3.0 * d3 + cc1 * (12.0 * d2 + 10.0 * cc1sq))
            t5cof = 0.2 * (3.0 * d4 + 12.0 * cc1 * d3 + 6.0 * d2 * d2 +
                           15.0 * cc1sq * (2.0 * d2 + cc1sq))

        self._k = (
            isimp, mdot, argpdot, nodedot, nodecf, cc1, cc4, cc5, t2cof,
            omgcof, eta, xmcof, delmo, sinmao, d2, d3, d4, t3cof, t4cof, t5cof,
            con41, x1mth2, x7thm1, xlcof, aycof,
        )

    # ------------------------------------------------------------------
    def state(self, tsince_min):
        """Position (km) and velocity (km/s) in TEME, ``tsince_min``
        minutes after the element epoch.  Raises SGP4Error on failure."""
        (isimp, mdot, argpdot, nodedot, nodecf, cc1, cc4, cc5, t2cof,
         omgcof, eta, xmcof, delmo, sinmao, d2, d3, d4, t3cof, t4cof, t5cof,
         con41, x1mth2, x7thm1, xlcof, aycof) = self._k
        bstar = self.bstar
        mo = self.mean_anomaly
        argpo = self.arg_perigee
        nodeo = self.raan
        no = self.no_unkozai
        deep = self.deep

        temp4 = 1.5e-12
        vkmpersec = RADIUS_EARTH_KM * XKE / 60.0
        t = float(tsince_min)

        # ---- secular gravity and atmospheric drag ----
        xmdf = mo + mdot * t
        argpdf = argpo + argpdot * t
        nodedf = nodeo + nodedot * t
        argpm = argpdf
        mm = xmdf
        t2 = t * t
        nodem = nodedf + nodecf * t2
        tempa = 1.0 - cc1 * t
        tempe = bstar * cc4 * t
        templ = t2cof * t2

        if isimp != 1:
            delomg = omgcof * t
            delmtemp = 1.0 + eta * cos(xmdf)
            delm = xmcof * (delmtemp * delmtemp * delmtemp - delmo)
            temp = delomg + delm
            mm = xmdf + temp
            argpm = argpdf - temp
            t3 = t2 * t
            t4 = t3 * t
            tempa = tempa - d2 * t2 - d3 * t3 - d4 * t4
            tempe = tempe + bstar * cc5 * (sin(mm) - sinmao)
            templ = templ + t3cof * t3 + t4 * (t4cof + t * t5cof)

        nm = no
        em = self.eccentricity
        inclm = self.inclination
        if deep:
            em, argpm, inclm, mm, nodem, nm = _resonance_update(
                self._resonance, argpo, argpdot, t, self.gsto, no,
                em, argpm, inclm, mm, nodem, nm)

        if nm <= 0.0:
            self._fail(2, nm, t)

        am = pow((XKE / nm), _X2O3) * tempa * tempa
        nm = XKE / pow(am, 1.5)
        em = em - tempe

        if em >= 1.0 or em < -0.001:
            self._fail(1, em, t)
        if em < 1.0e-6:
            em = 1.0e-6
        mm = mm + no * templ
        xlm = mm + argpm + nodem

        nodem = fmod(nodem, TWO_PI)
        argpm = argpm % TWO_PI
        xlm = xlm % TWO_PI
        mm = (xlm - argpm - nodem) % TWO_PI

        sinim = sin(inclm)
        cosim = cos(inclm)

        # ---- lunar-solar periodics ----
        ep = em
        xincp = inclm
        argpp = argpm
        nodep = nodem
        mp = mm
        sinip = sinim
        cosip = cosim
        if deep:
            ep, xincp, nodep, argpp, mp = _lunisolar_periodics(
                self._lunisolar, t, ep, xincp, nodep, argpp, mp)
            if xincp < 0.0:
                xincp = -xincp
                nodep = nodep + pi
                argpp = argpp - pi
            if ep < 0.0 or ep > 1.0:
                self._fail(3, ep, t)

        # ---- long-period periodics ----
        if deep:
            sinip = sin(xincp)
            cosip = cos(xincp)
            aycof = -0.5 * J3OJ2 * sinip
            if fabs(cosip + 1.0) > 1.5e-12:
                xlcof = -0.25 * J3OJ2 * sinip * (3.0 + 5.0 * cosip) / (1.0 + cosip)
            else:
                xlcof = -0.25 * J3OJ2 * sinip * (3.0 + 5.0 * cosip) / temp4

        axnl = ep * cos(argpp)
        temp = 1.0 / (am * (1.0 - ep * ep))
        aynl = ep * sin(argpp) + temp * aycof
        xl = mp + argpp + nodep + temp * xlcof * axnl

        # ---- Kepler's equation ----
        u = (xl - nodep) % TWO_PI
        eo1 = u
        tem5 = 9999.9
        ktr = 1
        sineo1 = coseo1 = 0.0
        while fabs(tem5) >= 1.0e-12 and ktr <= 10:
            sineo1 = sin(eo1)
            coseo1 = cos(eo1)
            tem5 = 1.0 - coseo1 * axnl - sineo1 * aynl
            tem5 = (u - aynl * coseo1 + axnl * sineo1 - eo1) / tem5
            if fabs(tem5) >= 0.95:
                tem5 = 0.95 if tem5 > 0.0 else -0.95
            eo1 = eo1 + tem5
            ktr = ktr + 1

        # ---- short-period preliminary quantities ----
        ecose = axnl * coseo1 + aynl * sineo1
        esine = axnl * sineo1 - aynl * coseo1
        el2 = axnl * axnl + aynl * aynl
        pl = am * (1.0 - el2)
        if pl < 0.0:
            self._fail(4, pl, t)

        rl = am * (1.0 - ecose)
        rdotl = sqrt(am) * esine / rl
        rvdotl = sqrt(pl) / rl
        betal = sqrt(1.0 - el2)
        temp = esine / (1.0 + betal)
        sinu = am / rl * (sineo1 - aynl - axnl * temp)
        cosu = am / rl * (coseo1 - axnl + aynl * temp)
        su = atan2(sinu, cosu)
        sin2u = (cosu + cosu) * sinu
        cos2u = 1.0 - 2.0 * sinu * sinu
        temp = 1.0 / pl
        temp1 = 0.5 * J2 * temp
        temp2 = temp1 * temp

        # ---- short-period periodics ----
        if deep:
            cosisq = cosip * cosip
            con41 = 3.0 * cosisq - 1.0
            x1mth2 = 1.0 - cosisq
            x7thm1 = 7.0 * cosisq - 1.0

        mrt = rl * (1.0 - 1.5 * temp2 * betal * con41) + \
            0.5 * temp1 * x1mth2 * cos2u
        su = su - 0.25 * temp2 * x7thm1 * sin2u
        xnode = nodep + 1.5 * temp2 * cosip * sin2u
        xinc = xincp + 1.5 * temp2 * cosip * sinip * cos2u
        mvt = rdotl - nm * temp1 * x1mth2 * sin2u / XKE
        rvdot = rvdotl + nm * temp1 * (x1mth2 * cos2u +
                                       1.5 * con41) / XKE

        # ---- orientation vectors ----
        sinsu = sin(su)
        cossu = cos(su)
        snod = sin(xnode)
        cnod = cos(xnode)
        sini = sin(xinc)
        cosi = cos(xinc)
        xmx = -snod * cosi
        xmy = cnod * cosi
        ux = xmx * sinsu + cnod * cossu
        uy = xmy * sinsu + snod * cossu
        uz = sini * sinsu
        vx = xmx * cossu - cnod * sinsu
        vy = xmy * cossu - snod * sinsu
        vz = sini * cossu

        if mrt < 1.0:
            self._fail(6, mrt, t)

        _mr = mrt * RADIUS_EARTH_KM
        r = (_mr * ux, _mr * uy, _mr * uz)
        v = ((mvt * ux + rvdot * vx) * vkmpersec,
             (mvt * uy + rvdot * vy) * vkmpersec,
             (mvt * uz + rvdot * vz) * vkmpersec)
        return r, v

    def state_at(self, jd, fr=0.0):
        """State at UTC Julian date ``jd + fr`` (split for precision)."""
        tsince = (jd - self.jdsatepoch) * 1440.0 + (fr - self.jdsatepochF) * 1440.0
        return self.state(tsince)

    def _fail(self, code, value, t):
        label = self.name or self.satnum
        raise SGP4Error("satellite %s at %.6g min from epoch: %s"
                        % (label, t, _ERROR_MESSAGES[code].format(value)), code)

    def __repr__(self):
        return "TLE(%r, satnum=%r, epoch_jd=%.8f, period_min=%.3f%s)" % (
            self.name, self.satnum, self.epoch_jd, self.period_min,
            ", deep" if self.deep else "")


def parse(line1, line2, name=""):
    """Parse and initialise one element set from its two lines."""
    return TLE(line1, line2, name)


def read_file(text):
    """Parse every element set in ``text``: 2-line sets, or 3-line sets
    whose first line is a title (an optional leading '0 ' is dropped).
    Blank lines are skipped.  Errors name the offending line number."""
    lines = [(i, ln.rstrip("\r\n").rstrip())
             for i, ln in enumerate(text.splitlines(), start=1)]
    lines = [(i, ln) for i, ln in lines if ln.strip()]
    out = []
    k = 0
    n = len(lines)
    while k < n:
        i, ln = lines[k]
        name = ""
        if not (ln.startswith("1 ") and k + 1 < n and lines[k + 1][1].startswith("2 ")):
            name = ln.strip()
            if name.startswith("0 "):
                name = name[2:].strip()
            k += 1
            if k >= n:
                raise SGP4Error("line %d: title %r is not followed by an element set"
                                % (i, name))
        if k + 1 >= n:
            raise SGP4Error("line %d: element set is missing its second line" % lines[k][0])
        (i1, l1), (i2, l2) = lines[k], lines[k + 1]
        try:
            out.append(TLE(l1, l2, name))
        except SGP4Error as exc:
            raise SGP4Error("in element set at text lines %d-%d%s: %s"
                            % (i1, i2, (" (%s)" % name) if name else "", exc), exc.code)
        k += 2
    return out
