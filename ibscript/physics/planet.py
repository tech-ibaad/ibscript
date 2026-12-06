"""Building a planet from the inside out.

Give a mass and a stack of layers, and this solves hydrostatic equilibrium

    dm/dr = 4 pi r^2 rho(P)          dP/dr = -G m rho(P) / r^2

outward from the centre, shooting on the central pressure until the mass comes
out right.  From the resulting profile it derives the radius, the pressure,
density, gravity and temperature at every depth, the moment of inertia, the
fluid and tidal Love numbers (from Radau's equation), and - given a spin - the
J2 and flattening.  On top of that sits an atmosphere (composition, scale
height, lapse rate, greenhouse, tropopause, escape), a surface (albedo, oceans,
ice), a magnetosphere, and the habitable zone.

Everything here is SI; the interpreter converts at the boundary.

Equations of state
------------------
Rock, iron and water use the modified polytropes rho = rho0 + c P^n fitted by
Seager et al. (2007) to high-pressure data, valid from 0 to ~1e16 Pa.  They are
isothermal and slightly over-dense at low pressure, which is the dominant error
for small rocky bodies.  A hydrogen-helium envelope is an n = 1 polytrope,
P = K rho^2, with K calibrated so that a pure H/He body has Jupiter's radius -
the classic result that such a planet's radius barely depends on its mass.
"""
from __future__ import annotations

import math

G = 6.67430e-11
R_GAS = 8.314462618
K_B = 1.380649e-23
AMU = 1.66053906660e-27
SIGMA = 5.670374419e-8
MU0 = 4e-7 * math.pi
M_EARTH = 5.97217e24
R_EARTH = 6.371e6
M_JUP = 1.89812e27
R_JUP = 6.9911e7
S_EARTH = 1361.0
AU = 1.495978707e11
L_SUN = 3.828e26
R_SUN = 6.957e8
T_SUN = 5772.0


class ModelError(Exception):
    def __init__(self, message, hint=None):
        super().__init__(message)
        self.message = message
        self.hint = hint


# --- materials --------------------------------------------------------------
def birch_murnaghan(rho, rho0, k0, kp):
    """Third-order Birch-Murnaghan pressure at density `rho`."""
    x = rho / rho0
    return 1.5 * k0 * (x ** (7.0 / 3.0) - x ** (5.0 / 3.0)) * (
        1.0 + 0.75 * (kp - 4.0) * (x ** (2.0 / 3.0) - 1.0))


class Material:
    """A cold equation of state plus the few thermal and elastic numbers the
    rest of the model needs."""

    def __init__(self, key, label, rho0=0.0, c=0.0, n=0.0, poly_k=0.0,
                 gamma=1.0, k0=1e10, rigidity=0.0, alpha0=0.0, delta=5.0,
                 scale=1.0, color="#888888"):
        self.key = key
        self.label = label
        self.rho0 = rho0
        self.c = c
        self.n = n
        self.poly_k = poly_k          # > 0: an n = 1 polytrope, P = K rho^2
        self.gamma = gamma            # Grueneisen parameter, for the adiabat
        self.k0 = k0                  # floor for the bulk modulus, Pa
        self.rigidity = rigidity      # shear modulus of the solid, Pa
        self.alpha0 = alpha0          # thermal expansivity at zero pressure, 1/K
        self.delta = delta            # Anderson-Grueneisen: alpha ~ (rho0/rho)^delta
        self.scale = scale            # density multiplier, e.g. light elements
        self.color = color

    def cold_density(self, p):
        if self.poly_k:
            return math.sqrt(p / self.poly_k) if p > 0 else 0.0
        if p <= 0.0:
            return self.rho0 * self.scale
        return (self.rho0 + self.c * p ** self.n) * self.scale

    def density(self, p, t=None):
        rho = self.cold_density(p)
        if t is None or not self.alpha0 or t <= 300.0 or rho <= 0.0:
            return rho
        ref = self.rho0 * self.scale or rho
        alpha = self.alpha0 * (ref / rho) ** self.delta
        return rho / (1.0 + alpha * (t - 300.0))

    def bulk_modulus(self, p):
        """K_s = rho dP/drho, by finite difference on the cold curve."""
        if self.poly_k:
            return max(2.0 * p, 1.0)
        h = max(abs(p) * 1e-3, 1e5)
        lo, hi = self.cold_density(max(p - h, 0.0)), self.cold_density(p + h)
        drho = hi - lo
        if drho <= 0:
            return self.k0
        return max(self.cold_density(p) * (p + h - max(p - h, 0.0)) / drho, self.k0)


class PhasedMaterial(Material):
    """A rock whose low-pressure phase is a Birch-Murnaghan mineral and whose
    high-pressure phase is a Seager fit - e.g. olivine giving way to perovskite
    at the 660 km discontinuity."""

    def __init__(self, key, label, low, transition, high, **kw):
        Material.__init__(self, key, label, rho0=high[0], c=high[1], n=high[2], **kw)
        self.low = low                # (rho0, K0, K0')
        self.transition = transition
        self.low_rho0 = low[0]
        lo_p, hi_p = 1e5, transition
        self._lp0 = math.log(lo_p)
        self._lp1 = math.log(hi_p)
        self._tab = []
        n = 600
        for k in range(n):
            pp = math.exp(self._lp0 + (self._lp1 - self._lp0) * k / (n - 1))
            a, b = low[0], low[0] * 3.0
            for _ in range(70):
                mid = 0.5 * (a + b)
                if birch_murnaghan(mid, *low) < pp:
                    a = mid
                else:
                    b = mid
            self._tab.append(0.5 * (a + b))

    def cold_density(self, p):
        if p >= self.transition:
            return (self.rho0 + self.c * p ** self.n) * self.scale
        if p <= 1e5:
            return self.low_rho0 * self.scale
        f = (math.log(p) - self._lp0) / (self._lp1 - self._lp0) * (len(self._tab) - 1)
        i = min(max(int(f), 0), len(self._tab) - 2)
        w = f - i
        return (self._tab[i] * (1.0 - w) + self._tab[i + 1] * w) * self.scale

    def density(self, p, t=None):
        rho = self.cold_density(p)
        if t is None or not self.alpha0 or t <= 300.0:
            return rho
        ref = (self.low_rho0 if p < self.transition else self.rho0) * self.scale
        alpha = self.alpha0 * (ref / rho) ** self.delta
        return rho / (1.0 + alpha * (t - 300.0))


# Seager, Kuchner, Hier-Majumder & Militzer (2007), Table 3, for the
# high-pressure phases; Birch-Murnaghan olivine/peridotite (rho0 3350 kg/m^3,
# K0 130 GPa, K0' 4.3) above the 23.8 GPa perovskite transition.
MATERIALS = {
    "iron": Material("iron", "pure iron (epsilon Fe)", 8300.0, 0.00349, 0.528,
                     gamma=1.5, k0=1.65e11, rigidity=1.5e11, alpha0=5e-5,
                     delta=5.5, color="#9c6b3a"),
    "alloy": Material("alloy", "iron alloy (Fe with light elements)", 8300.0,
                      0.00349, 0.528, gamma=1.5, k0=1.3e11, rigidity=0.0,
                      alpha0=5e-5, delta=5.5, scale=0.95, color="#c4803f"),
    "silicate": PhasedMaterial("silicate", "rock (olivine over perovskite)",
                               low=(3350.0, 1.30e11, 4.3), transition=23.8e9,
                               high=(4100.0, 0.00161, 0.541), gamma=1.2,
                               k0=1.3e11, rigidity=7.8e10, alpha0=3e-5,
                               delta=5.0, color="#a0522d"),
    "perovskite": Material("perovskite", "MgSiO3 perovskite", 4100.0, 0.00161,
                           0.541, gamma=1.2, k0=2.5e11, rigidity=7.8e10,
                           alpha0=2e-5, delta=5.0, color="#8b4513"),
    "water": Material("water", "water ice (VII)", 1460.0, 0.00311, 0.513,
                      gamma=1.0, k0=2.4e10, rigidity=3.5e9, alpha0=1.5e-4,
                      delta=4.0, color="#5fa8d3"),
    "hhe": Material("hhe", "hydrogen-helium", poly_k=2.1e5, gamma=0.6,
                    k0=1.0, rigidity=0.0, color="#e8c38e"),
}
MATERIAL_ALIASES = {
    "fe": "iron", "metal": "iron", "nickel": "iron", "pure_iron": "iron",
    "core": "alloy", "fe_alloy": "alloy", "iron_alloy": "alloy", "fes": "alloy",
    "rock": "silicate", "rocky": "silicate", "mantle": "silicate",
    "silicates": "silicate", "peridotite": "silicate", "olivine": "silicate",
    "mgsio3": "perovskite", "bridgmanite": "perovskite",
    "ice": "water", "h2o": "water", "ices": "water", "ocean": "water",
    "gas": "hhe", "hydrogen": "hhe", "h2": "hhe", "envelope": "hhe",
    "helium": "hhe", "h_he": "hhe", "hhe": "hhe",
}


ENVELOPE_K_REF = 2.1e5          # n = 1 polytropic constant for Jupiter, SI
ENVELOPE_T_REF = 165.0          # Jupiter's 1-bar temperature, K


def envelope_material(mat, t_one_bar):
    """An H/He envelope on its own adiabat.

    A colder envelope sits on a colder, denser isentrope.  The polytropic
    constant is scaled linearly with the 1-bar temperature, midway between the
    ideal-gas limit (K ~ T^2) and the fully degenerate one (K independent of
    T); with that single assumption Jupiter, Saturn and Uranus all come out
    within 2% of their measured radii.
    """
    import copy
    if not mat.poly_k or not t_one_bar:
        return mat
    out = copy.copy(mat)
    out.poly_k = ENVELOPE_K_REF * (t_one_bar / ENVELOPE_T_REF)
    return out


def material(name):
    key = (name or "").lower().replace("-", "_").replace("/", "_")
    key = MATERIAL_ALIASES.get(key, key)
    if key not in MATERIALS:
        raise ModelError("unknown material %r" % name,
                         hint="materials: iron, silicate (rock), water (ice), "
                              "hydrogen (H/He gas)")
    return MATERIALS[key]


# --- the structure solver ---------------------------------------------------
class Layer:
    def __init__(self, name, mat, fraction, light=0.0):
        """`light` is a light-element fraction that lowers the layer's density,
        the way sulphur and oxygen make a real core lighter than pure iron."""
        import copy
        if light:
            mat = copy.copy(mat)
            mat.scale = mat.scale * (1.0 - light)
            mat.label = "%s, %.0f%% lighter" % (mat.label, 100 * light)
        self.name = name
        self.material = mat
        self.fraction = fraction
        self.light = light
        # filled in by the solver
        self.r_inner = 0.0
        self.r_outer = 0.0
        self.p_bottom = 0.0
        self.p_top = 0.0
        self.mass = 0.0


def _integrate(mass, layers, pc, p_surface, r_scale, record=False, steps=900,
               t_of_m=None):
    """One outward integration from central pressure `pc`.

    Returns (mass reached, radius, profile). Stops when the pressure falls to
    `p_surface`; layer changes happen when the enclosed mass crosses each
    layer's share of the target mass.
    """
    bounds = []
    acc = 0.0
    for lay in layers:
        acc += lay.fraction
        bounds.append(acc * mass)
    idx = 0
    mat = layers[0].material
    tm = t_of_m or (lambda _m: None)
    rho = mat.density(pc, tm(0.0))
    r = r_scale * 1e-6
    m = 4.0 / 3.0 * math.pi * r ** 3 * rho
    p = pc
    prof = [] if record else None
    if record:
        prof.append((r, m, p, rho, idx))
    dr_max = r_scale / 60.0
    dr_min = r_scale / (steps * 40.0)
    four_pi = 4.0 * math.pi
    guard = 0
    while True:
        guard += 1
        if guard > steps * 200:
            break
        rho = mat.density(p, tm(m))
        dpdr = -G * m * rho / (r * r) if m > 0 else -1e-30
        # a puffy envelope can reach many times the first guess of the radius
        cap = max(dr_max, r / 60.0)
        scale = p / -dpdr if dpdr < 0 else cap
        dr = min(cap, max(dr_min, scale / (steps / 30.0)), r / 3.0 + dr_min)

        # RK4 on (m, P)
        def f(rr, mm, pp):
            dd = mat.density(pp, tm(mm))
            return four_pi * rr * rr * dd, -G * mm * dd / (rr * rr)
        k1m, k1p = f(r, m, p)
        k2m, k2p = f(r + dr / 2, m + dr / 2 * k1m, max(p + dr / 2 * k1p, 0.0))
        k3m, k3p = f(r + dr / 2, m + dr / 2 * k2m, max(p + dr / 2 * k2p, 0.0))
        k4m, k4p = f(r + dr, m + dr * k3m, max(p + dr * k3p, 0.0))
        m_new = m + dr / 6.0 * (k1m + 2 * k2m + 2 * k3m + k4m)
        p_new = p + dr / 6.0 * (k1p + 2 * k2p + 2 * k3p + k4p)

        if p_new <= p_surface:
            # land exactly on the surface pressure
            frac = (p - p_surface) / (p - p_new) if p != p_new else 1.0
            r_end = r + frac * dr
            m_end = m + frac * (m_new - m)
            if record:
                prof.append((r_end, m_end, p_surface,
                             mat.density(p_surface, tm(m_end)), idx))
            return m_end, r_end, prof

        if idx < len(layers) - 1 and m_new >= bounds[idx]:
            # step exactly to the layer boundary, then change material
            frac = (bounds[idx] - m) / (m_new - m) if m_new != m else 1.0
            frac = min(max(frac, 0.0), 1.0)
            r += frac * dr
            p = p + frac * (p_new - p)
            m = bounds[idx]
            if record:
                prof.append((r, m, p, mat.density(p, tm(m)), idx))
            idx += 1
            mat = layers[idx].material
            if record:
                prof.append((r, m, p, mat.density(p, tm(m)), idx))
            continue

        r += dr
        m, p = m_new, p_new
        if record:
            prof.append((r, m, p, mat.density(p, tm(m)), idx))
    return m, r, prof


def solve_structure(mass, layers, p_surface=0.0, steps=900, tol=1e-7, t_of_m=None):
    """Find the central pressure that gives `mass`; returns the profile."""
    total = sum(l.fraction for l in layers)
    if total <= 0:
        raise ModelError("the interior needs at least one layer with mass")
    for l in layers:
        l.fraction /= total
    rho_guess = sum(l.fraction * max(l.material.rho0, 300.0) for l in layers)
    r_scale = (3.0 * mass / (4.0 * math.pi * rho_guess)) ** (1.0 / 3.0)

    lo, hi = math.log(1e3), math.log(1e18)
    best = None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        m_got, r_got, _p = _integrate(mass, layers, math.exp(mid), p_surface,
                                      r_scale, steps=steps, t_of_m=t_of_m)
        if m_got < mass:
            lo = mid
        else:
            hi = mid
        best = mid
        if abs(m_got / mass - 1.0) < tol:
            break
        # r_scale stays fixed: the step sizes depend on it, and a bisection
        # needs the same function every time it asks
    pc = math.exp(best)
    m_got, radius, prof = _integrate(mass, layers, pc, p_surface, r_scale,
                                     record=True, steps=steps, t_of_m=t_of_m)
    if abs(m_got / mass - 1.0) > 1e-3:
        raise ModelError("the structure did not converge (reached %.4g of %.4g kg)"
                         % (m_got, mass),
                         hint="the layers may be physically inconsistent, e.g. an "
                              "envelope too light to hold itself up")
    return pc, radius, prof


def radius_of(mass, spec, p_surface=0.0, steps=300, t_surface=288.0, thermal=True):
    """Radius only - for mass-radius curves and composition fits."""
    gaseous = any(material(m).poly_k for _n, m, _f in spec)
    if gaseous and not p_surface:
        p_surface = 1e5
    layers = [Layer(n, envelope_material(material(m), t_surface if gaseous else None), f)
              for n, m, f in spec]
    _pc, radius, prof = solve_structure(mass, layers, p_surface, steps=steps, tol=1e-6)
    if thermal:
        for _ in range(2):
            temps = adiabat(prof, layers, t_surface)
            t_of_m = _interpolator([row[1] for row in prof], temps)
            _pc, radius, prof = solve_structure(mass, layers, p_surface, steps=steps,
                                                tol=1e-6, t_of_m=t_of_m)
    return radius


def _interpolator(xs, ys):
    """Piecewise-linear y(x) for increasing xs, clamped at the ends."""
    import bisect
    pairs = sorted(zip(xs, ys))
    xs = [p[0] for p in pairs]
    ys = [p[1] for p in pairs]

    def f(x):
        if x <= xs[0]:
            return ys[0]
        if x >= xs[-1]:
            return ys[-1]
        i = bisect.bisect_right(xs, x)
        x0, x1 = xs[i - 1], xs[i]
        if x1 == x0:
            return ys[i]
        w = (x - x0) / (x1 - x0)
        return ys[i - 1] * (1 - w) + ys[i] * w
    return f


# --- figure of the planet ---------------------------------------------------
def radau_love(prof):
    """Fluid Love number k2 from Radau's equation over the density profile.

        r d(eta)/dr + eta^2 - eta - 6 + 6 (rho / rho_mean)(eta + 1) = 0

    with eta(0) = 0.  Then k2 = (3 - eta_s) / (2 + eta_s).  A uniform sphere
    gives 3/2; an n = 1 polytrope gives 15/pi^2 - 1 = 0.52.
    """
    eta = 0.0
    pts = [(r, m, rho) for r, m, _p, rho, _i in prof if r > 0 and m > 0]
    if len(pts) < 3:
        return 1.5, 0.0

    def rhs(e, d):
        return -e * e + e + 6.0 - 6.0 * d * (e + 1.0)

    for (r0, m0, rho0), (r1, m1, rho1) in zip(pts, pts[1:]):
        if r1 <= r0:
            continue
        d0 = rho0 / (3.0 * m0 / (4.0 * math.pi * r0 ** 3))
        d1 = rho1 / (3.0 * m1 / (4.0 * math.pi * r1 ** 3))
        h = math.log(r1 / r0)
        dm = 0.5 * (d0 + d1)
        k1 = rhs(eta, d0)
        k2 = rhs(eta + h / 2 * k1, dm)
        k3 = rhs(eta + h / 2 * k2, dm)
        k4 = rhs(eta + h * k3, d1)
        eta += h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
    return (3.0 - eta) / (2.0 + eta), eta


def moment_of_inertia(prof, mass, radius):
    """C / (M R^2) = (8 pi / 3) integral(rho r^4 dr) / (M R^2)."""
    total = 0.0
    for (r0, _m0, _p0, rho0, i0), (r1, _m1, _p1, rho1, i1) in zip(prof, prof[1:]):
        if r1 <= r0:
            continue
        rho = rho0 if i0 != i1 else 0.5 * (rho0 + rho1)
        total += 0.5 * (rho0 * r0 ** 4 + rho1 * r1 ** 4) * (r1 - r0)
    return (8.0 * math.pi / 3.0) * total / (mass * radius * radius)


# --- temperature ------------------------------------------------------------
def adiabat(prof, layers, t_surface, t_potential=None, jump=1000.0):
    """Approximate temperature with depth.

    A conductive lid from the surface to the top of the convecting interior,
    then an adiabat dT/dP = gamma T / K_s inward, with a thermal boundary layer
    of `jump` kelvin at each change of material.  Gas envelopes start their
    adiabat at the surface.  This is a sketch of the thermal state, not a
    thermal-evolution model.
    """
    n = len(prof)
    temps = [0.0] * n
    outer = layers[prof[-1][4]].material
    gaseous = bool(outer.poly_k)
    if t_potential is None:
        t_potential = t_surface if gaseous else max(t_surface, 1600.0)
    radius = prof[-1][0]
    lid = 0.0 if gaseous else 0.015 * radius

    t = t_potential
    temps[-1] = t_surface
    top_of_adiabat = None
    for k in range(n - 1, 0, -1):
        r1, _m1, p1, _rho1, i1 = prof[k]
        r0, _m0, p0, _rho0, i0 = prof[k - 1]
        if radius - r0 < lid:
            f = (radius - r0) / lid if lid > 0 else 1.0
            temps[k - 1] = t_surface + f * (t_potential - t_surface)
            continue
        if top_of_adiabat is None:
            top_of_adiabat = k
            t = t_potential
        if i0 != i1:
            t += jump
        mat = layers[i0].material
        kmod = mat.bulk_modulus(0.5 * (p0 + p1))
        t *= math.exp(mat.gamma * (p0 - p1) / kmod)
        temps[k - 1] = t
    return temps


# --- atmospheres ------------------------------------------------------------
# molar mass (g/mol), molar heat capacity (J/mol/K) near room temperature
SPECIES = {
    "H2": (2.016, 28.8), "He": (4.0026, 20.8), "H": (1.008, 20.8),
    "N2": (28.014, 29.1), "O2": (31.998, 29.4), "Ar": (39.948, 20.8),
    "CO2": (44.01, 37.1), "H2O": (18.015, 33.6), "CH4": (16.04, 35.7),
    "NH3": (17.03, 35.1), "SO2": (64.07, 39.9), "Ne": (20.18, 20.8),
    "CO": (28.01, 29.1), "O3": (48.0, 39.2), "N2O": (44.01, 38.6),
    "H2S": (34.08, 34.2), "HCN": (27.03, 35.9), "Kr": (83.80, 20.8),
    "Xe": (131.29, 20.8), "Na": (22.99, 20.8), "K": (39.10, 20.8),
}
SPECIES_LOWER = {k.lower(): k for k in SPECIES}


def species(name):
    key = SPECIES_LOWER.get((name or "").lower())
    if key is None:
        raise ModelError("unknown gas %r" % name,
                         hint="gases: " + ", ".join(sorted(SPECIES)))
    return key


def mean_molecular_weight(gases):
    total = sum(gases.values())
    if total <= 0:
        return 28.97, 29.1
    mu = sum(x * SPECIES[g][0] for g, x in gases.items()) / total
    cp = sum(x * SPECIES[g][1] for g, x in gases.items()) / total
    return mu, cp


def equilibrium_temperature(insolation, albedo, redistribution=0.25):
    """T_eq = [S (1 - A) f / sigma]^(1/4); f = 1/4 for full redistribution."""
    if insolation <= 0:
        return 0.0
    return (insolation * (1.0 - albedo) * redistribution / SIGMA) ** 0.25


def boiling_point(pressure):
    """Water's boiling point at `pressure` (Clausius-Clapeyron)."""
    if pressure <= 611.657:
        return 273.16
    lv, rv = 2.26e6, 461.5
    return 1.0 / (1.0 / 373.15 - rv / lv * math.log(pressure / 101325.0))


def water_phase(pressure, temperature):
    if pressure < 611.657:
        return "no liquid water: below water's triple-point pressure"
    if temperature < 273.15:
        return "frozen"
    tb = boiling_point(pressure)
    if temperature > tb:
        return "boiling away (boils at %.0f K at this pressure)" % tb
    return "liquid water possible (%.0f-%.0f K at this pressure)" % (273.15, tb)


def atmosphere(mass, radius, pressure, gases, t_eq, greenhouse=None,
               t_surface=None, lapse=None, clouds=0.0, t_exosphere=None,
               star_radius=None):
    """Vertical structure, retention and observability of an atmosphere."""
    g = G * mass / radius ** 2
    mu, cp_molar = mean_molecular_weight(gases)
    m_kg = mu * 1e-3
    cp = cp_molar / m_kg                                   # J/kg/K

    if t_surface is not None:
        tau = max(((t_surface / t_eq) ** 4 - 1.0) / 0.75, 0.0) if t_eq > 0 else 0.0
    else:
        tau = greenhouse or 0.0
        t_surface = t_eq * (1.0 + 0.75 * tau) ** 0.25 if t_eq > 0 else 0.0
    t_skin = t_eq * 2.0 ** -0.25 if t_eq > 0 else t_surface
    gamma = lapse if lapse else g / cp
    z_trop = max(0.0, (t_surface - t_skin) / gamma) if gamma > 0 else 0.0
    scale_height = R_GAS * t_surface / (m_kg * g) if t_surface > 0 else 0.0

    # hydrostatic column, with gravity falling off for thick atmospheres
    zs, ts, ps = [0.0], [t_surface], [pressure]
    z, p, t = 0.0, pressure, t_surface
    dz = max(scale_height / 40.0, 1.0)
    while p > pressure * 1e-7 and z < 50 * max(scale_height, 1.0):
        t = max(t_surface - gamma * z, t_skin) if z < z_trop else t_skin
        gz = G * mass / (radius + z) ** 2
        p *= math.exp(-gz * m_kg * dz / (R_GAS * max(t, 1.0)))
        z += dz
        zs.append(z)
        ts.append(max(t_surface - gamma * z, t_skin) if z < z_trop else t_skin)
        ps.append(p)

    column = pressure / g
    atm_mass = 4.0 * math.pi * radius ** 2 * column

    # Jeans escape: a gas is held for billions of years when the escape speed
    # is more than about six times its thermal speed
    t_exo = t_exosphere or (max(t_skin, 1.0) * 5.0 if pressure > 0 else t_eq)
    v_esc = math.sqrt(2.0 * G * mass / radius)
    escape = []
    for gas in sorted(set(list(gases) + ["H", "He", "H2O", "N2", "O2", "CO2"])):
        if gas not in SPECIES:
            continue
        v_th = math.sqrt(2.0 * K_B * t_exo / (SPECIES[gas][0] * AMU))
        ratio = v_esc / v_th
        escape.append((gas, v_th, ratio, ratio > 6.0))

    feature = None
    if star_radius:
        feature = 2.0 * scale_height * radius / star_radius ** 2

    return {
        "pressure": pressure, "gases": dict(gases), "mu": mu, "cp": cp,
        "gravity": g, "t_eq": t_eq, "t_surface": t_surface, "t_skin": t_skin,
        "greenhouse": tau, "lapse": gamma, "tropopause": z_trop,
        "scale_height": scale_height, "column_mass": column, "mass": atm_mass,
        "clouds": clouds, "t_exosphere": t_exo, "escape": escape,
        "water": water_phase(pressure, t_surface),
        "profile": (zs, ts, ps), "transit_feature": feature,
        "sky": sky_color(gases, pressure, t_surface),
    }


def sky_color(gases, pressure, temperature):
    """A rough haze colour, for the renderer."""
    total = sum(gases.values()) or 1.0
    x = {g: v / total for g, v in gases.items()}
    if x.get("H2", 0) + x.get("He", 0) > 0.5:
        return "#b8c4d0"
    if x.get("CH4", 0) > 0.005 and temperature < 150 and pressure > 5e4:
        return "#d98a2b"                      # Titan's organic haze
    if x.get("CO2", 0) > 0.5:
        return "#e9d7a0" if pressure > 1e6 else "#d9a07a"   # Venus / Mars
    return "#5f8fe8"                          # Rayleigh blue


# --- environment ------------------------------------------------------------
KOPPARAPU = {
    # Kopparapu et al. (2013), with the published erratum
    "recent venus":        (1.7763, 1.4335e-4, 3.3954e-9, -7.6364e-12, -1.1950e-15),
    "runaway greenhouse":  (1.0385, 1.2456e-4, 1.4612e-8, -7.6345e-12, -1.7511e-15),
    "moist greenhouse":    (1.0146, 8.1884e-5, 1.9394e-9, -4.3618e-12, -6.8260e-16),
    "maximum greenhouse":  (0.3507, 5.9578e-5, 1.6707e-9, -3.0058e-12, -5.1925e-16),
    "early mars":          (0.3207, 5.4471e-5, 1.5275e-9, -2.1709e-12, -3.8282e-16),
}


def habitable_zone(teff, luminosity=None):
    """Effective-flux limits (in S_earth) and, given L/Lsun, distances in AU."""
    t = min(max(teff, 2600.0), 7200.0) - 5780.0
    out = {}
    for name, (s0, a, b, c, d) in KOPPARAPU.items():
        s = s0 + a * t + b * t ** 2 + c * t ** 3 + d * t ** 4
        out[name] = (s, math.sqrt(luminosity / s) if luminosity else None)
    return out


def hz_verdict(s_eff, teff):
    hz = habitable_zone(teff)
    if s_eff > hz["recent venus"][0]:
        return "too hot: inside even the optimistic inner edge (recent Venus)"
    if s_eff > hz["moist greenhouse"][0]:
        return "optimistic habitable zone only (between recent Venus and moist greenhouse)"
    if s_eff >= hz["maximum greenhouse"][0]:
        return "inside the conservative habitable zone"
    if s_eff >= hz["early mars"][0]:
        return "optimistic habitable zone only (between maximum greenhouse and early Mars)"
    return "too cold: beyond even the optimistic outer edge (early Mars)"


def magnetopause(field_tesla, radius, wind_pressure=2e-9):
    """Chapman-Ferraro stand-off distance, in planetary radii.

    Pressure balance with the field compressed by a factor 2 at the boundary:
    r / R = (2 B0^2 / (mu0 p_wind))^(1/6).  The Earth sits near 10.
    """
    if field_tesla <= 0 or wind_pressure <= 0:
        return None
    return (2.0 * field_tesla ** 2 / (MU0 * wind_pressure)) ** (1.0 / 6.0)


def ice_line(t_surface, has_water, swing=40.0):
    """Sine of the latitude poleward of which water freezes (1 = no ice).

    Uses a simple annual-mean profile T(phi) = T + swing (1/3 - sin^2 phi).
    """
    if not has_water or t_surface <= 0:
        return 1.0
    s2 = 1.0 / 3.0 + (t_surface - 263.0) / swing
    if s2 <= 0.0:
        return 0.0                              # frozen over
    if s2 >= 1.0:
        return 1.0                              # ice free
    return math.sqrt(s2)


# --- the whole planet ---------------------------------------------------------
class PlanetModel:
    """Everything derived for one planet. Build it with `build_planet`."""

    def __init__(self, name):
        self.name = name
        self.notes = []


def first_surface_temperature(mass, gas_giant, atm, surface, insolation):
    """Surface (or 1-bar) temperature before the structure is known.

    Returns (temperature, internal temperature of a giant)."""
    albedo = (surface or {}).get("albedo", 0.3)
    t_eq = equilibrium_temperature(insolation, albedo) if insolation else 0.0
    t_int = 0.0
    if atm.get("t_surface"):
        t = atm["t_surface"]
    elif gas_giant:
        # a giant's 1-bar level runs warmer than its equilibrium temperature:
        # it still radiates the heat of its formation (T_int ~ 100 K (M/M_J)^0.3
        # after 4.5 Gyr), and 1 bar sits below the photosphere (x1.35)
        t_int = 100.0 * (mass / M_JUP) ** 0.3
        t = 1.35 * (t_eq ** 4 + t_int ** 4) ** 0.25
    elif atm.get("pressure", 0.0) > 0 and atm.get("gases"):
        t = t_eq * (1.0 + 0.75 * (atm.get("greenhouse") or 0.0)) ** 0.25
    else:
        t = t_eq
    return (t or 50.0), t_int


def build_planet(name, mass, layers, rotation=None, rigidity=None,
                 t_potential=None, boundary_jump=1000.0, atmosphere_spec=None,
                 surface=None, insolation=None, star_teff=T_SUN,
                 star_luminosity=None, star_radius=None, distance=None,
                 observed_radius=None, fit=None, steps=900, thermal=True):
    """Solve and derive a planet. All arguments SI; returns a PlanetModel."""
    pm = PlanetModel(name)
    pm.t_internal = 0.0
    surface = dict(surface or {})
    atm = dict(atmosphere_spec or {})
    p_surface = atm.get("pressure", 0.0) if any(
        material(l[1]).poly_k for l in layers) else 0.0
    gas_giant = any(material(l[1]).poly_k for l in layers)
    if gas_giant and not p_surface:
        p_surface = 1e5                         # giants are measured at 1 bar

    lights = {row[0]: (row[3] if len(row) > 3 else 0.0) for row in layers}
    spec = [(row[0], row[1], row[2]) for row in layers]

    # the surface temperature does not depend on the structure, so settle it
    # first; the interior temperature then feeds back through thermal expansion
    t_surf_pre, pm.t_internal = first_surface_temperature(
        mass, gas_giant, atm, surface, insolation)

    if fit is not None:
        spec = fit_composition(mass, spec, fit, observed_radius, p_surface,
                               t_surface=t_surf_pre)
        pm.fitted = {l[0]: l[2] for l in spec}
        pm.notes.append("layer fractions fitted to the observed radius")
    else:
        pm.fitted = None

    lays = [Layer(n, envelope_material(material(m), t_surf_pre if gas_giant else None),
                  f, lights.get(n, 0.0)) for n, m, f in spec]
    pc, radius, prof = solve_structure(mass, lays, p_surface, steps=steps)
    pm.cold_radius = radius
    t_of_m = None
    if thermal:
        for _ in range(3):
            temps = adiabat(prof, lays, t_surf_pre, t_potential, boundary_jump)
            ms = [row[1] for row in prof]
            t_of_m = _interpolator(ms, temps)
            pc, radius, prof = solve_structure(mass, lays, p_surface, steps=steps,
                                               t_of_m=t_of_m)
    pm.thermal = thermal
    pm.mass, pm.radius, pm.layers, pm.profile = mass, radius, lays, prof
    pm.central_pressure = pc
    pm.central_density = prof[0][3]

    # layer geometry
    for lay in lays:
        lay.r_inner = lay.r_outer = None
    for r, m, p, rho, i in prof:
        lay = lays[i]
        if lay.r_inner is None:
            lay.r_inner, lay.p_bottom = r, p
        lay.r_outer, lay.p_top = r, p
    lays[0].r_inner = 0.0
    for k, lay in enumerate(lays):
        lay.mass = lay.fraction * mass
        vol = 4.0 / 3.0 * math.pi * ((lay.r_outer or 0) ** 3 - (lay.r_inner or 0) ** 3)
        lay.mean_density = lay.mass / vol if vol > 0 else 0.0

    pm.gravity = G * mass / radius ** 2
    pm.escape_velocity = math.sqrt(2.0 * G * mass / radius)
    pm.mean_density = mass / (4.0 / 3.0 * math.pi * radius ** 3)
    pm.inertia = moment_of_inertia(prof, mass, radius)
    pm.k2_fluid, pm.eta_surface = radau_love(prof)
    pm.inertia_radau = (2.0 / 3.0) * (1.0 - 0.4 * math.sqrt(max(1.0 + pm.eta_surface, 0.0)))

    # the tidal response is set by the outermost layer: a fluid envelope or a
    # global ocean decouples a rigid interior from the tide
    outer_solid = lays[-1] if lays[-1].material.rigidity > 0 else None
    mu_rigid = rigidity if rigidity is not None else (
        outer_solid.material.rigidity if outer_solid else 0.0)
    pm.rigidity = mu_rigid
    mu_tilde = 19.0 * mu_rigid / (2.0 * pm.mean_density * pm.gravity * radius)
    pm.k2 = pm.k2_fluid / (1.0 + mu_tilde)
    if gas_giant:
        pm.q_tidal = 3e4
    elif surface.get("ocean", 0.0) > 0.2:
        pm.q_tidal = 12.0
    elif outer_solid and outer_solid.material.key == "water":
        pm.q_tidal = 100.0
    else:
        pm.q_tidal = 100.0

    pm.rotation = rotation
    if rotation:
        omega = 2.0 * math.pi / abs(rotation)
        q = omega ** 2 * radius ** 3 / (G * mass)
        pm.spin_parameter = q
        pm.j2 = pm.k2_fluid * q / 3.0
        pm.flattening = 1.5 * pm.j2 + 0.5 * q
        pm.breakup_fraction = math.sqrt(q)
    else:
        pm.spin_parameter = pm.j2 = pm.flattening = pm.breakup_fraction = 0.0

    # irradiation
    pm.insolation = insolation
    pm.star_teff = star_teff
    albedo = surface.get("albedo", 0.3)
    pm.albedo = albedo
    pm.t_eq = equilibrium_temperature(insolation, albedo) if insolation else 0.0

    # atmosphere
    if atm.get("pressure", 0.0) > 0 and atm.get("gases"):
        pm.atmosphere = atmosphere(
            mass, radius, atm["pressure"], atm["gases"], pm.t_eq,
            greenhouse=atm.get("greenhouse"),
            t_surface=atm.get("t_surface") or (t_surf_pre if gas_giant else None),
            lapse=atm.get("lapse"), clouds=atm.get("clouds", 0.0),
            t_exosphere=atm.get("t_exosphere"), star_radius=star_radius)
        pm.t_surface = pm.atmosphere["t_surface"]
    else:
        pm.atmosphere = None
        pm.t_surface = atm.get("t_surface") or pm.t_eq

    pm.temperature = adiabat(prof, lays, pm.t_surface or t_surf_pre, t_potential,
                             boundary_jump)
    pm.central_temperature = pm.temperature[0]

    # surface and environment
    pm.ocean = surface.get("ocean", 0.0)
    water_present = pm.ocean > 0 or (pm.atmosphere and "H2O" in pm.atmosphere["gases"])
    pm.ice_line = ice_line(pm.t_surface, water_present)
    pm.field = surface.get("field", 0.0)
    wind = 2e-9 * (insolation / S_EARTH) if insolation else 2e-9
    pm.magnetopause = magnetopause(pm.field, radius, wind) if pm.field else None
    pm.distance = distance
    if insolation:
        s_eff = insolation / S_EARTH
        pm.s_eff = s_eff
        pm.hz = hz_verdict(s_eff, star_teff)
        pm.hz_limits = habitable_zone(star_teff, star_luminosity)
    else:
        pm.s_eff, pm.hz, pm.hz_limits = None, None, None
    pm.observed_radius = observed_radius
    return pm


def fit_composition(mass, spec, fit, observed_radius, p_surface, t_surface=288.0):
    """Adjust one layer's fraction until the radius matches the observation.

    `fit` names the layer that varies; the layer marked with a fraction of
    None takes whatever is left over.  Radius is monotonic in either, so a
    bisection is enough - and if no split can match, that is itself a result.
    """
    if not observed_radius:
        raise ModelError("fitting a composition needs an observed `radius`")
    names = [s[0] for s in spec]
    if fit not in names:
        raise ModelError("there is no layer called %r to fit" % fit)
    rest = [s[0] for s in spec if s[2] is None and s[0] != fit]
    fixed = sum(s[2] for s in spec if s[2] is not None and s[0] != fit)
    if len(rest) != 1:
        raise ModelError("mark exactly one other layer as `rest` to take up "
                         "the remainder of the mass")
    free = 1.0 - fixed

    def trial(frac):
        out = []
        for n, m, f in spec:
            if n == fit:
                out.append((n, m, frac))
            elif n == rest[0]:
                out.append((n, m, max(free - frac, 0.0)))
            else:
                out.append((n, m, f))
        return out

    def radius_at(frac):
        tr = [(n, m, f) for n, m, f in trial(frac) if f > 1e-9]
        return radius_of(mass, tr, p_surface, t_surface=t_surface)

    r_lo, r_hi = radius_at(1e-6), radius_at(free - 1e-6)
    lo_f, hi_f = 1e-6, free - 1e-6
    target = observed_radius
    if not (min(r_lo, r_hi) <= target <= max(r_lo, r_hi)):
        which = "denser" if target < min(r_lo, r_hi) else "less dense"
        raise ModelError(
            "no split of these layers reproduces a radius of %.0f km: the "
            "planet is %s than any mixture allows (%.0f-%.0f km)"
            % (target / 1e3, which, min(r_lo, r_hi) / 1e3, max(r_lo, r_hi) / 1e3),
            hint="that usually means another ingredient - water or a gas "
                 "envelope for a puffy planet, more iron for a dense one")
    rising = r_hi > r_lo
    for _ in range(40):
        mid = 0.5 * (lo_f + hi_f)
        r = radius_at(mid)
        if (r < target) == rising:
            lo_f = mid
        else:
            hi_f = mid
        if hi_f - lo_f < 1e-5:
            break
    return trial(0.5 * (lo_f + hi_f))


# --- composition curves for mass-radius diagrams ----------------------------
COMPOSITIONS = (
    ("pure iron", [("core", "iron", 1.0)]),
    ("Earth-like (32.5% iron)", [("core", "iron", 0.325), ("mantle", "silicate", 0.675)]),
    ("pure rock", [("mantle", "silicate", 1.0)]),
    ("50% water", [("core", "iron", 0.1625), ("mantle", "silicate", 0.3375),
                   ("ocean", "water", 0.5)]),
    ("pure water", [("ocean", "water", 1.0)]),
)


def mass_radius_curve(spec, masses, p_surface=0.0):
    out = []
    for m in masses:
        try:
            out.append((m, radius_of(m, spec, p_surface, steps=260)))
        except ModelError:
            out.append((m, float("nan")))
    return out


# --- the Solar System, built with the same machinery --------------------------
# Compositions are the usual textbook splits; the models land within about 2%
# of the measured radii and are the regression set for the solver.
_AIR = {"N2": 0.7808, "O2": 0.2095, "Ar": 0.0093, "CO2": 0.00042, "H2O": 0.004}
PLANET_PRESETS = {
    "earth": dict(
        mass=M_EARTH, rotation=86164.1, insolation=1361.0,
        layers=[("core", "alloy", 0.325), ("mantle", "silicate", 0.675)],
        atmosphere={"pressure": 101325.0, "gases": _AIR, "greenhouse": 0.83,
                    "lapse": 0.0065, "clouds": 0.67},
        surface={"albedo": 0.306, "ocean": 0.71, "field": 3.1e-5,
                 "color": "#6f7f45", "color2": "#1f4f8a"},
        radius=6.371e6),
    "venus": dict(
        mass=4.8675e24, rotation=-2.0997e7, insolation=2601.0,
        layers=[("core", "alloy", 0.30), ("mantle", "silicate", 0.70)],
        atmosphere={"pressure": 9.2e6, "gases": {"CO2": 0.965, "N2": 0.035},
                    "t_surface": 737.0, "clouds": 1.0},
        surface={"albedo": 0.76, "color": "#d8b27a", "color2": "#a7824f"},
        radius=6.0518e6),
    "mars": dict(
        mass=6.4171e23, rotation=88642.7, insolation=586.2,
        layers=[("core", "alloy", 0.24, 0.12), ("mantle", "silicate", 0.76)],
        atmosphere={"pressure": 610.0, "gases": {"CO2": 0.951, "N2": 0.028, "Ar": 0.02},
                    "t_surface": 210.0, "clouds": 0.05},
        surface={"albedo": 0.25, "color": "#b5653a", "color2": "#6e3b24"},
        radius=3.3895e6),
    "mercury": dict(
        mass=3.3011e23, rotation=5.0670e6, insolation=9082.7,
        layers=[("core", "alloy", 0.68), ("mantle", "silicate", 0.32)],
        surface={"albedo": 0.088, "color": "#8f877d", "color2": "#5c554d"},
        radius=2.4397e6),
    "moon": dict(
        mass=7.342e22, rotation=2.3606e6, insolation=1361.0,
        layers=[("core", "alloy", 0.015), ("mantle", "silicate", 0.985)],
        surface={"albedo": 0.11, "color": "#9a958d", "color2": "#5f5a53"},
        radius=1.7374e6),
    "titan": dict(
        mass=1.3452e23, rotation=1.3778e6, insolation=14.8,
        layers=[("core", "silicate", 0.55), ("mantle", "water", 0.45)],
        atmosphere={"pressure": 146700.0, "gases": {"N2": 0.984, "CH4": 0.014},
                    "t_surface": 94.0, "clouds": 0.3},
        surface={"albedo": 0.22, "color": "#c79a4a", "color2": "#6b4a22"},
        radius=2.5747e6),
    "jupiter": dict(
        mass=M_JUP, rotation=35730.0, insolation=50.5,
        layers=[("core", "alloy", 0.012), ("rock", "silicate", 0.02),
                ("envelope", "hhe", 0.968)],
        atmosphere={"pressure": 1e5, "t_surface": 165.0, "gases": {"H2": 0.86, "He": 0.136, "CH4": 0.003}},
        surface={"albedo": 0.503, "field": 4.2e-4}, radius=6.9911e7),
    "saturn": dict(
        mass=5.6834e26, rotation=38362.0, insolation=14.9,
        layers=[("core", "alloy", 0.04), ("rock", "silicate", 0.08),
                ("envelope", "hhe", 0.88)],
        atmosphere={"pressure": 1e5, "t_surface": 134.0, "gases": {"H2": 0.96, "He": 0.0325, "CH4": 0.0045}},
        surface={"albedo": 0.342, "field": 2.1e-5}, radius=5.8232e7),
    "uranus": dict(
        mass=8.6810e25, rotation=-62064.0, insolation=3.7,
        layers=[("core", "alloy", 0.07), ("rock", "silicate", 0.15),
                ("ice", "water", 0.64), ("envelope", "hhe", 0.14)],
        atmosphere={"pressure": 1e5, "t_surface": 76.0, "gases": {"H2": 0.83, "He": 0.15, "CH4": 0.023}},
        surface={"albedo": 0.300, "field": 2.3e-5}, radius=2.5362e7),
    "neptune": dict(
        mass=1.02413e26, rotation=57996.0, insolation=1.5,
        layers=[("core", "alloy", 0.07), ("rock", "silicate", 0.15),
                ("ice", "water", 0.67), ("envelope", "hhe", 0.11)],
        atmosphere={"pressure": 1e5, "t_surface": 72.0, "gases": {"H2": 0.80, "He": 0.19, "CH4": 0.015}},
        surface={"albedo": 0.290, "field": 1.4e-5}, radius=2.4622e7),
}


def preset(name):
    return PLANET_PRESETS.get(name.lower().replace(" ", "_"))


def build_preset(name, **overrides):
    p = dict(preset(name))
    kw = dict(rotation=p.get("rotation"), insolation=p.get("insolation"),
              atmosphere_spec=p.get("atmosphere"), surface=p.get("surface"))
    kw.update(overrides)
    return build_planet(name, p["mass"], p["layers"], **kw)
