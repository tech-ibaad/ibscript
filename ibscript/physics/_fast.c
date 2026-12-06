/* IBScript's optional compiled core.
 *
 * Pure Newtonian gravity only: these loops are used for a stretch of steps
 * between two snapshots when nothing else (J2, relativity, tides, radiation,
 * an external potential, collisions, a stop condition) needs to look at the
 * system after every step. Everything here mirrors a Python routine in
 * integrators.py or kepler.py step for step, so the two paths agree to
 * rounding error; the Python versions remain the reference.
 *
 * Arrays are flat: pos[3*i + k]. Every function returns 0 on success and
 * nonzero if the state became infinite or undefined.
 */
#include <math.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif

static int finite3(const double *x, int n)
{
    for (int i = 0; i < 3 * n; i++)
        if (!isfinite(x[i]))
            return 0;
    return 1;
}

/* Direct-sum accelerations with Plummer softening; frozen bodies feel nothing. */
API void ibs_accel(int n, const double *m, const double *pos, double soft2, double G,
                   const int *frozen, double *acc)
{
    for (int i = 0; i < 3 * n; i++)
        acc[i] = 0.0;
    for (int i = 0; i < n; i++) {
        const double xi = pos[3 * i], yi = pos[3 * i + 1], zi = pos[3 * i + 2];
        for (int j = i + 1; j < n; j++) {
            const double dx = pos[3 * j] - xi, dy = pos[3 * j + 1] - yi,
                         dz = pos[3 * j + 2] - zi;
            const double r2 = dx * dx + dy * dy + dz * dz + soft2;
            const double inv = 1.0 / (r2 * sqrt(r2));
            const double fi = G * m[j] * inv, fj = G * m[i] * inv;
            acc[3 * i] += fi * dx;
            acc[3 * i + 1] += fi * dy;
            acc[3 * i + 2] += fi * dz;
            acc[3 * j] -= fj * dx;
            acc[3 * j + 1] -= fj * dy;
            acc[3 * j + 2] -= fj * dz;
        }
    }
    if (frozen)
        for (int i = 0; i < n; i++)
            if (frozen[i])
                acc[3 * i] = acc[3 * i + 1] = acc[3 * i + 2] = 0.0;
}

static void kick(int n, double *vel, const double *a, double h)
{
    for (int i = 0; i < 3 * n; i++)
        vel[i] += a[i] * h;
}

static void drift(int n, double *pos, const double *vel, double h)
{
    for (int i = 0; i < 3 * n; i++)
        pos[i] += vel[i] * h;
}

/* scheme: 0 euler, 1 leapfrog, 2 yoshida, 3 pefrl. `acc` holds the
 * acceleration at the current positions on entry (leapfrog reuses it) and
 * on exit. */
API int ibs_symplectic(int n, const double *m, double *pos, double *vel, double *acc,
                       double soft2, double G, const int *frozen, int scheme, double dt,
                       long nsteps)
{
    const double w1 = 1.0 / (2.0 - cbrt(2.0)), w0 = -cbrt(2.0) * w1;
    const double yc[4] = {w1 / 2, (w0 + w1) / 2, (w0 + w1) / 2, w1 / 2};
    const double yd[4] = {w1, w0, w1, 0.0};
    const double xi = 0.1786178958448091, lam = -0.2123418310626054,
                 chi = -0.06626458266981849;
    for (long s = 0; s < nsteps; s++) {
        switch (scheme) {
        case 0:
            ibs_accel(n, m, pos, soft2, G, frozen, acc);
            kick(n, vel, acc, dt);
            drift(n, pos, vel, dt);
            break;
        case 1:
            kick(n, vel, acc, 0.5 * dt);
            drift(n, pos, vel, dt);
            ibs_accel(n, m, pos, soft2, G, frozen, acc);
            kick(n, vel, acc, 0.5 * dt);
            break;
        case 2:
            for (int k = 0; k < 4; k++) {
                drift(n, pos, vel, yc[k] * dt);
                if (yd[k] != 0.0) {
                    ibs_accel(n, m, pos, soft2, G, frozen, acc);
                    kick(n, vel, acc, yd[k] * dt);
                }
            }
            break;
        default:
            drift(n, pos, vel, xi * dt);
            ibs_accel(n, m, pos, soft2, G, frozen, acc);
            kick(n, vel, acc, (1 - 2 * lam) * dt / 2);
            drift(n, pos, vel, chi * dt);
            ibs_accel(n, m, pos, soft2, G, frozen, acc);
            kick(n, vel, acc, lam * dt);
            drift(n, pos, vel, (1 - 2 * (chi + xi)) * dt);
            ibs_accel(n, m, pos, soft2, G, frozen, acc);
            kick(n, vel, acc, lam * dt);
            drift(n, pos, vel, chi * dt);
            ibs_accel(n, m, pos, soft2, G, frozen, acc);
            kick(n, vel, acc, (1 - 2 * lam) * dt / 2);
            drift(n, pos, vel, xi * dt);
            break;
        }
        if ((s & 255) == 255 && !finite3(pos, n))
            return 1;
    }
    return finite3(pos, n) && finite3(vel, n) ? 0 : 1;
}

/* --- Kepler propagation in universal variables (kepler._kepler_step) ----- */
static void stumpff(double psi, double *c2, double *c3)
{
    if (psi > 1e-10) {
        const double sq = sqrt(psi);
        *c2 = (1.0 - cos(sq)) / psi;
        *c3 = (sq - sin(sq)) / (psi * sq);
    } else if (psi < -1e-10) {
        const double sq = sqrt(-psi);
        *c2 = (cosh(sq) - 1.0) / (-psi);
        *c3 = (sinh(sq) - sq) / ((-psi) * sq);
    } else {
        *c2 = 0.5 - psi / 24.0 + psi * psi / 720.0;
        *c3 = 1.0 / 6.0 - psi / 120.0 + psi * psi / 5040.0;
    }
}

static double residual(double x, double alpha, double sigma0, double r0m, double sqmu,
                       double dt, double *dfdx)
{
    double c2, c3;
    const double psi = alpha * x * x;
    stumpff(psi, &c2, &c3);
    *dfdx = x * x * c2 + sigma0 * x * (1.0 - psi * c3) + r0m * (1.0 - psi * c2);
    return sigma0 * x * x * c2 + (1.0 - alpha * r0m) * x * x * x * c3 + r0m * x - sqmu * dt;
}

/* Propagate r, v (in place) through dt about mu. `chi` is the guess on entry
 * (NAN for none) and the solution on exit. Returns 0, or 1 on breakdown. */
static int kepler_step(double mu, double *r, double *v, double dt, double *chi_io)
{
    const double tol = 1e-13;
    if (dt == 0.0)
        return 0;
    const double r0m = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
    if (r0m == 0.0)
        return 1;
    const double v0sq = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    const double sqmu = sqrt(mu);
    const double alpha = 2.0 / r0m - v0sq / mu;
    const double sigma0 = (r[0] * v[0] + r[1] * v[1] + r[2] * v[2]) / sqmu;
    double chi;
    if (alpha > 1e-12) {
        const double span = sqmu * dt * pow(alpha, 1.5);
        if (span > 2 * M_PI || span < -2 * M_PI) {
            const double period = 2 * M_PI / (sqmu * pow(alpha, 1.5));
            dt -= floor(dt / period) * period;
        }
        chi = isnan(*chi_io) ? sqmu * dt * alpha : *chi_io;
    } else if (alpha < -1e-12) {
        const double a = 1.0 / alpha, sign = dt >= 0 ? 1.0 : -1.0;
        double arg = (-2.0 * mu * alpha * dt /
                      (sigma0 * sqmu + sign * sqrt(-mu * a) * (1.0 - r0m * alpha)));
        if (arg < 1e-300)
            arg = 1e-300;
        chi = sign * sqrt(-a) * log(arg);
    } else {
        chi = sqmu * dt / r0m;
    }
    int converged = 0;
    const double target = sqmu * dt, one_minus = 1.0 - alpha * r0m;
    for (int it = 0; it < 60; it++) {
        const double psi = alpha * chi * chi;
        double c2, c3;
        stumpff(psi, &c2, &c3);
        const double chi2 = chi * chi;
        const double f = sigma0 * chi2 * c2 + one_minus * chi2 * chi * c3 + r0m * chi - target;
        const double dfdx = chi2 * c2 + sigma0 * chi * (1.0 - psi * c3) + r0m * (1.0 - psi * c2);
        if (dfdx <= 0.0)
            break;
        const double dchi = -f / dfdx;
        chi += dchi;
        if (fabs(dchi) < tol * (1.0 + fabs(chi))) {
            converged = 1;
            break;
        }
    }
    if (!converged) {
        double lo = dt >= 0 ? 0.0 : -1.0, hi = dt >= 0 ? 1.0 : 0.0, d;
        double step = fabs(sqmu * dt / (r0m > 1e-30 ? r0m : 1e-30));
        if (step < 1.0)
            step = 1.0;
        for (int it = 0; it < 200; it++) {
            if (dt >= 0) {
                hi = step;
                if (residual(hi, alpha, sigma0, r0m, sqmu, dt, &d) > 0.0)
                    break;
            } else {
                lo = -step;
                if (residual(lo, alpha, sigma0, r0m, sqmu, dt, &d) < 0.0)
                    break;
            }
            step *= 2.0;
        }
        double mid = 0.0;
        for (int it = 0; it < 200; it++) {
            mid = 0.5 * (lo + hi);
            if (residual(mid, alpha, sigma0, r0m, sqmu, dt, &d) > 0.0)
                hi = mid;
            else
                lo = mid;
            if (hi - lo < tol * (1.0 + fabs(mid)))
                break;
        }
        chi = 0.5 * (lo + hi);
        for (int it = 0; it < 12; it++) {
            const double f = residual(chi, alpha, sigma0, r0m, sqmu, dt, &d);
            if (d <= 0.0)
                break;
            chi -= f / d;
        }
    }
    if (!(chi == chi) || fabs(chi) > 1e150)
        return 1;
    double c2, c3;
    stumpff(alpha * chi * chi, &c2, &c3);
    const double ff = 1.0 - chi * chi * c2 / r0m;
    const double gg = dt - chi * chi * chi * c3 / sqmu;
    double r1[3];
    for (int k = 0; k < 3; k++)
        r1[k] = ff * r[k] + gg * v[k];
    const double r1m = sqrt(r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]);
    if (!isfinite(r1m) || r1m == 0.0 || r1m > 1e150)
        return 1;
    const double fd = sqmu / (r1m * r0m) * (alpha * chi * chi * chi * c3 - chi);
    const double gd = 1.0 - chi * chi * c2 / r1m;
    for (int k = 0; k < 3; k++) {
        const double vk = fd * r[k] + gd * v[k];
        r[k] = r1[k];
        v[k] = vk;
    }
    *chi_io = chi;
    return 0;
}

/* WHFast in democratic heliocentric coordinates (integrators.WHFast).
 * Q, V: heliocentric positions and barycentric velocities, centre row zero.
 * chi: per-body Kepler guesses (NAN for none). closest: running minimum of
 * the separation in mutual Hill radii, checked every 16th step as in Python;
 * checks: the running step counter that schedules those checks. */
static void wh_kick(int n, const double *m, int c, const double *Q, double *V,
                    double soft2, double G, double h)
{
    for (int i = 0; i < n; i++) {
        if (i == c)
            continue;
        for (int j = i + 1; j < n; j++) {
            if (j == c)
                continue;
            const double dx = Q[3 * j] - Q[3 * i], dy = Q[3 * j + 1] - Q[3 * i + 1],
                         dz = Q[3 * j + 2] - Q[3 * i + 2];
            const double r2 = dx * dx + dy * dy + dz * dz + soft2;
            const double inv = 1.0 / (r2 * sqrt(r2));
            const double fi = G * m[j] * inv * h, fj = G * m[i] * inv * h;
            V[3 * i] += fi * dx;
            V[3 * i + 1] += fi * dy;
            V[3 * i + 2] += fi * dz;
            V[3 * j] -= fj * dx;
            V[3 * j + 1] -= fj * dy;
            V[3 * j + 2] -= fj * dz;
        }
    }
}

static void wh_jump(int n, const double *m, int c, double *Q, const double *V, double h)
{
    double s[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < n; i++)
        if (i != c)
            for (int k = 0; k < 3; k++)
                s[k] += m[i] * V[3 * i + k];
    for (int k = 0; k < 3; k++)
        s[k] *= h / m[c];
    for (int i = 0; i < n; i++)
        if (i != c)
            for (int k = 0; k < 3; k++)
                Q[3 * i + k] += s[k];
}

API int ibs_whfast(int n, const double *m, int c, double soft2, double G, double *Q,
                   double *V, double *chi, double dt, long nsteps, double *closest,
                   long *checks)
{
    const double mu = G * m[c];
    for (long s = 0; s < nsteps; s++) {
        wh_kick(n, m, c, Q, V, soft2, G, 0.5 * dt);
        wh_jump(n, m, c, Q, V, 0.5 * dt);
        for (int i = 0; i < n; i++) {
            if (i == c)
                continue;
            if (isnan(chi[i])) {
                /* as in Python: solve once without a guess, then seed the
                 * cache from a solve that starts at zero */
                double r[3] = {Q[3 * i], Q[3 * i + 1], Q[3 * i + 2]};
                double v[3] = {V[3 * i], V[3 * i + 1], V[3 * i + 2]};
                double seed = 0.0;
                if (kepler_step(mu, r, v, dt, &seed))
                    return 1;
                double none = NAN;
                if (kepler_step(mu, &Q[3 * i], &V[3 * i], dt, &none))
                    return 1;
                chi[i] = seed;
            } else if (kepler_step(mu, &Q[3 * i], &V[3 * i], dt, &chi[i])) {
                return 1;
            }
        }
        wh_jump(n, m, c, Q, V, 0.5 * dt);
        wh_kick(n, m, c, Q, V, soft2, G, 0.5 * dt);
        *checks += 1;
        if (n > 2 && *checks % 16 == 0) {
            for (int i = 0; i < n; i++) {
                if (i == c)
                    continue;
                const double ri = sqrt(Q[3 * i] * Q[3 * i] + Q[3 * i + 1] * Q[3 * i + 1] +
                                       Q[3 * i + 2] * Q[3 * i + 2]);
                for (int j = i + 1; j < n; j++) {
                    if (j == c)
                        continue;
                    const double rj = sqrt(Q[3 * j] * Q[3 * j] + Q[3 * j + 1] * Q[3 * j + 1] +
                                           Q[3 * j + 2] * Q[3 * j + 2]);
                    const double hill = cbrt((m[i] + m[j]) / (3.0 * m[c])) * 0.5 * (ri + rj);
                    if (hill <= 0)
                        continue;
                    const double dx = Q[3 * i] - Q[3 * j], dy = Q[3 * i + 1] - Q[3 * j + 1],
                                 dz = Q[3 * i + 2] - Q[3 * j + 2];
                    const double d = sqrt(dx * dx + dy * dy + dz * dz) / hill;
                    if (d < *closest)
                        *closest = d;
                }
            }
        }
    }
    return finite3(Q, n) && finite3(V, n) ? 0 : 1;
}
