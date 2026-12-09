"""Markov chain Monte Carlo: the affine-invariant ensemble sampler.

Goodman & Weare (2010, CAMCoS 5, 65), the "stretch move" that emcee
(Foreman-Mackey et al. 2013) made the standard tool for fitting orbits. A set
of walkers explores the posterior together; each moves along the line to
another, chosen at random, by a factor z drawn from g(z) ~ 1/sqrt(z) on
[1/a, a], and is accepted with probability min(1, z^(d-1) p(new)/p(old)).
Because the moves are built from the walkers' own spread, the sampler is
unaffected by how the parameters are scaled or correlated, which is what
makes it work on orbits without tuning. The walkers are updated in two
halves, each against the other, so the members of a half can be evaluated
at the same time.
"""
from __future__ import annotations

import math

from ..errors import PhysicsError


def stretch_sample(log_prob, start, steps, rng, a=2.0, evaluate=None, progress=None):
    """Run the sampler.

    `log_prob(theta)` is the log posterior of a parameter vector; `start` a
    list of walkers (vectors), at least 2 * dim of them, each with a finite
    log posterior; `evaluate(list of vectors)` returns their log posteriors
    (in parallel, say), defaulting to calling `log_prob` on each. Returns
    (chain, lnp, accepted): chain[step][walker] is a vector, lnp the matching
    log posteriors, accepted the fraction of proposals taken.
    """
    nw = len(start)
    if nw < 2:
        raise PhysicsError("the sampler needs at least two walkers")
    dim = len(start[0])
    evaluate = evaluate or (lambda thetas: [log_prob(t) for t in thetas])
    walkers = [list(w) for w in start]
    lnp = list(evaluate(walkers))
    if not all(math.isfinite(x) for x in lnp):
        raise PhysicsError("a walker starts where the posterior is zero")
    chain, chain_lnp = [], []
    taken = proposed = 0
    half = nw // 2
    groups = (list(range(half)), list(range(half, nw)))
    for step in range(steps):
        for g in (0, 1):
            movers, others = groups[g], groups[1 - g]
            proposals, zs = [], []
            for k in movers:
                j = others[rng.randrange(len(others))]
                z = ((a - 1.0) * rng.random() + 1.0) ** 2 / a
                proposals.append([walkers[j][d] + z * (walkers[k][d] - walkers[j][d])
                                  for d in range(dim)])
                zs.append(z)
            new = evaluate(proposals)
            for k, theta, z, lp in zip(movers, proposals, zs, new):
                proposed += 1
                if not math.isfinite(lp):
                    continue
                q = (dim - 1) * math.log(z) + lp - lnp[k]
                if q >= 0.0 or rng.random() < math.exp(q):
                    walkers[k] = theta
                    lnp[k] = lp
                    taken += 1
        chain.append([list(w) for w in walkers])
        chain_lnp.append(list(lnp))
        if progress is not None:
            progress(step + 1)
    return chain, chain_lnp, taken / proposed if proposed else 0.0


def autocorrelation_time(chain, d, c=5.0):
    """The integrated autocorrelation time of parameter d, averaged over the
    walkers (Goodman & Weare's estimator, with Sokal's adaptive window as
    emcee uses it). Returns inf if the chain is too short to say."""
    steps = len(chain)
    nw = len(chain[0]) if steps else 0
    if steps < 8 or nw == 0:
        return float("inf")
    series = []
    for w in range(nw):
        x = [chain[s][w][d] for s in range(steps)]
        m = sum(x) / steps
        x = [v - m for v in x]
        var = sum(v * v for v in x) / steps
        if var > 0.0:
            series.append((x, var))
    if not series:
        return float("inf")
    tau = 1.0
    for lag in range(1, steps):
        rho = sum(sum(x[i] * x[i + lag] for i in range(steps - lag)) / (steps * var)
                  for x, var in series) / len(series)
        tau += 2.0 * rho
        if lag >= c * tau:
            return tau
    return float("inf")


def quantiles(values, qs=(0.16, 0.5, 0.84)):
    xs = sorted(values)
    n = len(xs)
    out = []
    for q in qs:
        pos = q * (n - 1)
        lo = int(math.floor(pos))
        hi = min(lo + 1, n - 1)
        out.append(xs[lo] + (xs[hi] - xs[lo]) * (pos - lo))
    return out
