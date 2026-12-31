"""Synthetic three-dimensional flow with one growing mode and a curved separatrix.

NOT general relativity.  The flow stands in for the dynamics near a critical
solution written in self-similar time tau:

    dx/dtau =  kappa x + a2 y^2 + a3 y z
    dy/dtau = -mu1 y
    dz/dtau = -mu2 z + d1 y^2

x is the growing mode, y and z decay.  "Collapse" = x reaches +1, "dispersal"
= x reaches -1.  The stable manifold (threshold surface) is

    x = alpha y^2 + beta y z + O(3),   alpha = -a2/(kappa + 2 mu1),
                                       beta  = -a3/(kappa + mu1 + mu2),

so G(x, y, z) = x - alpha y^2 - beta y z is the threshold coordinate to second
order.  The module is used to test the numerical pipeline planned for the real
problem: bisection for p_*, finite-difference sensitivity v_I = dG/dphi^I,
curvature b_IJ, exit-time scaling, and the ensemble probability.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class Flow:
    kappa: float = 1.0 / 0.374
    mu1: float = 0.7
    mu2: float = 1.3
    a2: float = 1.5
    a3: float = -0.8
    d1: float = 0.6

    @property
    def alpha(self):
        return -self.a2 / (self.kappa + 2 * self.mu1)

    @property
    def beta(self):
        return -self.a3 / (self.kappa + self.mu1 + self.mu2)

    def rhs(self, _tau, s):
        x, y, z = s
        return [self.kappa * x + self.a2 * y * y + self.a3 * y * z,
                -self.mu1 * y,
                -self.mu2 * z + self.d1 * y * y]

    def g_second_order(self, s):
        """Threshold coordinate to second order (exact up to cubic terms)."""
        x, y, z = np.asarray(s, float).T
        return x - self.alpha * y * y - self.beta * y * z

    def outcome(self, s0, tau_max=400.0):
        """Return (+1 | -1, tau_exit): which side the trajectory leaves on and when."""

        def hit_plus(_t, s):
            return s[0] - 1.0

        def hit_minus(_t, s):
            return s[0] + 1.0

        hit_plus.terminal = hit_minus.terminal = True
        sol = solve_ivp(self.rhs, (0.0, tau_max), list(s0), events=(hit_plus, hit_minus),
                        rtol=1e-11, atol=1e-14, method="DOP853")
        if sol.t_events[0].size:
            return +1, float(sol.t_events[0][0])
        if sol.t_events[1].size:
            return -1, float(sol.t_events[1][0])
        raise RuntimeError("trajectory did not leave the neighbourhood (exactly critical?)")


def critical_parameter(flow, base, direction, lo, hi, tol=1e-13):
    """Bisection for p_* along phi(p) = base + p * direction; outcome(lo) = -1, outcome(hi) = +1."""
    base = np.asarray(base, float)
    direction = np.asarray(direction, float)
    s_lo, _ = flow.outcome(base + lo * direction)
    s_hi, _ = flow.outcome(base + hi * direction)
    if s_lo != -1 or s_hi != +1:
        raise ValueError("bracket does not straddle the threshold")
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if flow.outcome(base + mid * direction)[0] > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def sensitivity_by_bisection(flow, base, direction, bracket, eps=1e-4):
    """v_I/a = -d p_*/d eps_I and b_IJ/a = -d^2 p_*/(d eps_I d eps_J) by finite differences.

    The threshold of the family base + p direction + eps e_I moves by
    -(v_I/a) eps - (b_II/(2a)) eps^2, with a = dG/dp.
    """
    n = len(base)
    lo, hi = bracket
    p0 = critical_parameter(flow, base, direction, lo, hi)
    grad = np.zeros(n)
    hess = np.zeros((n, n))
    shifts = {}
    for i in range(n):
        for s in (+1, -1):
            e = np.zeros(n)
            e[i] = s * eps
            shifts[(i, s)] = critical_parameter(flow, np.asarray(base, float) + e, direction, lo, hi)
        grad[i] = -(shifts[(i, +1)] - shifts[(i, -1)]) / (2 * eps)
        hess[i, i] = -(shifts[(i, +1)] - 2 * p0 + shifts[(i, -1)]) / eps ** 2
    for i in range(n):
        for j in range(i + 1, n):
            e = np.zeros(n)
            e[i] = e[j] = eps
            ppp = critical_parameter(flow, np.asarray(base, float) + e, direction, lo, hi)
            hess[i, j] = hess[j, i] = -(ppp - shifts[(i, +1)] - shifts[(j, +1)] + p0) / eps ** 2
    return p0, grad, hess


def ensemble_probability(flow, base, direction, p, cov, n=4000, seed=0):
    """Fraction of noisy initial data that end in collapse, by direct integration."""
    rng = np.random.default_rng(seed)
    x = rng.multivariate_normal(np.zeros(len(base)), cov, size=n)
    s0 = np.asarray(base, float) + p * np.asarray(direction, float)
    hits = sum(flow.outcome(s0 + dx)[0] > 0 for dx in x)
    pr = hits / n
    return pr, float(np.sqrt(max(pr * (1 - pr), 1e-12) / n))
