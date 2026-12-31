"""Normal form of a collapse threshold smeared by fluctuations of initial data.

Setting (stage V0).  Near the threshold the outcome of the classical evolution
is decided by the sign of one smooth functional G of the initial data phi:
G > 0  -> a trapped surface forms, G < 0 -> dispersal.  For a type-II critical
solution with a single growing mode, G is the amplitude C_0 of that mode
extrapolated back to the initial surface, C(tau) = C_0 exp(kappa tau), and the
scale at which the solution leaves the critical one is

    L_* = L_0 |C_0|**gamma,     gamma = 1/kappa,     M_BH = M_0 C_0**gamma (C_0 > 0).

Fluctuations of the initial data, x ~ N(0, Sigma), enter through

    G = gbar + v.x + (1/2) x.b.x + ...,   gbar = a (p - p_*).

Everything below is elementary probability; none of it is a simulation of GR.
"""
from __future__ import annotations

import numpy as np
from scipy import integrate, special, stats

#: standard normal quantile at 0.9
Z90 = float(stats.norm.ppf(0.9))
#: P = 0.1 ... 0.9 width of a Gaussian-smeared step in units of sigma_C/|a|
WIDTH_10_90 = 2.0 * Z90


# ----------------------------------------------------------------------------
# leading order: one Gaussian quadrature
# ----------------------------------------------------------------------------
def p_proxy(gbar, sigma):
    """P(G > 0) for G ~ N(gbar, sigma^2):  Phi(gbar/sigma) = erfc(-gbar/(sqrt2 sigma))/2."""
    gbar = np.asarray(gbar, dtype=float)
    return 0.5 * special.erfc(-gbar / (np.sqrt(2.0) * sigma))


def width_10_90(sigma_c, a=1.0):
    """Width in p between P = 0.1 and P = 0.9 for gbar = a (p - p_*)."""
    return WIDTH_10_90 * sigma_c / abs(a)


def width_quantiles(sigma_c, a=1.0, lo=0.1, hi=0.9):
    """Width in p between two probability levels."""
    return (stats.norm.ppf(hi) - stats.norm.ppf(lo)) * sigma_c / abs(a)


# ----------------------------------------------------------------------------
# type-II mass law with a Gaussian C_0
# ----------------------------------------------------------------------------
def mean_mass(gbar, sigma, gamma):
    """E[ C_0**gamma ; C_0 > 0 ] for C_0 ~ N(gbar, sigma^2)  (mass in units of M_0).

    Closed form through the parabolic-cylinder function is avoided on purpose:
    direct quadrature is transparent and accurate to ~1e-10.
    """
    gbar = float(gbar)

    def f(c):
        return c ** gamma * np.exp(-0.5 * ((c - gbar) / sigma) ** 2)

    # integrate only where the Gaussian lives: a narrow peak far from 0 is otherwise missed
    lo = max(0.0, gbar - 12.0 * sigma)
    hi = max(gbar, 0.0) + 12.0 * sigma
    pts = [gbar] if lo < gbar < hi else None
    val, _ = integrate.quad(f, lo, hi, points=pts, limit=400, epsabs=0, epsrel=1e-11)
    return val / (sigma * np.sqrt(2.0 * np.pi))


def mean_mass_at_threshold(sigma, gamma):
    """E[C_0**gamma; C_0>0] at gbar = 0:  sigma**gamma 2**(gamma/2) Gamma((gamma+1)/2) / (2 sqrt(pi))."""
    return sigma ** gamma * 2.0 ** (gamma / 2.0) * special.gamma((gamma + 1.0) / 2.0) / (2.0 * np.sqrt(np.pi))


def mass_pdf(m, gbar, sigma, gamma):
    """Probability density of m = M/M_0 = C_0**gamma (only the C_0 > 0 branch).

    Integrates to P(G > 0), not to one.  Low-mass tail: dP/dln m ~ m**(1/gamma).
    """
    m = np.asarray(m, dtype=float)
    c = m ** (1.0 / gamma)
    return (c / (gamma * m)) * stats.norm.pdf(c, loc=gbar, scale=sigma)


def prob_scale_below(ell_over_l0, sigma, gamma, gbar=0.0):
    """P(L_* < ell) = P(|C_0| < (ell/L_0)**(1/gamma))."""
    c = ell_over_l0 ** (1.0 / gamma)
    return float(stats.norm.cdf(c, gbar, sigma) - stats.norm.cdf(-c, gbar, sigma))


# ----------------------------------------------------------------------------
# second order: curved threshold surface
# ----------------------------------------------------------------------------
def quadratic_stats(v, b, cov):
    """Moments of G - gbar = v.x + x.b.x/2 for x ~ N(0, cov).

    Returns a dict with
      sigma2        v.cov.v, variance of the linear part
      var           full variance
      mean_shift    Tr(b cov)/2, shift of <G>
      median_shift  Tr(b cov_perp)/2, shift of the median of G to first order;
                    cov_perp is the covariance conditioned on v.x (Schur complement)
      kappa3        third cumulant
      skew_coeff    v.cov.b.cov.v / (2 sigma^4): coefficient of gbar^2 in the argument of Phi
    The point where P(G>0) = 1/2 is gbar = -median_shift, the point where
    <G> = 0 is gbar = -mean_shift; they differ unless v.cov.b.cov.v = 0
    (mean_shift - median_shift = v.cov.b.cov.v / (2 sigma^2)).
    """
    v = np.asarray(v, float)
    b = np.asarray(b, float)
    cov = np.asarray(cov, float)
    sv = cov @ v
    sigma2 = float(v @ sv)
    bc = b @ cov
    cov_perp = cov - np.outer(sv, sv) / sigma2
    return {
        "sigma2": sigma2,
        "var": sigma2 + 0.5 * float(np.trace(bc @ bc)),
        "mean_shift": 0.5 * float(np.trace(bc)),
        "median_shift": 0.5 * float(np.trace(b @ cov_perp)),
        "kappa3": 3.0 * float(v @ cov @ b @ cov @ v) + float(np.trace(bc @ bc @ bc)),
        "skew_coeff": 0.5 * float(v @ cov @ b @ cov @ v) / sigma2 ** 2,
    }


def p_second_order(gbar, v, b, cov, skew=True):
    """P(G>0) to first order in the curvature b:

        Phi( [gbar + Tr(b cov_perp)/2 + (v.cov.b.cov.v) gbar^2 / (2 sigma^4)] / sigma ).

    The last term (skew=True) does not move the median nor, at this order, the 10-90 % width,
    but it is of the same order as the shift at gbar ~ sigma and skews the curve.  (Pointed
    out by the independent review; the first version of this function omitted it.)
    """
    s = quadratic_stats(v, b, cov)
    g = np.asarray(gbar, dtype=float)
    arg = g + s["median_shift"] + (s["skew_coeff"] * g * g if skew else 0.0)
    return p_proxy(arg, np.sqrt(s["sigma2"]))


def p_monte_carlo(gbar, v, b, cov, n=400_000, seed=0):
    """Monte-Carlo P(G>0) with its binomial standard error."""
    rng = np.random.default_rng(seed)
    x = rng.multivariate_normal(np.zeros(len(v)), cov, size=n)
    g = gbar + x @ np.asarray(v, float) + 0.5 * np.einsum("ni,ij,nj->n", x, np.asarray(b, float), x)
    p = float(np.mean(g > 0))
    return p, float(np.sqrt(max(p * (1 - p), 1e-300) / n))


# ----------------------------------------------------------------------------
# admissible quantum covariances
# ----------------------------------------------------------------------------
def is_quantum_state(cov, jmat, hbar=1.0, tol=1e-10):
    """Robertson-Schroedinger condition  cov + i hbar J / 2 >= 0  (J = Poisson matrix)."""
    m = np.asarray(cov, float) + 0.5j * hbar * np.asarray(jmat, float)
    w = np.linalg.eigvalsh(0.5 * (m + m.conj().T))
    return bool(w.min() >= -tol * max(1.0, abs(w).max())), float(w.min())


def squeezed_pair_cov(sig0, r):
    """Covariance of a pure one-mode state squeezed by e^{-r} in g and e^{+r} in its conjugate u.

    Variables (g, u) with {g, u} = 1 and vacuum widths sig0 in both (hbar = 2 sig0^2).
    """
    return np.diag([sig0 ** 2 * np.exp(-2 * r), sig0 ** 2 * np.exp(2 * r)])


def squeezing_floor(sig0, b_uu):
    """Optimum of the simplest squeezing family: G = g + b_uu u^2/2, Gaussian state squeezed in g.

    Var G = sig0^2 e^{-2r} + b_uu^2 sig0^4 e^{4r}/2  is minimal at e^{6r} = 1/(b_uu sig0)^2:

        sigma_opt = sqrt(3/2) |b_uu|**(1/3) sig0**(4/3).

    This is NOT a bound.  The conjugate U is defined only up to U -> U + w with {G, w} = 0, so
    b_uu can generically be tuned to zero (cross terms then limit a Gaussian state at sig0**(3/2)),
    and the non-Gaussian state exp(i b U^3 / 6 hbar)|squeezed> makes G exactly Gaussian with an
    arbitrarily small width (independent review, item 2.5).  What the formula shows is only that
    naive Gaussian squeezing of the linear quadrature stops paying off once the curvature of
    the threshold folds the anti-squeezed fluctuation back in.
    """
    r_opt = -np.log(abs(b_uu) * sig0) / 3.0
    return float(np.sqrt(1.5) * abs(b_uu) ** (1.0 / 3.0) * sig0 ** (4.0 / 3.0)), float(r_opt)


# ----------------------------------------------------------------------------
# regime boundaries in the (|p - p_*|, eps = l_P/L_0) plane
# ----------------------------------------------------------------------------
def regime_boundaries(eps, gamma, n_width=1.0, c_shift=1.0, a=1.0):
    """Offsets |p - p_*| (in units where a = dG/dp) that separate the regimes.

    width   fluctuation of the growing mode equals the offset:        n_width eps / a
    shift   one-loop mean back-reaction equals the offset:            c_shift eps^2 / a
    planck  the solution leaves the critical one at L_* = l_P:        eps**(1/gamma) / a
    """
    eps = np.asarray(eps, float)
    return {
        "width": n_width * eps / abs(a),
        "shift": c_shift * eps ** 2 / abs(a),
        "planck": eps ** (1.0 / gamma) / abs(a),
    }


def quantum_scale(eps, gamma, n_width=1.0):
    """L_q/L_0 = (n_width eps)**gamma: typical exit scale when p sits on the classical threshold."""
    return (n_width * np.asarray(eps, float)) ** gamma


def loop_parameter_at_quantum_scale(eps, gamma, n_width=1.0):
    """(l_P/L_q)^2 = eps^2 (n_width eps)^(-2 gamma): curvature in Planck units at L_q."""
    eps = np.asarray(eps, float)
    return eps ** 2 * (n_width * eps) ** (-2.0 * gamma)
