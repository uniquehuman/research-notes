import numpy as np
import pytest
from scipy import stats

from ncc import normal_form as nf


def test_width_factor():
    assert nf.Z90 == pytest.approx(1.2815515655446004, rel=1e-12)
    assert nf.WIDTH_10_90 == pytest.approx(2.5631031310892007, rel=1e-12)
    # definition check: P = 0.1 and 0.9 at the ends of the interval
    sig, a = 3e-4, 0.7
    w = nf.width_10_90(sig, a)
    assert nf.p_proxy(a * (+w / 2), sig) == pytest.approx(0.9, abs=1e-12)
    assert nf.p_proxy(a * (-w / 2), sig) == pytest.approx(0.1, abs=1e-12)


def test_p_proxy_is_normal_cdf():
    x = np.linspace(-4, 4, 41)
    assert np.allclose(nf.p_proxy(x, 1.0), stats.norm.cdf(x), atol=1e-14)


def test_mean_mass_closed_form():
    for gamma in (0.25, 0.374, 0.5, 0.9):
        for sig in (1e-6, 1e-2):
            assert nf.mean_mass(0.0, sig, gamma) == pytest.approx(nf.mean_mass_at_threshold(sig, gamma), rel=1e-8)


def test_mean_mass_non_analytic_scaling():
    # <M> at threshold scales as sigma**gamma, i.e. hbar**(gamma/2)
    g = 0.374
    r = nf.mean_mass_at_threshold(1e-8, g) / nf.mean_mass_at_threshold(1e-4, g)
    assert r == pytest.approx(1e-4 ** g, rel=1e-12)


def test_mean_mass_classical_limit():
    g = 0.374
    assert nf.mean_mass(1.0, 1e-4, g) == pytest.approx(1.0, rel=1e-6)   # sigma -> 0 at fixed offset
    assert nf.mean_mass(-1.0, 1e-4, g) == pytest.approx(0.0, abs=1e-12)


def test_mass_pdf_normalisation():
    g, gbar, sig = 0.374, 0.3e-3, 1e-3
    m = np.linspace(1e-12, (gbar + 10 * sig) ** g, 400001)
    assert np.trapezoid(nf.mass_pdf(m, gbar, sig, g), m) == pytest.approx(float(nf.p_proxy(gbar, sig)), rel=2e-3)


def test_median_shift_formula_against_monte_carlo():
    rng = np.random.default_rng(1)
    n = 5
    a = rng.normal(size=(n, n))
    cov = 0.02 ** 2 * (a @ a.T / n + 0.2 * np.eye(n))
    v = rng.normal(size=n)
    b = rng.normal(size=(n, n))
    b = 2.0 * (b + b.T)
    st = nf.quadratic_stats(v, b, cov)
    x = rng.multivariate_normal(np.zeros(n), cov, size=2_000_000)
    g = x @ v + 0.5 * np.einsum("ni,ij,nj->n", x, b, x)
    err = 1.2533 * g.std() / np.sqrt(len(g))
    assert g.mean() == pytest.approx(st["mean_shift"], abs=5 * g.std() / np.sqrt(len(g)))
    # the median follows Tr(b Sigma_perp)/2, not Tr(b Sigma)/2 (they differ by many sigma here)
    assert abs(np.median(g) - st["median_shift"]) < 6 * err + 0.05 * abs(st["median_shift"])
    assert abs(st["mean_shift"] - st["median_shift"]) > 20 * err


def test_first_order_formula_with_skew_term():
    # P(G>0) for G = gbar + g + beta g^2/2 + q, with the gbar^2 term, against Monte Carlo off the median
    rng = np.random.default_rng(3)
    n = 4
    a = rng.normal(size=(n, n))
    cov = 0.02 ** 2 * (a @ a.T / n + 0.3 * np.eye(n))
    v = rng.normal(size=n)
    b = rng.normal(size=(n, n))
    b = 1.5 * (b + b.T)
    st = nf.quadratic_stats(v, b, cov)
    sg = np.sqrt(st["sigma2"])
    x = rng.multivariate_normal(np.zeros(n), cov, size=1_500_000)
    fluct = x @ v + 0.5 * np.einsum("ni,ij,nj->n", x, b, x)
    for off in (-1.5, 1.5):
        p_mc = np.mean(off * sg + fluct > 0)
        with_skew = float(nf.p_second_order(off * sg, v, b, cov))
        without = float(nf.p_second_order(off * sg, v, b, cov, skew=False))
        assert abs(with_skew - p_mc) < abs(without - p_mc) or abs(without - p_mc) < 5e-4
    # identity between the two shifts
    assert st["mean_shift"] - st["median_shift"] == pytest.approx(st["skew_coeff"] * st["sigma2"], rel=1e-12)


def test_uncertainty_condition():
    sig0 = 1e-3
    j = np.array([[0.0, 1.0], [-1.0, 0.0]])
    hbar = 2 * sig0 ** 2
    assert nf.is_quantum_state(nf.squeezed_pair_cov(sig0, 0.0), j, hbar)[0]
    assert nf.is_quantum_state(nf.squeezed_pair_cov(sig0, 3.0), j, hbar)[0]       # squeezing is allowed
    assert not nf.is_quantum_state(0.5 * nf.squeezed_pair_cov(sig0, 0.0), j, hbar)[0]


def test_squeezing_optimum_of_the_simple_family():
    sig0, b = 1e-3, 0.8
    floor, r_opt = nf.squeezing_floor(sig0, b)
    rs = np.linspace(0, 6, 6001)
    spread = np.sqrt(sig0 ** 2 * np.exp(-2 * rs) + 0.5 * b ** 2 * sig0 ** 4 * np.exp(4 * rs))
    assert spread.min() == pytest.approx(floor, rel=1e-6)
    assert rs[spread.argmin()] == pytest.approx(r_opt, abs=2e-3)
    # scaling sigma0^(4/3)
    assert nf.squeezing_floor(sig0 / 8, b)[0] == pytest.approx(floor / 16, rel=1e-12)


def test_regime_ordering_for_gamma_below_half():
    b = nf.regime_boundaries(1e-20, 0.374)
    assert b["planck"] < b["shift"] < b["width"]
