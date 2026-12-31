"""Fast checks of the dynamical modules (a few seconds each; the long runs are in scripts/)."""
import numpy as np
import pytest

from ncc import choptuik_null as cn
from ncc import quantum_toy as qt
from ncc import saddle_flow as sf
from ncc import vacuum_kernel as vk


# ---------------------------------------------------------------- null-cone scalar collapse
def test_flat_space_limit_h_constant_along_rays():
    fam = cn.GaussianShell(r0=5.0, sigma=1.0)
    p = 1e-7
    r = cn.initial_grid(10.0, 400)
    res = cn.evolve(r, p * fam.h_unit(r), record=True, max_steps=150)
    rf, hf, u = res.history["final_r"], res.history["final_h"], res.u_end
    exact = p * fam.h_unit(rf + 0.5 * u)          # ingoing rays r + u/2 = const in flat space
    assert np.max(np.abs(hf - exact)) < 2e-4 * p * np.max(np.abs(fam.h_unit(r)))


def test_cone_fields_regular_centre_and_mass():
    fam = cn.GaussianShell(r0=5.0, sigma=1.0)
    r = cn.initial_grid(10.0, 2000)
    hb, g, gb, h0, h1 = cn.cone_fields(r, 0.04 * fam.h_unit(r))
    two_m_over_r = 1 - gb / g
    assert np.all(two_m_over_r >= -1e-12) and two_m_over_r[0] < 1e-8
    m = 0.5 * r * two_m_over_r
    assert np.all(np.diff(m) > -1e-10)             # mass function is non-decreasing on the cone
    assert np.all(np.diff(g) >= 0) and g[0] == pytest.approx(1.0, abs=1e-6)


def test_outcomes_on_both_sides():
    fam = cn.GaussianShell(r0=5.0, sigma=1.0)
    lo = cn.run(fam, 0.030, r_max=10.0, n=200, margin=0.4)
    hi = cn.run(fam, 0.060, r_max=10.0, n=200, margin=0.4)
    assert lo.outcome == -1 and hi.outcome == +1 and hi.mass > 0.1


def test_scale_invariance_of_the_threshold():
    # Einstein-massless-scalar has no scale: rescaling (r0, sigma, r_max) by 3 must not move p_*
    kw = dict(n=200, margin=0.4, lo=0.03, hi=0.06, rel_tol=2e-5)
    a = cn.find_threshold(cn.GaussianShell(5.0, 1.0), r_max=10.0, **kw)
    b = cn.find_threshold(cn.GaussianShell(15.0, 3.0), r_max=30.0, **kw)
    assert 0.5 * (a[0] + a[1]) == pytest.approx(0.5 * (b[0] + b[1]), rel=1e-4)


def test_core_radius_interpolation():
    r = np.linspace(0.1, 1.0, 10)
    tm = np.array([0.0, 0.0, 0.01, 0.03, 0.2, 0.3, 0.3, 0.3, 0.3, 0.3])
    assert cn.core_radius(r, tm, 0.02) == pytest.approx(0.35, abs=1e-12)
    assert cn.core_radius(r, 0.0 * tm, 0.02) is None


def test_core_scale_is_continuous_and_tracks_the_core():
    # self-similar-like profile: 2m/r ~ (r/L)^2 inside L, constant outside
    r = np.linspace(1e-4, 50.0, 200001)
    def scale(L):
        tm = 0.4 * np.minimum((r / L) ** 2, 1.0)
        return cn.core_scale(r, tm)
    assert scale(1.0) == pytest.approx(4.0 / 3.0, rel=2e-2)        # (4/3) L for this profile (R -> infinity)
    assert scale(2.0) / scale(1.0) == pytest.approx(2.0, rel=4e-2)  # finite outer radius: correction ~ L/R
    # continuity: a small bump crossing any level changes the scale only slightly
    tm0 = 0.4 * np.minimum(r ** 2, 1.0)
    bump = lambda a: tm0 + a * np.exp(-((r - 0.1) / 0.01) ** 2)
    assert abs(cn.core_scale(r, bump(0.0165)) - cn.core_scale(r, bump(0.0155))) < 1e-2
    # whereas the level-crossing radius used before jumps by a factor of two
    assert cn.core_radius(r, bump(0.0165), 0.02) < 0.6 * cn.core_radius(r, bump(0.0155), 0.02)


def test_central_slope_second_order():
    r = np.array([0.01, 0.02, 0.03, 0.04])
    h = 0.3 + 2.0 * r - 5.0 * r ** 2
    assert cn.central_slope(r, h) == pytest.approx(2.0, abs=1e-12)


# ---------------------------------------------------------------- vacuum covariance
def test_width_integral_gaussian_kernel_is_pi():
    s = 0.25
    c = 0.5 + s * np.arange(24)
    r = np.linspace(0, 8, 4001)
    w, cc = 0.6, 3.4
    kb = np.array([np.trapezoid(np.exp(-(r - cc) ** 2 / (2 * w * w)) * cn.bspline3((r - ci) / s), r) for ci in c])
    a = vk.spline_coefficients(kb, c, s)
    # K~ = w sqrt(2 pi) exp(-k^2 w^2/2)  ->  int k |K~|^2 dk = pi, independent of w
    assert vk.width_integral(a, vk.q_matrix_fourier(c, s)) == pytest.approx(np.pi, rel=1e-5)
    assert vk.width_integral(a, vk.q_matrix_realspace(c, s, nq=3000)) == pytest.approx(np.pi, rel=2e-3)


def test_q_matrix_positive():
    c = 1.0 + 0.3 * np.arange(10)
    assert np.linalg.eigvalsh(vk.q_matrix_fourier(c, 0.3)).min() > 0


# ---------------------------------------------------------------- synthetic flow
def test_saddle_flow_second_order_surface():
    fl = sf.Flow()
    base, direction = np.array([0.0, 0.3, -0.2]), np.array([1.0, 0.2, 0.1])
    p0 = sf.critical_parameter(fl, base, direction, -0.5, 0.5, tol=1e-11)
    # the critical point lies on G = 0 up to cubic terms
    assert abs(fl.g_second_order(base + p0 * direction)) < 2e-3
    # exit time grows by ln(10)/kappa per decade of offset
    t1 = fl.outcome(base + (p0 + 1e-6) * direction)[1]
    t2 = fl.outcome(base + (p0 + 1e-8) * direction)[1]
    assert (t2 - t1) == pytest.approx(2 * np.log(10) / fl.kappa, rel=2e-3)


# ---------------------------------------------------------------- quantum toy
def test_quantum_packet_matches_classical_ensemble_at_small_hbar():
    xm, _, kappa = qt.barrier_top()
    hbar = 0.04
    sx = np.sqrt(hbar / (2 * kappa))
    cov = qt.gaussian_cov(hbar, sx)
    sig = qt.p_linear(xm, 0.0, cov)[2]
    xbar, pbar = xm + 0.5 * sig, 0.5 * kappa * sig          # one sigma_G on the collapse side
    pq = qt.p_schroedinger(hbar, xbar, pbar, sx)
    ptwa = qt.p_classical_ensemble(xbar, pbar, cov)
    plin = qt.p_linear(xbar, pbar, cov)[0]
    assert plin == pytest.approx(0.8413447, abs=1e-6)
    assert pq == pytest.approx(ptwa, abs=4e-3)
    assert pq == pytest.approx(plin, abs=6e-3)


def test_vacuum_covariance_is_an_admissible_quantum_state():
    """Sigma + i hbar J / 2 >= 0 for the cone vacuum, with J from [h(r), h(r')] = i hbar delta'(r - r')/(8 pi).

    This ties the normalisation of the two-point function (hbar/16 pi^2) to that of the commutator
    (hbar/8 pi): Sigma + i hbar J/2 is then the Gram matrix (hbar/16 pi^2) int_0^inf k f_i~* f_j~ dk.
    Doubling J (a factor-2 error in either normalisation) must violate the inequality.
    """
    s = 0.3
    c = 2.0 + s * np.arange(10)
    hbar = 1.0
    sigma = hbar * vk.HBAR_PREF * vk.q_matrix_fourier(c, s)
    r = np.linspace(0.0, 8.0, 80001)
    b = cn.bspline3((r[None, :] - c[:, None]) / s)
    bp = vk.bspline3_prime((r[None, :] - c[:, None]) / s) / s
    jmat = np.trapezoid(b[:, None, :] * bp[None, :, :], r, axis=2) / (8.0 * np.pi)
    assert np.allclose(jmat, -jmat.T, atol=1e-9)
    m = sigma + 0.5j * hbar * jmat
    w = np.linalg.eigvalsh(0.5 * (m + m.conj().T))
    assert w.min() > -1e-9 * w.max()
    m2 = sigma + 1.0j * hbar * jmat
    assert np.linalg.eigvalsh(0.5 * (m2 + m2.conj().T)).min() < -1e-6 * w.max()


def test_vertex_cut_kernel_matches_spectral_integral():
    """Kernel that does not vanish at the vertex: real-space form + K(0)^2 (ln kmax + gamma) = int_0^kmax k|K~|^2 dk.

    Regression test for the sign of the cross term (found by the independent review)."""
    s, c = 0.5, np.array([0.3])
    r = np.linspace(0.0, c[0] + 2 * s, 3001)
    kern = cn.bspline3((r - c[0]) / s)
    kmax = 200.0
    kk = np.linspace(1e-4, kmax, 6001)
    kt = np.trapezoid(kern[None, :] * np.exp(1j * kk[:, None] * r[None, :]), r, axis=1)
    spectral = np.trapezoid(kk * np.abs(kt) ** 2, kk)
    k0 = float(cn.bspline3((0.0 - c[0]) / s))
    real = vk.q_matrix_realspace(c, s, nq=3000)[0, 0] + vk.vertex_term(k0, kmax)
    assert real == pytest.approx(spectral, rel=2e-3)


def test_gram_matrix_equals_direct_quadrature():
    # the memory-light matrix product must reproduce the plain trapezoid rule
    from ncc import vacuum_kernel as vk
    from ncc.choptuik_null import bspline3
    c, sp = np.array([0.4, 0.8, 1.2, 1.6, 2.0]), 0.4
    r = np.linspace(0.0, c.max() + 2 * sp, 20001)
    b = bspline3((r[None, :] - c[:, None]) / sp)
    direct = np.trapezoid(b[:, None, :] * b[None, :, :], r, axis=2)
    assert np.allclose(vk.gram_matrix(c, sp), direct, rtol=0, atol=1e-13)
