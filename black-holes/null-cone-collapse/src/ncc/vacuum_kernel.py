"""Zero-point covariance of null data and the width of the collapse threshold.

Spherical massless scalar on an outgoing null cone, G = c = 1 (so hbar = l_P^2).
Free data: h(r) = d(r phi)/dr.  Null symplectic form (derivations.tex, sec. 2)

    Omega = 4 pi int dr  d(dchi/dr) ^ d(chi),      chi = r phi,
    [chi(r), dchi/dr'(r')] = i hbar delta(r - r') / (8 pi).

For the state that is the Minkowski in-vacuum on a weak-field cone (positive
frequency with respect to the areal radius along the cone)

    <h(r) h(r')>_sym = (hbar / 16 pi^2) int_0^inf k cos k(r - r') dk
                     = -(hbar / 16 pi^2) d_r d_r' ln|r - r'|.

A linear response of the threshold amplitude, delta p_* = int K(r) delta h(r) dr,
therefore has the zero-point variance

    sigma_p^2 = (hbar / 16 pi^2) I[K],
    I[K] = int_0^inf k |K~(k)|^2 dk = - int int K'(r) K'(r') ln|x(r) - x(r')| dr dr',

where x(r) = r for the state above; another choice of "positive frequency"
coordinate x(r) along the cone (e.g. the affine parameter) is another state.

The kernel is represented in the cubic B-spline basis used for the perturbations:
K(r) = sum_i a_i B_i(r), B_i(r) = B3((r - c_i)/s).
"""
from __future__ import annotations

import numpy as np
from scipy import integrate

from .choptuik_null import bspline3

HBAR_PREF = 1.0 / (16.0 * np.pi ** 2)


def bspline3_prime(x):
    ax = np.abs(x)
    sgn = np.sign(x)
    return sgn * np.where(ax < 1.0, -2.0 * ax + 1.5 * ax ** 2, np.where(ax < 2.0, -0.5 * (2.0 - ax) ** 2, 0.0))


def gram_matrix(centres, s, r_min=0.0, nq=20001):
    """M_ij = int_{r_min}^inf B_i B_j dr (bumps are cut at the vertex r = 0)."""
    centres = np.asarray(centres, float)
    r = np.linspace(r_min, centres.max() + 2.0 * s, nq)
    b = bspline3((r[None, :] - centres[:, None]) / s)
    w = np.full(nq, r[1] - r[0])          # trapezoid weights; a matrix product instead of an (nb, nb, nq) array
    w[0] *= 0.5
    w[-1] *= 0.5
    return (b * w) @ b.T


def spline_coefficients(k_bump, centres, s):
    """Coefficients a with K(r) = sum a_i B_i(r) from the measured responses k_bump_j = int K B_j dr."""
    return np.linalg.solve(gram_matrix(centres, s), np.asarray(k_bump, float))


def kernel_values(a, centres, s, r):
    return bspline3((np.asarray(r)[:, None] - np.asarray(centres)[None, :]) / s) @ np.asarray(a)


def q_matrix_fourier(centres, s, kmax_s=400.0):
    """Q_ij = int_0^inf k B~_i(k) conj(B~_j(k)) dk for uncut bumps: B~ = s sinc^4(k s/2) e^{i k c}."""
    centres = np.asarray(centres, float)
    d = centres[:, None] - centres[None, :]
    q = np.empty_like(d)
    cache = {}
    for i in range(d.shape[0]):
        for j in range(d.shape[1]):
            key = round(abs(d[i, j]) / s, 9)
            if key not in cache:
                def f(t, dd=key):          # t = k s
                    sinc = np.sinc(t / (2 * np.pi))
                    return t * sinc ** 8 * np.cos(t * dd)
                val, _ = integrate.quad(f, 0.0, kmax_s, limit=4000, epsabs=1e-13, epsrel=1e-11)
                cache[key] = val
            q[i, j] = cache[key]            # s^2 * (1/s^2) from dk k = dt t / s^2
    return q


def q_matrix_realspace(centres, s, x_of_r=None, r_min=0.0, nq=6000):
    """Q_ij = - int int B_i'(r) B_j'(r') ln|x(r) - x(r')| dr dr' + boundary terms at r_min.

    Works for a general monotonic "positive-frequency coordinate" x(r) and for bumps cut
    at the vertex r_min.  For a kernel K on r > r_min with K(r_min) != 0 one has
    K~(k) = (i/k)[K(r_min) + K'~(k)], hence, with L = ln|x(r) - x(r')| and a wavenumber
    cutoff k_max,

        int_0^kmax k |K~|^2 dk = - int int K'(r) K'(r') L dr dr'
                                 - 2 K(r_min) int K'(r) ln|x(r) - x(r_min)| dr
                                 + K(r_min)^2 (ln k_max + gamma_Euler).

    The first two terms are returned here; the last one, the logarithmic vertex term, is
    cutoff dependent and is returned separately by vertex_term().  (The sign of the cross
    term was wrong in the first version of this module; found by the independent review,
    see results/review/independent_review.md, and covered by tests/test_solvers.py.)
    """
    centres = np.asarray(centres, float)
    r_max = centres.max() + 2.0 * s
    edges = np.linspace(r_min, r_max, nq + 1)
    rm = 0.5 * (edges[1:] + edges[:-1])
    w = np.diff(edges)
    x = rm if x_of_r is None else np.asarray(x_of_r(rm), float)
    xp = np.gradient(x, rm)
    dx = np.abs(x[:, None] - x[None, :])
    np.fill_diagonal(dx, 1.0)
    lmat = np.log(dx)
    # cell average of ln|x - x'| for both points in the same cell of width w: ln(x' w) - 3/2
    np.fill_diagonal(lmat, np.log(xp * w) - 1.5)
    bp = bspline3_prime((rm[None, :] - centres[:, None]) / s) / s           # (nb, nq)
    bw = bp * w[None, :]
    q = -bw @ lmat @ bw.T
    # boundary pieces linear in K(r_min)
    b0 = bspline3((r_min - centres) / s)
    x0 = r_min if x_of_r is None else float(np.asarray(x_of_r(np.array([r_min])))[0])
    l0 = np.log(np.abs(x - x0))
    lin = bw @ l0                                                       # int B_i' ln|x - x0|
    q = q - np.outer(b0, lin) - np.outer(lin, b0)
    return q


def vertex_coefficient(a, centres, s, r_min=0.0):
    """Value of the spline at the vertex, K(r_min).

    Caution: with bump centres s, 2s, ... the spline space contains no function centred at 0 or
    -s, so this value is tied to the first coefficient (a_1/6) and is NOT an independent
    measurement of K at the vertex; use a linear extrapolation of the first few responses.
    """
    return float(bspline3((r_min - np.asarray(centres)) / s) @ np.asarray(a))


def vertex_term(k_vertex, kmax):
    """Cutoff-dependent vertex contribution K(0)^2 (ln k_max + gamma_Euler) to int_0^kmax k|K~|^2 dk."""
    return float(k_vertex ** 2 * (np.log(kmax) + np.euler_gamma))


def width_integral(a, q):
    a = np.asarray(a, float)
    return float(a @ q @ a)


def sigma_p(i_value, hbar=1.0):
    """Zero-point standard deviation of p_* in units where G = c = 1 and hbar = l_P^2 = 1."""
    return float(np.sqrt(hbar * HBAR_PREF * max(i_value, 0.0)))


def spectral_cumulative(a, centres, s, k):
    """Cumulative int_0^k k' |K~(k')|^2 dk' for uncut bumps, to display ultraviolet convergence."""
    a = np.asarray(a, float)
    centres = np.asarray(centres, float)
    k = np.asarray(k, float)
    kt = np.exp(1j * k[:, None] * centres[None, :]) @ a * s * np.sinc(k * s / (2 * np.pi)) ** 4
    dens = k * np.abs(kt) ** 2
    cum = np.concatenate(([0.0], np.cumsum(0.5 * (dens[1:] + dens[:-1]) * np.diff(k))))
    return dens, cum
