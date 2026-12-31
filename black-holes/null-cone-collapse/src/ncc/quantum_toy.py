"""Quantum packet at the top of a barrier versus a classical ensemble.

NOT gravity.  One degree of freedom, H = p^2/2 + V(x) with

    V(x) = V0 sech^2(x) (1 + beta tanh x),

a single maximum at x_m, growth rate kappa = sqrt(-V''(x_m)) and free motion at
both infinities, so that "ends on the right" is an absorbing outcome like
"a black hole formed".  The cubic term (beta != 0) curves the separatrix.

Three numbers are compared for a Gaussian initial state placed near the top:

  P_Q    exact Schroedinger evolution (split-step Fourier), probability at x > x_cut;
  P_TWA  classical ensemble drawn from the Wigner function of the same state and
         sorted by the exact classical separatrix (model B of the report);
  P_lin  Phi(Gbar/sigma_G) with the linear threshold coordinate
         G = (x - x_m) + p/kappa  (the "proxy" formula).

For a purely parabolic barrier P_Q = P_TWA = P_lin exactly; the differences
measured here are therefore the anharmonic (second order) and the genuinely
quantum corrections.
"""
from __future__ import annotations

import numpy as np
from scipy import optimize, special


def potential(x, v0=0.5, beta=0.3):
    return v0 * (1.0 + beta * np.tanh(x)) / np.cosh(x) ** 2


def barrier_top(v0=0.5, beta=0.3):
    """Return (x_m, V_max, kappa)."""
    res = optimize.minimize_scalar(lambda x: -potential(x, v0, beta), bounds=(-2, 2), method="bounded",
                                   options={"xatol": 1e-13})
    xm = float(res.x)
    h = 1e-4
    d2 = (potential(xm + h, v0, beta) - 2 * potential(xm, v0, beta) + potential(xm - h, v0, beta)) / h ** 2
    return xm, float(potential(xm, v0, beta)), float(np.sqrt(-d2))


def gaussian_cov(hbar, sx, chirp=0.0):
    """Wigner covariance of psi ~ exp(-(x-xb)^2/(4 sx^2) + i chirp (x-xb)^2/(2 hbar) + i pb x/hbar)."""
    return np.array([[sx ** 2, chirp * sx ** 2],
                     [chirp * sx ** 2, hbar ** 2 / (4 * sx ** 2) + chirp ** 2 * sx ** 2]])


def p_linear(xbar, pbar, cov, v0=0.5, beta=0.3):
    xm, _, kappa = barrier_top(v0, beta)
    v = np.array([1.0, 1.0 / kappa])
    gbar = (xbar - xm) + pbar / kappa
    sig = np.sqrt(v @ cov @ v)
    return 0.5 * special.erfc(-gbar / (np.sqrt(2) * sig)), gbar, sig


def p_classical_ensemble(xbar, pbar, cov, v0=0.5, beta=0.3, nquad=4001):
    """P(right) for (x, p) ~ N((xbar, pbar), cov) under exact classical dynamics.

    A point ends on the right iff p > p_s(x), where on the separatrix
    p_s = +sqrt(2 (V_max - V(x))) for x < x_m and -sqrt(...) for x > x_m.
    The p-integral is done in closed form, the x-integral by quadrature.
    """
    xm, vmax, _ = barrier_top(v0, beta)
    sxx, sxp, spp = cov[0, 0], cov[0, 1], cov[1, 1]
    sx = np.sqrt(sxx)
    x = np.linspace(xbar - 9 * sx, xbar + 9 * sx, nquad)
    rho = np.exp(-0.5 * ((x - xbar) / sx) ** 2) / (sx * np.sqrt(2 * np.pi))
    ps = np.sqrt(np.maximum(2.0 * (vmax - potential(x, v0, beta)), 0.0)) * np.where(x < xm, 1.0, -1.0)
    pmean = pbar + sxp / sxx * (x - xbar)
    pstd = np.sqrt(spp - sxp ** 2 / sxx)
    frac = 0.5 * special.erfc((ps - pmean) / (np.sqrt(2) * pstd))
    return float(np.trapezoid(rho * frac, x))


def p_schroedinger(hbar, xbar, pbar, sx, chirp=0.0, v0=0.5, beta=0.3, t_final=None,
                   x_cut=3.0, points_per_wavelength=6.0, phase_step=0.4, return_diag=False):
    """Exact evolution by Strang splitting; returns P(x > x_m) after the packet has left the top."""
    xm, vmax, kappa = barrier_top(v0, beta)
    cov = gaussian_cov(hbar, sx, chirp)
    sig_g = np.sqrt(cov[0, 0] + 2 * cov[0, 1] / kappa + cov[1, 1] / kappa ** 2)
    if t_final is None:
        # time for the growing mode to reach O(1) from 0.02 sigma_G, plus travel to x_cut and margin
        t_final = np.log(1.0 / (0.02 * sig_g)) / kappa + 3.0 * x_cut
    pmax = np.sqrt(2 * vmax) + abs(pbar) + 6 * np.sqrt(cov[1, 1])
    dx = 2 * np.pi * hbar / pmax / points_per_wavelength
    half = pmax * t_final + 8.0
    n = int(2 ** np.ceil(np.log2(2 * half / dx)))
    x = (np.arange(n) - n // 2) * (2 * half / n)
    dx = x[1] - x[0]
    k = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    psi = np.exp(-(x - xbar) ** 2 / (4 * sx ** 2) + 1j * (pbar * x + 0.5 * chirp * (x - xbar) ** 2) / hbar)
    psi = psi / np.sqrt(np.sum(np.abs(psi) ** 2) * dx)
    vx = potential(x, v0, beta)
    # Strang splitting: potential and kinetic phases per step below phase_step (pmax is a 6-sigma bound,
    # so the bulk of the packet advances by a much smaller phase); the Fourier grid needs > 2 points per
    # shortest de Broglie wavelength and gets points_per_wavelength of them
    dt = min(phase_step * hbar / vmax, phase_step * hbar / (0.5 * pmax ** 2), 0.02)
    nsteps = int(np.ceil(t_final / dt))
    dt = t_final / nsteps
    half_v = np.exp(-0.5j * vx * dt / hbar)
    kin = np.exp(-0.5j * hbar * k ** 2 * dt)
    for _ in range(nsteps):
        psi = half_v * np.fft.ifft(kin * np.fft.fft(half_v * psi))
    prob = np.abs(psi) ** 2 * dx
    p_right = float(prob[x > xm + x_cut].sum())
    p_left = float(prob[x < xm - x_cut].sum())
    p_mid = 1.0 - p_right - p_left
    if return_diag:
        return p_right + 0.5 * p_mid, {"p_mid": p_mid, "n": n, "nsteps": nsteps, "t_final": t_final,
                                      "norm": float(prob.sum())}
    return p_right + 0.5 * p_mid
