"""Order-of-magnitude numbers: quantum smearing of a collapse threshold versus PBH abundance.

SI constants (CODATA 2018).  Nothing here simulates PBH formation; the functions
turn the scaling relations of the report into numbers for given inputs.
"""
from __future__ import annotations

import numpy as np

G = 6.67430e-11          # m^3 kg^-1 s^-2
C = 2.99792458e8         # m s^-1
HBAR = 1.054571817e-34   # J s
L_PLANCK = np.sqrt(HBAR * G / C ** 3)      # 1.616255e-35 m
M_PLANCK = np.sqrt(HBAR * C / G)           # 2.176434e-8 kg
T_PLANCK = L_PLANCK / C


def schwarzschild_radius(m_kg):
    return 2.0 * G * m_kg / C ** 2


def eps_horizon(m_kg):
    """(l_P / r_s)^2: the usual Planck suppression at the horizon scale."""
    return (L_PLANCK / schwarzschild_radius(m_kg)) ** 2


def hubble_from_horizon_mass(m_h_kg):
    """H = c^3 / (2 G M_H); the Hubble radius equals the Schwarzschild radius of M_H."""
    return C ** 3 / (2.0 * G * m_h_kg)


def eps0(m_h_kg):
    """l_P / R_H at horizon entry of a region of horizon mass M_H  (= m_P / (2 M_H))."""
    return L_PLANCK / schwarzschild_radius(m_h_kg)


def quantum_scale(l0_m, gamma, n_width=1.0):
    """L_q = L_0 (N l_P / L_0)^gamma and the associated mass c^2 L_q / G (order of magnitude)."""
    e = n_width * L_PLANCK / l0_m
    lq = l0_m * e ** gamma
    return {"eps": L_PLANCK / l0_m, "L_q_m": lq, "L_q_over_lP": lq / L_PLANCK,
            "M_q_kg": C ** 2 * lq / G, "M_0_kg": C ** 2 * l0_m / G,
            "curvature_at_Lq_in_planck_units": (L_PLANCK / lq) ** 2,
            "prob_reach_planck_scale": float(np.sqrt(2 / np.pi) * (L_PLANCK / l0_m) ** (1.0 / gamma) / e),
            "tau_q": gamma * np.log(1.0 / e), "tau_planck": np.log(l0_m / L_PLANCK)}


def beta_relative_change(sigma, n_width, eps, model, delta_c=0.45, c_shift=1.0):
    """Relative change of the collapse fraction from (a) added zero-point variance and (b) a one-loop shift.

    model = "md_sigma5"     beta ~ sigma^5            (matter era, anisotropy only)
            "md_sigma13_2"  beta ~ sigma^(13/2)       (matter era, anisotropy and inhomogeneity)
            "gaussian"      beta ~ erfc(delta_c / (sqrt2 sigma))   (sharp threshold, radiation-like)
    (a) sigma^2 -> sigma^2 + (n_width eps)^2 ; (b) delta_c -> delta_c + c_shift eps^2.
    """
    dvar = (n_width * eps) ** 2 / sigma ** 2            # relative change of the variance
    if model == "md_sigma5":
        a, b = 2.5 * dvar, 0.0
    elif model == "md_sigma13_2":
        a, b = 3.25 * dvar, 0.0
    elif model == "gaussian":
        nu2 = (delta_c / sigma) ** 2
        a = 0.5 * nu2 * dvar
        b = nu2 * c_shift * eps ** 2 / delta_c
    else:
        raise ValueError(model)
    return {"variance": a, "shift": b}


def occupation_number(sigma, n_width, eps):
    """Ratio of primordial to zero-point variance of the same mode: the squeezed-state occupation ~ n."""
    return (sigma / (n_width * eps)) ** 2 / 2.0
