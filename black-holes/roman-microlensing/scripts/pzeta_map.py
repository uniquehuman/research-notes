#!/usr/bin/env python3
"""Upper limits on the curvature power P_zeta(k) in an early matter era from microlensing limits on f_PBH(M), with the
Einstein-Vlasov thresholds of paper I (11 Dec 2026).

For a reheating temperature T_RH and a hole of mass M formed in the matter era (mean mass at the deadline gamma_M M_H):
    D = gamma_M M_H(T_RH) / M                       (paper I, Eq. D; M_H(T_RH) = 4 pi M_Pl^2 / H_RH)
    f_PBH = 1.7e9 beta_* (T_RH / GeV)  ->  beta_max = f_max(M) / (1.7e9 T_RH)
    P_zeta,max = sigma_zeta^2 at which beta_*(sigma_zeta, D) = beta_max  (abundance_from_thresholds.sigma_for_beta)
The thresholds mu_th(e; D) extend the six-column estimate (abundance_low_e.model6: columns e = 0.015, 0.03, 0.065, 0.13,
0.2 measured, the spherical D^-2/3 law at e = 0) by a seventh column, e = 0.005 (s1b_mu0.04_e0.005_ll, 10 Dec 2026: full
sphere of mu = 0.04 at 2.604 t_C(0) = 216.2 t_H), built like the other one-point columns (abundance_low_e.th_low: upper
edge 0.040 for D >= 216.2, a fixed multiple of t_C(0) below; lower edge with the borrowed slope n = 3.56).  The lowest
column E_LOW is 0.005 by default; PZ_COLUMNS=6 in the environment restores the six-column model of the 11 Dec report.
Two choices:
    "robust": upper edges of every column, the step below E_LOW (mu_th = mu_th(E_LOW) for every e > 0), no collapse
              for e > 0.2, gamma_M = 0.04, C = 0.30 -- each choice lowers beta at fixed sigma, so the P_zeta limit is the
              largest the measured thresholds allow (monotonic rise of the threshold with e assumed);
    "band"  : q = 1/2, 1, 2 below E_LOW, both edges (upper edges only beyond D = 1000), gamma_M 0.04-0.2, C 0.30-0.42.
Valid for 30 <= D (shorter deadlines: thresholds not modelled; the hole forms within ~30 entry times of reheating).
The comoving wavenumber of the peak: k = sqrt(6) a H at entry, in the matter era M_H ~ a^{3/2}, so k = sqrt(6) k_RH D^{1/3}
with k_RH = a_RH H_RH (entropy conservation, g_* = g_*s from a standard table).

Also returned: the radiation-era reference (a hole of the same mass from a mode entering after reheating; Press-
Schechter with delta_c = 0.45 on the comoving density contrast, sigma_delta = (4/9) sigma_zeta, gamma = 0.2) for masses
above the matter-era range, and the CMB-normalised P_zeta = 2.1e-9.
"""
import os, sys
import numpy as np
from scipy.special import erfc
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import abundance_from_thresholds as A      # noqa: E402
import abundance_low_e as L                # noqa: E402

MSUN_G = 1.989e33
MPL_GEV = 2.435e18                           # reduced Planck mass
GEV_G = 1.783e-24                            # 1 GeV in grams
GEV_TO_INV_MPC = 1.5637e38
T0_GEV = 2.348e-13
GS0 = 3.91

def gstar(T):
    """effective relativistic degrees of freedom (energy = entropy here), coarse standard-model table"""
    Tt = np.array([1e-4, 1e-3, 0.01, 0.1, 0.15, 0.2, 0.3, 1.0, 3.0, 10.0, 80.0, 200.0, 1e3, 1e6])
    gt = np.array([3.36, 10.75, 10.75, 17.0, 30.0, 50.0, 61.75, 72.0, 80.0, 86.25, 95.0, 106.75, 106.75, 106.75])
    return float(np.interp(np.log(T), np.log(Tt), gt))

def MH_RH_g(T):
    """horizon mass at reheating 4 pi M_Pl^2 / H_RH in grams (paper I: 1.9e37 at 4 MeV ... 9.5e21 at 1e5 GeV)"""
    H = np.pi * np.sqrt(gstar(T) / 90.0) * T * T / MPL_GEV
    return 4 * np.pi * MPL_GEV ** 2 / H * GEV_G

def k_RH(T):
    """comoving a_RH H_RH in Mpc^-1"""
    a = (GS0 / gstar(T)) ** (1 / 3) * T0_GEV / T
    H = np.pi * np.sqrt(gstar(T) / 90.0) * T * T / MPL_GEV
    return a * H * GEV_TO_INV_MPC

def k_peak(T, D):
    return np.sqrt(6.0) * k_RH(T) * D ** (1 / 3)

def f_gw(k):
    """frequency today of a mode k [Mpc^-1]: f = c k / 2 pi"""
    return k * 9.716e-15 / (2 * np.pi)          # c = 9.716e-15 Mpc/s

N_NEW = A.N_K
E0, D0, K0 = 0.005, 216.21, 2.6043936      # full sphere of (0.04, 0.005): t_H and t_C(0)  (T1, s1b_mu0.04_e0.005_ll)
NCOL = int(os.environ.get("PZ_COLUMNS", "7"))
E_COLS = np.concatenate([[E0], L.E_COLS6]) if NCOL == 7 else L.E_COLS6
E_LOW = float(E_COLS[0])

def cols(D, side, n=N_NEW):
    """measured columns at the deadline D: [e = 0.005,] 0.015, 0.03, 0.065, 0.13, 0.2 (side 0 lower, 1 upper edge)"""
    c = L.columns(D, side, n)
    return np.concatenate([[L.th_low(D, D0, K0, n)[side]], c]) if NCOL == 7 else c

def th_robust(D):
    sph = A.th_sph(D); c = cols(D, 1)                    # upper edges
    e = A.E_GRID
    th = np.where(e <= E_LOW, c[0], np.interp(np.clip(e, 0, 0.2), E_COLS, c))
    th = np.maximum(th, sph)
    return np.where(e > 0.2, 1e9, th)

def th_band(D, side, q):
    """q-family restarted at the lowest measured column (the convention of abundance_low_e.model6)"""
    sph = A.th_sph(D); c = cols(D, side)
    e = np.clip(A.E_GRID, 0.0, 0.2)
    low = sph + (c[0] - sph) * (np.minimum(e, E_LOW) / E_LOW) ** q
    return np.where(e <= E_LOW, low, np.interp(e, E_COLS, c))

def P_limit(fmax, T, D, mode="robust", gM=0.04, C=0.300, q=None, side=1):
    """P_zeta upper limit for f_PBH <= fmax; nan if no sigma reaches beta_max within the bracket"""
    bmax = fmax / (1.7e9 * T)
    th = th_robust(D) if mode == "robust" else th_band(D, side, q)
    s = A.sigma_for_beta(bmax, (lambda e, th=th: th), C, gM)
    return s * s

def P_band(fmax, T, D):
    vals = []
    sides = (0, 1) if D <= A.D_BAND_MAX else (1,)
    for q in (0.5, 1.0, 2.0):
        for sd in sides:
            for C in (0.30, 0.42):
                for g in (0.04, 0.2):
                    vals.append(P_limit(fmax, T, D, "band", g, C, q, sd))
    v = np.array(vals); v = v[np.isfinite(v)]
    return (v.min(), v.max()) if v.size else (np.nan, np.nan)

def P_RD(fmax, M_g, gamma=0.2, delta_c=0.45):
    """radiation-era reference: beta from f_PBH = beta (M/Msun)^{-1/2} gamma^{1/2} (g*/106.75)^{-1/4} / 4.1e-9... use
    the standard f = 2.4e8 beta (gamma/0.2)^{1/2} (M/Msun)^{-1/2} (g*~ 10-100 factor ~ order unity ignored)"""
    beta = fmax / (2.4e8 * np.sqrt(gamma / 0.2) * (M_g / MSUN_G) ** -0.5)
    g = lambda ls: np.log(max(erfc(delta_c / (np.sqrt(2) * (4 / 9) * np.exp(ls))), 1e-300)) - np.log(beta)
    return np.exp(brentq(g, np.log(1e-3), np.log(5.0))) ** 2

if __name__ == "__main__":
    for T in (0.004, 1.0, 100.0, 1e4, 1e5):
        print(f"T_RH = {T:g} GeV: M_H = {MH_RH_g(T):.2e} g, k_RH = {k_RH(T):.3e} /Mpc, f(k_RH) = {f_gw(k_RH(T)):.2e} Hz")
    # reproduce the paper: P_zeta for f = 1 at (1 GeV, D = 300) and the window point (3e4 GeV, D = 1000)
    for T, D in ((1.0, 300.0), (3e4, 1000.0)):
        print(f"T = {T:g}, D = {D:g}: f=1 band {P_band(1.0, T, D)}, robust {P_limit(1.0, T, D):.3e}")
