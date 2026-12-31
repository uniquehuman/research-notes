#!/usr/bin/env python3
"""PBH formation fraction beta and the P_zeta needed for f_PBH = 1 from the measured GR thresholds.

Chain: a narrow spectrum P_zeta at the PBH scale -> Gaussian peaks of height nu = mu / sigma_zeta
(sigma_zeta = sqrt(P_zeta)) with the Sheth-Mo-Tormen/BBKS shape distribution p(e, p | nu) -> a peak collapses if
mu > mu_th(e; D), where D is the deadline (end of the matter era) in horizon times t_H of the peak scale -> beta =
gamma_M * C * int dnu f(nu) exp(-nu^2/2) P_coll(nu), with f(nu) the BBKS peak-count kernel for a monochromatic spectrum
(gamma = 1; BBKS 1986 eq. A19, f -> nu^3 - 3 nu for nu >> 1) and C = V_H^com / ((2 pi)^2 R_*^3) the number of peaks per
comoving Hubble volume at horizon entry: V_H^com = (4 pi / 3) (aH)^-3, R_* = sqrt(3) / k, and the entry convention of the
simulations k / aH = sqrt(6) at t_H (M_H = 3 t_H / 4 is the horizon mass then) give C = 2 sqrt(2) / (3 pi) = 0.300
(k = aH would give 0.0204). For a log-normal spectrum of width Delta (gamma = e^{-2 Delta^2}, R_* = sqrt(3) e^{-3 Delta^2} / k)
the high-peak count scales as e^{3 Delta^2}: C = 0.30-0.42 for Delta <= 1/3, the band used here. gamma_M = M_PBH / M_H
is the mean mass of the holes AT THE DEADLINE (reheating), where both the fraction and the mass are fixed (in the radiation
era that follows the holes hardly grow). For a deadline-limited threshold the collapsing peaks lie just above it and form
just before the deadline (median 0.02-0.16 t_C(0) before it), so at reheating the holes have their formation mass plus
little growth: 0.04-0.14 M_H on average if the first horizon is point-like and grows as in the 1D cold runs (0.1 M_H after
0.31 t_C(0), 0.3 after 0.80), 0.11-0.20 if the holes are born with the 0.09 M_H of the 3D spherical control
(mass_at_deadline below, which also redoes the abundance with each peak's own mass at the deadline and agrees with the
gamma_M band to within ~10 %). Hence gamma_M = 0.04-0.2 for finite D. Only when the holes form long before the deadline,
as for D = inf, the 0.32 floor and the 0.04/0.0425 ceilings, do they have the 0.9-1.4 M_H reached by 4-5 t_C(0)
(GAMMA_LATE; runs of 28 Oct-5 Nov 2026), a lower bound since the area of a horizon does not decrease.
-> f_PBH = 1.7e9 beta (T_RH / GeV) (entropy dilution of a matter era ending at T_RH).
Reference laws: Harada et al. 2016 beta = 0.05556 sigma_H^5 with sigma_H the rms comoving density contrast at the
horizon entry of the collapsing region, delta_k = (2/5) (k/aH)^2 zeta_k in matter domination. Since 27 Nov 2026 the law is
evaluated at the entry time of this paper, k/aH = sqrt(6): sigma_H = 2.4 sigma_zeta (SIGMA_H_ENTRY). This is the
convention of the analytic hoop criterion of Yoo et al. 2026 (their Eq. 5.14 with aH = k/sqrt6) and of Ye et al. 2025, who
find for a monochromatic spectrum that the collapsing region has comoving radius sqrt(6)/k and beta = 1.08 sigma_h^5 with
sigma_h = 6 sigma_h* (sigma_h* the variance at k = aH). Until 27 Nov 2026 the column used sigma_H = 0.4 sigma_zeta, the
density contrast at k = aH (Eq. 61 of Harada et al. 2016 read literally; SIGMA_H_KAH), which is 36 times higher in P_zeta
and is not consistent with the entry time, the horizon mass and the deadline of this paper. Both are printed by --text.
The law has no deadline; the hoop criterion with the deadline of the paper is computed in abundance_crosscheck.py.

Measured thresholds (runs of 28 Oct-15 Nov 2026):
  e = 0   : spherical, deadline-limited, no floor: mu_th = 0.039 (D / 100 t_H)^(-2/3) (1D cold map; 3D control agrees)
  e = 0.13: full sphere at mu = 0.05 by 200 t_H, 0.045 by 294-298 t_H, 0.04 by 494 t_H (9 levels; run to 499 t_H):
            no floor found down to 0.04 -> band [lo, hi](D); for D >= 494 the upper edge is the measured 0.040 and the
            lower edge the power-law extrapolation of the last two formation times, 0.040 (D / 494.3)^(-1/4.43)
            (0.034 at D = 1000; a simple-pole fit of the three times gives 0.035)
  e = 0.065: full sphere at mu = 0.045 by 165.6 t_H and at 0.04 by 251.9 t_H (8 levels, 22-24 Nov 2026): band
            [0.040, 0.045] for 166 <= D < 252; beyond 252 the upper edge is the measured 0.040 and the lower edge the
            power law of the two formation times, 0.040 (D / 251.9)^(-1/3.56) (0.027 at D = 1000, a factor of four in
            time); for shorter deadlines the lower edge is the same power law and the upper edge a fixed multiple of
            t_C(0) (the full sphere at 2.345 t_C(0), the mu = 0.045 value)
  e = 0.2 : mu = 0.045 at 212, 0.0425 at 230-236 t_H; 0.04 not by 332 (bounce, lapse falling again at the stop)
            -> band [0.040, 0.0425] for 240 <= D <= 332 (both sides at 8 and 9 levels), upper edge 0.0425 beyond; the
            lower edge beyond 332 t_H is not measured and is taken not above the e = 0.13 one; the "3 t_C(0)" rule
            (first full sphere at ~3.0 t_C(0) for every mu) for shorter deadlines.
  D = inf : no lower edges are measured, so only the upper edges (0.040, 0.0425) are used and the P_zeta column is an
            upper limit.
The threshold's p-dependence is not measured (all runs have p = 0); mu_th is taken independent of p.
Interpolation in e (the main systematic): piecewise-linear through the measured columns e = 0.065, 0.13 and 0.2, flat
beyond 0.2, and below the first elliptical column mu_th = sph + (mu_th(0.065) - sph) (e / 0.065)^q with q = 1/2, 1, 2
(MODELS below). The three-column models used before the e = 0.065 column was measured (A piecewise-linear through
e = 0, 0.13, 0.2; B and C with a knee at 0.05 or 0.13) are kept as MODELS_3COL and selected by --three-columns.

Usage: abundance_from_thresholds.py [--D 100 300 1000 inf] [--q 0.5 1 2] [--C 0.300 0.42] [--gammaM 0.9 1.4]
       [--csv docs/tables/abundance_from_thresholds.csv] [--three-columns [--knee 0.05 0.13]]
Prints beta(sigma_zeta) curves and the P_zeta required for f_PBH = 1 at T_RH = 4 MeV ... 1e5 GeV, with the band over
models x threshold intervals x (C, gamma_M), and the reference columns (Harada sigma^5, Ye x19, floor 0.32).
"""
import argparse, csv, functools, os, sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
# LTBGaussian comes from the public code of Paper I: git clone https://github.com/uniquehuman/pbh, then PBH_REPO=<clone>
sys.path.insert(0, os.path.join(os.environ.get("PBH_REPO", "pbh"), "pbhgr"))
from pbhgr.ltb import LTBGaussian  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--D", nargs="*", default=["100", "300", "1000", "inf"], help="deadlines in t_H (inf = no deadline: upper edges of the elliptical thresholds only, an upper limit)")
ap.add_argument("--q", nargs="*", type=float, default=[0.5, 1.0, 2.0], help="exponents of the rise below the first elliptical column: mu_th = sph + (mu_th(0.065) - sph) (e / 0.065)^q")
ap.add_argument("--three-columns", action="store_true", help="the three-column models A/B/C used before the e = 0.065 column was measured (e = 0, 0.13, 0.2 only)")
ap.add_argument("--knee", nargs="*", type=float, default=[0.05, 0.13], help="--three-columns only: e below which mu_th rises linearly from the spherical value to the elliptical value (models B/C)")
ap.add_argument("--C", nargs=2, type=float, default=[0.300, 0.42], help="peaks per comoving Hubble volume at entry: 2 sqrt2/(3 pi) for a monochromatic spectrum, x e^{3 Delta^2} for a log-normal of width Delta (0.42 at Delta = 1/3)")
ap.add_argument("--gammaM", nargs=2, type=float, default=[0.04, 0.2], help="mean M_PBH / M_H at the deadline for a deadline-limited threshold (finite D): 0.04-0.2, see mass_at_deadline")
ap.add_argument("--TRH", nargs="*", type=float, default=[0.004, 1.0, 100.0, 1e4, 1e5], help="reheating temperatures in GeV")
ap.add_argument("--csv", default="docs/tables/abundance_from_thresholds.csv")
ap.add_argument("--quiet", action="store_true")
ap.add_argument("--text", action="store_true", help="print the numbers quoted in the text of Sec. abundance that are not table cells (per-shape values, window deadlines at 1e4 GeV, the floor ceiling, which peaks collapse, the delay-interpolation check, the sensitivity to the extrapolated lower edges) and exit")

T_H = 100 * np.sqrt(6)          # t_H of the peak scale in code units (H_i = 5, k = 1)
GAMMA_LATE = (0.9, 1.4)         # M_PBH / M_H of holes formed long before the deadline: measured at 4-5 t_C(0), can only grow
def gammas(D, a):
    return tuple(a.gammaM) if np.isfinite(D) else GAMMA_LATE
_tc_cache = {}
def tC0_tH(mu):
    """LTB central caustic time of the Yoo profile in t_H."""
    if mu not in _tc_cache:
        _tc_cache[mu] = float(LTBGaussian(mu, k=1.0, H_i=5.0).tC(1e-6)) / T_H
    return _tc_cache[mu]

@functools.lru_cache(maxsize=None)
def mu_of_ktC0(D, k):
    """mu whose first full sphere, taken at k t_C(0), lands exactly at the deadline D."""
    return brentq(lambda m: k * tC0_tH(m) - D, 0.02, 0.6)

def mu_of_3tC0(D):
    """mu whose first full sphere (at ~3.0 t_C(0), the e = 0.2 series rule) lands exactly at the deadline D."""
    return mu_of_ktC0(D, 3.0)

# ---- measured thresholds as bands [lo, hi] at the three abscissae -------------------------------------------------
def th_sph(D):
    return 0.039 * (D / 100.0) ** (-2.0 / 3.0) if np.isfinite(D) else 0.0

D_LATE, MU_LATE, N_LATE = 494.3, 0.040, 4.43           # full sphere of (0.04, 0.13) at 9 levels; t_form ~ mu^-N_LATE between 0.045 and 0.04
D_BAND_MAX = 1000.0                                     # longest deadline with a (lower, upper) band: twice the simulated time; beyond it only upper edges are used

def th_e013(D):
    if not np.isfinite(D):                              # no measured lower edge: only the upper edge is used (main)
        return 0.0, MU_LATE
    if D >= D_LATE:                                     # 0.04 traps at 491-494 t_H: upper edge measured, lower extrapolated
        return MU_LATE * (D / D_LATE) ** (-1.0 / N_LATE), MU_LATE
    if D >= 298:                                        # 0.045 traps at 294-298 t_H, 0.04 not before 491 t_H
        return 0.040, 0.045
    if D >= 199:                                        # 0.05 traps at 199 t_H
        return 0.045, 0.050
    m = mu_of_3tC0(D) * (3.21 / 3.0)                    # e = 0.13 full sphere comes ~3.2 t_C(0) (mu = 0.05 point)
    return 0.9 * m, 1.1 * m

def th_e02(D):
    lo, hi = 0.040, 0.0425                              # 0.0425 traps (full sphere 233-236 t_H), 0.04 bounces (to 332 t_H)
    if not np.isfinite(D) or D >= 240:                  # beyond 332 t_H the lower edge is not measured: not above e = 0.13
        return min(lo, th_e013(D)[0]), hi
    if D >= 212:                                        # 0.045 full sphere at 212 t_H, 0.0425 at 236
        return 0.0425, 0.045
    m = mu_of_3tC0(D)                                   # shorter deadlines: the "3 t_C(0)" rule
    return 0.9 * m, 1.1 * m

E_K = 0.065                                             # the first elliptical column (8 levels)
D_K1, MU_K1 = 165.6, 0.045                              # full sphere of (0.045, 0.065)
D_K2, MU_K2 = 251.9, 0.040                              # full sphere of (0.04, 0.065)
N_K = np.log(D_K2 / D_K1) / np.log(MU_K1 / MU_K2)       # t_form ~ mu^-N_K between the two points (3.56)
K_TC = 2.345                                            # full sphere of (0.045, 0.065) in t_C(0)

def th_e0065(D):
    if not np.isfinite(D):                              # no measured lower edge: only the upper edge is used (main)
        return 0.0, MU_K2
    if D >= D_K2:                                       # 0.04 traps at 252 t_H: upper edge measured, lower extrapolated
        return MU_K2 * (D / D_K2) ** (-1.0 / N_K), MU_K2
    if D >= D_K1:                                       # 0.045 traps at 166 t_H, 0.04 not before 251 t_H
        return MU_K2, MU_K1
    # shorter deadlines: t_form(mu) for mu > 0.045 falls no faster than the measured mu^-N_K (lower edge) and no
    # slower than a fixed multiple of t_C(0), the 2.345 t_C(0) of the mu = 0.045 hole (upper edge)
    return MU_K1 * (D / D_K1) ** (-1.0 / N_K), mu_of_ktC0(D, K_TC)

# ---- interpolation models in e -------------------------------------------------------------------------------------
E_COLS = np.array([E_K, 0.13, 0.2])

def model_Q(e, D, side, q):
    """four columns: mu_th = sph + (mu_th(0.065) - sph) (e / 0.065)^q below the first elliptical column, piecewise-linear
    through the measured columns e = 0.065, 0.13 and 0.2, flat beyond 0.2. side: 0 = lower edges, 1 = upper edges."""
    sph = th_sph(D); cols = np.array([th_e0065(D)[side], th_e013(D)[side], th_e02(D)[side]])
    e = np.clip(np.asarray(e, dtype=float), 0.0, 0.2)
    low = sph + (cols[0] - sph) * (np.minimum(e, E_K) / E_K) ** q
    return np.where(e <= E_K, low, np.interp(e, E_COLS, cols))

MODELS = {"q = 1/2 (early rise)": 0.5, "q = 1 (linear)": 1.0, "q = 2 (late rise)": 2.0}

# ---- the three-column models used before the e = 0.065 column was measured (--three-columns) -----------------------
# Each returns mu_th(e) for arrays e, given D, the band choice (0 = lower edges, 1 = upper edges) and the knee.
def model_A(e, D, side, knee=None):
    """piecewise-linear through (0, sph), (0.13, band13), (0.2, band20); flat beyond 0.2"""
    pts_e = np.array([0.0, 0.13, 0.2]); pts_m = np.array([th_sph(D), th_e013(D)[side], th_e02(D)[side]])
    return np.interp(np.clip(e, 0, 0.2), pts_e, pts_m)

def model_B(e, D, side, knee):
    """max(spherical deadline value, elliptical floor reached linearly at e = knee): mu_th = max(sph, floor * min(e/knee, 1))"""
    floor = min(th_e013(D)[side], th_e02(D)[side]) if side == 0 else max(th_e013(D)[side], th_e02(D)[side])
    return np.maximum(th_sph(D), floor * np.minimum(e / knee, 1.0))

def model_C(e, D, side, knee):
    """additive: spherical deadline value + elliptical floor reached linearly at e = knee"""
    floor = min(th_e013(D)[side], th_e02(D)[side]) if side == 0 else max(th_e013(D)[side], th_e02(D)[side])
    return th_sph(D) + floor * np.minimum(e / knee, 1.0)

MODELS_3COL = {"A piecewise-linear": model_A, "B max(sph, floor)": model_B, "C sph + floor": model_C}

def model_list(a):
    """(name, parameter label, mu_th(e, D, side)) for every interpolation model of the run"""
    if a.three_columns:
        return [(mname, knee, (lambda e, D, side, mfn=mfn, knee=knee: mfn(e, D, side, knee)))
                for mname, mfn in MODELS_3COL.items() for knee in (a.knee if mname[0] != "A" else [None])]
    return [(f"q = {q:g}", q, (lambda e, D, side, q=q: model_Q(e, D, side, q))) for q in a.q]

# ---- peak shape distribution (Sheth, Mo & Tormen 2001 eq. A3; BBKS for the shear eigenvalues) ----------------------
from scipy.special import erf
# e grid: logarithmic below 2e-3, linear above. For long deadlines the collapsing peaks have e ~ 1e-4-1e-3 (the spherical
# threshold vanishes and P(e < e_c) ~ e_c^5), which a uniform grid of step 5e-4 does not resolve: with the uniform grid
# used until 24 Nov 2026 the D = inf entries at T_RH >= 1e4 GeV came out 1.6 times too high (finite D: unchanged to 0.1 %).
E_GRID = np.concatenate([np.geomspace(1e-7, 2e-3, 300), np.linspace(2e-3, 0.8, 1600)[1:]])
NU_GRID = np.linspace(0.1, 12.0, 477)

def bbks_f(x):
    """BBKS 1986 eq. A19: peak-count kernel for gamma = 1 (monochromatic spectrum), n_pk(nu) dnu = f(nu) e^{-nu^2/2} dnu / ((2 pi)^2 R_*^3);
    f -> nu^3 - 3 nu for nu >> 1 and f >= 0 everywhere (int_0^inf f e^{-x^2/2} dx = (29 - 6 sqrt6) / (2 5^{3/2}) = 0.6397)"""
    x = np.asarray(x, dtype=float)
    return (0.5 * (x ** 3 - 3 * x) * (erf(x * np.sqrt(2.5)) + erf(x * np.sqrt(5 / 8)))
            + np.sqrt(2 / (5 * np.pi)) * ((31 * x ** 2 / 4 + 1.6) * np.exp(-5 * x ** 2 / 8) + (x ** 2 / 2 - 1.6) * np.exp(-2.5 * x ** 2)))

def p_e_given_nu(e, nu):
    """marginal density of the ellipticity e for a peak of height nu: p integrated over [-e, e] in closed form
    (int (e^2 - p^2) exp(-b p^2) dp with b = 2.5 nu^2)"""
    e = np.asarray(e, dtype=float); b = 2.5 * nu ** 2; sb = np.sqrt(b)
    inner = e ** 2 * np.sqrt(np.pi / b) * erf(sb * e) - (np.sqrt(np.pi) / (2 * b ** 1.5) * erf(sb * e) - e / b * np.exp(-b * e ** 2))
    return 1125.0 / np.sqrt(10 * np.pi) * nu ** 5 * e * np.exp(-7.5 * nu ** 2 * e ** 2) * inner

# p(e | nu) on the (nu, e) grid, normalised in e for every nu
PE = np.array([p_e_given_nu(E_GRID, nu) for nu in NU_GRID])
PE /= np.trapezoid(PE, E_GRID, axis=1)[:, None]
W_NU = bbks_f(NU_GRID) * np.exp(-NU_GRID ** 2 / 2)   # BBKS peak count, monochromatic spectrum (full kernel, not the high-peak form)

def beta(sigma, mu_th_fn, C, gammaM):
    """beta = gammaM C int dnu f(nu) e^{-nu^2/2} P_coll(nu), P_coll = P(nu sigma > mu_th(e)) over p(e | nu)"""
    th = mu_th_fn(E_GRID)                                       # (e,)
    ok = (NU_GRID[:, None] * sigma) > th[None, :]               # (nu, e)
    pc = np.trapezoid(PE * ok, E_GRID, axis=1)
    return gammaM * C * float(np.trapezoid(W_NU * pc, NU_GRID))

def P_collapse(nu, sigma, mu_th_fn):
    i = int(np.argmin(np.abs(NU_GRID - nu)))
    return float(np.trapezoid(PE[i] * ((nu * sigma) > mu_th_fn(E_GRID)), E_GRID))

SIGMA_MIN, SIGMA_MAX = 1e-5, 0.6      # search bracket for sigma_zeta (P_zeta from 1e-10 to 0.36)
def sigma_for_beta(beta_target, mu_th_fn, C, gammaM):
    """sigma_zeta at which beta = beta_target; SIGMA_MIN if even the smallest sigma over-produces (no floor, no
    deadline: the sigma^5-type regime), nan if the largest cannot reach it"""
    f = lambda ls: np.log(max(beta(np.exp(ls), mu_th_fn, C, gammaM), 1e-300)) - np.log(beta_target)
    lo, hi = np.log(SIGMA_MIN), np.log(SIGMA_MAX)
    if f(hi) < 0:
        return np.nan
    if f(lo) > 0:
        return SIGMA_MIN
    return float(np.exp(brentq(f, lo, hi, xtol=1e-3)))

# ---- reference formulas of the brief --------------------------------------------------------------------------------
SIGMA_H_ENTRY = 2.4               # sigma_H / sigma_zeta at k/aH = sqrt(6), the entry time of the paper (Yoo et al. 2026, Ye et al. 2025)
SIGMA_H_KAH = 0.4                 # the same at k = aH (the convention of the column until 27 Nov 2026)
def beta_harada(sigma_zeta, c=SIGMA_H_ENTRY):      # 0.05556 sigma_H^5 with sigma_H = c sigma_zeta, delta = (2/5)(k/aH)^2 zeta
    return 0.05556 * (c * sigma_zeta) ** 5
def beta_floor(sigma_zeta, mu0=0.32, C=0.300, gammaM=1.0):
    nu0 = mu0 / sigma_zeta
    return gammaM * C * quad(lambda nu: bbks_f(nu) * np.exp(-nu ** 2 / 2), nu0, 40)[0]

def P_required(beta_fn, beta_target):
    f = lambda ls: np.log(max(beta_fn(np.exp(ls)), 1e-300)) - np.log(beta_target)
    lo, hi = np.log(SIGMA_MIN), np.log(SIGMA_MAX)
    if f(hi) < 0:
        return np.nan
    if f(lo) > 0:
        return SIGMA_MIN ** 2
    return float(np.exp(brentq(f, lo, hi)) ** 2)

# ---- numbers quoted in the text ------------------------------------------------------------------------------------
def _P(th, TRH, C=0.300, gM=0.1):
    s = sigma_for_beta(1.0 / (1.7e9 * TRH), (lambda e, th=th: th), C, gM)
    return s * s

def _who(TRH, D, side, q, gM=0.1):
    """10/50/90 % of nu and of e over the collapsing peaks at the sigma_zeta that gives f_PBH = 1 (C = 0.30, gamma_M = 0.1;
    1.0 for D = inf)"""
    gM = gM if np.isfinite(D) else 1.0
    th = model_Q(E_GRID, D, side, q); s = sigma_for_beta(1.0 / (1.7e9 * TRH), (lambda e, th=th: th), 0.300, gM)
    w2 = W_NU[:, None] * PE * ((NU_GRID[:, None] * s) > th[None, :])
    wn = np.trapezoid(w2, E_GRID, axis=1); cn = np.cumsum(wn) / wn.sum()
    de = np.gradient(E_GRID); we = np.trapezoid(w2, NU_GRID, axis=0) * de; ce = np.cumsum(we) / we.sum()
    g = lambda c, x, p: x[np.searchsorted(c, p)]
    pe = PE[np.searchsorted(cn, 0.5)] * de; cpe = np.cumsum(pe) / pe.sum()
    return (f"nu {g(cn, NU_GRID, 0.1):.2f}/{g(cn, NU_GRID, 0.5):.2f}/{g(cn, NU_GRID, 0.9):.2f}; e {g(ce, E_GRID, 0.1):.4f}/{g(ce, E_GRID, 0.5):.4f}/{g(ce, E_GRID, 0.9):.4f}; "
            f"median e of all peaks at the median nu {g(cpe, E_GRID, 0.5):.3f}; mu at the median nu {s * g(cn, NU_GRID, 0.5):.4f}")

def mu_th_delay(e, D, a_exp):
    """interpolation of the delay instead of the threshold: t_form(mu, e) = t_sph(mu) [1 + g1(mu) (e/0.065)^a] for e <= 0.065,
    with t_sph from the 1D law and t_form(mu, 0.065) = 251.9 (mu/0.04)^-N_K (the two measured points, extrapolated)"""
    x = min(e / E_K, 1.0)
    tsph = lambda mu: 100.0 * (mu / 0.039) ** (-1.5); tk = lambda mu: D_K2 * (mu / MU_K2) ** (-N_K)
    return brentq(lambda mu: tsph(mu) * (1.0 + max(tk(mu) / tsph(mu) - 1.0, 0.0) * x ** a_exp) - D, 1e-4, 0.5)

# ---- mass of the holes at the deadline -------------------------------------------------------------------------------
# growth after the first horizon in M_H against t_C(0) elapsed: 1D cold (1e-3 at the first horizon, 0.1 after 0.31, 0.3
# after 0.80), then the 3D e = 0 rate of 0.306 M_H per t_C(0) (0.91 at +2.8), capped at the largest followed mass, 1.4
_GX, _GY = np.array([0.0, 0.31, 0.80, 2.80]), np.array([0.001, 0.10, 0.30, 0.91])
def m_growth(dlt):
    return np.minimum(np.where(dlt <= _GX[-1], np.interp(dlt, _GX, _GY), _GY[-1] + 0.306 * (dlt - _GX[-1])), 1.4)

def m_form(e, born):
    """mass at the threshold-defining mark: `born` at e = 0 (0: the point-like 1D first horizon of the spherical law;
    0.09: the 3D spherical control at its full sphere), the lower ends of the 3D full spheres at the columns"""
    return np.interp(np.minimum(e, 0.2), [0.0, E_K, 0.13, 0.2], [born, 0.14, 0.20, 0.30])

_TH_CACHE = {}
def mass_weight(sigma, D, side, q, born):
    """(beta count / gamma_M C, beta with each peak's mass at D / C, Delta of each peak): a peak (mu, e) that collapses
    by D formed at the deadline D' at which mu = mu_th(e; D') and has m_form + m_growth((D - D') / t_C(0)(mu)) at D"""
    if (D, side, q) not in _TH_CACHE:
        Dp = np.geomspace(40.0, D, 160); _TH_CACHE[(D, side, q)] = (Dp, np.array([model_Q(E_GRID, d, side, q) for d in Dp]))
    Dp, TH = _TH_CACHE[(D, side, q)]
    mu = NU_GRID * sigma; coll = mu[:, None] > TH[-1][None, :]
    tf = np.empty((len(NU_GRID), len(E_GRID)))
    for j in range(len(E_GRID)):
        tf[:, j] = np.interp(-mu, -TH[:, j], Dp, left=Dp[0], right=D)
    tcm = np.array([tC0_tH(float(m)) if m > 0.004 else 1e9 for m in mu])[:, None]
    dlt = np.clip((D - tf) / tcm, 0, None)
    m = np.minimum(m_form(E_GRID, born)[None, :] + m_growth(dlt), 1.4)
    w = W_NU[:, None] * PE * coll
    return float(np.trapezoid(np.trapezoid(w, E_GRID, axis=1), NU_GRID)), float(np.trapezoid(np.trapezoid(w * m, E_GRID, axis=1), NU_GRID)), w, dlt

def mass_at_deadline(TRH, D, side, q, born, C=0.300):
    """P_zeta for f_PBH = 1 with each peak's own mass at the deadline, the mean mass there and the median and 90 % of Delta"""
    breq = 1.0 / (1.7e9 * TRH)
    f = lambda ls: np.log(max(C * mass_weight(np.exp(ls), D, side, q, born)[1], 1e-300)) - np.log(breq)
    s = float(np.exp(brentq(f, np.log(3e-4), np.log(0.05), xtol=1e-4)))
    bc, bm, w, dlt = mass_weight(s, D, side, q, born)
    ww = w.ravel(); dd = dlt.ravel(); ok = ww > 0; o = np.argsort(dd[ok]); c = np.cumsum(ww[ok][o]); c /= c[-1]
    return s * s, bm / bc, dd[ok][o][np.searchsorted(c, 0.5)], dd[ok][o][np.searchsorted(c, 0.9)]

def T_of(gM, D, M_g):
    """reheating temperature at which a hole of mean mass M_g (grams) has deadline D: Eq. (D), M_H(T_RH) = 9.5e21 g (1e5 GeV / T)^2"""
    return 1e5 * np.sqrt(gM * 9.5e21 / (D * M_g))

def text_numbers(a):
    inf = float("inf"); TR = a.TRH; Cs, gMs = a.C, a.gammaM
    band = lambda T, D: (lambda v: (min(v), max(v)))([_P(model_Q(E_GRID, D, sd, q), T, C, g) for q in a.q for sd in (0, 1) for C in Cs for g in gMs])
    har = {T: P_required(beta_harada, 1.0 / (1.7e9 * T)) for T in TR}; flo = {T: P_required(beta_floor, 1.0 / (1.7e9 * T)) for T in TR}
    print("hoop law (sigma_H = 2.4 sigma_zeta, k/aH = sqrt6):", {T: f"{v:.3e}" for T, v in har.items()}, "\nfloor 0.32:", {T: f"{v:.3e}" for T, v in flo.items()})
    print("hoop law (sigma_H = 0.4 sigma_zeta, k = aH; the column until 27 Nov 2026):", {T: f"{P_required(lambda sg: beta_harada(sg, SIGMA_H_KAH), 1.0 / (1.7e9 * T)):.3e}" for T in TR})
    print("hoop law x19 (Ye et al. 2025 coefficient, sigma_H = 2.4 sigma_zeta):", {T: f"{P_required(lambda sg: 19 * beta_harada(sg), 1.0 / (1.7e9 * T)):.3e}" for T in TR})
    print("mass at the deadline (C = 0.30; P with each peak's own mass / mean mass / Delta median, 90 % in t_C(0)), born = 0 and 0.09:")
    for T, D in ((1e5, 1000.0), (3e4, 1000.0), (1.0, 300.0), (1e5, 100.0)):
        r = [mass_at_deadline(T, D, sd, q, b) for q in a.q for sd in (0, 1) for b in (0.0, 0.09)]
        g01 = [_P(model_Q(E_GRID, D, sd, q), T, 0.300, g) for q in a.q for sd in (0, 1) for g in gMs]
        print(f"  T_RH = {T:g}, D = {D:g}: P {min(x[0] for x in r):.3e}-{max(x[0] for x in r):.3e} (gamma_M band at C = 0.30: {min(g01):.3e}-{max(g01):.3e}); "
              f"<m> {min(x[1] for x in r):.3f}-{max(x[1] for x in r):.3f}; Delta median {min(x[2] for x in r):.3f}-{max(x[2] for x in r):.3f}, 90 % {min(x[3] for x in r):.3f}-{max(x[3] for x in r):.3f}")
    lo, hi = band(1e5, 1000.0); print(f"table cell (1e5 GeV, D = 1000): {lo:.3e}-{hi:.3e}; below the hoop law by {har[1e5] / hi:.1f}-{har[1e5] / lo:.1f}")
    TW = 3e4                                  # window point: a 1e19 g hole has D = 1000 at 3e4 GeV for gamma_M = 0.1 (Eq. D)
    lo, hi = band(TW, 1000.0); hW = P_required(beta_harada, 1.0 / (1.7e9 * TW)); hY = P_required(lambda sg: 19 * beta_harada(sg), 1.0 / (1.7e9 * TW))
    print(f"window point (1e19 g, T_RH = {TW:g} GeV, D = 1000 at gamma_M = 0.1, kept fixed over the gamma_M band): {lo:.3e}-{hi:.3e}; hoop law {hW:.3e} "
          f"(ratio {hW / hi:.1f}-{hW / lo:.1f}); Ye x19 {hY:.3e} (ratio {hY / hi:.1f}-{hY / lo:.1f}); CMB enhancement {lo / 2.1e-9:.0f}-{hi / 2.1e-9:.0f}")
    MH_W = 9.5e21 * (1e5 / TW) ** 2
    for D in (100.0, 300.0, 1000.0):
        print(f"  short-paper table, T_RH = {TW:g}, D = {D:g} (M_PBH = {0.1 * MH_W / D:.2e} g at gamma_M = 0.1): {band(TW, D)[0]:.3e}-{band(TW, D)[1]:.3e}")
    for q in a.q:
        v = [_P(model_Q(E_GRID, 1000.0, sd, q), TW, 0.300, g) for sd in (0, 1) for g in gMs]
        print(f"  window point per shape, C = 0.30, gamma_M band: q = {q:g}: {min(v):.3e}-{max(v):.3e}")
    Tw = {g: T_of(g, 1000.0, 1e19) for g in gMs}
    v = [(_P(model_Q(E_GRID, 1000.0, sd, q), Tw[g], C, g), g) for q in a.q for sd in (0, 1) for C in Cs for g in gMs]
    hw = {g: P_required(beta_harada, 1.0 / (1.7e9 * Tw[g])) for g in gMs}
    lo, hi = min(x[0] for x in v), max(x[0] for x in v)
    print(f"variant, each end of the gamma_M band with its own T_RH (1e19 g, D = 1000): T_RH = " + ", ".join(f"{Tw[g]:.3g} GeV at gamma_M = {g:g}" for g in gMs) + f": {lo:.3e}-{hi:.3e}; "
          f"hoop law there " + ", ".join(f"{hw[g]:.3e}" for g in gMs) + f"; ratio {min(hw[g] / x for x, g in v):.1f}-{max(hw[g] / x for x, g in v):.1f}; CMB enhancement {lo / 2.1e-9:.0f}-{hi / 2.1e-9:.0f}")
    for g in gMs:
        D5 = 950.0 * g; b = [_P(model_Q(E_GRID, D5, sd, q), 1e5, C, g) for q in a.q for sd in (0, 1) for C in Cs]
        print(f"  the same 1e19 g hole at 1e5 GeV: D = {D5:.0f} (gamma_M = {g:g}): {min(b):.3e}-{max(b):.3e}")
    lo, hi = band(1.0, 300.0); print(f"(1 GeV, D = 300): {lo:.3e}-{hi:.3e}; below the hoop law by {har[1.0] / hi:.0f}-{har[1.0] / lo:.0f}; below the 0.32 floor by {flo[1.0] / hi:.0f}-{flo[1.0] / lo:.0f}; CMB enhancement {lo / 2.1e-9:.0f}-{hi / 2.1e-9:.0f}")
    for D in (100.0, 300.0, 1000.0):
        print(f"D = {D:g}: width of the band (max/min) per T_RH:", " ".join(f"{(lambda b: b[1] / b[0])(band(T, D)):.1f}" for T in TR))
    for T in TR:
        b1, b2 = band(T, 100.0), band(T, 1000.0); print(f"T_RH = {T:g}: P(D = 100) / P(D = 1000), lower ends {b1[0] / b2[0]:.1f}, upper ends {b1[1] / b2[1]:.1f}")
    print("per shape at the window point, C = 0.30, both ends of gamma_M with their T_RH (min-max over the lower and upper edges):")
    for q in a.q:
        v = [_P(model_Q(E_GRID, 1000.0, sd, q), Tw[g], 0.300, g) for sd in (0, 1) for g in gMs]
        print(f"  q = {q:g}: {min(v):.3e}-{max(v):.3e}")
    print("per shape at T_RH = 1 GeV, D = 300, C = 0.30, gamma_M band (lower / upper edges):")
    for q in a.q:
        print(f"  q = {q:g}: " + " / ".join(f"{min(_P(model_Q(E_GRID, 300.0, sd, q), 1.0, 0.300, g) for g in gMs):.3e}-{max(_P(model_Q(E_GRID, 300.0, sd, q), 1.0, 0.300, g) for g in gMs):.3e}" for sd in (0, 1)))
    print("upper edges only, per shape (largest over C, gamma_M); D = inf with GAMMA_LATE:")
    for T in TR:
        print(f"  D = inf, T_RH = {T:g}: " + "  ".join(f"q = {q:g}: {max(_P(model_Q(E_GRID, inf, 1, q), T, C, g) for C in Cs for g in GAMMA_LATE):.2e}" for q in a.q))
    print("window at 1e4 GeV: D = 9.5e3 gamma_M (1e20 g) and 9.5e4 gamma_M (1e19 g); upper edges, largest over C and the gamma_M band, at each end of the band:")
    for M_g, D0 in ((1e20, 9.5e3), (1e19, 9.5e4)):
        for g in gMs:
            D = D0 * g
            print(f"  {M_g:.0e} g, gamma_M = {g:g}, D = {D:.0f}: " + "  ".join(f"q = {q:g}: {max(_P(model_Q(E_GRID, D, 1, q), 1e4, C, g) for C in Cs):.2e}" for q in a.q) + f"   (sph {th_sph(D):.5f})")
    for mu0 in (0.040, 0.0425):
        v = {T: max(P_required(lambda sg: beta_floor(sg, mu0=mu0, C=C, gammaM=g), 1.0 / (1.7e9 * T)) for C in Cs for g in GAMMA_LATE) for T in TR}
        print(f"ceiling, a threshold of {mu0} for every e > 0: " + "  ".join(f"{T:g}: {v[T]:.2e} (hoop law / {har[T] / v[T]:.1f})" for T in TR))
    print("collapsing peaks, 10/50/90 %:")
    for T, D in ((1.0, 300.0), (1e5, 300.0), (1e5, 1000.0), (100.0, inf), (0.004, inf)):
        for side in ((0, 1) if D != inf else (1,)):
            for q in a.q:
                print(f"  T_RH = {T:g}, D = {D:g}, {('lo', 'hi')[side]}, q = {q:g}: {_who(T, D, side, q)}")
    print("delay interpolation (lower edges): effective q of the threshold and the required power")
    for D, T in ((300.0, 1.0), (1000.0, 1e5)):
        sph = th_sph(D); m1 = th_e0065(D)[0]; sel = E_GRID <= E_K
        for a_exp in (1.0, 1.5, 2.0):
            qe = [np.log((mu_th_delay(e, D, a_exp) - sph) / (m1 - sph)) / np.log(e / E_K) for e in (0.003, 0.01, 0.02, 0.03, 0.045)]
            th = model_Q(E_GRID, D, 0, 1.0).copy(); th[sel] = [mu_th_delay(e, D, a_exp) for e in E_GRID[sel]]
            print(f"  D = {D:g}, a = {a_exp:g}: effective q at e = 0.003...0.045: {min(qe):.2f}-{max(qe):.2f}; P(T_RH = {T:g}, gamma_M = 0.04/0.2) = {_P(th, T, 0.300, 0.04):.3e} / {_P(th, T, 0.300, 0.2):.3e} (band {band(T, D)[0]:.3e}-{band(T, D)[1]:.3e})")
    D, T = 1000.0, 1e5
    def custom(cols, q):
        e = np.clip(E_GRID, 0.0, 0.2); sph = th_sph(D); low = sph + (cols[0] - sph) * (np.minimum(e, E_K) / E_K) ** q
        return np.where(e <= E_K, low, np.interp(e, E_COLS, cols))
    base = min(_P(model_Q(E_GRID, D, 0, q), T, max(Cs), max(gMs)) for q in a.q)
    print(f"lower end of the window point against the extrapolated lower edges (base {base:.3e}):")
    for m1 in (0.015, 0.020, 0.0272, 0.034, 0.040):
        for m2 in (0.027, 0.0341, 0.040):
            v = min(_P(custom(np.array([m1, max(m1, m2), max(m1, m2)]), q), T, max(Cs), max(gMs)) for q in a.q)
            print(f"  e = 0.065: {m1}, e = 0.13 and 0.2: {max(m1, m2)}: {v:.3e} ({v / base - 1:+.1%})")

# ---- main ---------------------------------------------------------------------------------------------------------
def main(argv=None):
    a = ap.parse_args(argv)
    if a.text:
        return text_numbers(a)
    Ds = [float("inf") if d == "inf" else float(d) for d in a.D]
    rows = []
    models = model_list(a)
    print("Measured threshold bands used (mu_th at e = 0 / 0.065 / 0.13 / 0.2)" + (" [three-column models: e = 0.065 not used]" if a.three_columns else "") + ":")
    for D in Ds:
        print(f"  D = {D:>6}: sph {th_sph(D):.4f}   e=0.065 [{th_e0065(D)[0]:.4f}, {th_e0065(D)[1]:.4f}]   e=0.13 [{th_e013(D)[0]:.4f}, {th_e013(D)[1]:.4f}]   e=0.2 [{th_e02(D)[0]:.4f}, {th_e02(D)[1]:.4f}]")
    print("\nP_zeta = sigma_zeta^2 required for f_PBH = 1 (beta_req = 5.8e-10 GeV/T_RH); band = min..max over models, band edges, C and gamma_M")
    print("T_RH [GeV] | beta_req  | " + " | ".join(f"D={d}" for d in a.D) + " | Harada s^5 (s_H = 2.4 s_zeta) | Ye x19 | Yoo slope (Ye/81) | floor 0.32")
    for TRH in a.TRH:
        breq = 1.0 / (1.7e9 * TRH)
        cells = []
        for D in Ds:
            Ps = []
            for mname, par, mfn in models:
                for side in ((0, 1) if D <= D_BAND_MAX else (1,)):    # beyond D_BAND_MAX (and D = inf): upper edges only (upper limit)
                    th = mfn(E_GRID, D, side)                         # mu_th(e) on the grid, once per model and edge
                    for C in a.C:
                        for gM in gammas(D, a):
                            s = sigma_for_beta(breq, (lambda e, th=th: th), C, gM)
                            if s == s:
                                Ps.append(s ** 2)
                                rows.append({"TRH_GeV": TRH, "D": D, "model": mname, "band": ("lo", "hi")[side], ("knee" if a.three_columns else "q"): par, "C": C, "gammaM": gM, "sigma_zeta": s, "P_zeta": s ** 2, "beta_req": breq})
            if D > D_BAND_MAX:
                cells.append(f"<{min(Ps):.1e}–{max(Ps):.1e} (upper edges)" if Ps else "n/a")
                continue
            cells.append((("≤" if min(Ps) <= SIGMA_MIN ** 2 * 1.0001 else "") + f"{min(Ps):.1e}–{max(Ps):.1e}") if Ps else "n/a")
        ref_h = P_required(beta_harada, breq); ref_ye = P_required(lambda s: 19 * beta_harada(s), breq)
        ref_yoo = P_required(lambda s: 19 / 81 * beta_harada(s), breq); ref_fl = P_required(beta_floor, breq)
        print(f"{TRH:10.3g} | {breq:.1e} | " + " | ".join(cells) + f" | {ref_h:.1e} | {ref_ye:.1e} | {ref_yoo:.1e} | {ref_fl:.1e}")

    if not a.quiet:
        print("\nbeta(sigma_zeta) for D = 300, C = 0.300, gamma_M = 1.0 (models x band edges):")
        sig = [0.02, 0.03, 0.04, 0.05, 0.07, 0.1]
        print("sigma_zeta | " + " | ".join(f"{s:.2f}" for s in sig))
        D = 300.0
        for mname, par, mfn in models:
            if a.three_columns and par == 0.05:
                continue
            for side in (0, 1):
                fn = (lambda e, side=side, mfn=mfn: mfn(e, D, side))
                print(f"{mname:20s} {('lo','hi')[side]} | " + " | ".join(f"{beta(s, fn, 0.300, 1.0):.1e}" for s in sig))
        print(f"{'Harada 0.05556 s_H^5':23s} | " + " | ".join(f"{beta_harada(s):.1e}" for s in sig))
        print(f"{'floor mu0 = 0.32':23s} | " + " | ".join(f"{beta_floor(s):.1e}" for s in sig))
        # which peaks collapse: median nu and e of the collapsing population for one case
        D = 300.0; fn = (lambda e: model_B(e, D, 0, 0.13)) if a.three_columns else (lambda e: model_Q(e, D, 0, 1.0)); s = 0.03
        tag = "model B lo" if a.three_columns else "q = 1 lo"
        w = W_NU * np.array([P_collapse(nu, s, fn) for nu in NU_GRID])
        cdf = np.cumsum(w) / w.sum()
        print(f"\ncollapsing peaks at sigma_zeta = {s}, D = 300, {tag}: median nu = {NU_GRID[np.searchsorted(cdf, 0.5)]:.2f} (mu = {s * NU_GRID[np.searchsorted(cdf, 0.5)]:.3f}), 10-90 % nu = {NU_GRID[np.searchsorted(cdf, 0.1)]:.2f}-{NU_GRID[np.searchsorted(cdf, 0.9)]:.2f}")
        for s in (0.0065, 0.0085):
            w = W_NU * np.array([P_collapse(nu, s, fn) for nu in NU_GRID]); cdf = np.cumsum(w) / w.sum()
            print(f"collapsing peaks at sigma_zeta = {s} (beta = {beta(s, fn, 0.300, 1.0):.1e}), D = 300, {tag}: median nu = {NU_GRID[np.searchsorted(cdf, 0.5)]:.2f}, 10-90 % nu = {NU_GRID[np.searchsorted(cdf, 0.1)]:.2f}-{NU_GRID[np.searchsorted(cdf, 0.9)]:.2f}; share of the asymptotic kernel at the median: {(NU_GRID[np.searchsorted(cdf, 0.5)]**3 - 3*NU_GRID[np.searchsorted(cdf, 0.5)]) / bbks_f(NU_GRID[np.searchsorted(cdf, 0.5)]):.4f}")
        print(f"kernel check: int_0^inf f e^(-x^2/2) dx = {quad(lambda x: bbks_f(x) * np.exp(-x**2/2), 0, 40)[0]:.4f} (BBKS: 0.6397); C(monochromatic) = {2*np.sqrt(2)/(3*np.pi):.4f}")

    if a.csv:
        os.makedirs(os.path.dirname(a.csv), exist_ok=True)
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
        print(f"\n{len(rows)} rows written to {a.csv}")


if __name__ == "__main__":
    main()
