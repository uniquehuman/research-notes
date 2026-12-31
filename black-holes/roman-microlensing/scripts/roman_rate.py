#!/usr/bin/env python3
"""Monte Carlo microlensing event rates and detection for the Roman Galactic Bulge Time Domain Survey (11 Dec 2026).

Lens populations
  DM   : compact dark matter of one mass M with density f * rho_DM (NFW or cored halo), isotropic Maxwellian velocities
  STAR : stars + remnants of the bar (Dwek G2) and the disk, Kroupa-type mass function (calibration of the rate)
  FFP  : free-floating planets of mass M that follow the stars, Z_FFP per star per dex (the background of short events)
Sources: bulge (bar) stars at distance D_S drawn from rho_bar(D) D^2 along the line of sight, in a few classes (radius,
photometric precision per epoch, number in the survey footprint, blending).  Survey: seasons of length T_SEASON, cadence
DT in the wide filter.

Detection (as in the Roman FFP-yield simulations): >= N_CONSEC consecutive epochs with (A - 1) f_s > N_SIG sigma and
Delta chi^2 = sum ((A - 1) f_s / sigma)^2 >= DCHI2_MIN, with the finite-source magnification of a uniform disk and a cap
from wave optics at the survey wavelength.  Delta chi^2 uses the continuum integral (1/DT) int ((A-1) f_s / sigma)^2 dt,
restricted to the season that contains the peak.

Rates per source star and per year; expected numbers = rate x N_src x total season time.  All physical inputs are in
PARAMS so that the forecast can be redone with the final survey definition.
"""
import numpy as np
from lensing import FSTable, wave_factor

G = 6.674e-8; C = 2.998e10; MSUN = 1.989e33; RSUN = 6.957e10; KPC = 3.0857e21; DAY = 86400.0; YR = 365.25 * DAY
GEV_CM3_TO_MSUN_PC3 = 0.02633

PARAMS = dict(
    l_deg=1.0, b_deg=-1.5,                 # representative GBTDS line of sight
    R0=8.2, zsun=0.02,                     # kpc
    vsun=(11.1, 12.24 + 233.0, 7.25),      # km/s, (U, V, W) in the Galactic rest frame
    # dark matter
    halo="NFW", rho_local=0.4, rs=20.0, rcore=4.0,   # GeV/cm^3, kpc; "NFW" or "cored" (isothermal core rcore)
    sigma_dm=156.0,                        # km/s per component (v_c / sqrt2)
    # stars
    M_bar=1.6e10, bar_angle=27.0, x0=1.58, y0=0.62, z0=0.43,     # Dwek G2 bar (kpc, Msun)
    rho_disk_local=0.05, hR=2.75, h1=0.156, h2=0.439, beta_disk=0.565, Rhole=1.0,    # Msun/pc^3, kpc (Zheng et al. 2001 form)
    sigma_bar=110.0, sigma_disk=(30.0, 20.0), vrot_disk=220.0,
    # survey
    T_SEASON=70.5, N_SEASON=6, DT_MIN=12.1, LAMBDA_UM=1.46,
    N_CONSEC=6, N_SIG=3.0, DCHI2_MIN=300.0,
)

# source classes: radius [Rsun], photometric precision per epoch, number of sources in the footprint, source flux fraction
SOURCES = [
    dict(name="giants", R=10.0, sigma=0.003, N=2.0e6, fs=1.0),
    dict(name="subgiants/turnoff", R=1.5, sigma=0.008, N=3.0e7, fs=0.9),
    dict(name="upper MS", R=0.9, sigma=0.03, N=8.0e7, fs=0.7),
    dict(name="lower MS", R=0.6, sigma=0.10, N=1.0e8, fs=0.5),
]

def los(P, D):
    """Galactocentric cartesian position (kpc) at distance D along (l, b); Sun at x = -R0"""
    l, b = np.radians(P["l_deg"]), np.radians(P["b_deg"])
    x = -P["R0"] + D * np.cos(b) * np.cos(l); y = D * np.cos(b) * np.sin(l); z = P["zsun"] + D * np.sin(b)
    return x, y, z

def rho_dm(P, D):
    """Msun / kpc^3"""
    x, y, z = los(P, D); r = np.sqrt(x * x + y * y + z * z)
    rl = P["rho_local"] * GEV_CM3_TO_MSUN_PC3 * 1e9
    if P["halo"] == "NFW":
        s = lambda r: 1.0 / ((r / P["rs"]) * (1 + r / P["rs"]) ** 2)
        return rl * s(np.maximum(r, 1e-3)) / s(P["R0"])
    rc = P["rcore"]
    return rl * (P["R0"] ** 2 + rc ** 2) / (r * r + rc * rc)

_BAR_NORM = {}
def rho_bar(P, D):
    x, y, z = los(P, D); a = np.radians(P["bar_angle"])
    xp = x * np.cos(a) + y * np.sin(a); yp = -x * np.sin(a) + y * np.cos(a)
    rs4 = ((xp / P["x0"]) ** 2 + (yp / P["y0"]) ** 2) ** 2 + (z / P["z0"]) ** 4
    shape = np.exp(-0.5 * np.sqrt(rs4))
    # normalisation: integral of exp(-r_s^2/2) over space, computed once numerically
    key = (P["x0"], P["y0"], P["z0"])
    if key in _BAR_NORM:
        P["_bar_norm"] = _BAR_NORM[key]
    if "_bar_norm" not in P:
        g = np.linspace(-6, 6, 241); X, Y, Z = np.meshgrid(g * P["x0"], g * P["y0"], g * P["z0"], indexing="ij")
        r4 = ((X / P["x0"]) ** 2 + (Y / P["y0"]) ** 2) ** 2 + (Z / P["z0"]) ** 4
        P["_bar_norm"] = float(np.exp(-0.5 * np.sqrt(r4)).sum() * (g[1] - g[0]) ** 3 * P["x0"] * P["y0"] * P["z0"])
        _BAR_NORM[key] = P["_bar_norm"]
    return P["M_bar"] / P["_bar_norm"] * shape

def rho_disk(P, D):
    x, y, z = los(P, D); R = np.sqrt(x * x + y * y)
    vert = (1 - P["beta_disk"]) / np.cosh(z / P["h1"]) ** 2 + P["beta_disk"] * np.exp(-np.abs(z) / P["h2"])
    vert0 = (1 - P["beta_disk"]) + P["beta_disk"]
    rad = np.exp(-(R - P["R0"]) / P["hR"]) * (R > P["Rhole"])
    return P["rho_disk_local"] * 1e9 * rad * vert / vert0

# ---- stellar lens mass function (Msun), for the calibration rate --------------------------------------------------
def stellar_mass_samples(rng, n):
    """Kroupa (2001) 0.01-1 Msun plus remnants of a 10 Gyr population (by number: WD 0.6 Msun, NS 1.35, BH 7)"""
    m = np.geomspace(0.01, 1.0, 4000)
    dn = np.where(m < 0.08, (m / 0.08) ** -0.3, np.where(m < 0.5, (m / 0.08) ** -1.3, (0.5 / 0.08) ** -1.3 * (m / 0.5) ** -2.3))
    w = dn * m                                           # per dlog m
    # stars born with 1-8 Msun are remnants now: number per unit with the same IMF slope
    mb = np.geomspace(1.0, 100.0, 2000); dnb = (0.5 / 0.08) ** -1.3 * (mb / 0.5) ** -2.3; wb = dnb * mb
    nb = np.trapezoid(wb, np.log(mb)); n_wd = np.trapezoid(wb[mb < 8], np.log(mb[mb < 8])); n_ns = np.trapezoid(wb[(mb >= 8) & (mb < 20)], np.log(mb[(mb >= 8) & (mb < 20)]))
    n_bh = nb - n_wd - n_ns; ns = np.trapezoid(w, np.log(m))
    tot = ns + nb
    k = rng.random(n)
    out = np.empty(n)
    ps = k < ns / tot
    cdf = np.cumsum(w); cdf /= cdf[-1]
    out[ps] = np.interp(rng.random(ps.sum()), cdf, m)
    rem = ~ps; r2 = rng.random(rem.sum()) * nb
    out[rem] = np.where(r2 < n_wd, 0.6, np.where(r2 < n_wd + n_ns, 1.35, 7.0))
    return out

_MMS = []
def mean_mass_star(rng=None):
    if not _MMS:
        _MMS.append(float(stellar_mass_samples(np.random.default_rng(1), 400000).mean()))
    return _MMS[0]

# ---- velocities: transverse components (along l, along b) -----------------------------------------------------------
def vsun_transverse(P):
    l, b = np.radians(P["l_deg"]), np.radians(P["b_deg"])
    U, V, W = P["vsun"]
    el = np.array([-np.sin(l), np.cos(l), 0.0]); eb = np.array([-np.sin(b) * np.cos(l), -np.sin(b) * np.sin(l), np.cos(b)])
    v = np.array([U, V, W]); return float(v @ el), float(v @ eb)

def sample_vperp(P, rng, n, x, lens, D):
    """relative transverse velocity of the lens with respect to the observer-source line, km/s; x = D_L / D_S"""
    vo_l, vo_b = vsun_transverse(P)
    vs_l = rng.normal(0, P["sigma_bar"], n); vs_b = rng.normal(0, P["sigma_bar"], n)
    if lens == "DM":
        vl_l = rng.normal(0, P["sigma_dm"], n); vl_b = rng.normal(0, P["sigma_dm"], n)
    else:                                                    # stars and FFPs: bar or disk member, by local density
        pb = rho_bar(P, D); pd = rho_disk(P, D); inbar = rng.random(n) < pb / (pb + pd + 1e-300)
        sd_l, sd_b = P["sigma_disk"]
        # disk rotation projected on the l direction: v_rot * cos(angle); near the line to the GC the disk rotation is
        # mostly transverse for the near disk, approximate by the full v_rot (the error is a few per cent for D < 6 kpc)
        vl_l = np.where(inbar, rng.normal(0, P["sigma_bar"], n), P["vrot_disk"] + rng.normal(0, sd_l, n))
        vl_b = np.where(inbar, rng.normal(0, P["sigma_bar"], n), rng.normal(0, sd_b, n))
    vl = vl_l - (1 - x) * vo_l - x * vs_l; vb = vl_b - (1 - x) * vo_b - x * vs_b
    return np.hypot(vl, vb)

# ---- event sample and detection -------------------------------------------------------------------------------------
_TAB = None
def table():
    global _TAB
    if _TAB is None:
        import os
        _TAB = FSTable(path=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tables", "fs_table.npz"))
    return _TAB

def u_threshold(rho, athr, w_cap):
    """u at which the (capped) excess falls to athr; 0 if never reached"""
    T = table()
    peak = np.minimum(T.excess(np.full_like(rho, 1e-4), rho), w_cap)
    lo = np.full_like(rho, 1e-4); hi = rho + 40.0
    for _ in range(50):
        mid = np.sqrt(lo * hi)
        f = np.minimum(T.excess(mid, rho), w_cap) > athr
        lo = np.where(f, mid, lo); hi = np.where(f, hi, mid)
    return np.where(peak > athr, lo, 0.0)

def simulate(M_list, lens="DM", P=None, sources=None, n=200000, seed=7, M_star_samples=None, return_events=False):
    """For each lens mass M (Msun): detected event rate per source per year (f = 1 for DM; per lens of mass M per star
    for FFP when combined with the planet number) summed over source classes, weighted by the class numbers.
    Returns dict with N_det (expected detections over the survey), rate_all (all events with u0 < 1, per source per yr,
    point-source definition) and optional event lists."""
    P = dict(PARAMS if P is None else P); S = SOURCES if sources is None else sources
    rng = np.random.default_rng(seed)
    T = table()
    out = dict(M=np.atleast_1d(M_list).astype(float), N_det=[], N_det_class=[], rate_u1=[], events=[])
    dt = P["DT_MIN"] * 60.0
    Ttot = P["T_SEASON"] * P["N_SEASON"] * DAY
    for M in out["M"]:
        Ndet_cls = []; rate_u1 = 0.0; evs = []
        for cls in S:
            # source distance and lens distance (uniform proposal in x)
            Dgrid = np.linspace(4.0, 12.0, 801); ws = rho_bar(P, Dgrid) * Dgrid ** 2; cdf = np.cumsum(ws); cdf /= cdf[-1]
            DS = np.interp(rng.random(n), cdf, Dgrid)
            x = rng.uniform(1e-4, 1.0, n); DL = x * DS
            if lens == "DM":
                nL = rho_dm(P, DL) / M                                   # per kpc^3
                Ml = np.full(n, M)
            elif lens == "STAR":
                Ml = stellar_mass_samples(rng, n) if M_star_samples is None else M_star_samples
                nL = (rho_bar(P, DL) + rho_disk(P, DL)) / mean_mass_star()   # stars per kpc^3
            elif lens == "FFP":
                Ml = np.full(n, M)
                nL = (rho_bar(P, DL) + rho_disk(P, DL)) / mean_mass_star()   # one planet of mass M per star
            RE = np.sqrt(4 * G * Ml * MSUN / C ** 2 * DS * KPC * x * (1 - x))  # cm
            v = sample_vperp(P, rng, n, x, lens, DL) * 1e5                      # cm/s
            tE = RE / v                                                         # s
            rho = (cls["R"] * RSUN) * x / RE
            w_wave = 4 * G * Ml * MSUN / C ** 3 * (2 * np.pi * C / (P["LAMBDA_UM"] * 1e-4))
            cap = wave_factor(w_wave) - 1.0
            athr = P["N_SIG"] * cls["sigma"] / cls["fs"]
            uthr = u_threshold(rho, athr, cap)
            umax = np.maximum(uthr, 1.0)
            # rate weight per source per second: D_S dx n_L 2 umax R_E v  (n_L per cm^3)
            wgt = DS * KPC * nL / KPC ** 3 * 2 * umax * RE * v / n
            rate_u1 += cls["N"] * float(np.sum(wgt / umax)) * YR      # u0 < 1 events (per year, all sources of the class)
            u0 = rng.random(n) * umax
            ok = u0 < uthr
            thalf = tE * np.sqrt(np.maximum(uthr ** 2 - u0 ** 2, 0.0))
            # peak time uniform in a season; points above threshold inside the season
            t0 = rng.random(n) * P["T_SEASON"] * DAY
            a = np.maximum(t0 - thalf, 0.0); bnd = np.minimum(t0 + thalf, P["T_SEASON"] * DAY)
            npts = np.floor((bnd - a) / dt + rng.random(n))
            ok &= npts >= P["N_CONSEC"]
            # Delta chi^2 by quadrature in s = t / t_E over the observed window
            idx = np.nonzero(ok)[0]
            dchi = np.zeros(n)
            if idx.size:
                s_lo = (0.0 - t0[idx]) / tE[idx]; s_hi = (P["T_SEASON"] * DAY - t0[idx]) / tE[idx]
                s_lim = np.sqrt(np.maximum((3 * uthr[idx] + 3) ** 2 - u0[idx] ** 2, 1e-12))
                s_lo = np.maximum(s_lo, -s_lim); s_hi = np.minimum(s_hi, s_lim)
                q = np.linspace(0, 1, 161)
                for chunk in np.array_split(np.arange(idx.size), max(1, idx.size // 8000)):
                    ii = idx[chunk]
                    s = s_lo[chunk, None] + (s_hi[chunk] - s_lo[chunk])[:, None] * q[None, :]
                    u = np.sqrt(u0[ii, None] ** 2 + s ** 2)
                    ex = np.minimum(T.excess(u, rho[ii, None]), cap[ii, None]) * cls["fs"] / cls["sigma"]
                    dchi[ii] = np.trapezoid(ex ** 2, s, axis=1) * tE[ii] / dt
            ok &= dchi >= P["DCHI2_MIN"]
            rate_det = float(np.sum(wgt[ok])) * YR
            Ndet_cls.append(cls["N"] * rate_det * Ttot / YR)
            if return_events:
                evs.append(dict(cls=cls["name"], tE=tE[ok] / DAY, rho=rho[ok], DL=DL[ok], w=wgt[ok] * cls["N"] * Ttot, thetaE=(RE / (DL * KPC))[ok]))
        out["N_det"].append(sum(Ndet_cls)); out["N_det_class"].append(Ndet_cls); out["rate_u1"].append(rate_u1)
        out["events"].append(evs)
    out["N_det"] = np.array(out["N_det"]); out["rate_u1"] = np.array(out["rate_u1"])
    return out

if __name__ == "__main__":
    P = dict(PARAMS)
    print("mean stellar lens mass:", mean_mass_star())
    print("vsun transverse (l, b):", vsun_transverse(P))
    for D in (1, 2, 4, 6, 7, 7.5, 8, 8.5, 9):
        print(f"D = {D}: rho_DM NFW = {rho_dm(P, D) / 1e9:.4f} Msun/pc^3, bar = {rho_bar(P, D) / 1e9:.3f}, disk = {rho_disk(P, D) / 1e9:.4f}")
    Ms = [1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10]
    r = simulate(Ms, "DM", n=100000)
    for M, N, Nc in zip(r["M"], r["N_det"], r["N_det_class"]):
        print(f"M = {M:.0e}: N_det(f=1) = {N:.3g}   by class " + ", ".join(f"{x:.2g}" for x in Nc))
