#!/usr/bin/env python3
"""Numbers of the microlensing note (11 Dec 2026), with the seven-column thresholds of pzeta_map.py.

Parts (all printed; tables written to ../tables/paper2_*.csv):
  map       masses, wavenumbers and SIGW frequencies of the simulated deadlines D = 100-1000 per T_RH
  summary   per T_RH: robust minimum over the masses, band lower end, f = 1 value, radiation-era reference, for the
            current envelope and the Roman curves (reads the pzeta_limits_*_7col.csv tables of pzeta_compute.py)
  leverage  P_zeta limit against the f_PBH limit at T_RH = 1 GeV for the step and the q-shapes, and the radiation era
  who       which peaks collapse on the microlensing limit (nu and e quantiles) for the step and q = 1
  emf       extended mass function: f_eff = [int psi / f_max dlnM]^-1 against the monochromatic f_max(gamma_M M_H)
  gstar     sensitivity of the radiation-era reference to the g_* factor in f = c beta (M/Msun)^-1/2
Usage: python3 paper2_numbers.py [part ...]
"""
import csv, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pzeta_map as Z                      # noqa: E402
import abundance_from_thresholds as A      # noqa: E402
from pzeta_compute import load_bound, fmax_at   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__)); TAB = os.path.join(HERE, "..", "tables")
MSUN = 1.989e33; MEARTH = 5.972e27
F_NOW, F_ROMAN, F_NOBG = 1.3e-3, 2.5e-4, 4.0e-6       # envelope at 1e-6-1e-5 Msun; Roman with FFP background; background-free
assert Z.NCOL == 7, "run with the seven-column model (unset PZ_COLUMNS)"


def fl(x):
    try:
        return float(x)
    except ValueError:
        return np.nan


def part_map():
    print("== map: D = 1000 ... 100, gamma_M = 0.1")
    rows = []
    for T in (0.004, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0):
        MH = Z.MH_RH_g(T)
        m_lo, m_hi = 0.1 * MH / 1000 / MSUN, 0.1 * MH / 100 / MSUN
        k_lo, k_hi = Z.k_peak(T, 100.0), Z.k_peak(T, 1000.0)
        rows.append(dict(T_RH=T, MH_g=MH, M_lo_Msun=m_lo, M_hi_Msun=m_hi, k_lo=k_lo, k_hi=k_hi, fGW_lo=Z.f_gw(k_lo), fGW_hi=Z.f_gw(k_hi)))
        print(f"  T = {T:g} GeV: M_H = {MH:.2e} g, M = {m_lo:.2e}-{m_hi:.2e} Msun, k = {k_lo:.2e}-{k_hi:.2e} /Mpc, f = {Z.f_gw(k_lo):.2e}-{Z.f_gw(k_hi):.2e} Hz")
    write("paper2_map.csv", rows)


def part_summary():
    print("== summary (seven columns)")
    out = []
    for path, curves in (("pzeta_limits_current_7col.csv", ["Microlensing"]),
                         ("pzeta_limits_roman_7col.csv", ["Roman_sys30x_NFW", "Roman_sys30x_cored", "Roman_nobg_NFW"])):
        r = list(csv.DictReader(open(os.path.join(TAB, path))))
        for c in curves:
            for T in sorted(set(float(x["T_RH"]) for x in r)):
                sel = [x for x in r if x["curve"] == c and float(x["T_RH"]) == T and np.isfinite(fl(x["P_robust"]))]
                if not sel:
                    continue
                g = lambda k: np.array([fl(x[k]) for x in sel])
                M, P, lo, k, f, P1, RD = g("M_Msun"), g("P_robust"), g("P_band_lo"), g("k"), g("f_max"), g("P_fPBH1"), g("P_RD")
                i = int(np.argmin(P))
                row = dict(curve=c, T_RH=T, M_min=M.min(), M_max=M.max(), k_min=k.min(), k_max=k.max(), P_robust_min=P[i], M_at_min=M[i],
                           k_at_min=k[i], f_at_min=f[i], P_band_lo_min=np.nanmin(lo), P_fPBH1_at_min=P1[i], P_RD_min=np.nanmin(RD), P_RD_max=np.nanmax(RD),
                           P_robust_edge_max=P.max())
                out.append(row)
                print(f"  {c:20s} T={T:<6g} M {M.min():.1e}-{M.max():.1e} k {k.min():.1e}-{k.max():.1e} | robust min {P[i]:.3e} at M={M[i]:.1e} "
                      f"(f={f[i]:.1e}, k={k[i]:.1e}); max over M {P.max():.1e}; band lo {np.nanmin(lo):.1e}; f=1 {P1[i]:.2e}; RD {np.nanmin(RD):.4f}-{np.nanmax(RD):.4f}")
    write("paper2_summary.csv", out)
    # Roman improvement of the robust minimum
    by = {(o["curve"], o["T_RH"]): o["P_robust_min"] for o in out}
    for T in sorted(set(o["T_RH"] for o in out)):
        now = by.get(("Microlensing", T))
        s = " ".join(f"{c.split('_', 1)[1]} {now / by[(c, T)]:.3f}" for c in ("Roman_sys30x_NFW", "Roman_sys30x_cored", "Roman_nobg_NFW") if (c, T) in by)
        print(f"  T={T:g}: now/Roman  {s}")


def part_leverage():
    print("== leverage at T_RH = 1 GeV")
    T = 1.0; fs = np.geomspace(1e-6, 1.0, 25)
    cases = [("step, D=1e3", lambda f: Z.P_limit(f, T, 1e3, "robust", 0.04, 0.30)),
             ("step, D=1e4", lambda f: Z.P_limit(f, T, 1e4, "robust", 0.04, 0.30)),
             ("q=1/2, D=inf", lambda f: Z.P_limit(f, T, float("inf"), "band", 1.0, 0.30, 0.5, 1)),
             ("q=1, D=inf", lambda f: Z.P_limit(f, T, float("inf"), "band", 1.0, 0.30, 1.0, 1)),
             ("q=2, D=inf", lambda f: Z.P_limit(f, T, float("inf"), "band", 1.0, 0.30, 2.0, 1)),
             ("q=1, D=300", lambda f: Z.P_limit(f, T, 300.0, "band", 0.1, 0.30, 1.0, 1)),
             ("q=1, D=1e3", lambda f: Z.P_limit(f, T, 1e3, "band", 0.1, 0.30, 1.0, 1)),
             ("RD", lambda f: Z.P_RD(f, 1e-6 * MSUN))]
    rows = []
    for lab, fn in cases:
        p = np.array([fn(f) for f in fs])
        pn, pr, pb = fn(F_NOW), fn(F_ROMAN), fn(F_NOBG)
        rows.append(dict(case=lab, P_now=pn, P_roman=pr, P_nobg=pb, **{f"f={x:.3e}": y for x, y in zip(fs, p)}))
        print(f"  {lab:14s} P(f=1) {p[-1]:.2e}; now {pn:.3e}, Roman {pr:.3e} (x{pn / pr:.2f}), no bg {pb:.3e} (x{pn / pb:.2f}); "
              f"slope dlnP/dlnf at 1e-3: {np.gradient(np.log(p), np.log(fs))[np.argmin(abs(fs - 1e-3))]:.3f}")
    write("paper2_leverage_1GeV.csv", rows)


def quantiles(th, s):
    w2 = A.W_NU[:, None] * A.PE * ((A.NU_GRID[:, None] * s) > th[None, :])
    wn = np.trapezoid(w2, A.E_GRID, axis=1); cn = np.cumsum(wn) / wn.sum()
    de = np.gradient(A.E_GRID); we = np.trapezoid(w2, A.NU_GRID, axis=0) * de; ce = np.cumsum(we) / we.sum()
    g = lambda c, x, p: x[np.searchsorted(c, p)]
    return [g(cn, A.NU_GRID, p) for p in (0.1, 0.5, 0.9)] + [g(ce, A.E_GRID, p) for p in (0.1, 0.5, 0.9)] + [float(we[A.E_GRID < Z.E_LOW].sum() / we.sum())]


def part_who():
    print("== which peaks collapse at T_RH = 1 GeV (upper edges, C = 0.30, gamma_M = 0.1)")
    T = 1.0; rows = []
    for D in (300.0, 1e3, 1e4):
        for lab, th in (("step", Z.th_robust(D)), ("q=1", Z.th_band(D, 1, 1.0)), ("q=1/2", Z.th_band(D, 1, 0.5))):
            for fname, f in (("now", F_NOW), ("Roman", F_ROMAN)):
                s = A.sigma_for_beta(f / (1.7e9 * T), (lambda e, th=th: th), 0.30, 0.1)
                q = quantiles(th, s)
                rows.append(dict(D=D, shape=lab, f=f, P=s * s, nu10=q[0], nu50=q[1], nu90=q[2], e10=q[3], e50=q[4], e90=q[5], frac_below_Elow=q[6]))
                print(f"  D={D:<6g} {lab:5s} {fname:5s} P={s * s:.3e}  nu {q[0]:.2f}/{q[1]:.2f}/{q[2]:.2f}  e {q[3]:.4f}/{q[4]:.4f}/{q[5]:.4f}  below e={Z.E_LOW}: {q[6]:.2f}")
    write("paper2_who_1GeV.csv", rows)


def part_emf():
    print("== extended mass function (log-normal in M/M_H: median 0.089, sigma_ln 1.17 = 10-90 % of 0.02-0.4)")
    env = load_bound("Microlensing")
    med, sl = np.sqrt(0.02 * 0.4), np.log(0.4 / 0.02) / (2 * 1.2816)
    x = np.linspace(-4, 4, 161); w = np.exp(-x * x / 2); w /= np.trapezoid(w, x)
    rows = []
    for T in (0.01, 1.0, 10.0):
        MH = Z.MH_RH_g(T)
        for D in np.geomspace(100, 1e5, 13):
            MHe = MH / D                                       # horizon mass at entry [g]
            fm = fmax_at(env, 0.04 * MHe / MSUN)               # monochromatic: the robust mass gamma_M = 0.04
            Ms = med * MHe * np.exp(sl * x) / MSUN
            inv = np.array([1.0 / fmax_at(env, m) if np.isfinite(fmax_at(env, m)) else np.nan for m in Ms])
            if not np.all(np.isfinite(inv)) or not np.isfinite(fm):
                continue
            fe = 1.0 / np.trapezoid(w * inv, x)
            Dr = 0.04 * MH / (0.04 * MHe)                      # = D
            p1, p2 = Z.P_limit(min(fm, 1), T, Dr, "robust", 0.04, 0.30), Z.P_limit(min(fe, 1), T, Dr, "robust", 0.04, 0.30)
            rows.append(dict(T_RH=T, D=D, M_mono_Msun=0.04 * MHe / MSUN, f_mono=fm, f_eff=fe, P_mono=p1, P_emf=p2))
            print(f"  T={T:<5g} D={D:8.0f} M={0.04 * MHe / MSUN:.1e}: f_mono {fm:.2e}, f_eff {fe:.2e} ({fe / fm:.2f}); P {p1:.3e} -> {p2:.3e} ({p2 / p1:.3f})")
    write("paper2_emf.csv", rows)


def part_gstar():
    print("== radiation-era reference: prefactor 1.84e8 (g*=106.75) ... 3.26e8 (g*=10.75) instead of 2.4e8")
    for f in (1e-3, 1.0):
        for M in (1e-8, 1e-5, 1.0):
            base = Z.P_RD(f, M * MSUN)
            alt = [Z.P_RD(f * 2.4 / c, M * MSUN) for c in (1.84, 3.26)]
            print(f"  f={f:g}, M={M:g}: P_RD {base:.4f}; {alt[0]:.4f} / {alt[1]:.4f} ({max(abs(a / base - 1) for a in alt) * 100:.2f} %)")


def write(name, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(TAB, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, restval="nan"); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    parts = sys.argv[1:] or ["map", "summary", "leverage", "who", "emf", "gstar"]
    for p in parts:
        globals()["part_" + p]()
