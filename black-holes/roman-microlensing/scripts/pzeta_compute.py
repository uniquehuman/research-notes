#!/usr/bin/env python3
"""P_zeta(k) upper limits in an early matter era from f_PBH(M) limits (current microlensing envelope, OGLE high-cadence,
HSC, and the Roman forecast), for a set of reheating temperatures (11 Dec 2026).

Usage: python3 pzeta_compute.py [--roman ../tables/roman_f95.csv] [--workers 3]
Writes ../tables/pzeta_limits.csv: T_RH, curve, M_g, D (gamma_M = 0.1), k [1/Mpc], f_GW [Hz], f_max, P_robust (gamma_M = 0.04
in both D and beta, step below e = 0.015, upper edges), P_band_lo/hi (q = 1/2, 1, 2; edges; gamma_M 0.04-0.2; C = 0.30),
P_fPBH1 (robust, f = 1) and P_RD (radiation-era reference for the same f_max).
"""
import argparse, csv, os, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

HERE = os.path.dirname(os.path.abspath(__file__)); TAB = os.path.join(HERE, "..", "tables")
# constraint tables, not copied here: git clone https://github.com/bradkav/PBHbounds (commit 96bc091), then PBHBOUNDS=<clone>/bounds
BOUNDS = os.environ.get("PBHBOUNDS", os.path.join(HERE, "..", "data_ext", "PBHbounds", "bounds"))
MSUN_G = 1.989e33
TRH_LIST = [0.004, 0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]
D_MIN = 30.0

def load_bound(name):
    rows = []
    for line in open(os.path.join(BOUNDS, name + ".txt"), encoding="utf-8", errors="replace"):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        try:
            rows.append([float(x) for x in s.replace(",", " ").split()[:2]])
        except ValueError:
            pass
    d = np.array(rows); d = d[np.argsort(d[:, 0])]
    return d[:, 0], d[:, 1]

def curves(roman_csv):
    out = {}
    for name in ("Microlensing", "OGLE-highcadence", "HSC"):
        m, f = load_bound(name); out[name] = (m, f)
    if roman_csv and os.path.exists(roman_csv):
        r = list(csv.DictReader(open(roman_csv)))
        for col in [c for c in r[0].keys() if c.startswith("f95_")]:
            m = np.array([float(x["M_Msun"]) for x in r]); f = np.array([float(x[col]) for x in r])
            ok = np.isfinite(f) & (f < 1e3)
            out["Roman_" + col[4:]] = (m[ok], f[ok])
    return out

def fmax_at(curve, M):
    m, f = curve
    if M < m.min() or M > m.max():
        return np.nan
    return float(np.exp(np.interp(np.log(M), np.log(m), np.log(f))))

def job(args):
    import pzeta_map as Z
    T, name, M, fmax = args
    Mg = M * MSUN_G
    res = dict(T_RH=T, curve=name, M_Msun=M, M_g=Mg, f_max=fmax)
    MH = Z.MH_RH_g(T)
    D01 = 0.1 * MH / Mg; D004 = 0.04 * MH / Mg
    res.update(D=D01, k=Z.k_peak(T, D01) if D01 > 0 else np.nan, f_GW=Z.f_gw(Z.k_peak(T, D01)))
    if not np.isfinite(fmax) or D004 < D_MIN:
        res.update(P_robust=np.nan, P_band_lo=np.nan, P_band_hi=np.nan, P_fPBH1=np.nan)
    else:
        fm = min(fmax, 1.0)
        res["P_robust"] = Z.P_limit(fm, T, D004, "robust", 0.04, 0.30)
        res["P_fPBH1"] = Z.P_limit(1.0, T, D004, "robust", 0.04, 0.30)
        vals = []
        for q in (0.5, 1.0, 2.0):
            for sd in ((0, 1) if D01 <= 1000 else (1,)):
                for g in (0.04, 0.2):
                    vals.append(Z.P_limit(fm, T, g * MH / Mg, "band", g, 0.30, q, sd))
        v = np.array(vals); v = v[np.isfinite(v)]
        res["P_band_lo"], res["P_band_hi"] = (v.min(), v.max()) if v.size else (np.nan, np.nan)
    try:
        res["P_RD"] = Z.P_RD(min(fmax, 1.0), Mg) if np.isfinite(fmax) else np.nan
    except Exception:
        res["P_RD"] = np.nan
    return res

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--roman", default=os.path.join(TAB, "roman_f95.csv"))
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--out", default=os.path.join(TAB, "pzeta_limits.csv"))
    ap.add_argument("--only", nargs="*", default=None, help="restrict to these curve names (prefix match)")
    a = ap.parse_args()
    C = curves(a.roman)
    if a.only:
        C = {k: v for k, v in C.items() if any(k.startswith(p) for p in a.only)}
    Ms = np.geomspace(1e-11, 1e2, 40)
    tasks = [(T, name, M, fmax_at(c, M)) for T in TRH_LIST for name, c in C.items() for M in Ms]
    tasks = [t for t in tasks if np.isfinite(t[3])]
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(job, tasks, chunksize=4))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"{len(rows)} rows -> {a.out}")

if __name__ == "__main__":
    main()
