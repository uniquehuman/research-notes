#!/usr/bin/env python3
"""Per-T_RH summary of a pzeta_limits_*.csv table (robust minimum, band lower end, f = 1 value, RD reference)."""
import csv, sys
import numpy as np
def fl(x):
    try: return float(x)
    except ValueError: return np.nan
path, curve = sys.argv[1], sys.argv[2]
r = [x for x in csv.DictReader(open(path)) if x["curve"] == curve]
for T in sorted(set(float(x["T_RH"]) for x in r)):
    sel = [x for x in r if float(x["T_RH"]) == T and np.isfinite(fl(x["P_robust"]))]
    if not sel:
        print(f"T={T:g}: none"); continue
    g = lambda c: np.array([fl(x[c]) for x in sel])
    M, P, lo, k, f = g("M_Msun"), g("P_robust"), g("P_band_lo"), g("k"), g("f_max"); i = np.argmin(P)
    print(f"T={T:g}: M {M.min():.1e}-{M.max():.1e}, k {k.min():.1e}-{k.max():.1e}; robust min {P.min():.2e} at M={M[i]:.1e} (f={f[i]:.1e}); band lo min {np.nanmin(lo):.1e}; RD {np.nanmin(g('P_RD')):.4f}")
