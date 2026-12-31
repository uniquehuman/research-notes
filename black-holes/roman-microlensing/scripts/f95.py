#!/usr/bin/env python3
"""Roman 95 % sensitivity to compact dark matter from the event samples of forecast.py (11 Dec 2026).

Signal: PBH events of one mass at f = 1, binned in t_E.  Backgrounds binned the same way:
  * free-floating planets with the Sumi et al. 2023 (AJ 166, 108; MOA-II 9 yr) mass function
        dN / dlog10 M = Z (M / 8 M_E)^-alpha per star, Z = 2.18, alpha = 0.96, 0.33-6660 M_E  (about 21 per star)
  * stellar lenses (bar + disk, Kroupa + remnants) for t_E above about a day.
Limits (one-sided 95 %):
  nobg   : 3 / N_signal (no background, no candidate events)
  stat   : sum_i f^2 S_i^2 / B_i = 2.71 (backgrounds known exactly, Poisson only), not below the nobg value
  sys30  : sum_i f^2 S_i^2 / (B_i + (0.3 B_i)^2) = 2.71 (30 % uncertainty per t_E bin on the backgrounds)
t_E alone is used; finite-source theta_E and parallax would separate the populations further (not modelled).
Writes ../tables/roman_f95.csv with columns M_Msun, f95_<limit>_<halo>.
"""
import csv, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); TAB = os.path.join(HERE, "..", "tables")
MEARTH = 3.003e-6
Z_FFP, ALPHA_FFP = 2.18, 0.96

def main():
    z = np.load(os.path.join(TAB, "roman_forecast_events.npz"))
    Ms = z["Ms"]; Mf = z["ffp_M"]
    bins = np.geomspace(1e-3, 3e3, 61)                      # t_E in days
    # FFP background
    dlog = np.gradient(np.log10(Mf))
    B_ffp = np.zeros(bins.size - 1)
    for i, M in enumerate(Mf):
        nper = Z_FFP * (M / (8 * MEARTH)) ** (-ALPHA_FFP) * dlog[i]
        h, _ = np.histogram(z[f"ffp_{i}_tE"], bins, weights=z[f"ffp_{i}_w"]); B_ffp += nper * h
    B_star, _ = np.histogram(z["star_tE"], bins, weights=z["star_w"])
    B = B_ffp + B_star
    # pessimistic: the Sumi power law extrapolated to 0.01 M_E (ffp_extend.py)
    Bx = B.copy()
    px = os.path.join(TAB, "roman_forecast_ffpx.npz")
    if os.path.exists(px):
        zx = np.load(px); Mx = zx["ffpx_M"]; dlx = np.log10(Mx[1] / Mx[0])
        for i, M in enumerate(Mx):
            nper = Z_FFP * (M / (8 * MEARTH)) ** (-ALPHA_FFP) * dlx
            h, _ = np.histogram(zx[f"ffpx_{i}_tE"], bins, weights=zx[f"ffpx_{i}_w"]); Bx += nper * h
        print(f"extra FFP events below 0.33 M_E (extrapolated): {Bx.sum() - B.sum():.0f}")
    print(f"FFP background events (Sumi+2023 MF): {B_ffp.sum():.0f}; stellar-lens events: {B_star.sum():.0f}")
    rows = []
    for i, M in enumerate(Ms):
        row = dict(M_Msun=M, M_g=M * 1.989e33)
        for halo in ("NFW", "cored"):
            S, _ = np.histogram(z[f"{halo}_{i}_tE"], bins, weights=z[f"{halo}_{i}_w"])
            N = S.sum()
            nobg = 3.0 / N if N > 0 else np.inf
            row[f"N_f1_{halo}"] = N
            row[f"f95_nobg_{halo}"] = nobg
            for tag, kap, BB in (("stat", 0.0, B), ("sys30", 0.3, B), ("sys30x", 0.3, Bx)):
                var = BB + (kap * BB) ** 2
                m = S > 0
                q = np.sum(S[m] ** 2 / np.maximum(var[m], 1e-12))
                f = np.sqrt(2.71 / q) if q > 0 else np.inf
                row[f"f95_{tag}_{halo}"] = max(f, nobg)
            tE = z[f"{halo}_{i}_tE"]; w = z[f"{halo}_{i}_w"]
            if tE.size:
                o = np.argsort(tE); c = np.cumsum(w[o]) / w.sum()
                row[f"tE_med_h_{halo}"] = 24 * tE[o][np.searchsorted(c, 0.5)]
        rows.append(row)
    with open(os.path.join(TAB, "roman_f95.csv"), "w", newline="") as f:
        keys = list(dict.fromkeys(k for r in rows for k in r)); wr = csv.DictWriter(f, fieldnames=keys, restval="nan"); wr.writeheader(); wr.writerows(rows)
    for r in rows[8::2]:
        print(f"M = {r['M_Msun']:.1e} Msun: N(f=1) NFW {r['N_f1_NFW']:.3g}, cored {r['N_f1_cored']:.3g}; f95 nobg {r['f95_nobg_NFW']:.2e}, "
              f"stat {r['f95_stat_NFW']:.2e}, sys30 {r['f95_sys30_NFW']:.2e}, sys30x {r['f95_sys30x_NFW']:.2e} (NFW); sys30 cored {r['f95_sys30_cored']:.2e}; median t_E {r.get('tE_med_h_NFW', np.nan):.3g} h")

if __name__ == "__main__":
    main()
