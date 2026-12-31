#!/usr/bin/env python3
"""Roman GBTDS forecast for compact dark matter (11 Dec 2026).  Uses roman_rate.simulate.

Survey (ROTAC final report, arXiv:2505.10574; roman-docs GBTDS page of 18 Nov 2026): 1.7 deg^2 (5 fields + GC field),
6 high-cadence seasons x 70.5 d, F146 every 12.1 min (66.9 s exposures, S/N ~ 100 at F146 = 21.2 AB).
Sources (Penny et al. 2019, Table 2, 1.96 deg^2: W149 < 21: 3.8e7, < 23: 1.1e8, < 25: 2.4e8; scaled by 1.7/1.96) in four
classes with radii from the bulge colour-magnitude relation (distance modulus 14.5, A_H ~ 1.2, AB-Vega ~ 1.2) and
per-epoch precision 1 % at 21.15 rising as 10^{0.3 (m - 21.15)} (between photon- and background-limited).

Steps
  1 calibration: stellar lenses (all events with u0 < 1; detected) vs ~27,000 |u0| < 1 events of Penny et al. 2019
    (renormalised ~1.4x lower by ROTAC) -- an order-of-magnitude check of the Galactic model and source counts;
  2 calibration: one free-floating planet per star at 0.1 and 1 Earth mass vs ROTAC (8.7, 38.4) and Johnson et al. 2020
    (17.9, 88.3) -- a check of the detection model;
  3 PBH dark matter, f = 1: expected detections N(M) for an NFW and a cored halo; f_95 = 3 / N (no background) and with a
    free-floating-planet background (Sumi et al. 2023 mass function) in t_E bins, known exactly or to 30 % per bin.
Outputs: ../tables/roman_forecast.csv, ../tables/roman_forecast_events.npz
"""
import csv, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import roman_rate as R

HERE = os.path.dirname(os.path.abspath(__file__)); TAB = os.path.join(HERE, "..", "tables")
MEARTH = 3.003e-6
SCALE = 1.7 / 1.96

def sigma_of_m(m):
    return np.sqrt(0.002 ** 2 + (0.01 * 10 ** (0.3 * (m - 21.15))) ** 2)

SOURCES = [
    dict(name="giants W149<18", R=10.0, sigma=0.004, N=3.0e6 * SCALE, fs=1.0),
    dict(name="turnoff/subgiants 18-21", R=1.5, sigma=float(sigma_of_m(20.0)), N=(3.8e7 - 3.0e6) * SCALE, fs=1.0),
    dict(name="upper MS 21-23", R=0.8, sigma=float(sigma_of_m(22.0)), N=(1.1e8 - 3.8e7) * SCALE, fs=0.8),
    dict(name="lower MS 23-25", R=0.5, sigma=float(sigma_of_m(24.0)), N=(2.4e8 - 1.1e8) * SCALE, fs=0.6),
]

def main(n=60000, quick=False):
    t0 = time.time()
    for s in SOURCES:
        print(f"source class {s['name']}: N = {s['N']:.2e}, R = {s['R']} Rsun, sigma = {s['sigma']:.4f}, fs = {s['fs']}")
    P = dict(R.PARAMS)
    # 1 stellar lenses
    st = R.simulate([1.0], "STAR", P=P, sources=SOURCES, n=n, seed=11, return_events=True)
    T = P["T_SEASON"] * P["N_SEASON"] / 365.25
    print(f"\n[1] stellar lenses: u0 < 1 events over the survey = {st['rate_u1'][0] * T:.3g} (Penny+2019 ~27,000 for 1.96 deg^2, "
          f"ROTAC renormalised ~ {27000 / 1.4 * SCALE:.3g} for 1.7 deg^2); detected = {st['N_det'][0]:.3g}   [{time.time() - t0:.0f} s]")
    # 2 free-floating planets, one per star
    ff = R.simulate([0.1 * MEARTH, MEARTH, 10 * MEARTH, 300 * MEARTH], "FFP", P=P, sources=SOURCES, n=n, seed=12)
    for M, N in zip(ff["M"], ff["N_det"]):
        print(f"[2] one FFP of {M / MEARTH:g} Earth masses per star: N_det = {N:.3g}")
    print("    (ROTAC adopted design: 8.7 at 0.1 and 38.4 at 1 Earth mass; Johnson+2020: 17.9 and 88.3)"); sys.stdout.flush()
    if quick:
        return
    # 3 PBH dark matter
    Ms = np.geomspace(1e-12, 1e2, 43)
    rows = []; ev = {}
    for halo in ("NFW", "cored"):
        P3 = dict(P); P3["halo"] = halo
        r = R.simulate(Ms, "DM", P=P3, sources=SOURCES, n=n, seed=13, return_events=True)
        for i, M in enumerate(Ms):
            rows.append(dict(halo=halo, M_Msun=M, M_g=M * 1.989e33, N_det_f1=r["N_det"][i], f95_nobg=3.0 / max(r["N_det"][i], 1e-300),
                             **{f"N_{c['name'].split()[0]}": r["N_det_class"][i][j] for j, c in enumerate(SOURCES)}))
            tE = np.concatenate([e["tE"] for e in r["events"][i]]) if r["events"][i] else np.array([])
            w = np.concatenate([e["w"] for e in r["events"][i]]) if r["events"][i] else np.array([])
            ev[f"{halo}_{i}_tE"] = tE; ev[f"{halo}_{i}_w"] = w
        print(f"[3] halo {halo} done [{time.time() - t0:.0f} s]"); sys.stdout.flush()
    # FFP background (Sumi et al. 2023): dN/dlog10 M per star = Z (M / 8 M_E)^-alpha, 0.33-6660 M_E
    Mf = np.geomspace(0.33 * MEARTH, 6660 * MEARTH, 25)
    rf = R.simulate(Mf, "FFP", P=P, sources=SOURCES, n=n, seed=14, return_events=True)
    for i, M in enumerate(Mf):
        ev[f"ffp_{i}_tE"] = np.concatenate([e["tE"] for e in rf["events"][i]]); ev[f"ffp_{i}_w"] = np.concatenate([e["w"] for e in rf["events"][i]])
    ev["star_tE"] = np.concatenate([e["tE"] for e in st["events"][0]]); ev["star_w"] = np.concatenate([e["w"] for e in st["events"][0]])
    ev["star_thetaE"] = np.concatenate([e["thetaE"] for e in st["events"][0]])
    ev["ffp_M"] = Mf; ev["ffp_Ndet_one_per_star"] = rf["N_det"]; ev["Ms"] = Ms
    np.savez(os.path.join(TAB, "roman_forecast_events.npz"), **ev)
    with open(os.path.join(TAB, "roman_forecast.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(f"written roman_forecast.csv and roman_forecast_events.npz [{time.time() - t0:.0f} s]")

if __name__ == "__main__":
    main(n=int(sys.argv[1]) if len(sys.argv) > 1 else 60000, quick=("--quick" in sys.argv))
