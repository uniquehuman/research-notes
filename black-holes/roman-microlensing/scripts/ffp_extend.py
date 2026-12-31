#!/usr/bin/env python3
"""Free-floating planets below the Sumi et al. 2023 range (0.01-0.33 Earth masses), for the pessimistic background:
the Sumi power law dN/dlog10 M = 2.18 (M / 8 M_E)^-0.96 extrapolated down to 0.01 M_E (about 5 more planets per star)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import roman_rate as R
from forecast import SOURCES, MEARTH
TAB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tables")
Mx = np.geomspace(0.01 * MEARTH, 0.33 * MEARTH, 9)[:-1]
r = R.simulate(Mx, "FFP", P=dict(R.PARAMS), sources=SOURCES, n=60000, seed=15, return_events=True)
out = {"ffpx_M": Mx, "ffpx_Ndet_one_per_star": r["N_det"]}
for i in range(Mx.size):
    out[f"ffpx_{i}_tE"] = np.concatenate([e["tE"] for e in r["events"][i]]); out[f"ffpx_{i}_w"] = np.concatenate([e["w"] for e in r["events"][i]])
np.savez(os.path.join(TAB, "roman_forecast_ffpx.npz"), **out)
print("one FFP per star:", ", ".join(f"{m / MEARTH:.3f} M_E: {n:.3g}" for m, n in zip(Mx, r["N_det"])))
