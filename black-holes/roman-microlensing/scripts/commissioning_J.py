#!/usr/bin/env python3
"""Order-of-magnitude reach of the Roman commissioning time series (Dataset J, PID 1054) for ultrashort events (11 Dec 2026).
Run 2 (29-30 Sep 2026, guided): 8.26 h, ~11 F146 visits per field (2-5 back-to-back exposures each), six fields of
the GBTDS footprint.  Modelled as one 'season' of 8.26 h with a visit every 45 min, per-visit precision equal to the
single-exposure value of the full survey (stacking sqrt(2-5) gain offset by the pre-final-focus PSF), the same sources.
Two detection rules: strict (6 consecutive visits > 3 sigma, Delta chi^2 > 300) and loose (4 visits, Delta chi^2 > 100).
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import roman_rate as R
from forecast import SOURCES
P = dict(R.PARAMS); P.update(T_SEASON=8.26 / 24, N_SEASON=1, DT_MIN=45.0)
Ms = [1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3]
for tag, nc, dchi in (("strict", 6, 300.0), ("loose", 4, 100.0)):
    P.update(N_CONSEC=nc, DCHI2_MIN=dchi)
    r = R.simulate(Ms, "DM", P=P, sources=SOURCES, n=30000, seed=21)
    print(tag + ": " + "; ".join(f"M={M:.0e}: N(f=1)={N:.3g}, f95={3 / max(N, 1e-9):.2g}" for M, N in zip(r["M"], r["N_det"])), flush=True)
