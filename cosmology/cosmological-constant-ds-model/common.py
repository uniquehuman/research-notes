"""Shared constants and small helpers for the scripts."""
import csv
import json
import os

import numpy as np

from dsmodel import PI

OUT = os.environ.get("DS_OUT", "out")
MPL_GEV = 2.435e18          # reduced Planck mass
LAMBDA_OBS = 7.0e-121       # observed Lambda / M4^2 (3 Omega_L H0^2 / M_pl^2), order of magnitude 1e-120
CORR_PPM = 279.0            # paper, sec. 5.5: bound on uncomputed corrections, ppm of the Casimir scale
ALLOW_PPM = 405.0           # paper, sec. 5.5: tolerance used for the finite well

# Published reference numbers (paper table / repository output) used as acceptance targets
PUBLISHED = dict(
    # section5/spectrum-output.txt of github.com/gbdl/ds-frontier (commit 17e778f), resummed evaluation
    lam=7.0187996348635e-35,
    lengths=[1682355.2487705797, 8276.3738133030092, 185.30660578764687, 122.61728456484012,
             1243.5217469873476, 93.236834625689127, 196.49177125100903],
    hess_over_E=[16.269368942828, 109.31155340829, 852.72139214336],
    H=4.8369410563783e-18,
    # section5/scales-output.txt (printed for the finite-sum fit; agrees with the resummed one to ~1e-7)
    inv_l11=5.1924415028454e-08, kx=1.9392498291955e-13,
    # section5/check_flux_steps.py: values in units of 1e-36, rounded to two decimals
    ladder={79864: 4.42, 79856: -1.15},
    step_up=4.55, step_low=5.57,
)


def ensure_out():
    os.makedirs(OUT, exist_ok=True)
    return OUT


def write_csv(name, rows, fields):
    path = os.path.join(ensure_out(), name)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (repr(float(r[k])) if isinstance(r[k], (float, np.floating)) else r[k]) for k in fields})
    return path


def write_json(name, obj):
    path = os.path.join(ensure_out(), name)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
    return path


def read_json(name):
    with open(os.path.join(OUT, name)) as f:
        return json.load(f)


def scales(x, info):
    """Physical scales in units of M4 and in GeV."""
    L = np.exp(np.array(x[:7]))
    M4 = info["M4"]
    lam = info["lam"]
    H = np.sqrt(abs(lam) / 3)
    kx = 2 * PI / L[0] / M4
    ky = 2 * PI / L[1] / M4
    return dict(inv_l11=1 / M4, kx=kx, ky=ky, H=H, kx_over_H=kx / H if H > 0 else float("inf"),
                M11_GeV=MPL_GEV / M4, kx_GeV=MPL_GEV * kx, ky_GeV=MPL_GEV * ky,
                shortest_half_winding=float(min(L[2:]) / 2))
