"""Step 5. Sensitivity of the vacuum-energy scale to the other discrete data at N=4:
the flux n2 (allowed values 2/3, 2, 10/3, ...), the wall magnetic-energy coefficient,
and the tilt of the (t, s) winding lattice. All at the same relative detuning as the paper."""
import argparse

import numpy as np

from common import read_json, write_csv
from crit import critical, ds_point, rescale, track
from dsmodel import Params


def run_family(tag, make, values, x, g, eps, predict=None):
    """Follow the zero-energy vacuum along make(t), t in values, then step to the dS side.
    predict(x, g, t_old, t_new) gives a starting guess; default is linear extrapolation."""
    rows, hist = [], []
    for t in values:
        if hist:
            t0, x0, g0 = hist[-1]
            if predict is not None:
                xp, gp = predict(x0, g0, t0, t)
            elif len(hist) >= 2:
                tm, xm, gm = hist[-2]
                f = (t - t0) / (t0 - tm)
                xp, gp = x0 + f * (x0 - xm), g0 * (g0 / gm) ** f
            else:
                xp, gp = x0, g0
            res = critical(make(t), xp, gp)
            if res is None or res[2][0] <= 0:
                res = track(make, t0, t, x0, g0)
            x, g, _ = res
        hist.append((t, np.array(x, float), float(g)))
        xe, ie = ds_point(make(t), x, g * (1 + eps))
        rows.append(dict(family=tag, value=float(t), g_eff_star=float(g), lam=ie["lam"],
                         stable=bool(ie["ok"] and ie["hess_min"] > 0)))
        print("%-5s %.5f  g*=%.2f  Lambda=%.4e  stable=%s" % (tag, t, g, ie["lam"], rows[-1]["stable"]), flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="skip the slow tilt family")
    a = ap.parse_args()
    cr = read_json("critical_ref.json")
    x0, g0 = np.array(cr["x"]), cr["g_eff_star"]
    eps = 79966.0 / g0 - 1
    rows = []
    rows += run_family("n2", lambda t: Params(n2=t), [2 / 3, 2.0, 10 / 3], x0, g0, eps,
                       predict=lambda x, g, a_, b_: rescale(x, g, t=b_ / a_))
    rows += run_family("wall", lambda t: Params(wall=t), [1.0, 0.5, 0.25], x0, g0, eps,
                       predict=lambda x, g, a_, b_: rescale(x, g, w=b_ / a_))
    if not a.quick:
        tilts = [5 / 6, 0.832, 0.830, 0.827, 0.823, 0.818, 0.812, 0.806, 0.800]
        rows += run_family("tilt", lambda t: Params(tilt=t), tilts, x0, g0, eps)
    write_csv("sensitivity.csv", rows, ["family", "value", "g_eff_star", "lam", "stable"])
    by = lambda tag: [r for r in rows if r["family"] == tag]
    n2 = by("n2")
    print("exponent of Lambda in n2 (2/3 -> 2): %.2f (expected 14)" % (np.log(n2[1]["lam"] / n2[0]["lam"]) / np.log(3)))
    w = by("wall")
    print("exponent of Lambda in the wall coefficient (1 -> 0.5): %.2f (expected 7)"
          % (np.log(w[1]["lam"] / w[0]["lam"]) / np.log(0.5)))
    t = by("tilt")
    if t:
        print("tilt %.4f -> %.3f (%.1f%%) multiplies Lambda by %.0f"
              % (t[0]["value"], t[-1]["value"], 100 * (t[-1]["value"] / t[0]["value"] - 1), t[-1]["lam"] / t[0]["lam"]))


if __name__ == "__main__":
    main()
