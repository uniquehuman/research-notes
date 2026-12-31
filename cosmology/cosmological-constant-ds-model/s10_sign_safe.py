"""Step 10. Smallest Lambda whose sign survives the paper's 279 ppm estimate, over all 152 ladders at N=4.
The estimate was made in the paper only for |n1|<=2/3 and g_eff in [79964,79972]; carrying it over to other
ladders is an assumption, so the numbers for other n1 are conditional."""
import csv
import json
import multiprocessing as mp
import os

import numpy as np

from common import ALLOW_PPM, CORR_PPM, OUT, write_csv
from dsmodel import Model, Params


def ladder(r):
    n1, gs, x = r["n1"], r["g_eff_star"], np.array(r["x"])
    ge, out = r["g_eff"] + 8 * 3, []
    for _ in range(9):                                      # climb until the net energy passes 405 ppm
        x, i = Model(Params(n1=n1, geff=ge)).solve(x)
        if not i["ok"] or i["hess_min"] <= 0:
            break
        out.append((ge, i["lam"], 1e6 * i["frac"]))
        if out[-1][2] > ALLOW_PPM:
            break
        ge += 8
    res = dict(n1=n1, p1=r["p1"], p1p=r["p1p"])
    for tag, lim in (("279", CORR_PPM), ("405", ALLOW_PPM)):
        ok = [o for o in out if o[2] > lim]
        if ok:
            res["g_eff_" + tag], res["lam_" + tag], res["ppm_" + tag] = ok[0]
    res["first_ppm"] = out[0][2] if out else None
    return res


def main():
    with open(os.path.join(OUT, "flux_scan.json")) as f:
        rows = json.load(f)
    with mp.Pool(int(os.environ.get("JOBS", min(8, os.cpu_count() or 2)))) as pool:
        res = pool.map(ladder, rows, chunksize=4)
    assert all(r["first_ppm"] is None or r["first_ppm"] < CORR_PPM for r in res), "a rung below the start was skipped"
    keys = ["n1", "p1", "p1p", "g_eff_279", "lam_279", "ppm_279", "g_eff_405", "lam_405", "ppm_405"]
    write_csv("sign_safe.csv", [{k: r.get(k, "") for k in keys} for r in res], keys)
    pub = min(res, key=lambda r: abs(r["n1"] - 2 / 3))
    for tag in ("279", "405"):
        b = min((r for r in res if "lam_" + tag in r), key=lambda r: r["lam_" + tag])
        print("net > %s ppm: published ladder Lambda=%.3e (g_eff=%d, %.0f ppm); best of %d ladders %.3e at n1=%.3f, "
              "(p1,p1')=(%d,%d), g_eff=%d, %.0f ppm" % (tag, pub["lam_" + tag], pub["g_eff_" + tag], pub["ppm_" + tag], len(res),
                                                        b["lam_" + tag], b["n1"], b["p1"], b["p1p"], b["g_eff_" + tag], b["ppm_" + tag]))


if __name__ == "__main__":
    main()
