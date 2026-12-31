"""Step 9. Checks of step 8 that do not use its reduction:
 a) full 11-field critical vacua and dS minima (dsmodel.py, Ewald sum) at quantised n1, n2, g;
 b) a second multi-start search aimed at very short W (commensurate tilts), for missed branches;
 c) statistics of the lowest rungs of the 152 ladders at N=4 (task 5 of the note)."""
import csv
import multiprocessing as mp
import os

import numpy as np

from common import MPL_GEV, OUT, read_json, write_csv, write_json
from crit import critical, ds_point, step8
from dsmodel import Params
from s8_twist_table import finish, fr, reduced_hessian, shape

CASES = [(4, "1/6"), (4, "5/6"), (8, "1/3"), (12, "1/2"), (16, "2/3"), (24, "1")]


def full(case):
    N, dl = case
    with open(os.path.join(OUT, "twist_true.csv")) as f:
        r = [q for q in csv.DictReader(f) if int(q["N"]) == N and q["delta"] == dl and q["lam"]]
    r = min(r, key=lambda q: float(q["lam"]))
    d, n2, w, c0 = fr(dl), fr(r["n2"]), fr(r["wall"]), -32.0 / N
    # quantised n1: same offset class as n2, spacing 2*n2 (p, p' in 4 + 8Z)
    n1 = n2 + 2 * n2 * round((float(r["n1"]) - n2) / (2 * n2))
    phi, br = float(r["phi"]), read_json("twist_branches.json")
    key = min(br, key=lambda k: abs(float(k) - d))
    y = min((b for b in br[key] if b[2] > 0 and abs(b[0] - phi) < 1e-9),
            key=lambda b: finish(d, phi, np.array(b[1]), n2, w, N / abs(c0))["lam_per_eps"])[1]
    s = finish(d, phi, np.array(y), n2, w, N / abs(c0))
    x0 = np.r_[np.log(s["L"]), np.zeros(4)]
    p0 = Params(N=N, c0=c0, n1=s["n1"], n2=n2, geff=s["g"], tilt=1 - d, wall=w)
    res = critical(p0, x0, s["g"])
    if res is None:
        return dict(N=N, delta=dl, ok=False)
    red = abs(res[1] / s["g"] - 1)
    x, g = res[0], res[1]
    for t in np.linspace(0, 1, 9)[1:]:                      # move n1 to the quantised value
        nx = critical(p0.copy(n1=s["n1"] + t * (n1 - s["n1"])), x, g)
        if nx is None:
            return dict(N=N, delta=dl, ok=False)
        x, g, ev = nx
    p = p0.copy(n1=n1)
    eps = 79966.0 / read_json("critical_ref.json")["g_eff_star"] - 1
    xe, ie = ds_point(p, x, g * (1 + eps))
    return dict(N=N, delta=dl, ok=bool(ie["ok"]), n1=n1, n2=n2, wall=w, tilt=1 - d, g_star=g, reduction_err=red,
                lam=ie["lam"], net_ppm=1e6 * ie["frac"], hess_min=ie["hess_min"], step8=float(step8(x, p.copy(geff=g))),
                M11_GeV=MPL_GEV / ie["M4"], shortest=float(min(np.exp(xe[2:7]))))


def wide(task):
    """Extra multi-start with W up to ~50 times shorter than the other lengths, all phi."""
    delta, seed = task
    br = read_json("twist_branches.json")
    key = min(br, key=lambda k: abs(float(k) - delta))
    old = min((finish(delta, q[0], np.array(q[1]))["lam_per_eps"] for q in br[key] if q[2] > 0), default=np.inf)
    rng, best, conv = np.random.default_rng(seed), np.inf, 0
    for phi in (0., .1, .2, .3, .35, .4, .5, .6, .7, .8):
        for _ in range(14):
            y0 = np.log(150) + rng.normal(0, .5, 5) + np.array([0, 0, rng.uniform(0, 2.), 1. - rng.uniform(0, 4.), 0])
            ok, y = shape(delta, phi, y0)
            if not ok:
                continue
            conv += 1
            s = finish(delta, phi, y)
            if s["lam_per_eps"] < best and reduced_hessian(delta, s, 2 / 3, 1., .5)[0] > 0:
                best = s["lam_per_eps"]
    return delta, (old, best, conv)


def main():
    dl = [1 / 6, 1 / 4, 1 / 3, 1 / 2, 2 / 3, 3 / 4, 5 / 6, 1.]
    with mp.Pool(int(os.environ.get("JOBS", min(8, os.cpu_count() or 2)))) as pool:
        a = pool.map_async(full, CASES, chunksize=1)
        b = pool.map_async(wide, [(d, 11) for d in dl], chunksize=1)
        rows, extra = a.get(), dict(b.get())
    print("a) full 11-field model at quantised n1, n2 and the paper's detuning")
    for r in rows:
        if not r["ok"]:
            print("  N=%d delta=%s: NOT CONFIRMED" % (r["N"], r["delta"]))
            continue
        print("  N=%2d delta=%3s n1=%7.3f n2=%.3f g*=%.5e Lambda=%.3e min eig=%+.2e net=%.0f ppm  "
              "reduced vs full g*: %.1e  shortest length %.0f" % (r["N"], r["delta"], r["n1"], r["n2"], r["g_star"], r["lam"],
                                                                  r["hess_min"], r["net_ppm"], r["reduction_err"], r["shortest"]))
    keys = ["N", "delta", "ok", "n1", "n2", "wall", "tilt", "g_star", "lam", "net_ppm", "hess_min", "step8", "M11_GeV",
            "shortest", "reduction_err"]
    write_csv("twist_full.csv", [{k: r.get(k, "") for k in keys} for r in rows], keys)

    print("b) second multi-start (short W): lowest stable Lambda/eps per delta, against step 8")
    new = {}
    for d in dl:
        old, w, conv = extra[d]
        new[d] = w < 0.97 * old
        print("  delta=%.4f  step 8: %.3e   second search: %.3e (%d converged)   %s"
              % (d, old, w, conv, "LOWER BRANCH" if new[d] else "nothing lower"))

    print("c) lowest rungs at N=4")
    with open(os.path.join(OUT, "flux_scan.csv")) as f:
        fs = list(csv.DictReader(f))
    pos = np.sort([(float(r["g_eff"]) - float(r["g_eff_star"])) / 8 for r in fs])
    n = len(pos)
    ks = max(np.max(np.arange(1, n + 1) / n - pos), np.max(pos - np.arange(n) / n))
    rho = sum(1 / float(r["step8"]) for r in fs)
    lam = min(float(r["lam"]) for r in fs)
    print("  %d ladders; position of g* between rungs: KS distance from uniform %.3f (5%% level %.3f)" % (n, ks, 1.358 / np.sqrt(n)))
    print("  density of vacua at Lambda=0: %.3e per unit; expected minimum %.2e; found %.2e, probability of <= that: %.2f"
          % (rho, 1 / rho, lam, 1 - np.exp(-rho * lam)))
    print("  ladders needed for one vacuum below 1e-120 at this spacing: %.1e" % (1e120 / rho * n))
    write_json("twist_checks.json", dict(full=rows, missed_branch={str(k): bool(v) for k, v in new.items()},
                                         ks=float(ks), ks_5pct=float(1.358 / np.sqrt(n)), density=rho, expected_min=1 / rho,
                                         found_min=lam, ladders_needed=1e120 / rho * n))
    ref = [r for r in rows if r["N"] == 4 and r["delta"] == "1/6"][0]
    checks = {
        "full model confirms every reduced solution (g* within 3%)": all(r["ok"] and r["reduction_err"] < .03 for r in rows),
        "all 11 eigenvalues positive": all(r["ok"] and r["hess_min"] > 0 for r in rows),
        "N=4, tilt 5/6 has the smallest scale": all(r["lam"] > ref["lam"] for r in rows if r is not ref),
        "second search converged for every delta": all(np.isfinite(extra[d][1]) for d in dl),
        "no lower branch missed": not any(new.values()),
        "g* uniformly distributed between rungs (KS, 5%)": ks < 1.358 / np.sqrt(n)}
    for k, v in checks.items():
        print("%s  %s" % ("PASS" if v else "FAIL", k))
    if not all(checks.values()):
        raise SystemExit(1)
    print("ALL TWIST CHECKS PASSED")


if __name__ == "__main__":
    main()
