"""Two robustness checks of the threshold amplitude with the final solver.

(a) horizon criterion: p_* with the black hole declared at 2m/r > 0.80 and > 0.95 instead of 0.90;
(b) outer boundary: p_* with r_max = 12 instead of 10 at the same initial grid spacing
    (480 against 400 points, 960 against 800 points).

Writes results/choptuik/X_robustness.json.  Usage: python scripts/run_robustness_checks.py [workers]
"""
import json
import pathlib
import sys
import time
from multiprocessing import get_context

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ncc import choptuik_null as cn  # noqa: E402

CFG = json.loads((ROOT / "configs" / "choptuik_calibration.json").read_text())
OUT = ROOT / "results" / "choptuik"
FAM = cn.GaussianShell(r0=CFG["r0"], sigma=CFG["sigma"])


def job(args):
    label, n, r_max, kw, guess = args
    t0 = time.time()
    lo, hi = cn.find_threshold(FAM, r_max=r_max, n=n, margin=CFG["margin"], guess=guess, rel_width=1e-4,
                               rel_tol=1e-11, lo=CFG["p_lo"], hi=CFG["p_hi"], **kw)
    return {"label": label, "n": n, "r_max": r_max, "options": kw, "p_star": 0.5 * (lo + hi), "bracket": hi - lo,
            "seconds": time.time() - t0}


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    ref = {n: json.loads((OUT / f"A_threshold_N{n}.json").read_text())["p_star"] for n in (400, 800)}
    jobs = [("horizon criterion 2m/r > 0.80", 400, CFG["r_max"], {"mu_bh": 0.80}, ref[400]),
            ("horizon criterion 2m/r > 0.95", 400, CFG["r_max"], {"mu_bh": 0.95}, ref[400]),
            ("outer boundary r_max = 12, same spacing as 400 points", 480, 12.0, {}, ref[400]),
            ("outer boundary r_max = 12, same spacing as 800 points", 960, 12.0, {}, ref[800])]
    with get_context("fork").Pool(workers) as pool:
        res = pool.map(job, jobs)
    for r in res:
        base = ref[800] if r["n"] == 960 else ref[400]
        r["reference_p_star"] = base
        r["rel_diff"] = r["p_star"] / base - 1.0
        print(f"{r['label']}: p* = {r['p_star']:.13f}, relative difference {r['rel_diff']:+.2e} (bracket {r['bracket']:.1e}, {r['seconds']:.0f} s)", flush=True)
    (OUT / "X_robustness.json").write_text(json.dumps({"reference": {str(k): v for k, v in ref.items()}, "checks": res}, indent=1))


if __name__ == "__main__":
    main()
