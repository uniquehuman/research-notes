"""Step 6. Verify the best candidate of the flux scan with independent numerical settings,
check all 11 Hessian eigenvalues, the (n1,n2)->(-n1,-n2) symmetry, and compare with the
paper's bound on uncomputed corrections."""
import numpy as np

from common import CORR_PPM, read_json, scales, write_json
from dsmodel import Model, Params, m4sq, tree_terms


def main():
    rows = read_json("flux_scan.json")
    good = sorted([r for r in rows if r["stable"] and r["lam"] > 0], key=lambda r: r["lam"])
    best = good[0]
    p = Params(n1=best["n1"], n2=best["n2"], geff=best["g_eff"])
    x0 = np.array(best["x"])
    print("best candidate: n1=%.6f n2=%.6f (p1,p1',p2,p2')=(%d,%d,%d,%d) g=%d g_eff=%d"
          % (best["n1"], best["n2"], best["p1"], best["p1p"], best["p2"], best["p2p"], best["g"], best["g_eff"]))
    vals = []
    for kw in (dict(cut=42.0, margin=1.6), dict(cut=60.0, margin=1.3),
               dict(cut=50.0, margin=1.5, split_factor=0.5), dict(cut=50.0, margin=1.5, split_factor=2.0)):
        m = Model(p, cas_kwargs=kw)
        x, info = m.solve(x0)
        vals.append(info["lam"])
        print("  Ewald settings %-48s Lambda=%.7e  net=%.5e ppm  |grad|=%.1e"
              % (kw, info["lam"], 1e6 * info["frac"], info["grad"]))
    spread = float(np.ptp(vals) / np.mean(vals))
    print("  relative spread across settings: %.1e" % spread)

    m = Model(p)
    x, info = m.solve(x0)
    eig = np.array(info["eig"])
    sc = scales(x, info)
    print("  Hessian eigenvalues (units of the Casimir scale):", np.array2string(eig, precision=4))
    print("  all 11 positive:", bool(np.all(eig > 0)), "; kx/H = %.3e" % sc["kx_over_H"])

    # exact symmetry partner
    ps = Params(n1=-best["n1"], n2=-best["n2"], geff=best["g_eff"])
    xs0 = x.copy()
    xs0[7] *= -1
    xs0[8] *= -1
    xs, infos = Model(ps).solve(xs0)
    sym = float(infos["lam"] / info["lam"] - 1)
    print("  symmetry partner (-n1,-n2): Lambda rel. difference %.1e" % sym)

    budget = CORR_PPM * 1e-6 * info["D"] / m4sq(x)
    print("  paper's bound on corrections (%d ppm of Casimir) = %.3e in Lambda/M4^2 = %.0f x this candidate"
          % (CORR_PPM, budget, budget / info["lam"]))
    write_json("best_candidate.json", dict(
        fluxes=dict(p1=best["p1"], p1p=best["p1p"], p2=best["p2"], p2p=best["p2p"], p3p="20/3", g=best["g"]),
        n1=best["n1"], n2=best["n2"], g_eff=best["g_eff"], lam=info["lam"], net_ppm=1e6 * info["frac"],
        lengths=[float(v) for v in np.exp(x[:7])], shears=[float(v) for v in x[7:10]], x=[float(v) for v in x],
        eig_over_D=info["eig"], all_positive=bool(np.all(eig > 0)), scales=sc, settings_spread=spread,
        symmetry_reldiff=sym, correction_budget_lam=float(budget), budget_over_lam=float(budget / info["lam"]),
        tree_terms_over_D=[float(v) for v in tree_terms(x, p).real / info["D"]]))


if __name__ == "__main__":
    main()
