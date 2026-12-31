"""Step 2. The ladder of flux values g (steps of eight) at the published fluxes:
vacuum energy on each rung, the zero-energy flux g*, and the top of the de Sitter window."""
import numpy as np

from common import ALLOW_PPM, CORR_PPM, read_json, write_csv, write_json
from crit import critical, step8
from dsmodel import Model, Params


def main():
    ref = read_json("reference.json")
    x0 = np.array(ref["x"])
    p = Params()
    rows = []
    x = x0.copy()
    for g in [79976] + list(range(79968, 79855, -8)):
        m = Model(p.copy(geff=g - 2.0))
        xs, info = m.solve(x0 if g >= 79968 else x)
        if g < 79968:
            x = xs
        ppm = 1e6 * info["frac"]
        rows.append(dict(g=g, g_eff=g - 2, lam=info["lam"], net_ppm=ppm, hess_min=info["hess_min"],
                         stable=bool(info["ok"] and info["hess_min"] > 0),
                         sign_safe=bool(ppm > CORR_PPM), within_tolerance=bool(ppm > ALLOW_PPM)))
    rows.sort(key=lambda r: -r["g"])
    print("  g      g_eff   Lambda/M4^2    net [ppm of Casimir]  sign-safe(>%d ppm)" % CORR_PPM)
    for r in rows:
        print("  %d  %d  %+.4e   %8.1f   %s" % (r["g"], r["g_eff"], r["lam"], r["net_ppm"], r["sign_safe"]))
    write_csv("ladder.csv", rows, ["g", "g_eff", "lam", "net_ppm", "hess_min", "stable", "sign_safe", "within_tolerance"])

    xc, gc, ev = critical(p, x, 79856.0)
    s8 = step8(xc, p.copy(geff=gc))
    print("zero-energy flux: g_eff* = %.6f (g* = %.6f); step of Lambda per rung there = %.4e" % (gc, gc + 2, s8))

    # top of the de Sitter window: raise g_eff until the minimum disappears
    g, xg, step, last = 79966.0, x0.copy(), 64.0, None
    while step > 0.5:
        m = Model(p.copy(geff=g + step))
        try:
            xn, info = m.solve(xg)
            good = info["ok"] and info["hess_min"] > 0 and np.max(np.abs(xn[:7] - xg[:7])) < 0.5
        except Exception:
            good = False
        if good:
            g, xg, last = g + step, xn, info
        else:
            step /= 2
    print("top of the dS window: g_eff ~ %.1f (ratio to g* %.5f), Lambda there %.4e" % (g, g / gc, last["lam"]))
    n_ds = int(np.floor((g - 6) / 8) - np.ceil((gc - 6) / 8) + 1)
    print("number of de Sitter rungs with g_eff = 6 mod 8 in the window: %d" % n_ds)
    write_json("critical_ref.json", dict(g_eff_star=gc, x=[float(v) for v in xc], step8=float(s8),
                                         eig_min=float(ev[0]), window_top=float(g), lam_top=last["lam"],
                                         n_ds_rungs=n_ds))


if __name__ == "__main__":
    main()
