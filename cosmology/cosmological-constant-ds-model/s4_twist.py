"""Step 4. Formal scaling of the vacuum energy with the twist N.

"Formal" means: the published N=4 potential with N -> N in the curvature term and
c0 = -32/N (Gauss law N c0 = -32 of the paper), everything else unchanged (n1 = n2 = 2/3,
tilt 5/6, wall energy, Casimir images). The flux lattice, tilt and wall bundle for N > 4
were NOT derived here; step 5 shows that the prefactor is very sensitive to them.
Expected scaling at fixed relative detuning eps = g_eff/g* - 1:
    Lambda/M4^2 ~ eps * n2^14 * N^-30 ,  g* ~ N^4 ,  small lengths ~ N^(4/3),
    X ~ N^(16/3), Y ~ N^(10/3), 1/(l11 M4) ~ N^(-23/3), kx/M4 ~ N^-13."""
import argparse

import numpy as np

from common import LAMBDA_OBS, MPL_GEV, read_json, scales, write_csv, write_json
from crit import critical, ds_point, rescale, step8, track
from dsmodel import Params

HBARC_GEV_M = 1.9733e-16
LIGHT_YEAR_M = 9.4607e15


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    Ns = [4, 8, 16, 32] if a.quick else [4, 8, 12, 16, 20, 24, 28, 32, 48, 64, 96]
    cr = read_json("critical_ref.json")
    x, g, Nprev = np.array(cr["x"]), cr["g_eff_star"], 4
    eps = 79966.0 / cr["g_eff_star"] - 1
    rows = []
    for N in Ns:
        p = Params(N=float(N), c0=-32.0 / N)
        x0, g0 = rescale(x, g, s=N / Nprev)
        res = critical(p, x0, g0)
        if res is None or res[2][0] <= 0:
            res = track(lambda t: Params(N=float(np.exp(t)), c0=-32.0 / float(np.exp(t))),
                        np.log(Nprev), np.log(N), x, g)
        x, g, ev = res
        Nprev = N
        xe, ie = ds_point(p, x, g * (1 + eps))
        sc = scales(xe, ie)
        L = np.exp(xe[:7])
        rows.append(dict(N=N, c0=-32.0 / N, g_eff_star=g, lam=ie["lam"], net_ppm=1e6 * ie["frac"],
                         stable=bool(ie["ok"] and ie["hess_min"] > 0), M11_GeV=sc["M11_GeV"],
                         kx_GeV=sc["kx_GeV"], ky_GeV=sc["ky_GeV"], kx_over_H=sc["kx_over_H"],
                         X=float(L[0]), Y=float(L[1]), U=float(L[2]), shortest=sc["shortest_half_winding"],
                         step8=float(step8(x, p.copy(geff=g)))))
        print("N=%3d c0=%+.4f g*=%.4e Lambda=%.3e M11=%.2e GeV kx=%.2e GeV stable=%s"
              % (N, -32.0 / N, g, ie["lam"], sc["M11_GeV"], sc["kx_GeV"], rows[-1]["stable"]), flush=True)
    write_csv("twist.csv", rows, ["N", "c0", "g_eff_star", "lam", "net_ppm", "stable", "M11_GeV", "kx_GeV",
                                  "ky_GeV", "kx_over_H", "X", "Y", "U", "shortest", "step8"])
    r0, r1 = rows[0], rows[-1]
    s = np.log(r1["N"] / r0["N"])
    expo = {k: float(np.log(r1[k] / r0[k]) / s) for k in ("lam", "g_eff_star", "M11_GeV", "kx_GeV", "X", "Y", "U")}
    print("measured exponents between N=%d and N=%d:" % (r0["N"], r1["N"]), {k: round(v, 3) for k, v in expo.items()})
    print("expected:                              lam -30, g* 4, M11 -7.667, kx -13, X 5.333, Y 3.333, U 1.333")
    target = 1e-120
    Nneed = 4 * (r0["lam"] / target) ** (1 / 30)
    M11 = r0["M11_GeV"] * (Nneed / 4) ** (-23 / 3)
    kx = r0["kx_GeV"] * (Nneed / 4) ** -13
    size_m = 2 * np.pi * HBARC_GEV_M / kx
    print("twist needed for Lambda/M4^2 = 1e-120 at the same detuning: N ~ %.0f" % Nneed)
    print("  there: M11 ~ %.2e GeV (%.3f eV), lightest KK ~ %.1e GeV, size of X ~ %.1e m = %.1f light years"
          % (M11, M11 * 1e9, kx, size_m, size_m / LIGHT_YEAR_M))
    write_json("twist_summary.json", dict(eps=eps, exponents=expo, N_needed_for_1e120=float(Nneed),
                                          M11_GeV_there=float(M11), kx_GeV_there=float(kx),
                                          X_size_m=float(size_m), X_size_ly=float(size_m / LIGHT_YEAR_M),
                                          lambda_obs_used=LAMBDA_OBS))


if __name__ == "__main__":
    main()
