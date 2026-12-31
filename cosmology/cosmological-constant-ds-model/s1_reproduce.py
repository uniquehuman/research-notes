"""Step 1. Reproduce the published homogeneous minimum and cross-check the numerics."""
import numpy as np

from common import PUBLISHED, scales, write_json
from dsmodel import Casimir, Model, Params, X_REF, casimir_bruteforce, tree_terms


def main():
    p = Params()
    m = Model(p)
    x, info = m.solve(X_REF)
    assert info["ok"], info
    sc = scales(x, info)
    L = np.exp(x[:7])
    eig_over_E = np.array(info["eig"]) / info["frac"]

    print("Reference fluxes: N=4, c0=-8, n1=n2=2/3, g_eff=79966")
    print("  Lambda/M4^2 = %.13e   (published %.13e)" % (info["lam"], PUBLISHED["lam"]))
    print("  net energy / Casimir scale = %.4f ppm" % (1e6 * info["frac"]))
    print("  lengths (X,Y,U,V,F,W,Z) =", np.array2string(L, precision=6))
    print("  shears (dx,dy,dw) =", x[7:10], " beta =", x[10])
    print("  lowest Hessian eigenvalues / E =", np.array2string(eig_over_E[:3], precision=6),
          " (published", PUBLISHED["hess_over_E"], ")")
    print("  1/(l11 M4) = %.6e  kx/M4 = %.6e  H/M4 = %.6e" % (sc["inv_l11"], sc["kx"], sc["H"]))

    # numerical cross-checks of the Casimir sum
    cas = Casimir(x, p)
    D, g = cas(x)
    brute = {R: float(casimir_bruteforce(x, p, R)) for R in (1500.0, 2000.0)}
    fd = {}
    for i in (2, 3, 4, 5, 6, 9):
        h = 1e-5
        e = np.zeros(11)
        e[i] = h
        fd[i] = float((cas(x + e)[0] - cas(x - e)[0]) / (2 * h) / g[i] - 1)
    print("  Casimir D (Ewald) = %.10e ; brute-force R=2000: %.10e (rel diff %.1e, truncation tail)"
          % (D, brute[2000.0], brute[2000.0] / D - 1))
    print("  analytic vs finite-difference Casimir gradient, max rel diff = %.1e" % max(abs(v) for v in fd.values()))

    write_json("reference.json", dict(
        params=p.as_dict(), x=[float(v) for v in x], lengths=[float(v) for v in L],
        lam=info["lam"], net_ppm=1e6 * info["frac"], P=info["P"], D=info["D"],
        eig_over_D=info["eig"], eig_over_E=[float(v) for v in eig_over_E], grad=info["grad"],
        scales=sc, tree_terms_over_D=[float(v) for v in tree_terms(x, p).real / info["D"]],
        casimir_bruteforce=brute, casimir_grad_fd_reldiff=fd))


if __name__ == "__main__":
    main()
