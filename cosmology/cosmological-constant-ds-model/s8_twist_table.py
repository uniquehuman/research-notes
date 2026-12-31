"""Step 8. Lambda(N) with the flux lattice, tilt and wall energy derived in step 7.

For X,Y >> small lengths the stiff direction a = ell and the ratio X/Y can be eliminated by hand
and the shears vanish. What remains is a shape problem for the five short lengths y=log(U,V,F,W,Z).
With S = wall + n1 + n2 terms, G = flux g, D = Casimir, a zero-energy extremum obeys S+G=D and

    -d ln D / dy = s (3-phi, 1+phi, 2, 1+phi, 5/2+phi/2) + (1-s) (2, 2, 6, 0, 4),   s = 2/(3-phi),

where phi = T(n1)/(T(n1)+T(wall)). The shape depends only on (delta, phi); overall scale, g*, n1
and Lambda then follow in closed form for any N/|c0|, n2 and wall coefficient.
The Casimir sum is evaluated with theta functions, independently of the Ewald code of dsmodel.py."""
import multiprocessing as mp
import os

import numpy as np
from scipy.optimize import root
from scipy.special import gamma

from common import MPL_GEV, read_json, write_csv, write_json
from dsmodel import CAS, PI, Q, Casimir, Params

LT = np.linspace(-9.5, 5.2, 99)
STEP = LT[1] - LT[0]


def theta(a, c):
    """sum_n exp(-a (n+c)^2) and its derivative with respect to ln a."""
    a, c = np.broadcast_arrays(np.asarray(a, float), np.asarray(c, float))
    v, g = np.empty(a.shape), np.empty(a.shape)
    big = a > 2.5
    if big.any():
        A = a[big][:, None]
        q = (np.arange(-5, 6) + c[big][:, None]) ** 2
        e = np.exp(-A * q)
        v[big], g[big] = e.sum(1), -(A * q * e).sum(1)
    s = ~big
    if s.any():
        A = a[s][:, None]
        m = np.arange(1, 6)
        e = 2 * np.exp(-PI ** 2 * m * m / A) * np.cos(2 * PI * m * c[s][:, None])
        r, S = np.sqrt(PI / A[:, 0]), 1 + e.sum(1)
        v[s], g[s] = r * S, -0.5 * r * S + r * (e * PI ** 2 * m * m / A).sum(1)
    return v, g


def casimir(y, tilt):
    """D and dD/dy for y = log(U,V,F,W,Z), zero shear."""
    U, V, F, W, Z = np.exp(y)
    t = 10 * np.exp(-2 * np.mean(y)) * np.exp(LT)
    (u, du), (v, dv), (z, dz) = (theta(t * L * L, .5) for L in (U, V, Z))
    T, dF, dW = (np.zeros_like(t) for _ in range(3))
    for lo in range(0, len(t), 11):
        tt = t[lo:lo + 11]
        j = np.arange(int(min(4000, np.ceil(np.sqrt(42 / (tt[0] * W * W))) + 1))) + .5
        f, df = theta(tt[:, None] * F * F, np.mod(.5 - tilt * j, 1.)[None, :])
        w = np.exp(-tt[:, None] * W * W * j * j)
        T[lo:lo + 11], dF[lo:lo + 11] = 2 * (f * w).sum(1), 2 * (df * w).sum(1)
        dW[lo:lo + 11] = -2 * (f * w * tt[:, None] * W * W * j * j).sum(1)
    k = CAS / gamma(5.5) * STEP * t ** 5.5
    g = 2 * np.array([(k * a).sum() for a in (du * v * z * T, u * dv * z * T, u * v * z * dF,
                                              u * v * z * dW, u * v * dz * T)])
    return (k * u * v * z * T).sum(), g


def exponents(phi):
    s = 2 / (3 - phi)
    return s * np.array([3 - phi, 1 + phi, 2, 1 + phi, 2.5 + phi / 2]) + (1 - s) * np.array([2, 2, 6, 0, 4.])


BAS = np.linalg.svd(np.ones((1, 5)))[2][1:]


def shape(delta, phi, y0):
    tgt, y0 = exponents(phi), np.asarray(y0) - np.mean(y0) + np.log(150.)

    def f(q):
        y = y0 + BAS.T @ q
        if np.max(np.abs(y - np.log(150.))) > 4:
            return 1e2 * (1 + np.abs(q))                  # penalty without zeros
        D, g = casimir(y, 1 - delta)
        return BAS @ (g / D + tgt)
    r = root(f, np.zeros(4), method="hybr", options=dict(xtol=1e-11, maxfev=300))
    return bool(np.max(np.abs(f(r.x))) < 1e-8), y0 + BAS.T @ r.x


def finish(delta, phi, y, n2=2 / 3, w=1., R=.5):
    """Scale the shape to a solution. R = N/|c0|. Lambda = eps * lam_per_eps, eps = g_eff/g* - 1."""
    s = 2 / (3 - phi)

    def parts(y):
        U, V, F, W, Z = np.exp(y)
        return U, V, F, W, Z, R * U * V * F * F * Z / Q
    U, V, F, W, Z, XY = parts(y)
    S = 2 * np.sqrt(2 * Q * w / (3 * Z * U * U) / (1 - phi) * (Q * n2 / (2 * U * W * Z)) ** 2) / XY
    y = y + np.log(S / casimir(y, 1 - delta)[0] / s) / -1.5
    U, V, F, W, Z, XY = parts(y)
    D = casimir(y, 1 - delta)[0]
    ratio = np.sqrt(2 * Q * w / (3 * Z * U * U) / (1 - phi)) / (Q * n2 / (2 * U * W * Z))
    X, Y = np.sqrt(XY * ratio), np.sqrt(XY / ratio)
    g = 2 * np.sqrt((1 - s) * D) * XY * F * Z / Q
    n1 = np.sqrt(8 * w * phi / (3 * (1 - phi) * Q)) * V * W * np.sqrt(Z) / U
    M2 = 2 * XY * U * V * F * W * Z / 16 / (2 * PI) ** 8
    return dict(g=g, n1=n1, D=D, lam_per_eps=2 * (1 - s) * D / M2, D_over_M2=D / M2, M4=np.sqrt(M2),
                L=[X, Y, U, V, F, W, Z], y=y)


def reduced_hessian(delta, sol, n2, w, R):
    """Eigenvalues of the 5-field Hessian (X/Y minimised, a=ell) at fixed n1, n2, g, in units of D."""
    n1, g, y0 = sol["n1"], sol["g"], sol["y"]

    def E(y):
        U, V, F, W, Z = np.exp(y)
        XY = R * U * V * F * F * Z / Q
        A = 2 * Q * w / (3 * Z * U * U) + (Q * n1 / (2 * V * W * Z)) ** 2
        S = 2 * np.sqrt(A) * Q * n2 / (2 * U * W * Z) / XY
        return (S + (Q * g / (XY * F * Z)) ** 2 / 4 - casimir(y, 1 - delta)[0]) / (XY * U * V * F * W * Z)
    U, V, F, W, Z = np.exp(y0)
    vol = R * U * V * F * F * Z / Q * U * V * F * W * Z
    h, H = 2e-3, np.zeros((5, 5))
    I = np.eye(5) * h
    for i in range(5):
        for j in range(i, 5):
            H[i, j] = H[j, i] = (E(y0 + I[i] + I[j]) - E(y0 + I[i] - I[j]) - E(y0 - I[i] + I[j])
                                 + E(y0 - I[i] - I[j])) / (4 * h * h)
    return np.linalg.eigvalsh(H * vol / sol["D"])


def branches(delta, phis=np.round(np.arange(0, .91, .05), 3), nst=8, seed=0):
    """All zero-energy extrema found by multi-start for one delta: list of (phi, y, lowest eigenvalue)."""
    rng = np.random.default_rng(seed)
    seeds, out = [np.log([185., 122., min(207 / max(delta, .05), 2000.), 93., 196.])], []
    for phi in phis:
        found = []
        starts = seeds[-3:] + [np.log(150) + rng.normal(0, .6, 5) + [0, 0, .6, 0, 0] for _ in range(nst)]
        for y0 in starts:
            ok, y = shape(delta, phi, y0)
            if ok and not any(np.max(np.abs(y - y.mean() - z + z.mean())) < 1e-4 for z in found):
                found.append(y)
                seeds.append(y)
        for y in found:
            sol = finish(delta, phi, y)
            out.append((float(phi), [float(v) for v in y], float(reduced_hessian(delta, sol, 2 / 3, 1., .5)[0])))
    # refine phi around the best stable point
    good = [b for b in out if b[2] > 0]
    if good:
        lam = lambda b: finish(delta, b[0], np.array(b[1]))["lam_per_eps"]
        b0 = min(good, key=lam)
        for sgn in (1, -1):
            y = b0[1]
            for i in range(1, 6):
                phi = round(b0[0] + sgn * .01 * i, 3)
                if not 0 <= phi < 1:
                    break
                ok, y = shape(delta, phi, y)
                if not ok:
                    break
                ev = float(reduced_hessian(delta, finish(delta, phi, y), 2 / 3, 1., .5)[0])
                out.append((phi, [float(v) for v in y], ev))
    return delta, out


def endpoint_bounds(n=4000, seed=3):
    """delta=0: -dlnD/dlnF <= 1, needed 6-4s >= 2.  delta=1: -dlnD/dlnW >= 1, needed s(1+phi)."""
    rng = np.random.default_rng(seed)
    f = max(-g[2] / D for D, g in (casimir(np.log(100) + rng.normal(0, .7, 5), 1.) for _ in range(n)))
    w = min(-g[3] / D for D, g in (casimir(np.log(100) + rng.normal(0, .7, 5), 0.) for _ in range(n)))
    return f, w


def fr(s):
    a, _, b = str(s).partition("/")
    return float(a) / float(b or 1)


def main():
    import csv
    from common import OUT
    with open(os.path.join(OUT, "twist_sectors.csv")) as f:
        sect = list(csv.DictReader(f))
    deltas = sorted({fr(r["delta"]) for r in sect if fr(r["delta"]) > 0})
    ref = read_json("reference.json")
    crit = read_json("critical_ref.json")
    eps = 79966.0 / crit["g_eff_star"] - 1

    # independent check of the Casimir evaluation and of the reduction against the 11-field result
    y = np.log(np.exp(crit["x"][2:7]))
    x = np.r_[0, 0, y, np.zeros(4)]
    D1, D2 = casimir(y, 5 / 6)[0], Casimir(x, Params())(x)[0]
    print("Casimir sum, theta functions vs Ewald: relative difference %.1e" % (D1 / D2 - 1))
    assert abs(D1 / D2 - 1) < 1e-10

    with mp.Pool(int(os.environ.get("JOBS", min(8, os.cpu_count() or 2)))) as pool:
        ends = pool.apply_async(endpoint_bounds)
        br = dict(pool.map(branches, deltas, chunksize=1))
        fmax, wmin = ends.get()
    print("delta=0: max(-dlnD/dlnF) over 4000 random shapes = %.6f (vacuum needs >= 2): no vacuum" % fmax)
    print("delta=1: min(-dlnD/dlnW) over 4000 random shapes = %.6f (vacuum at phi=0 needs 2/3; phi>=1/3 required)" % wmin)
    assert fmax <= 1 + 1e-6 and wmin >= 1 - 1e-6

    rows = []
    for r in sect:
        N, c0, d, n2, w = int(r["N"]), fr(r["c0"]), fr(r["delta"]), fr(r["n2min"]), fr(r["wall"])
        row = dict(N=N, n=int(r["n"]), h=r["h"], p3=r["p3"], tau=r["tau"], delta=r["delta"], n2=r["n2min"], wall=r["wall"],
                   link_torsion=r["link_torsion"], lam_formal=ref["lam"] * (N / 4) ** -30)
        best = None
        for phi, y, ev in br.get(d, []):
            if not ev > 0:
                continue
            s = finish(d, phi, np.array(y), n2, w, N / abs(c0))
            if best is None or s["lam_per_eps"] < best[1]["lam_per_eps"]:
                best = (phi, s, ev)
        if best:
            phi, s, ev = best
            row.update(phi=phi, n1=s["n1"], g_star=s["g"], lam=eps * s["lam_per_eps"], step8=8 / s["g"] * s["lam_per_eps"],
                       M11_GeV=MPL_GEV / s["M4"], kx_GeV=2 * PI / s["L"][0] / s["M4"] * MPL_GEV,
                       X=s["L"][0], Y=s["L"][1], U=s["L"][2], V=s["L"][3], F=s["L"][4], W=s["L"][5], Z=s["L"][6], evmin=ev)
        rows.append(row)
    keys = ["N", "n", "h", "p3", "tau", "delta", "n2", "wall", "link_torsion", "phi", "n1", "g_star", "lam", "lam_formal",
            "step8", "M11_GeV", "kx_GeV", "X", "Y", "U", "V", "F", "W", "Z", "evmin"]
    write_csv("twist_true.csv", [{k: r.get(k, "") for k in keys} for r in rows], keys)
    write_json("twist_branches.json", {str(k): v for k, v in br.items()})
    print("\nLambda at the same detuning eps=%.3e as in the paper, minimised over n1 (lower bound on the scale)" % eps)
    print("   N  n delta  n2   w    Lambda_true   N^-30 formal   g*        M11,GeV   phi  link torsion")
    for r in rows:
        if "lam" in r:
            print("%4d %2d %5s %4s %4s   %.3e     %.3e     %.2e  %.2e  %.2f  %s" % (
                r["N"], r["n"], r["delta"], r["n2"], r["wall"], r["lam"], r["lam_formal"], r["g_star"], r["M11_GeV"], r["phi"], r["link_torsion"]))
        else:
            print("%4d %2d %5s %4s %4s   no vacuum" % (r["N"], r["n"], r["delta"], r["n2"], r["wall"]))
    ok = [r for r in rows if "lam" in r]
    b = min(ok, key=lambda r: r["lam"])
    print("smallest scale: N=%d, delta=%s, Lambda=%.3e" % (b["N"], b["delta"], b["lam"]))
    # check of the reduction: phi -> 0 at the paper's sector must reproduce the 11-field critical flux at small n1
    s0 = [finish(1 / 6, p, np.array(y)) for p, y, ev in br[min(deltas)] if p == 0 and ev > 0][0]
    print("reduced g*(n1=0)=%.1f; 11-field g*(n1=2/3)=%.1f" % (s0["g"], crit["g_eff_star"]))


if __name__ == "__main__":
    main()
