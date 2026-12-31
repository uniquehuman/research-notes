"""Step 3. Leading-order flux discretuum at twist N=4.

Flux lattice (repository notes Sector.md / Exact.md): independent steps of eight in
p1, p2, p1', p2', g (and p3'), with p_i = 4 mod 8, p_i' = -4 mod 8, g = 0 mod 8, p3' = 20/3.
Only three combinations enter the homogeneous potential:
    n_i = p_i + 5 p_i'/6  in 2/3 + (4/3) Z ,     g_eff = g + p1' p2' / c0 .
(n1, n2) -> (-n1, -n2) is an exact symmetry, so n2 = +2/3 covers both signs of n2;
|n2| > 2/3 raises the energy scale by |n2|^14 and is not scanned.

For each n1 = 2/3 + 4 m1/3 the script finds the zero-energy flux g*(n1) and then the
smallest allowed g_eff above it: the lowest de Sitter rung of that ladder."""
import argparse
import multiprocessing as mp

import numpy as np

from common import read_json, scales, write_csv, write_json
from crit import critical, ds_point, step8, track
from dsmodel import Params, tree_terms


def flux_tuple(m1):
    """An explicit representative (p1, p1') with n1 = p1 + 5 p1'/6 = 2/3 + 4 m1/3 and |p1'| <= 20."""
    k1 = ((-m1 + 2) % 6) - 2            # k1 = -m1 mod 6, chosen in {-2,...,3}
    j1 = (m1 - 5 * k1) // 6
    assert 6 * j1 + 5 * k1 == m1
    p1, p1p = 4 + 8 * j1, -4 + 8 * k1
    assert abs(p1 + 5 * p1p / 6 - (2 / 3 + 4 * m1 / 3)) < 1e-9
    return p1, p1p


def lowest_rung(gstar, p1p, p2p=-4, c0=-8):
    """Smallest allowed g_eff = g + p1' p2'/c0 above gstar, with g a multiple of 8."""
    shift = p1p * p2p / c0
    g = 8 * np.ceil((gstar - shift) / 8)
    return float(g), float(g + shift)


def sweep(args):
    m1_list, start = args
    gh, xh, out = [start[0]], [np.array(start[1])], []
    n_prev = 2 / 3
    for m1 in m1_list:
        n1 = 2 / 3 + 4 * m1 / 3
        p = Params(n1=n1)
        if len(gh) >= 3:
            gp, xp = 3 * gh[-1] - 3 * gh[-2] + gh[-3], 2 * xh[-1] - xh[-2]
        elif len(gh) == 2:
            gp, xp = 2 * gh[-1] - gh[-2], 2 * xh[-1] - xh[-2]
        else:
            gp, xp = gh[-1], xh[-1]
        res = critical(p, xp, gp)
        if res is None or res[2][0] <= 0:
            res = track(lambda t: Params(n1=t), n_prev, n1, xh[-1], gh[-1])
        xc, gc, ev = res
        p1, p1p = flux_tuple(m1)
        g, geff = lowest_rung(gc, p1p)
        xa, ia = ds_point(p, xc, geff)
        tt = tree_terms(xc, p.copy(geff=gc)).real
        sc = scales(xa, ia)
        L = np.exp(xa[:7])
        row = dict(m1=m1, n1=n1, n2=2 / 3, p1=p1, p1p=p1p, p2=4, p2p=-4, g=int(g), g_eff=geff,
                   g_eff_star=gc, lam=ia["lam"], net_ppm=1e6 * ia["frac"], hess_min=ia["hess_min"],
                   stable=bool(ia["ok"] and ia["hess_min"] > 0), step8=float(step8(xc, p.copy(geff=gc))),
                   T3_over_T6=float(tt[2] / tt[5]), X=float(L[0]), Y=float(L[1]),
                   kx_over_H=sc["kx_over_H"], x=[float(v) for v in xa])
        out.append(row)
        print("m1=%+4d n1=%+8.3f g*=%.3f g_eff=%d Lambda=%.4e net=%.3e ppm stable=%s"
              % (m1, n1, gc, geff, ia["lam"], row["net_ppm"], row["stable"]), flush=True)
        gh.append(gc)
        xh.append(xc)
        n_prev = n1
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mmax", type=int, default=75, help="scan m1 in [-mmax-1, mmax] (n1 = 2/3 + 4 m1/3)")
    ap.add_argument("--jobs", type=int, default=2, help="1 = sequential, 2 or more = the two sweeps in parallel")
    ap.add_argument("--quick", action="store_true", help="short scan (mmax=6) for a smoke test")
    a = ap.parse_args()
    M = 6 if a.quick else a.mmax
    cr = read_json("critical_ref.json")
    start = (cr["g_eff_star"], cr["x"])
    tasks = [(list(range(0, M + 1)), start), (list(range(-1, -M - 2, -1)), start)]
    if a.jobs > 1:
        with mp.Pool(2) as pool:
            parts = pool.map(sweep, tasks)
    else:
        parts = [sweep(t) for t in tasks]
    rows = sorted(parts[0] + parts[1], key=lambda r: r["m1"])
    fields = ["m1", "n1", "n2", "p1", "p1p", "p2", "p2p", "g", "g_eff", "g_eff_star", "lam", "net_ppm",
              "hess_min", "stable", "step8", "T3_over_T6", "X", "Y", "kx_over_H"]
    write_csv("flux_scan.csv", rows, fields)
    write_json("flux_scan.json", rows)
    good = sorted([r for r in rows if r["stable"] and r["lam"] > 0], key=lambda r: r["lam"])
    print("\nladders scanned: %d (stable dS rung found on %d); n1 in [%.2f, %.2f]"
          % (len(rows), len(good), rows[0]["n1"], rows[-1]["n1"]))
    print("median rung spacing: %.3e ; expected minimum ~ spacing / ladders = %.2e"
          % (np.median([r["step8"] for r in rows]), np.median([r["step8"] for r in rows]) / len(rows)))
    print("smallest positive leading-order Lambda/M4^2:")
    for r in good[:8]:
        print("  n1=%+8.3f (p1,p1')=(%d,%d) g=%d g_eff=%d  Lambda=%.4e  net=%.3e ppm"
              % (r["n1"], r["p1"], r["p1p"], r["g"], r["g_eff"], r["lam"], r["net_ppm"]))


if __name__ == "__main__":
    main()
