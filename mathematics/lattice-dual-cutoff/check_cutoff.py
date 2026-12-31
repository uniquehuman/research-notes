#!/usr/bin/env python3
"""Independent check of the sharp frequency cutoff (standard library only).

1. Rule at K*. Random dual lattices are index-p sublattices of Z^3 for a large
   prime p, rescaled to covolume one (close to Haar random), plus a stress set
   of sheared boxes. For each one the visible list {w : |w| <= K*} is built and
   the smallest visible length is compared with the least area of a visible
   pair. The answer must agree with a direct computation of r and s.
2. Sharpness. For cutoffs K below K* the two explicit lattices of Section 3 are
   built. Their visible lists must coincide and the order of r and s must differ.
3. The radial counterexample: equal visible lengths, opposite order.

Usage: python3 check_cutoff.py [number_of_lattices]   (default 4000)
"""
import math, random, sys


def root(f, a, b):
    for _ in range(200):
        m = (a + b) / 2
        if f(a) * f(m) <= 0:
            b = m
        else:
            a = m
    return (a + b) / 2


SIGMA = root(lambda x: x**3 - 4 * x**2 + 4, 1.0, 4 / 3)
KSTAR = math.sqrt(1 + SIGMA / 4)


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def reduce_basis(B):
    """Pairwise (Selling/Gauss style) reduction; enough to keep boxes small."""
    B = [list(b) for b in B]
    changed = True
    while changed:
        changed = False
        for i in range(3):
            for j in range(3):
                if i != j:
                    q = round(dot(B[i], B[j]) / dot(B[j], B[j]))
                    if q:
                        new = [B[i][t] - q * B[j][t] for t in range(3)]
                        if dot(new, new) < dot(B[i], B[i]) * (1 - 1e-12):
                            B[i] = new
                            changed = True
    return B


def dual(B):
    d = dot(B[0], cross(B[1], B[2]))
    return [tuple(x / d for x in cross(B[1], B[2])),
            tuple(x / d for x in cross(B[2], B[0])),
            tuple(x / d for x in cross(B[0], B[1]))]


def ball(B, R):
    """All nonzero vectors with |v| <= R, one of each +-pair. The coefficient
    box follows from Cauchy-Schwarz: |c_i| <= R * |dual basis vector i|."""
    D = dual(B)
    n = [int(math.floor(R * math.sqrt(dot(d, d)) + 1e-9)) for d in D]
    out = []
    for i in range(0, n[0] + 1):
        for j in range(-n[1] if i else 0, n[1] + 1):
            for k in range(-n[2] if (i or j) else 1, n[2] + 1):
                v = tuple(i*B[0][t] + j*B[1][t] + k*B[2][t] for t in range(3))
                if dot(v, v) <= R * R * (1 + 1e-13):
                    out.append(((i, j, k), v))
    return out


def shortest(B):
    # Every covolume-one lattice has a vector no longer than 2**(1/6) < 1.13.
    return min(math.sqrt(dot(v, v)) for _, v in ball(B, 1.13))


def decide(visible):
    """Return -1, 0, 1 for r < s, r = s, r > s from the visible list only."""
    if not visible:
        return 1
    s = min(math.sqrt(dot(v, v)) for _, v in visible)
    D = math.inf
    for a in range(len(visible)):
        for b in range(a):
            c = cross(visible[a][1], visible[b][1])
            A = math.sqrt(dot(c, c))
            if A > 1e-9:
                D = min(D, A)
    return (D > s + 1e-10) - (D < s - 1e-10)


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
    rng = random.Random(20261231)
    p = 1000003
    wrong = wrong_low = less = 0
    for t in range(n):
        if t % 2:
            a, b = rng.randrange(p), rng.randrange(p)
            W = [[p, 0, 0], [-a, 1, 0], [-b, 0, 1]]
            scale = p ** (-1 / 3)
            W = [[x * scale for x in w] for w in W]
        else:
            x, y = math.exp(rng.uniform(-.25, .25)), math.exp(rng.uniform(-.25, .25))
            W = [[x, 0, 0], [rng.random() * x, y, 0],
                 [rng.random() * x, rng.random() * y, 1 / (x * y)]]
        W = reduce_basis(W)
        r, s = shortest(reduce_basis(dual(W))), shortest(W)
        truth = (r > s + 1e-10) - (r < s - 1e-10)
        less += truth < 0
        wrong += decide(ball(W, KSTAR)) != truth
        wrong_low += decide(ball(W, 1.0)) != truth
    print(f"sigma = {SIGMA:.12f}   K* = {KSTAR:.12f}")
    print(f"lattices {n}, r < s in {less}; wrong at K*: {wrong}; wrong at K = 1: {wrong_low}")
    assert wrong == 0

    print("cutoff K   same list   order at t0+eps / t0-eps")
    for K in (1.05, 1.10, 1.13, 1.139, KSTAR - 1e-5):
        lo, hi = 1.0, math.sqrt(SIGMA)
        d = hi - (hi - lo) * 1e-3
        while 1 + d*d/4 <= max(K*K, d*d) * (1 + 1e-12):
            d = hi - (hi - d) / 10
        t0, eps = math.sqrt(1 - d**-4), 1e-9 + (hi - d) * 1e-3
        res = []
        for sign in (1, -1):
            W = [(d, 0, 0), (d/2, d**-2, t0 + sign*eps), (0, 0, d)]
            # r from the closed form of Section 3 is not used: enumerate instead
            r, s = shortest(reduce_basis(dual(W))), shortest(reduce_basis(W))
            res.append(([c for c, _ in ball(W, K)], (r > s) - (r < s), min(abs(r - s), 1)))
        same = res[0][0] == res[1][0] and all(c[1] == 0 for c in res[0][0])
        print(f"{K:.6f}   {same}        {res[0][1]:+d} / {res[1][1]:+d}   |r-s| = {res[0][2]:.1e}, {res[1][2]:.1e}")
        assert same and res[0][1] * res[1][1] == -1

    out = []
    for pq, h in ((0.0, math.sqrt(129/128)), (1/8, math.sqrt(127/128))):
        W = [(4/5, 0, 0), (pq, h, 0), (0, 0, 5 / (4*h))]
        lengths = sorted(round(math.sqrt(dot(v, v)), 12) for _, v in ball(W, KSTAR))
        out.append((lengths, shortest(reduce_basis(dual(W))) - shortest(reduce_basis(W))))
    print("radial example: lengths", out[0][0], out[1][0], " r-s:", f"{out[0][1]:+.6f} {out[1][1]:+.6f}")
    assert out[0][0] == out[1][0] and out[0][1] * out[1][1] < 0
    print("All checks passed.")


if __name__ == "__main__":
    main()
