"""Step 7 (task 1 of the note). Which twists N=4k, tilts and fluxes are actually allowed?

Exact arithmetic only (fractions), no potential. Inputs taken from arXiv:2612.30255v1:
the deck maps A_N, B_N, Omega for every N=4k (eq. generalmaps, allowedN), the Gauss law
N c0 = -32, and the Horava-Witten condition "period of G4/q = Chern-Simons period of the
E8 wall bundle mod 1" (eq. HWwallperiod). Derived here for general k:

 (i)   the relations A^2=Y, B^2=X, (AB)^2=TW hold for every k, both cones have half shifts in t,s;
 (ii)  torus (u,v,t) :  CS_t  = c0/4 mod 1   (mod 1/2 if extra discrete C-holonomy is put on the
       OM5 links); torus (u,v,t+s): CS_t + CS_s = (c0+p3')/4 mod 1;
 (iii) half cycle at a cone:  (c0+p3')/8 = h mod 1,  2h = CS_t + CS_s;
 (iv)  hence the tilt tau = -p3'/c0 satisfies  1 - tau = (c0+p3')/c0 = -k (h+m), m integer.
       The winding sum depends on tau only mod 2 and up to sign, so everything is a function of
       delta = distance of k(h+m) from the even integers, 0 <= delta <= 1.

Flat E8 connections on a three-torus have CS = j/n with n <= 6 (Borel-Friedman-Morgan); the
moduli space of order n has rank (number of Dynkin marks divisible by n) - 1. The magnetic wall
flux needs rank >= 1 on the generic fibre, which leaves n <= 4 there. At the cones the fibre
holonomies sit at isolated points, where every order up to 6 may occur (the paper uses h=-1/6)."""
from fractions import Fraction as Fr
from math import gcd, lcm

from common import write_csv, write_json

E8_MARKS = [1, 2, 3, 4, 5, 6, 4, 2, 3]
RANK = {n: sum(m % n == 0 for m in E8_MARKS) - 1 for n in range(1, 7)}
FLUX_ORDERS = [n for n in RANK if RANK[n] >= 1]


# ---------------------------------------------------------------- (i) deck group
def compose(*maps):
    def f(p):
        for m in reversed(maps):
            p = m(p)
        return p
    return f


def deck(k):
    N, c, h = 4 * k, Fr(k, 2) + Fr(1, 2), Fr(1, 2)
    A = lambda p: (-p[0], p[1] + h, -p[2], p[3], -p[4] + c, -p[5] + h)
    B = lambda p: (p[0] + h, -p[1], p[2], -p[3], -p[4] + Fr(N, 2) * p[1], -p[5])
    Ai = lambda p: (-p[0], p[1] - h, -p[2], p[3], c - p[4], h - p[5])
    Bi = lambda p: (p[0] - h, -p[1], p[2], -p[3], -p[4] - Fr(N, 2) * p[1], -p[5])
    X = lambda p: (p[0] + 1, p[1], p[2], p[3], p[4] - N * p[1], p[5])
    Xi = lambda p: (p[0] - 1, p[1], p[2], p[3], p[4] + N * p[1], p[5])
    Y = lambda p: (p[0], p[1] + 1) + p[2:]
    Yi = lambda p: (p[0], p[1] - 1) + p[2:]
    T = lambda n: (lambda p: p[:4] + (p[4] + n, p[5]))
    W = lambda n: (lambda p: p[:5] + (p[5] + n,))
    return A, B, Ai, Bi, X, Xi, Y, Yi, T, W


def check_deck(k):
    A, B, Ai, Bi, X, Xi, Y, Yi, T, W = deck(k)
    pts = [tuple(Fr(a, 97) for a in v) for v in
           [(3, 5, 7, 11, 13, 17), (41, -29, 8, 60, -31, 2), (-55, 88, 9, -4, 71, 33)]]
    same = lambda f, g: all(f(p) == g(p) for p in pts)
    assert same(compose(A, A), Y) and same(compose(B, B), X)
    assert same(compose(A, B, A, B), compose(T(1), W(1)))
    assert same(compose(A, X, Ai), compose(T(-2 * k), Xi))
    assert same(compose(B, Y, Bi), compose(T(2 * k), Yi))
    assert same(compose(X, Y, Xi, Yi), T(-4 * k))
    # cones: AB fixes (x,y)=(3/4,1/4) up to X; T^k X AB fixes (1/4,1/4): both shift t and s by 1/2
    q, h = Fr(1, 4), Fr(1, 2)
    for f, base in ((compose(A, B), (-q, q)), (compose(T(k), X, A, B), (q, q))):
        p = base + (Fr(1, 97), Fr(2, 97), Fr(3, 97), Fr(4, 97))
        r = f(p)
        assert r[:2] == base and r[2:4] == (-p[2], -p[3])
        assert (r[4] - p[4], r[5] - p[5]) == (h, h)


def twisted_h1_order(k):
    """H_1(M_3; Z_E): generators d=A-B, T with 2d=T, 2k T=0 -> cyclic of order 4k."""
    # relation matrix rows (d,T): (2,-1), (0,2k); order = |det|
    return abs(2 * 2 * k)


# ------------------------------------------------------ (ii)-(iv) allowed periods
def frac(x):
    return x - (x.numerator // x.denominator)


def order(x):
    return frac(x).denominator


def dist_even(x):
    y = x % 2
    return min(y, 2 - y)


def n2_min(tau):
    """Smallest non-zero |p2 + tau p2'| for p2, p2' in 4Z. All offsets found in the paper lie in 4Z
    (steps of eight, common offset 0 or 4), so this is a lower bound for every offset class."""
    return Fr(4, tau.denominator)


def sectors(k, link_torsion):
    """All (n, h, delta, tau) compatible with flux on the wall."""
    c0 = Fr(-8, k)
    out = {}
    offs = [Fr(0), Fr(1, 2)] if link_torsion else [Fr(0)]
    for off in offs:
        cs_t = frac(c0 / 4 + off)
        if order(cs_t) not in FLUX_ORDERS:
            continue
        for np_ in range(1, 7):                       # order at the cones
            for j in range(np_):
                h = Fr(j, np_)
                if order(h) != np_ and not (np_ == 1 and j == 0):
                    continue
                cs_s = frac(2 * h - cs_t)
                n = lcm(order(cs_t), order(cs_s))     # order of the generic (u,v | t,s) triple
                if n not in FLUX_ORDERS:
                    continue
                for m in range(-3, 4):
                    p3 = -c0 + 8 * (h + m)
                    tau = -p3 / c0
                    assert 1 - tau == -k * (h + m) and frac((c0 + p3) / 4) == frac(cs_t + cs_s)
                    d = dist_even(k * (h + m))
                    key = (n, d)
                    if key not in out or abs(p3) < abs(out[key]["p3"]):
                        out[key] = dict(k=k, N=4 * k, c0=c0, link_torsion=bool(off), CS_t=cs_t, CS_s=cs_s,
                                        h=h, n=n, p3=p3, tau=tau, delta=d, n2min=n2_min(tau),
                                        wall=Fr(3, n))
    return sorted(out.values(), key=lambda r: (r["delta"], r["n"]))


def main():
    print("E8: order n of a commuting triple -> rank of its moduli space:", RANK,
          "; orders compatible with wall flux:", FLUX_ORDERS)
    # Witten's counting (proved by BFM): sum over components of (rank+1) = dual Coxeter number of E8
    phi = {n: sum(gcd(j, n) == 1 for j in range(1, n + 1)) for n in RANK}
    assert sum(phi[n] * (RANK[n] + 1) for n in RANK) == 30 and sum(phi.values()) == 12
    for k in range(1, 61):
        check_deck(k)
    print("deck relations and half shifts at both cones verified for N = 4 ... 240")
    print("twisted H_1 of the base: Z/4k; for k=1 this is Z/4 as in the paper:", twisted_h1_order(1) == 4)

    kmax = 2000
    strict = [k for k in range(1, kmax + 1) if order(Fr(-2, k)) in FLUX_ORDERS]
    loose = [k for k in range(1, kmax + 1)
             if any(order(Fr(-2, k) + o) in FLUX_ORDERS for o in (Fr(0), Fr(1, 2)))]
    anyflat = [k for k in range(1, kmax + 1)
               if any(order(Fr(-2, k) + o) <= 6 for o in (Fr(0), Fr(1, 2)))]
    print("N allowed by the (u,v,t) period, product OM5 links      :", [4 * k for k in strict])
    print("N allowed with extra discrete holonomy on the OM5 links :", [4 * k for k in loose])
    print("N allowed if no magnetic flux on the wall is required   :", [4 * k for k in anyflat])

    rows = []
    for k in loose:
        for r in sectors(k, True):
            rows.append(r)
    paper = [r for r in rows if r["N"] == 4 and r["delta"] == Fr(1, 6)]
    assert paper and abs(paper[0]["p3"]) == Fr(20, 3)   # tau=+-5/6 are equivalent
    assert paper[0]["n"] == 3
    assert paper[0]["n2min"] == Fr(2, 3) and paper[0]["wall"] == 1
    print("\n  N    c0     n  h     p3'     tau     delta  min|n2|  wall w  link torsion")
    for r in rows:
        print("%4d %6s %3d %5s %7s %7s %7s %6s %7s   %s" % (r["N"], r["c0"], r["n"], r["h"], r["p3"], r["tau"],
                                                           r["delta"], r["n2min"], r["wall"], r["link_torsion"]))
    smallest = min(abs(r["c0"] + r["p3"]) for r in rows if r["delta"] != 0)
    print("smallest |c0+p3'| with delta != 0: %s (the paper has 4/3)" % smallest)
    assert smallest == Fr(4, 3)
    out = [{a: (str(b) if isinstance(b, Fr) else b) for a, b in r.items()} for r in rows]
    write_csv("twist_sectors.csv", out, ["N", "c0", "n", "h", "CS_t", "CS_s", "p3", "tau", "delta", "n2min",
                                         "wall", "link_torsion"])
    write_json("twist_allowed.json", dict(strict=[4 * k for k in strict], with_link_torsion=[4 * k for k in loose],
                                          without_wall_flux=[4 * k for k in anyflat], E8_ranks=RANK))


if __name__ == "__main__":
    main()
