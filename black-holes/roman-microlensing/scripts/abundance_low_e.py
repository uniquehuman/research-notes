#!/usr/bin/env python3
"""P_zeta required for f_PBH = 1 with the two low-ellipticity columns measured on 4-6 Dec 2026 added to the thresholds.

abundance_from_thresholds.py (the four-column estimate of the paper; its default output is not touched by this script)
lets the threshold rise from the spherical value to the first elliptical column, e = 0.065, as (e / 0.065)^q with
q = 1/2, 1, 2. The runs s1b_mu0.04_e0.015_ll and s1b_mu0.04_e0.03_ll (eight levels) put the full sphere of mu = 0.04 at
229.4 t_H (e = 0.015) and 243.1 t_H (e = 0.03), against 128.5 (e = 0) and 251.9 (e = 0.065): none of the three shapes
holds. Here the two points enter as columns and the unknown shape is moved below e = 0.015.

The two new columns have one amplitude each, so their dependence on the deadline D is not measured. Assumptions, all
of them switchable:
  * D >= D_j (the formation time of mu = 0.04 in that column): upper edge the measured 0.040; lower edge
    0.040 (D / D_j)^(-1/n) with the slope n of the e = 0.065 column, n = 3.56 (--slope; 1.5 is the slope of the sphere).
  * D < D_j: lower edge the same power law; upper edge a fixed multiple of t_C(0) (the full sphere of mu = 0.04:
    2.763 and 2.928 t_C(0)), not above the upper edge of the e = 0.065 column.
  * D = inf: upper edges only (0.040), as for the other columns.
  * between the columns e = 0.015, 0.03, 0.065, 0.13, 0.2 the threshold is linear in e, flat beyond 0.2.
  * below e = 0.015 (not measured): mu_th = sph + (mu_th(0.015) - sph) (e / 0.015)^q.
      main band   q = 1/2, 1, 2, the family of the paper restarted at the lowest measured column;
      "trend"     q taken from the two lowest columns, q = ln[(mu_th(0.03) - sph) / (mu_th(0.015) - sph)] / ln 2
                  (the measured rise between 0.015 and 0.03 continued to e -> 0);
      "step"      q = 0: the e = 0.015 threshold for every e > 0.
C, gamma_M and the peak statistics are those of abundance_from_thresholds.py; gamma_M is not redone here.

Usage (repository root): python3 scripts/abundance_low_e.py [--slope 3.56] [--csv docs/tables/abundance_low_e.csv]
Prints the table of the paper (four columns, recomputed and compared with the stored csv) next to the six-column one,
the window point and (1 GeV, D = 300) per shape, the variants, and which peaks collapse.
"""
import argparse, csv, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import abundance_from_thresholds as A  # noqa: E402

E1, D1, K1 = 0.015, 229.396, 2.763      # full sphere of (0.04, 0.015): t_H and t_C(0)  (T1, s1b_mu0.04_e0.015_ll)
E2, D2, K2 = 0.030, 243.069, 2.928      # full sphere of (0.04, 0.03)                   (T1, s1b_mu0.04_e0.03_ll)
MU0 = 0.040
E_COLS6 = np.array([E1, E2, A.E_K, 0.13, 0.2])
INF = float("inf")


def th_low(D, Dj, kj, n):
    """band [lo, hi] of a one-point column: mu = 0.04 forms at Dj; slope n of t_form ~ mu^-n is borrowed"""
    if not np.isfinite(D):
        return 0.0, MU0
    lo = MU0 * (D / Dj) ** (-1.0 / n)
    hi = MU0 if D >= Dj else min(A.mu_of_ktC0(D, kj), A.th_e0065(D)[1])
    return min(lo, hi), hi


def columns(D, side, n):
    return np.array([th_low(D, D1, K1, n)[side], th_low(D, D2, K2, n)[side], A.th_e0065(D)[side], A.th_e013(D)[side], A.th_e02(D)[side]])


def q_trend(D, side, n):
    """exponent of the rise between the two lowest columns (0 when they are equal)"""
    sph = A.th_sph(D); c = columns(D, side, n)
    if c[0] <= sph or c[1] <= c[0]:
        return 0.0
    return float(np.log((c[1] - sph) / (c[0] - sph)) / np.log(E2 / E1))


def model6(e, D, side, q, n):
    """six columns; q: a number, or "trend" (see the docstring); q = 0 is the step"""
    sph = A.th_sph(D); c = columns(D, side, n)
    if q == "trend":
        q = q_trend(D, side, n)
    e = np.clip(np.asarray(e, dtype=float), 0.0, 0.2)
    low = sph + (c[0] - sph) * (np.minimum(e, E1) / E1) ** q
    return np.where(e <= E1, low, np.interp(e, E_COLS6, c))


def P_of(th, TRH, C, gM):
    s = A.sigma_for_beta(1.0 / (1.7e9 * TRH), (lambda e, th=th: th), C, gM)
    return s * s


def who(th, TRH, gM):
    """10/50/90 % of nu and of e over the collapsing peaks at the sigma_zeta of f_PBH = 1 (C = 0.30)"""
    s = A.sigma_for_beta(1.0 / (1.7e9 * TRH), (lambda e, th=th: th), 0.300, gM)
    w2 = A.W_NU[:, None] * A.PE * ((A.NU_GRID[:, None] * s) > th[None, :])
    wn = np.trapezoid(w2, A.E_GRID, axis=1); cn = np.cumsum(wn) / wn.sum()
    de = np.gradient(A.E_GRID); we = np.trapezoid(w2, A.NU_GRID, axis=0) * de; ce = np.cumsum(we) / we.sum()
    g = lambda c, x, p: x[np.searchsorted(c, p)]
    below = float(we[A.E_GRID < E1].sum() / we.sum())
    return (g(cn, A.NU_GRID, 0.1), g(cn, A.NU_GRID, 0.5), g(cn, A.NU_GRID, 0.9), g(ce, A.E_GRID, 0.1), g(ce, A.E_GRID, 0.5), g(ce, A.E_GRID, 0.9), below)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slope", type=float, default=A.N_K, help="n of t_form ~ mu^-n for the two new columns (default: the e = 0.065 value)")
    ap.add_argument("--q", nargs="*", type=float, default=[0.5, 1.0, 2.0])
    ap.add_argument("--C", nargs=2, type=float, default=[0.300, 0.42])
    ap.add_argument("--gammaM", nargs=2, type=float, default=[0.04, 0.2])
    ap.add_argument("--TRH", nargs="*", type=float, default=[0.004, 1.0, 100.0, 1e4, 1e5])
    ap.add_argument("--csv", default="docs/tables/abundance_low_e.csv")
    ap.add_argument("--ref", default="docs/tables/abundance_from_thresholds.csv", help="stored four-column table, for the check")
    a = ap.parse_args()
    n = a.slope; Ds = [100.0, 300.0, 1000.0, INF]
    gam = lambda D: tuple(a.gammaM) if np.isfinite(D) else A.GAMMA_LATE
    sides = lambda D: (0, 1) if D <= A.D_BAND_MAX else (1,)

    print(f"columns used, [lower, upper] edges (slope n = {n:.2f} for the two new columns):")
    for D in Ds + [229.4, 243.1]:
        c0, c1 = columns(D, 0, n), columns(D, 1, n)
        print(f"  D = {D:>6}: sph {A.th_sph(D):.4f}  " + "  ".join(f"e={e:g} [{x:.4f}, {y:.4f}]" for e, x, y in zip(E_COLS6, c0, c1))
              + f"   trend q lo/hi: {q_trend(D, 0, n):.3f} / {q_trend(D, 1, n):.3f}")

    rows = []
    def band(model, T, D, qs, tag):
        v = []
        for q in qs:
            for sd in sides(D):
                th = model(A.E_GRID, D, sd, q)
                for C in a.C:
                    for g in gam(D):
                        P = P_of(th, T, C, g); v.append(P)
                        rows.append(dict(columns=tag, TRH_GeV=T, D=D, shape=q, band=("lo", "hi")[sd], C=C, gammaM=g, P_zeta=P, slope_new_columns=("" if tag == "four" else n)))
        return min(v), max(v)

    m4 = lambda e, D, sd, q: A.model_Q(e, D, sd, q)
    m6 = lambda e, D, sd, q: model6(e, D, sd, q, n)
    # check: the four-column band recomputed here against the stored table of the paper
    if os.path.exists(a.ref):
        ref = {}
        for r in csv.DictReader(open(a.ref)):
            ref.setdefault((float(r["TRH_GeV"]), float(r["D"])), []).append(float(r["P_zeta"]))
    else:
        ref = None
    print("\nP_zeta for f_PBH = 1, band over q = " + "/".join(f"{q:g}" for q in a.q) + ", both edges (upper edges only for D = inf), C and gamma_M")
    print("T_RH [GeV] | D | four columns (paper) | six columns | ratio of the lower ends | ratio of the upper ends | check against the stored table")
    worst = 0.0
    for T in a.TRH:
        for D in Ds:
            b4 = band(m4, T, D, a.q, "four"); b6 = band(m6, T, D, a.q, "six")
            chk = ""
            if ref is not None and (T, D) in ref:
                r0, r1 = min(ref[(T, D)]), max(ref[(T, D)]); dev = max(abs(b4[0] / r0 - 1), abs(b4[1] / r1 - 1)); worst = max(worst, dev)
                chk = f"stored {r0:.3e}-{r1:.3e}, deviation {dev:.1e}"
            print(f"{T:10.3g} | {D:>6} | {b4[0]:.2e}-{b4[1]:.2e} | {b6[0]:.2e}-{b6[1]:.2e} | {b6[0] / b4[0]:.2f} | {b6[1] / b4[1]:.2f} | {chk}")
    print(f"largest deviation of the recomputed four-column band from the stored table: {worst:.1e}")

    har = lambda T: A.P_required(A.beta_harada, 1.0 / (1.7e9 * T))
    print("\npoints of the text (band over both edges, C and gamma_M; per shape at C = 0.30, band over the edges and gamma_M):")
    for T, D, name in ((3e4, 1000.0, "window point (1e19 g, 3e4 GeV, D = 1000)"), (1e5, 1000.0, "(1e5 GeV, D = 1000)"), (1.0, 300.0, "(1 GeV, D = 300)"), (1e5, 100.0, "(1e5 GeV, D = 100)")):
        b4 = band(m4, T, D, a.q, "four-text"); b6 = band(m6, T, D, a.q, "six-text")
        print(f"  {name}: four columns {b4[0]:.3e}-{b4[1]:.3e}; six columns {b6[0]:.3e}-{b6[1]:.3e}; hoop law sigma^5 {har(T):.3e} (ratio to the six-column band {har(T) / b6[1]:.1f}-{har(T) / b6[0]:.1f})")
        for q in a.q:
            v4 = [P_of(m4(A.E_GRID, D, sd, q), T, 0.300, g) for sd in (0, 1) for g in a.gammaM]
            v6 = [P_of(m6(A.E_GRID, D, sd, q), T, 0.300, g) for sd in (0, 1) for g in a.gammaM]
            print(f"      q = {q:g}: four {min(v4):.3e}-{max(v4):.3e}; six {min(v6):.3e}-{max(v6):.3e}")
        for tag, q in (("trend", "trend"), ("step", 0.0)):
            b = band(m6, T, D, [q], "six-" + tag)
            print(f"      {tag} below e = 0.015: {b[0]:.3e}-{b[1]:.3e} (hoop law / {har(T) / b[1]:.1f}-{har(T) / b[0]:.1f})")
        for n2 in (1.5, 4.43):
            mm = lambda e, D, sd, q, n2=n2: model6(e, D, sd, q, n2)
            b = band(mm, T, D, a.q, f"six-slope{n2:g}")
            print(f"      slope n = {n2:g} for the two new columns: {b[0]:.3e}-{b[1]:.3e}")

    print("\nD = inf, upper edges only (largest over C and gamma_M = 0.9-1.4), per shape; four columns | six columns | step:")
    for T in a.TRH:
        f = lambda m, q: max(P_of(m(A.E_GRID, INF, 1, q), T, C, g) for C in a.C for g in A.GAMMA_LATE)
        print(f"  T_RH = {T:g}: " + "  ".join(f"q = {q:g}: {f(m4, q):.2e} | {f(m6, q):.2e}" for q in a.q) + f"  step: {f(m6, 0.0):.2e}")

    print("\ncollapsing peaks at f_PBH = 1 (C = 0.30, gamma_M = 0.1): nu 10/50/90 %; e 10/50/90 %; share of the collapsing peaks with e < 0.015")
    for T, D in ((3e4, 1000.0), (1.0, 300.0)):
        for sd in (0, 1):
            for tag, m, qs in (("four", m4, a.q), ("six", m6, list(a.q) + ["trend", 0.0])):
                for q in qs:
                    w = who(m(A.E_GRID, D, sd, q), T, 0.1)
                    print(f"  T_RH = {T:g}, D = {D:g}, {('lo', 'hi')[sd]}, {tag}, q = {q}: nu {w[0]:.2f}/{w[1]:.2f}/{w[2]:.2f}; e {w[3]:.4f}/{w[4]:.4f}/{w[5]:.4f}; e < 0.015: {100 * w[6]:.0f} %")

    if a.csv:
        os.makedirs(os.path.dirname(a.csv), exist_ok=True)
        with open(a.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
        print(f"\n{len(rows)} rows written to {a.csv}")


if __name__ == "__main__":
    main()
