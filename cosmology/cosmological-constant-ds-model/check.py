"""Acceptance checks: (A) published numbers of arXiv:2612.30255v1, (B) internal consistency,
(C) regression against the stored results in expected/. Exit code 1 if anything fails."""
import csv
import json
import os
import sys

import numpy as np

from common import OUT, PUBLISHED

FAILS = []


def check(name, ok, detail=""):
    print("%s  %s%s" % ("PASS" if ok else "FAIL", name, ("  [" + detail + "]") if detail else ""))
    if not ok:
        FAILS.append(name)


def rel(a, b):
    return abs(a / b - 1) if b != 0 else abs(a)


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def load_json(path):
    with open(path) as f:
        return json.load(f)


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def stage_a():
    print("== A. published reference numbers ==")
    ref = load_json(os.path.join(OUT, "reference.json"))
    check("Lambda/M4^2 at the published fluxes", rel(ref["lam"], PUBLISHED["lam"]) < 1e-9,
          "%.13e vs %.13e" % (ref["lam"], PUBLISHED["lam"]))
    check("seven lengths at the minimum",
          max(rel(a, b) for a, b in zip(ref["lengths"], PUBLISHED["lengths"])) < 1e-9)
    check("three lowest Hessian eigenvalues / E",
          max(rel(a, b) for a, b in zip(ref["eig_over_E"][:3], PUBLISHED["hess_over_E"])) < 1e-6)
    sc = ref["scales"]
    check("physical scales 1/(l11 M4), kx/M4, H/M4",
          max(rel(sc["inv_l11"], PUBLISHED["inv_l11"]), rel(sc["kx"], PUBLISHED["kx"])) < 1e-6
          and rel(sc["H"], PUBLISHED["H"]) < 1e-9)
    check("Ewald sum vs brute-force winding sum", abs(ref["casimir_bruteforce"]["2000.0"] / ref["D"] - 1) < 1e-6)
    check("analytic Casimir gradient vs finite differences",
          max(abs(v) for v in ref["casimir_grad_fd_reldiff"].values()) < 1e-6)
    lad = {int(r["g"]): float(r["lam"]) for r in load_csv(os.path.join(OUT, "ladder.csv"))}
    for g, v in PUBLISHED["ladder"].items():
        check("ladder value at g=%d (x1e-36, 2 decimals)" % g, round(lad[g] / 1e-36, 2) == v,
              "%.4f vs %.2f" % (lad[g] / 1e-36, v))
    check("ladder step 79968->79976", round((lad[79976] - lad[79968]) / 1e-36, 2) == PUBLISHED["step_up"])
    check("ladder step 79856->79864", round((lad[79864] - lad[79856]) / 1e-36, 2) == PUBLISHED["step_low"])


def stage_b():
    print("== B. internal consistency ==")
    p = os.path.join(OUT, "flux_scan.csv")
    if os.path.exists(p):
        rows = load_csv(p)
        check("flux scan: every ladder has a stable dS rung", all(r["stable"] == "True" and float(r["lam"]) > 0 for r in rows),
              "%d ladders" % len(rows))
        check("flux scan: g is a multiple of 8 and g_eff lies above g*",
              all(int(r["g"]) % 8 == 0 and float(r["g_eff"]) >= float(r["g_eff_star"]) for r in rows))
        lin = max(rel(float(r["lam"]), float(r["step8"]) * (float(r["g_eff"]) - float(r["g_eff_star"])) / 8)
                  for r in rows if float(r["g_eff"]) - float(r["g_eff_star"]) > 0.05)
        check("flux scan: Lambda is linear in the detuning near g*", lin < 0.02, "max deviation %.1e" % lin)
    p = os.path.join(OUT, "twist_summary.json")
    if os.path.exists(p):
        e = load_json(p)["exponents"]
        exp = dict(lam=-30, g_eff_star=4, M11_GeV=-23 / 3, kx_GeV=-13, X=16 / 3, Y=10 / 3, U=4 / 3)
        dev = max(abs(e[k] - v) for k, v in exp.items())
        check("twist scaling exponents (-30, 4, -23/3, -13, 16/3, 10/3, 4/3)", dev < 0.02, "max deviation %.3f" % dev)
    p = os.path.join(OUT, "best_candidate.json")
    if os.path.exists(p):
        b = load_json(p)
        check("best candidate: all 11 Hessian eigenvalues positive", b["all_positive"])
        check("best candidate: independent of Ewald settings", b["settings_spread"] < 1e-6, "%.1e" % b["settings_spread"])
        check("best candidate: (n1,n2)->(-n1,-n2) symmetry", abs(b["symmetry_reldiff"]) < 1e-6)


def stage_c():
    print("== C. regression against expected/ ==")
    if not os.path.isdir("expected"):
        print("(no expected/ directory, skipped)")
        return
    specs = [("ladder.csv", ["g"], dict(lam=1e-6, net_ppm=1e-6)),
             ("flux_scan.csv", ["m1"], dict(g_eff_star=1e-9, g_eff=0, lam=1e-5, step8=1e-6, X=1e-7)),
             ("twist.csv", ["N"], dict(g_eff_star=1e-8, lam=1e-6, M11_GeV=1e-7, kx_GeV=1e-7)),
             ("sensitivity.csv", ["family", "value"], dict(g_eff_star=1e-8, lam=1e-6))]
    for name, key, cols in specs:
        a, b = os.path.join(OUT, name), os.path.join("expected", name)
        if not (os.path.exists(a) and os.path.exists(b)):
            print("(%s missing on one side, skipped)" % name)
            continue
        kf = lambda r: tuple("%.6g" % num(r[k]) if num(r[k]) is not None else r[k] for k in key)
        ra, rb = {kf(r): r for r in load_csv(a)}, {kf(r): r for r in load_csv(b)}
        common = sorted(set(ra) & set(rb))
        worst = 0.0
        for k in common:
            for c, tol in cols.items():
                d = rel(float(ra[k][c]), float(rb[k][c]))
                worst = max(worst, d / tol if tol > 0 else (0.0 if d == 0 else np.inf))
        check("%s matches expected (%d of %d rows compared)" % (name, len(common), len(rb)),
              len(common) > 0 and worst <= 1.0, "worst deviation / tolerance = %.2g" % worst)
    a, b = os.path.join(OUT, "best_candidate.json"), os.path.join("expected", "best_candidate.json")
    if os.path.exists(a) and os.path.exists(b):
        ja, jb = load_json(a), load_json(b)
        if (ja["n1"], ja["g_eff"]) == (jb["n1"], jb["g_eff"]):
            check("best candidate matches expected", rel(ja["lam"], jb["lam"]) < 1e-5,
                  "%.6e vs %.6e" % (ja["lam"], jb["lam"]))
        else:
            print("(best candidate differs from expected: shorter scan, skipped)")


if __name__ == "__main__":
    stage_a()
    stage_b()
    stage_c()
    print()
    if FAILS:
        print("FAILED: %d check(s): %s" % (len(FAILS), "; ".join(FAILS)))
        sys.exit(1)
    print("ALL CHECKS PASSED")
