#!/usr/bin/env python3
"""Check the tables and recover the periods from the light curves in this folder.

  python3 check.py          counts, and a blind period search for the three main targets
  python3 check.py --all    the same search for all 68 systems; prints a table

Only NumPy is needed. The search was written independently of the scripts in code/:
it sums the improvement in chi-squared over the filters, with a separate mean and
sinusoid in each filter, and evaluates the sums with a fast Fourier transform.
"""
import csv, gzip, pathlib, sys
from collections import defaultdict
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
FMIN, FMAX = 2.15, 45.0          # cycles per day, the range of the original search
MOON = 29.530589                 # synodic month, days
MAIN = ("J1435-1747", "J2114-0729", "J1140-1645")


def table(name):
    with open(HERE / name, newline="") as f:
        return list(csv.DictReader(f))


def light_curves(names=None):
    """{system: {filter: (time, magnitude, error)}}, medians of each ZTF object removed."""
    raw = defaultdict(list)
    total = 0
    with gzip.open(HERE / "ztf_light_curves.csv.gz", "rt", newline="") as f:
        for r in csv.DictReader(f):
            total += 1
            if names is None or r["name"] in names:
                raw[r["name"], r["filter"], r["ztf_oid"]].append(
                    (float(r["hmjd"]), float(r["mag"]), float(r["mag_err"])))
    parts = defaultdict(lambda: defaultdict(list))
    for (name, band, _), rows in raw.items():
        t, m, e = np.array(rows).T
        if len(t) < 20:
            continue
        m = m - np.median(m)
        keep = abs(m) < max(6 * 1.4826 * np.median(abs(m)), 0.1)
        parts[name][band].append(np.array([t[keep], m[keep], np.hypot(e[keep], 0.01)]))
    out = {n: {b: np.concatenate(v, axis=1) for b, v in bands.items()} for n, bands in parts.items()}
    return out, total


def search(bands):
    """Frequencies and the summed improvement in chi-squared, scaled to chi2/N = 1."""
    t0 = min(b[0].min() for b in bands.values())
    span = max(b[0].max() for b in bands.values()) - t0
    size = 2 ** int(np.ceil(np.log2(4 * span * 2 * FMAX * 6)))
    step = 1 / (4 * span)                       # frequency step
    dt = 1 / (step * size)                      # time cell of the grid
    k = np.arange(int(np.ceil(FMIN / step)), int(FMAX / step))
    gain, chi2, number = np.zeros(len(k)), 0.0, 0
    for t, m, e in bands.values():
        if len(t) < 30:
            continue
        w = 1 / e**2
        moon = 2 * np.pi * t / MOON
        A = np.c_[np.ones(len(t)), np.cos(moon), np.sin(moon)]
        m = m - A @ np.linalg.lstsq(A * np.sqrt(w)[:, None], m * np.sqrt(w), rcond=None)[0]
        cell = np.rint((t - t0) / dt).astype(int)
        sw = np.fft.rfft(np.bincount(cell, w, size))
        sy = np.fft.rfft(np.bincount(cell, w * m, size))[k]
        W, w1, w2 = w.sum(), sw[k], sw[2 * k]
        C, S = w1.real, -w1.imag
        CC = (W + w2.real) / 2 - C * C / W
        SS = (W - w2.real) / 2 - S * S / W
        CS = -w2.imag / 2 - C * S / W
        mean = (w * m).sum()
        YC, YS = sy.real - mean * C / W, -sy.imag - mean * S / W
        gain += (YC**2 * SS - 2 * YC * YS * CS + YS**2 * CC) / (CC * SS - CS**2)
        chi2 += (w * m**2).sum() - mean**2 / W
        number += len(t)
    f = k * step
    gain[abs(f - np.rint(f)) < 0.045] = 0       # daily aliases, as in the original search
    return f, gain / ((chi2 - gain.max()) / number), span


def recover(bands, period_h):
    """Where the adopted period (or half of it) stands in the blind search."""
    f, gain, span = search(bands)
    best = f[gain.argmax()]
    other = gain[abs(f - best) > 0.05].max()
    margin = (gain.max() - other) / (2 * np.log(10))
    orbit = 24 / period_h
    tolerance = max(1.5 / span, 1e-4 * orbit)   # the table gives most periods to 0.0001 h
    for label, target in (("half the period", 2 * orbit), ("the period", orbit)):
        if abs(best - target) < tolerance:
            return label, best, margin, 0.0
    near = gain[(abs(f - 2 * orbit) < 2 * tolerance) | (abs(f - orbit) < tolerance)]
    return "another frequency", best, margin, (gain.max() - near.max()) / (2 * np.log(10))


def expect(what, found, stated):
    ok = found == stated
    print(f"{'ok  ' if ok else 'FAIL'} {what}: {found}" + ("" if ok else f", the text says {stated}"))
    return ok


def main():
    every = "--all" in sys.argv[1:]
    one, two = table("table1_periodic_systems.csv"), table("table2_candidate_pairs.csv")
    curves, points = light_curves(None if every else MAIN)
    short = [r for r in one if r["in_period_range_2p0_3p3h"] == "True"]
    known = [r for r in one if r["status"].startswith("published")]
    new = [r for r in short if r["status"] == "not_found_in_checked_sources"]
    good = [
        expect("candidate pairs", len(two), 1206),
        expect("pairs with a period search", sum(r["ztf_period_searched"] == "True" for r in two), 475),
        expect("periodic systems", len(one), 68),
        expect("all of them among the candidate pairs",
               {r["gaia_dr3_source_id"] for r in one} <= {r["gaia_dr3_source_id"] for r in two}, True),
        expect("periods of 2.0-3.3 h", len(short), 38),
        expect("the flag agrees with the period",
               all((2.0 <= float(r["period_h"]) <= 3.3) == (r in short) for r in one), True),
        expect("no earlier period found and no strong alias",
               sum(r["alias_unambiguous"] == "True" for r in new), 15),
        expect("orbital period in the literature", len(known), 13),
        expect("  of these the published value agrees",
               sum(abs(float(r["published_period_h"]) / float(r["period_h"]) - 1) < 0.005 for r in known), 11),
        expect("  of these the published value is half",
               sum(abs(2 * float(r["published_period_h"]) / float(r["period_h"]) - 1) < 0.005 for r in known), 2),
        expect("light curve points", points, 108806),
    ]
    period = {r["name"]: float(r["period_h"]) for r in one}
    flag = {r["name"]: r["alias_unambiguous"] == "True" for r in one}
    found = defaultdict(list)
    for name in (period if every else MAIN):
        label, best, margin, deficit = recover(curves[name], period[name])
        found[label].append(name)
        print(f"     {name:11s} P = {period[name]:.4f} h   strongest signal {24 / best:.5f} h = {label}"
              f"   margin 10^{margin:.1f}" + (f", adopted one lower by 10^{deficit:.1f}" if deficit else "")
              + ("" if flag[name] else "   [marked as ambiguous]"))
    hit = len(found["half the period"]) + len(found["the period"])
    if every:
        print(f"\nstrongest signal at the adopted period or half of it: {hit} of {len(period)}")
        print("among the systems without a competing alias:",
              sum(flag[n] for n in found["half the period"] + found["the period"]), "of", sum(flag.values()))
        print("elsewhere:", ", ".join(found["another frequency"]) or "none")
    else:
        good.append(expect("main targets recovered by a blind search", hit, 3))
    return 0 if all(good) else 1


if __name__ == "__main__":
    sys.exit(main())
