"""Reproduce the numerical tables for the three-dimensional torus paper.

Run python3 verify.py to read the supplied counts, or use
python3 verify.py --rerun to generate them in a temporary directory.
No third-party Python packages are needed.
"""

import argparse
from math import asin, asinh, log, pi, sin, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
PRIMES = (17, 53, 101, 211, 503, 1009, 2003)
SAMPLE = (1000000007, 20000000, 12345)
Z = 1.2020569031595942854
C = 2 - log(27 / 4)
K0 = sqrt(3) / 2
DISPLAYED = (0, 1, 2, 3, 4, 5, 10, 11)


def product(c):
    return 2 * c**2 * (2.5 - log(27 * c / 4)) / Z


def marginal(a):
    return (2 * pi * a**3 / 3 - 11 * a**6 / 12) / Z


def correction(t):
    d = min(0.5, sqrt(max(1 - t**2, 0)))
    return 2 * (d * (1 - 3 * t**2) - d**3 / 3 + 2 * t**3 * asin(d))


def rectangle(a, b):
    return (3 * a*a * b*b - 11 * (a**6 + b**6) / 12
            + a**6 * correction(b / a**2) + b**6 * correction(a / b**2)) / Z


def mixed(a, b):
    """Equation (8.1) after k=sin(theta), by composite Simpson quadrature."""
    assert 0 < b <= a*a <= 1
    t = b / a**2
    if t <= K0:
        return 0.0
    n = 2048
    width = (asin(t) - pi / 3) / n
    total = 0.0
    for i in range(n + 1):
        k = sin(pi / 3 + width * i)
        multiplier = 1 if i in (0, n) else 4 if i % 2 else 2
        total += multiplier * (t - k)**2 * (2 * t + k)
    return 2 * a**6 / Z * width * total / 3


def side_antiderivative(x):
    return x - 2 * (sqrt(x * (x - 1)) - asinh(sqrt(x - 1)))


def targets():
    events = [
        ("rho<0.5", product(0.5)), ("rho<1", product(1)),
        ("square", 1 / Z), ("J(.9,.75)", rectangle(.9, .75)),
        ("H(1,1)", 1 + (3 - 4 * pi / 3) / Z), ("G(.9,.75)", mixed(.9, .75))
    ]
    for a in (0.5, 0.8, 1.0):
        for name in ("r", "s"):
            events.append((f"{name}<={a}", marginal(a)))
    for i in range(4):
        left = side_antiderivative(1 + i / 12)
        right = side_antiderivative(1 + (i + 1) / 12)
        events.append((f"side {i}", .75 * (right - left) / Z))
    for i in range(4):
        events.append((f"quarter {i}", .25 / Z))
    events.append(("Q given rho<.1", 1 - C / (log(10) + C + .5)))
    return events


def read_counts(filename, args, executable):
    saved = (ROOT / filename).read_text().splitlines()
    if executable is not None:
        fresh = subprocess.check_output([str(executable), *map(str, args)], text=True)
        if saved != fresh.splitlines():
            raise ValueError(f"Mismatch in {filename}")
    assert saved[0].endswith("Kmax=1")
    counts = [list(map(int, row.split())) for row in saved[1:22]]
    assert len(counts) == 21
    for index, (j, hits, n) in enumerate(counts):
        assert j == index and 0 <= hits <= n and n > 0
    assert sum(row[1] for row in counts[16:20]) == counts[2][1]
    return counts, [row for row in saved[22:] if row.startswith("shell ")]


def simpson_half(f, n=4096):
    """Integrate over [0,1/2] with an even number of panels."""
    assert n > 0 and n % 2 == 0
    return sum((1 if i in (0, n) else 4 if i % 2 else 2) * f(i/(2*n))
               for i in range(n+1)) / (6*n)


def upper_law():
    # Use y=1/(1-u^2) to remove a square root at y=1.
    def kfun(u):
        return pi * (pi/3 - (1-2*u)/sqrt(1-u*u) - 2*asin(u))

    def integrand(u):
        w = 1-u*u
        h = 1-2*u
        return (u*u*(h+kfun(u)) - pi*h*sqrt(w)*(u*u/w+log(w))) * 2*u/w**2

    def reversed_order(u):
        k = 1/sqrt(1-u*u)
        return k*log(k)-k+1

    extra = 2/Z * simpson_half(integrand)
    left = 4*C/Z
    jump = 4/Z * simpson_half(lambda u: 2*u*kfun(u)/(1-u*u))
    check = 16*pi/Z * simpson_half(reversed_order)
    assert abs(jump-check) < 1e-13
    assert abs(extra - 2/Z * simpson_half(integrand, 2048)) < 1e-12
    print("\nSection 10")
    print(f"Mass below one {product(1):.12f}, sides above one {extra:.12f}")
    print(f"Elementary part {product(1)+extra:.12f}, corner {1-product(1)-extra:.12f}")
    print(f"Slope at one, left {left:.12f}, right {left+jump:.12f}")
    print(f"Jump {jump:.12f}, reversed integral {check:.12f}, increase {100*jump/left:.6f}%")


def upper_table(executable):
    rows = (ROOT / "integral.txt").read_text().splitlines()
    if executable is not None:
        binary = executable.parent / "integrate"
        subprocess.run(["cc", "-O3", "-std=c11", str(ROOT / "integrate.c"),
                        "-o", str(binary), "-lm"], check=True)
        fresh = subprocess.check_output([str(binary)], text=True).splitlines()
        assert rows[0] == fresh[0] and len(rows) == len(fresh)
        for a, b in zip(rows[1:], fresh[1:]):
            p, q = a.split(), b.split()
            assert p[0] == q[0] and len(p) == len(q) == 7
            for x, y in zip(p[1:], q[1:]):
                assert abs(float(x) - float(y)) <= 1e-12 + 1e-8 * abs(float(x))
        print("Regenerated integrals agree with the reference file.")

    raw = (ROOT / "large.txt").read_text().splitlines()
    tails = {int(k): tuple(map(int, values)) for name, k, *values in map(str.split, raw)
             if name == "tail"}
    n = SAMPLE[1]
    assert sum(tails[1000]) + int(raw[2].split()[1]) == n
    assert "equal_pair 0" in raw
    print("\nTable 11.3 in parts per million")
    print("   c       zero        one        sum       SE     sample     hits")
    assert [int(r.split()[0]) for r in rows[1:]] == [1000,1020,1050,1100,1150,1200]
    for row in rows[1:]:
        key, *data = row.split()
        k = int(key)
        p0, se0, p1, se1, prob, se = map(float, data)
        assert abs(p0+p1-prob) < 1e-12 and min(se0, se1, se) > 0
        zero, one, ties, equal = tails[k]
        hits = zero+one+ties
        print(f"{k/1000:4.2f} {p0*1e6:10.4f} {p1*1e6:10.4f} {prob*1e6:10.4f}"
              f" {se*1e6:8.5f} {1e6*hits/n:10.4f} {hits:8d}")
        if k == 1000:
            print(f"Exact total {1e6*(1-product(1)):.6f} ppm, deviation {(prob+product(1)-1)/se:+.3f} SE")
            print(f"One cycle {p1:.10f} +/- {se1:.10f}, counts {zero}, {one}, {ties} tied")
    local = tails[1000][1] - tails[1001][1]
    assert tails[1000][2] == tails[1001][2] and tails[1000][3] == tails[1001][3] == 0
    print(f"One cycle on (1,1.001], count {local}, mass per unit length {1000*local/n:.8f}")


def report(executable):
    print("Table 8.1")
    for d in (1e-2, 1e-3, 1e-4):
        value = mixed(.9, K0 * .9**2 + d)
        print(f"{d:g}  {value:.6e}  {value / d**3:.6f}")
    print(f"Limit {2 * sqrt(3) / Z:.9f}")
    for a, b in ((.9, .75), (.902, .75), (.9, .6), (1, 1), (.5, .25)):
        value = mixed(a, b)
        diff = marginal(b) - rectangle(a, b)
        assert abs(diff - value) < 1e-12
        print(f"G({a},{b})  quadrature {value:.15f}  subtraction {diff:.15f}")
    assert abs(1 - 2 * marginal(1) + rectangle(1, 1) - (1 + (3 - 4*pi/3)/Z)) < 1e-14

    print("\nTable 11.1, followed by G(.9,.75) counts")
    for p in PRIMES:
        counts, shells = read_counts(f"prime{p}.txt", (p,), executable)
        assert counts[0][2] == p*p+p+1
        print(p, counts[0][2], *(f"{h/n:.6f}" for _, h, n in counts[:5]), counts[5][1])
        if p == 2003:
            histogram = {int(d): int(h) for _, d, h in map(str.split, shells)}
            assert sum(histogram.values()) == counts[5][1]
            print("Rare cases by D", histogram)
            new_hits = sum(h for d, h in histogram.items() if 500**6 * d**3 > 451**6 * p**2)
            print("At a=.902", new_hits, f"{new_hits / (p*p+p+1):.9f}")

    print("\nTable 11.2 (*) and other diagnostics")
    counts, _ = read_counts("large.txt", SAMPLE, executable)
    assert counts[0][2] == SAMPLE[1]
    errors = []
    print("   Event             Hits  Denominator   Estimate      Haar         SE      z")
    for (i, hits, n), (label, haar) in zip(counts, targets()):
        q = hits / n
        se = sqrt(q * (1 - q) / n)
        z = (q - haar) / se
        errors.append(abs(z))
        mark = "*" if i in DISPLAYED else " "
        print(f"{mark} {label:15} {hits:9d} {n:10d}  {q:.8f}  {haar:.8f}  {se:.8f}  {z:+.4f}")
    print("Max |z| displayed / all", round(max(errors[i] for i in DISPLAYED), 4),
          round(max(errors), 4))
    if executable is not None:
        print("All regenerated counts match.")
    upper_law()
    upper_table(executable)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true")
    args = parser.parse_args()
    if args.rerun:
        with TemporaryDirectory() as tmp:
            executable = Path(tmp) / "audit"
            subprocess.run(["cc", "-O3", "-std=c11", "-ftrapv", str(ROOT / "audit.c"),
                            "-o", str(executable)], check=True)
            report(executable)
    else:
        report(None)
