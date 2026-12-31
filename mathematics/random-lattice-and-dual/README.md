# Shortest vectors of a random lattice and its dual in dimension three

Sergey Ivliev · version 3, 30 December 2026 · [PDF, 18 pages](shortest_lengths_v3.pdf) · [source](shortest_lengths_v3.tex)

**Status:** `proved/agent` `verified-computationally`

## What it says

Take a random periodic box in three dimensions. Its shortest closed loop has length $r$, and its longest wave has wavelength $1/s$. Here $r$ and $s$ are the shortest nonzero lengths in a random lattice of volume one and in its dual lattice. The note gives the exact joint probability law of $(r,s)$.

- Let $\rho = rs$. If $\rho<1$, the two shortest vectors are orthogonal. In the coordinates $X=r^4/s^2$, $Y=s^4/r^2$ the density is constant on the unit square, which has probability $1/\zeta(3)\approx 0.8319$.
- The loop is shorter than one wavelength ($\rho<1$) with probability about 0.98241.
- At $\rho=1$ the density of $\rho$ jumps from about 0.301009 to 0.343593, because the wave can now complete exactly one cycle along the loop.
- The formulas are elementary on a region of probability 0.994434 and are bounded integrals elsewhere.
- The wave completes one full cycle along the loop with probability about 0.002675.

## What was checked

| Claim | Status | How |
|---|---|---|
| Theorems of the note | `proved/agent` | Proofs in the text. Claude read the proofs of an earlier version, which covered $\rho<1$, by hand. |
| Formulas for $\rho<1$ | `verified-computationally` | Seven complete finite orbits, counted in exact integer arithmetic, and random samples |
| Law for $\rho>1$ | `verified-computationally` | Direct integration and 20 million lattices in `anc/`; 100 million more in `independent-check/` |
| Probability 0.002675 of one full cycle | `verified-computationally` | Numerical integral with a statistical error of 0.0000017, not a certified bound |

The separate check uses a different program for the lattice reduction and fresh random numbers. Probability per million that $\rho$ exceeds a threshold:

| Threshold | Formula, integrated | 100 million lattices | Difference, standard errors |
|---|---|---|---|
| 1.00 | 17585.8 | 17588.9 | 0.2 |
| 1.05 | 5899.9 | 5907.1 | 0.9 |
| 1.10 | 1360.9 | 1357.2 | −1.0 |
| 1.15 | 130.07 | 127.99 | −1.8 |
| 1.20 | 0.414 | 0.380 | −0.5 |

**Not checked:** no independent mathematician has read the proofs. Novelty was checked only by a literature search.

**Where an error is most likely:** the count of orientations of vector pairs in (9.5), the claim in Lemma 9.2 that a finite list of vectors suffices, and the limit in Theorem 10.2.

## Run it

```bash
cd anc
python3 verify.py            # formulas and saved results, under a second
python3 verify.py --rerun    # everything again, about 25 seconds, needs a C compiler
```

```bash
cd independent-check
cc -O3 -o lat3_tail lat3_tail.c
./lat3_tail random 1000000007 25000000 808337
```

The line `TAIL` gives the number of lattices, then how many have $\rho$ above 1.00, 1.05, 1.10, 1.15 and 1.20. `output.txt` holds four such runs. The PDF is built with `tectonic shortest_lengths_v3.tex`.

## AI credits

- OpenAI ChatGPT: derivations, literature search, drafting and numerical checks, including the law above $\rho=1$.
- Anthropic Claude: review of the proofs of an earlier version, earlier verification code, revision of the text. Claude Opus 5.6 ran the check in `independent-check/` on 31 December 2026.

## Versions

- **v3**, 30 December 2026: joint density for the full range of $\rho$, the jump at one, the law of long loops with long waves.
- Earlier drafts covered $\rho<1$ and were not published.
