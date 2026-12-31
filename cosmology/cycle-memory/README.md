# Can a field remember which cycle closed?

*Conditional scalar fluctuations on a fixed three-torus*

Sergey Ivliev · 30 December 2026, working draft · [PDF, 9 pages](cycle_memory.pdf) · [source](cycle_memory.tex)

A popular version of 5 pages, *What do waves remember after the Big Bang?*: [PDF](relics.pdf) · [source](relics.tex)

**На русском** (популярная версия, оригинал): [PDF](relics_ru.pdf) · [исходник](relics_ru.tex)

**Status:** `proved/agent` `verified-computationally`

## What it says

A universe can be finite without an edge, like a three-dimensional torus. In some models of its quantum birth, one of the circles of the torus shrinks smoothly to a point at the beginning. Different circles could have closed. If two such histories end in exactly the same space, does anything still tell them apart?

For a free massless field on a specified geometry (the continued AdS soliton) the note proves:

- **The statistics remember.** The exact variances of the waves determine the circle that closed, up to sign. Six wave directions suffice.
- **One universe is not enough.** A single realization can never decide between two histories with certainty, even with access to every wave.
- **An example.** For one pair of histories, the full field in the volume lets an optimal test guess right 58.3% of the time. A simplified model of the sky at large angles gives 55.3%, and 51.1% when the orientation is unknown. A coin toss gives 50%.

## What was checked

| Claim | Status | How |
|---|---|---|
| Theorem, parts 1 to 3 | `proved/agent` | Proofs in the text |
| Numbers of the example | `verified-computationally` | `relic.py`, `rotate.py`. The full run was repeated with newer Python and NumPy versions and gave the same tables. |
| Directional response in Section 7 | `verified-computationally` | `gradient.py`. The box sizes test convergence and give no rigorous error bound. |

**Not checked:** no independent physicist or mathematician has read it. The numerical bound combines computed modes with an analytic tail and is not a certified interval computation.

**What it does not say:** no sky data are used, and this is not a detection. The step from the field to temperature on the sky is a hypothetical linear conversion in a simplified Sachs–Wolfe picture. The note does not compute the full no-boundary state.

**Where to look first:** the prescription for the analytic continuation in Section 2, on which the sign of the effect depends.

## Run it

```bash
python3 relic.py --out reproduce --full
python3 rotate.py --out reproduce --full     # the longest step
python3 gradient.py --out reproduce
```

Run them in this order: the second script reads the covariance matrices written by the first. Without `--full` the first two do a quick test with fewer modes. Needs NumPy. The whole run takes about a minute.

To build the PDF use `tectonic cycle_memory.tex`. Times New Roman and Arial must be installed.

<details>
<summary>What the tables in <code>results/</code> contain</summary>

The torus has unit volume. Integer triples `i,j,h` give a dual vector `(i, j, h-0.4*j)`, and one sign of each wave is counted. History A contracts the x cycle and B the y cycle, both of length one.

| File | Contents |
|---|---|
| `kernel.csv` | Precision responses for K from 1.5 to 18 |
| `modes.csv` | One complex coefficient per pair of opposite waves, with predicted powers |
| `field.csv` | Relative entropies in nats and optimal success, orientation known |
| `cov_A.csv`, `cov_B.csv` | Covariances in a real harmonic basis, 77 by 77, multipoles 2 to 8 |
| `ell.csv` | Block traces divided by 2ℓ+1 and their ratios |
| `multipoles.csv` | Success and entropy against the largest multipole |
| `sensitivity.csv` | Checks of the sky truncation and radius |
| `orientation.csv` | Success when the orientation is unknown, with Monte Carlo errors |
| `gradient.csv` | Two directional derivatives for several box sizes |
| `checks.txt` | Diagnostics of the exact kernel and the likelihood |

</details>

## AI credits

OpenAI ChatGPT: derivation, implementation and writing, including the popular version in Russian. Claude Opus 5.6 repeated the full computation and translated the popular version on 31 December 2026.

## Versions

- 31 December 2026: the popular version was added in Russian and English. Dashes and apostrophes in the PDF were corrected, with no change to the content.
- 30 December 2026: working draft.
