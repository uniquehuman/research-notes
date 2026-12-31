# Geometry, channels, and range in an inverse problem for quantum walks

Sergey Ivliev · 30 December 2026 · [PDF, 10 pages](geometry_and_range.pdf) · [source](geometry_and_range.tex)

**Status:** `proved/agent` `verified-computationally`

## What it says

Suppose we know how the total return amplitude of a quantum walk changes after every number of steps. How much space does a walk need to reproduce these data?

Each site carries $d$ complex amplitudes (channels), sites lie in $s$ dimensions at mutual distance at least one, and one step reaches at most distance $R$. An antiunitary symmetry with $J^2=-I$ acts on each site. When both walks can be chosen for the target, the minimal triples $(s,d,R)$ are

$$(1,2,2),\qquad (1,4,1),\qquad (2,2,1).$$

So one can pay with a longer step, with more channels, or with a zigzag in the plane. Fixing the reference walk to a translation changes the answer. The note also gives an exact one-channel model when the symmetry may mix sites, and finds its sharp power law in two examples.

It continues [How localized can a perturbation of a shift be?](../localized-shift-perturbation/).

## What was checked

| Claim | Status | How |
|---|---|---|
| Theorems of the note | `proved/agent` | Proofs in the text |
| The constructions | `verified-computationally` | Finite walks of size 80 with 86 decimal digits, traces for powers 1 to 32, three targets |
| The one-channel model | `verified-computationally` | Fourier quadrature, Taylor coefficients through order 16 |
| First mismatch at order 102 in the finite-data example | `verified-computationally` | Exact rational arithmetic |

**Not checked:** no independent mathematician has read the proofs. The constructions use classical results on CMV matrices and rank-one perturbations.

**What it does not say:** the dimension measures how the sites are placed and is no evidence for a physical dimension. A background walk may hide information in coefficients arbitrarily far away. The examples with Euler factors make no statement about the zeros of an $L$-function.

## Run it

```bash
python3 check_geometry.py     # about a second, standard library only
```

`checks.txt` is the reference output. The PDF is built with `tectonic geometry_and_range.tex`.

## AI credits

OpenAI ChatGPT: arguments, literature search, calculations and draft.
