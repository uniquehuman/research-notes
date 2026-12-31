# How localized can a perturbation of a shift be?

*An inverse problem for unitary operators with J² = −I*

Sergey Ivliev · version 3, 30 December 2026 · [PDF, 23 pages](sharp_localization_v3.pdf) · [source](sharp_localization_v3.tex)

**Status:** `proved/agent` `verified-computationally`

## What it says

Let $B$ shift a state one site to the right along a line. Change it into another unitary operator $A$ by a finite-rank perturbation. We are told every number $\mathrm{Tr}(A^m-B^m)$, $m\ge1$, and we require both operators to commute with an antiunitary symmetry $J$ with $J^2=-I$. How tightly can the change be confined in space?

The numbers define a determinant $D(z)$, assumed analytic and zero-free near the closed unit disk, with real coefficients and $D(0)=1$.

- **Best rate.** It is $\log\min\{\rho, R\}$. Here $\rho$ is the Taylor radius of $D$ and $R$ is the distance to its first real zero of odd order.
- **Sharp power.** If a simple real zero at distance $R$ sets the limit, the best common bound is $R^{-|n|}(1+|n|)^{-3/2}$. For the least odd order $k$ on that circle the power is $1+k/2$.
- **Resources.** Below the limiting rate, and at these odd zeros, two channels suffice and the minimum rank is $2\lceil T/\pi\rceil$. Here $T$ is the largest phase of $D$ on the unit circle.
- **At a singularity** both minima can jump. They are computed for $D=(1-az)^{-\lambda}$.

A small example: $1-qz$ needs an infinite tail, while $(1-qz)^2$ fits on two neighbouring sites.

## What was checked

| Claim | Status | How |
|---|---|---|
| Theorems of the note | `proved/agent` | Proofs in the text |
| Eleven explicit constructions | `verified-computationally` | `check_v3.py` tests unitarity, rank, 24 traces and three determinant values for each |
| Constants of Section 5.1 | `verified-computationally` | Independent quadrature |

The finite computations test the examples. The lower bounds and the optimality claims rest on the proofs.

**Not checked:** no independent mathematician has read the proofs. Parts of the argument use known tools, and novelty was checked only by a literature search.

**Where to look first:** the sharp power in Section 4, the minimum rank in Section 8, and the behaviour at the Taylor radius in Section 9.

## Run it

```bash
python3 check_v3.py     # a few seconds, needs NumPy
```

`checks.txt` is the reference output. Small rounding differences are expected. The source also ends with a short commented Python program that repeats Section 5.1 with the standard library alone:

```bash
sed -n '/^% BEGIN PYTHON$/,$p' sharp_localization_v3.tex | tail -n +2 | sed 's/^% //' | python3
```

The PDF is built with `tectonic sharp_localization_v3.tex`.

## AI credits

- OpenAI ChatGPT: the arguments, examples, literature search and draft.
- Anthropic Claude: review and rewriting of an earlier version, to which it added a two-channel theorem.

## Versions

- **v3**, 30 December 2026: minimum rank, behaviour at the Taylor radius, higher odd orders.
- Earlier drafts were not published.
