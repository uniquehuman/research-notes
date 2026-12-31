# A sharp frequency cutoff for comparing a three-dimensional lattice with its dual

Sergey Ivliev · 30 December 2026 · [PDF, 3 pages](sharp_mode_cutoff.pdf) · [source](sharp_mode_cutoff.tex)

**Status:** `proved/agent` `verified-computationally`

## What it says

Let $r$ and $s$ be the shortest nonzero lengths in a three-dimensional lattice of volume one and in its dual. Suppose we see all dual vectors up to length $K$, with their relative directions. How far must we look to decide which of $r$ and $s$ is smaller?

The exact answer is

$$K_* = \sqrt{1+\sigma/4} = 1.13951048\ldots,$$

where $\sigma$ is the root of $\sigma^3-4\sigma^2+4=0$ between 1 and 4/3. At this cutoff, compare the smallest visible length with the smallest area spanned by two visible vectors. Below it, two lattices can show identical lists and have opposite answers. Lengths without directions are not enough even at $K_*$.

It is a companion to [Shortest vectors of a random lattice and its dual](../random-lattice-and-dual/).

## What was checked

| Claim | Status | How |
|---|---|---|
| Theorem 1: the rule works at $K_*$ | `proved/agent` | Section 2. On 20,000 test lattices the rule made no error at $K_*$; at $K=1$ it made 3,167. |
| Theorem 1: no smaller cutoff works | `proved/agent` | Section 3. The explicit pairs were built for five cutoffs up to $K_*-10^{-5}$. |
| Lengths alone do not suffice | `verified-computationally` | The two lattices of the note have the same visible lengths and opposite answers. |

**Not checked:** no independent mathematician has read the proof. No priority search beyond the quoted survey was recorded.

**Where an error is most likely:** the inequality chain in Lemma 2 that leads to the contradiction.

## Run it

```bash
python3 check_cutoff.py          # 4,000 lattices, about a second, standard library only
python3 check_cutoff.py 20000
```

The PDF is built with `tectonic sharp_mode_cutoff.tex`.

## AI credits

- OpenAI ChatGPT: the problem, the proof, the first numerical checks and the draft.
- Claude Opus 5.6: the check in this folder, written from the statement of the theorem on 31 December 2026.
