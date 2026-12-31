# What can the shape of the Universe remember about its quantum birth?

Sergey Ivliev · version 1, 30 December 2026 · [PDF, 10 pages](torus_memory.pdf) · [source](torus_memory.tex)

**На русском** (оригинал): [PDF](torus_memory_ru.pdf) · [исходник](torus_memory_ru.tex)

**Status:** `proved/agent` `verified-computationally`

## What it says

Take a universe in which you return to the starting point in three directions, a three-dimensional torus. It has a shortest loop and a longest wave. One model of its quantum birth favors shapes with certain short loops. A second model, the mirror image of the first, does the same for the waves and serves as a control. Can the final shape tell which of the two was at work?

- **One number cannot.** The product of the shortest loop and the shortest wave vector has exactly the same statistics in both models.
- **One comparison can, in an artificial regime.** Which of the two is shorter identifies the model with 98.91% success at the test parameter *C* = 10⁻⁶.
- **At the scale of the physical example it fails again.** With *C* ≈ 2·10¹¹, taken from Godet's inflationary example, even perfect knowledge of the shape gives at most 50.000048%. A coin toss gives 50%.
- **How many waves are needed.** To make the comparison it is enough to know the wave vectors up to 1.1395 in units of the inverse cube root of the volume. The proof is in [a separate note](../../mathematics/lattice-dual-cutoff/).

The squared response used as a probability is a hypothesis about the state. It is not derived from the theory.

## What was checked

| Claim | Status | How |
|---|---|---|
| Normalization, bounds on the success, bounds at large *C* | `proved/agent` | Proofs in the text |
| Jump of the density as a function of *C* | `verified-computationally` | Three quadrature orders. The last two agree to 4.5·10⁻¹¹. This is a convergence test, not a certified bound. |
| Sharp cutoff | `verified-computationally` | 20,000 random bases: no errors at the threshold, 2,200 errors at the smaller cutoff of 1 |

The full run was repeated on 31 December 2026 and gave the same tables.

**Not checked:** no independent mathematician or physicist has read it. No sky data are used.

**Where an error is most likely:** the step from Godet's sum to a normalizable state in Section 2. It is a choice, and other choices would change the numbers.

## Run it

```bash
python3 torus_memory.py --out reproduce --full
```

Needs NumPy. Without `--full` it does a shorter test. To build the PDF use `tectonic torus_memory.tex`. Times New Roman and Arial must be installed.

## Related notes

It uses the law from [Shortest vectors of a random lattice and its dual](../../mathematics/random-lattice-and-dual/). The next step, where waves remember more than the shape does, is [Can a field remember which cycle closed?](../cycle-memory/)

## AI credits

OpenAI ChatGPT: derivations, code and text. The model version was not recorded. Claude Opus 5.6 repeated the computation, translated the note and corrected several unclear sentences on 31 December 2026.

## Versions

- **v1**, 30 December 2026, in Russian. Published with an English translation on 31 December 2026.
