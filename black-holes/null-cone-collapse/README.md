# Quantum corrections to critical gravitational collapse

*What the quantization of gravity on a null cone changes at the threshold of black hole formation*

Sergey Ivliev · version 1, 26 November 2026 · [report](report.md) · [derivations, PDF](derivations.pdf) · [audit of the theory](theory_audit.md)

**На русском** (оригинал): [отчёт](report_ru.md) · [аудит теории](theory_audit_ru.md)

**Status:** `simulation` `proved/agent`

## What it says

A collapsing cloud either forms a black hole or disperses. Exactly at the threshold, tiny differences decide. Could quantum fluctuations matter there, long before the Planck scale is reached? The question came from a new formalism for quantum gravity on light cones ([Chandrasekaran, arXiv:2611.34924](https://arxiv.org/abs/2611.34924)).

- **The threshold is blurred, but only by the ordinary zero-point noise of the initial data.** For a Gaussian pulse of a scalar field, the relative width between the 10% and 90% probabilities of collapse is 2.563 *N* times the Planck length divided by the width of the pulse, with *N* ≈ 0.90.
- **The new formalism adds nothing at the order computed here.** It works on the initial cone in a weak field and fails at the surface where a black hole forms.
- **For primordial black holes the effect is negligible.** For masses of 10¹⁹ to 10²⁰ g the relative change of their abundance is at most 3·10⁻⁴⁴ in the matter-era models considered.

The answer is negative, and the report recommends stopping this line for black holes.

## What was checked

| Claim | Status | How |
|---|---|---|
| Classical collapse code | `simulation` | Reproduces the known critical exponent and echoes. Second-order convergence on grids of 400, 800 and 1600 points. |
| *N* ≈ 0.90 | `simulation` | Grids of 400 and 800 points agree to 0.002%. An ensemble of full evolutions with vacuum noise agrees with the linear prediction. |
| Formulas for the width, the mass law and convergence | `proved/agent` | [derivations.pdf](derivations.pdf) and symbolic tests |
| Everything above | reviewed by AI | A second instance of the same model repeated the derivations. It found eight errors, which were corrected ([review](results/review/independent_review.md)). |

On 31 December 2026 the 31 tests passed again, and the figures were redrawn from the saved results without any difference.

**Not checked:** no human specialist has read it. The one-loop statement of the source paper was accepted, not derived. Collapse of pure gravitational waves was not computed.

**Where an error is most likely:** assumption A4, that the probability of a growing disturbance on the initial cone is the probability of forming a black hole. The number *N* also depends on the assumed quantum state.

## Run it

```bash
python3 -m venv .venv && .venv/bin/pip install numpy scipy matplotlib sympy pytest
.venv/bin/python -m pytest                          # about one minute
.venv/bin/python scripts/run_v0_normal_form.py
.venv/bin/python scripts/run_choptuik_calibration.py 400     # grid of 400 points
.venv/bin/python scripts/make_figures.py            # add --ru for Russian labels
```

Everything runs on an ordinary processor. The calibration on fine grids takes hours.

## AI credits

Anthropic Claude: literature audit, derivations, code, text and the internal review, November 2026. The model version was not recorded. Claude Opus 5.6 translated the report, repeated the tests and corrected several slips on 31 December 2026.

## Versions

- **v1**, 26 November 2026, in Russian. Published with an English translation on 31 December 2026. The archive of downloaded literature is not included. Corrected in both languages: the range of occupation numbers, the cost range for a vacuum computation, and the wording of two statements taken from other papers.
