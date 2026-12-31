# Primordial black hole formation from collisionless matter in an early matter-dominated era

*General-relativistic thresholds against ellipticity and the reheating deadline*

Sergey Ivliev · 16 December 2026 · [PDF, 35 pages](ivliev_pbh_emd.pdf) · [source](source/)

**Status:** `simulation`

## What it says

Black holes with the mass of an asteroid could be dark matter if they formed in the first moments of the Universe. In some models the young Universe was filled with matter that has almost no pressure. A dense peak then collapses easily, unless it is too elongated or the era ends first. The paper simulates such peaks in general relativity, in spherical symmetry and in three dimensions.

- **Spherical peaks have no threshold of their own.** A horizon forms at every amplitude tested. The limit is time: $\mu_{\rm th}\simeq 0.039\cdot(D/100)^{-2/3}$, where $D$ is the length of the era in horizon-entry times.
- **Elongated peaks collapse later, after two to six collapse times.** At ellipticities 0.015 to 0.13 their threshold falls with $D$ only as $D^{-0.23}$ to $D^{-0.28}$.
- **No horizon in a run of fixed length is not a threshold.** A typical peak with ellipticity 0.13 had none at $D=332$ and formed one by $D\approx500$.
- **All dark matter?** For holes of 2 to 4 × 10¹⁹ g the power of the initial fluctuations must be about $4.5\times10^{-6}$ to $2.3\times10^{-5}$.

## What was checked

| Claim | Status | How |
|---|---|---|
| Spherical code | `simulation` | Against exact solutions, with convergence tests (Section III) |
| Three-dimensional code | `simulation` | Against the exact and spherical solutions, with convergence tests (Section IV, Appendix on resolution) |
| Numbers in the text | `verified-computationally` | A separate AI pass traced each number to the run table and the log |

**Not checked:** there has been no peer review, and no other group has reproduced the runs.

**Weakest points:** the lower end of the required power rests on thresholds at ellipticities 0.001 and 0.005, each measured at one amplitude. The peaks are isolated and made of cold matter.

## Data and code

- Codes: [uniquehuman/pbh](https://github.com/uniquehuman/pbh). Results and the computation log: [pbh.ivliev.org](https://pbh.ivliev.org).
- Run outputs and analysis scripts: [doi:10.5281/zenodo.25290663](https://doi.org/10.5281/zenodo.25290663).
- The paper on Zenodo: [doi:10.5281/zenodo.25290667](https://doi.org/10.5281/zenodo.25290667). The version here has the same results and a fuller description of how AI was used.

To build the PDF run `pdflatex main` three times in `source/` (REVTeX 4.2).

## AI credits

- Anthropic Claude Fable 5.1, Claude Fable 5.2 and Claude Opus 5.5, with a few calls to Claude Sonnet 5.5 and Haiku 5.5: codes, runs, analysis and draft.
- OpenAI ChatGPT 6.1 Sol: critical review and help with revising the text.

The paper gives the details in its AI use disclosure.
