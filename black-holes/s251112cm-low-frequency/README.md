# Low-frequency LIGO data disfavor a circular binary as the origin of the subsolar-mass candidate S251112cm

Sergey Ivliev · version 2, 19 December 2026 · [PDF, 7 pages](s251112cm_v2.pdf) · [source](source/)

**Status:** `data-analysis`

## What it says

On 12 November 2025 a gravitational-wave search reported a possible merger with an object lighter than the Sun. Stars are not expected to leave such black holes, so it was discussed as a merger of primordial ones. The data became public on 16 December 2026.

The search looked above 45 Hz. A real binary sweeps through lower frequencies first, so this note tests the candidate with the band 30 to 45 Hz.

- For an ordinary circular binary the squared signal-to-noise ratio should rise from 88 to about 99. It falls to 79.
- The added band favors noise over a circular binary by a factor of 40.
- A slightly eccentric binary (eccentricity about 0.02) is not excluded. The samples favor noise over it by a factor of about 2 to 5, which does not settle the question.
- The preference for black holes over neutron stars is no evidence for a primordial origin: 64% of pure-noise coincidences show it too.

## What was checked

| Claim | Status | How |
|---|---|---|
| Waveforms | `verified-computationally` | Compared with LALSimulation |
| Loss of signal at low frequency | `data-analysis` | None of 240 injected signals with the parameters of the candidate loses as much |
| Factor of 40 against a circular binary | `data-analysis` | Three runs with new random numbers |

**Known points to correct in the next version**

- The text says that arrival times are free within 3 ms of the trigger in the fast statistic. In fact the Hanford time is free within 30 ms, and the delay between the detectors within 3 ms.
- The factor can be multiplied into the odds from the alert only if the alert search did not use data below 45 Hz. That is not known from public data.
- The fast statistic was compared with the full one only for the candidate itself, not for the samples.
- The analysis assumes that frequencies are independent. The leakage between the two bands was not measured.

**Not checked:** no other group has reproduced the analysis. The background covers one day of data.

## Data and code

- Strain data: [Gravitational Wave Open Science Center](https://gwosc.org).
- Code, template banks and result tables: [doi:10.5281/zenodo.25409301](https://doi.org/10.5281/zenodo.25409301). One script regenerates the figures and the numbers.
- Version 1 was posted on Valency Hub: [doi:10.83295/2nky-teh3](https://doi.org/10.83295/2nky-teh3).

To build the PDF run `pdflatex main` three times in `source/` (REVTeX 4.2).

## AI credits

Anthropic Claude Opus 5.5 through Claude Code, 16 to 19 December 2026: tests, codes, analysis and draft.

## Versions

- **v2**, 19 December 2026: revised after a review of version 1 on Valency Hub.
- **v1**, 17 December 2026: on Valency Hub.
