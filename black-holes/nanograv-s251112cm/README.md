# Do pulsar timing data rule out an early matter era as the origin of S251112cm?

Sergey Ivliev · version 1, 18 December 2026 · [report](report.md)

**На русском** (оригинал): [отчёт](report_ru.md)

**Status:** `data-analysis`

## What it says

S251112cm is a possible merger with an object lighter than the Sun. If the objects are primordial black holes born in an early era dominated by matter, the same density peaks also produced a background of gravitational waves at 2 to 15 nHz. Pulsar timing arrays listen in exactly this range. So the NANOGrav 15-year data can test the idea.

- **If the matter era ended gradually, nothing is excluded.** This covers the usual decay of a particle at a constant rate, at all 24 combinations of mass, efficiency and duration.
- **Only an almost instantaneous end is excluded**, at 95%, for 9 of the 24 combinations, all with a reheating temperature of 17 MeV or less.
- **An end by evaporation of equal-mass black holes is never excluded.** At 9 combinations it is in tension with the data.
- **My rough estimate of the day before was too strong** by a factor of about four.

This does not show that S251112cm is primordial, or that it is a real merger. For the event itself see [the low-frequency analysis](../s251112cm-low-frequency/).

## What was checked

| Claim | Status | How |
|---|---|---|
| Likelihood | `data-analysis` | Own code against `ceffyl`, and the published background is recovered |
| Upper limits | `data-analysis` | Ten controls: priors, number of bins, window, data version, neutrino damping and others (Section 4) |
| Signal model | `simulation` | Convergence in the number of nodes |

On 31 December 2026 the first step was repeated and gave the table of 17 December. The tables of limits and the figures were rebuilt from the saved scans without any difference. The full run of about four hours was not repeated.

**Two controls did not fully pass.** One of the 16 checks with injected signals (C2) is outside its limits. For a gradual end of the era the signal differs from its narrow-peak approximation by more than the planned 5% (C8). The numbers are converged, so the report blames the approximation, which is not used for the limits. Both cases are described in Section 4.

**Not checked:** the result was not compared with a full analysis of the pulsar data. By the end of the era the density contrast reaches 0.4 to 0.75, and the effect of this nonlinearity is only estimated, as a factor of two.

**Where an error is most likely:** the window that maps the signal to frequency bins. The planned one turned out to be wrong for this purpose and was replaced (Section 6). With the planned window the limits would look about twenty times stronger.

## Run it

```bash
make venv data     # downloads the NANOGrav data and checks them
make all           # about 4 hours on 4 cores
make tables plots  # only tables and figures from the saved scans
```

## Data and code

- NANOGrav 15-year free spectra, version 2.0.0: [zenodo.org/records/21844115](https://zenodo.org/records/21844115). They are downloaded, not included.
- [`ceffyl`](https://github.com/astrolamb/ceffyl) 1.41.2 (Lamb et al. 2023) is used for comparison.

## AI credits

Anthropic Claude Opus 5.5 through Claude Code, 17 and 18 December 2026: plan, code, analysis and text. Claude Opus 5.6 translated the report and repeated the quick steps on 31 December 2026.

## Versions

- **v1**, 18 December 2026, in Russian. Published with an English translation on 31 December 2026. A section with plans for other work was left out. The range of excluded laws in the summary was made exact: *n* below 0.004 to 0.30, depending on the point.
