# Two rings on the sky: could they be the trace of one early event?

Sergey Ivliev · version 1, 30 December 2026 · [PDF, 7 pages](two_rings.pdf) · [source](rings/giant_ring.tex) · [3D view](rings/rings_3d.html) (download and open in a browser)

**На русском** (оригинал): [PDF](two_rings_ru.pdf) · [исходник](rings/giant_ring_ru.tex) · [3D](rings/rings_3d_ru.html)

**Status:** `data-analysis`

## What it says

In 2024 Lopez, Clowes and Williger reported the Big Ring, a circle of gas clouds about nine billion light years away. In 2026 Lopez and Clowes reported a larger ellipse around it, the Giant Ring. Two nested rings suggest two waves from one source. This note asks whether anything beyond the picture on the sky supports that.

- **An independent survey does not settle it.** After removing every direction already used, DESI has 2 systems in the band of the ellipse, against 2.56 expected by chance. Most of the outline was not covered, so this is a weak negative result.
- **No order in depth.** A plane, a helix and a sphere fit the distances no better than shuffled distances do.
- **No common center.** The centers of the two rings are 146 Mpc apart in projection. The radius of the inner ring is 172 Mpc.
- **Nothing unusual in the cosmic microwave background** along the ellipse in the WMAP map. The most unusual of three shapes is matched or exceeded at 26% of control positions.

## What was checked

| Claim | Status | How |
|---|---|---|
| Counts in DESI and their expectation | `data-analysis` | 19,999 permutations of the redshifts, 28 variants of the registration |
| Depth and center tests | `data-analysis` | Permutations and resampling with the same limits as the data |
| WMAP contrast | `data-analysis` | 4,641 control positions and one million Gaussian realizations |
| All numbers after the catalogues are read | `verified-computationally` | `python3 run.py --quick` was repeated on 31 December 2026 and gave the same tables. The slow simulations were not repeated. |

**Not checked:** the authors' list of 94 members of the Giant Ring is not public. The members were recovered from the published figures, which leaves 90 to 97 candidates, so the published significance of 3.38σ is neither reproduced nor refuted. No astronomer outside the project has read the note.

**Where an error is most likely:** the registration of the ellipse on the sky, which was read from figures, and the assumption that the selected DESI absorbers represent the coverage of the survey.

## Run it

```bash
python3 -m pip install -r requirements.txt
python3 run.py --quick      # about ten seconds, uses the saved simulations
python3 run.py              # with the slow simulations
```

The scripts overwrite the logs and tables, so run them in a copy of the folder. [REPRODUCE.md](REPRODUCE.md) explains how to start from the original catalogues. To build the PDF, run `tectonic giant_ring.tex` in `rings/`. Times New Roman and Arial must be installed.

The plan in [`rings/design.md`](rings/design.md) was written before the DESI counts were read. It was not registered with a third party.

## Data

Only the small subsets needed here are included. Sources: DESI DR1 Mg II absorber catalogue; SDSS DR16 quasar and Mg II catalogues (Lyke et al.; Anand et al.); SDSS DR16Q through the Astro Data Lab at NSF NOIRLab; WMAP nine-year map from NASA LAMBDA; Planck 2018 published illustrations; positions read from the figures of Lopez and Clowes. The full references are on the last page of the PDF. The included subsets keep the terms of their sources (DESI DR1 is under CC BY 4.0).

## AI credits

An AI model did the analysis, the code and the text under my direction. The files do not record which one. Claude Opus 5.6 translated the note, repeated the quick run and prepared this folder on 31 December 2026.

## Versions

- **v1**, 30 December 2026, in Russian. Published with an English translation on 31 December 2026. Dashes in the PDF were corrected.
