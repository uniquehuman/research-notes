# Nearby white dwarf + M dwarf binaries as optical candidates for long-period radio transients

Sergey Ivliev · version 1, 31 December 2026 · [PDF, 5 pages](preprint.pdf) · [doi:10.5281/zenodo.25829779](https://doi.org/10.5281/zenodo.25829779)

**Status:** `data-analysis`

## What it says

Some objects in the Galaxy send radio pulses at intervals of minutes to hours, and most of them are unexplained. At least two are close pairs of a cool white dwarf and a small red star, with orbits of 2.09 and 2.92 hours. Both were found in radio data. This note goes the other way and lists nearby pairs that look like them in visible light, so that radio telescopes know where to listen.

- **1206 candidate pairs** come from Gaia and Pan-STARRS. Light curves from the Zwicky Transient Facility (ZTF) could be searched for 475 of them.
- **68 show a periodic signal**, and 38 of these have adopted periods of 2.0 to 3.3 hours.
- **For 15 of the 38** the period has no strong competing alias, and no earlier period was found in the sources checked. The nearest is J1435−1747, at 83 pc, with a period of 2.334166 hours.
- **No radio counterpart** was found for any of the 68 in archival catalogues. Short survey exposures would miss most pulses, so this says little.

These are targets for observation. None is a detected radio transient.

The strong magnetic field and the orbital period of J2114−0729 were published first by R. Flanagan ([doi:10.5281/zenodo.25795582](https://doi.org/10.5281/zenodo.25795582)). This search recovered the period independently.

## What was checked

| Claim | Status | How |
|---|---|---|
| The counts 1206, 475, 68, 38, 15 and 13 | `verified-computationally` | `check.py` counts them in the tables |
| Periods without a competing alias | `verified-computationally` | A second blind search, written separately, finds the adopted period or half of it as the strongest signal in all 45 such systems |
| All 68 periods | `data-analysis` | The same search finds 60 of 68. The other 8 are marked as ambiguous in the table ([output](period_check.txt)). One of them, J2232−2248, is among the 38 |
| Comparison with the literature | `data-analysis` | 13 systems have a published orbital period: 11 agree, and for 2 the period given here is twice the published one |
| No radio counterpart | `data-analysis` | Positions compared with TGSS, RACS, NVSS and, where it covers them, LoTSS DR2 |

**Not checked:**

- Whether the 15 periods are new. SIMBAD was unavailable, and J1435−1747 may be listed as a binary candidate in the 100-pc sample of Rebassa-Mansergas et al. (2021).
- The second search was written by the same AI model as the first. It tests the frequency of the signal, not the choice between a period and its double.
- The selection of the 1206 pairs from the full Gaia catalogue and the radio comparison were not repeated.
- No spectra were taken, and no astronomer outside the project has read the note.

**Where an error is most likely:** the factor of two in the period. For most systems the adopted period is twice the strongest signal. The column `period_choice_basis` gives the reason, and `unconfirmed_could_be_half` marks the undecided cases. Next come the white dwarf temperatures, which depend on an assumed radius.

The list is not a statistical sample. The group was defined after J1435−1747 had stood out in an earlier pass ([selection criteria](code/selection_criteria.md)).

## Run it

```bash
python3 check.py          # two seconds: counts and the three main targets
python3 check.py --all    # half a minute: all 68 systems
```

## Data and code

| File | Contents |
|---|---|
| [`table1_periodic_systems.csv`](table1_periodic_systems.csv) | All 68 systems with periodic signals |
| [`table2_candidate_pairs.csv`](table2_candidate_pairs.csv) | All 1206 candidate pairs, with or without a period search |
| [`ztf_light_curves.csv.gz`](ztf_light_curves.csv.gz) | ZTF DR23 photometry of the 68 systems, 108,806 points |
| [`figure1_light_curves.png`](figure1_light_curves.png), [`figure2_period_distance.png`](figure2_period_distance.png) | Figures |
| [`code/`](code/) | The original scripts, a record of how the result was made |

[COLUMNS.md](COLUMNS.md) explains the columns. The text, tables, light curves, figures and scripts are the same files as in the [Zenodo deposit](https://doi.org/10.5281/zenodo.25829779). `check.py` and its output were added here.

The scripts in `code/` do not run as they are. They use temporary paths of the machine they were written on, and some intermediate files are not included. They read public data of Gaia, Pan-STARRS and ZTF from cloud storage. The source of the PDF, an HTML page, is not included either.

The data come from ESA Gaia DR3, the Pan-STARRS1 Surveys, ZTF, VizieR (CDS, Strasbourg) and the International Variable Star Index (AAVSO). The included subsets keep the terms of their sources. The full acknowledgements and references are at the end of the PDF.

## AI credits

Anthropic Claude Opus 5.6, 31 December 2026: the search, the analysis, the code and the text, under my direction. The same model wrote `check.py` and prepared this folder in a separate session.

## Versions

- **v1**, 31 December 2026: first version, also on Zenodo.
