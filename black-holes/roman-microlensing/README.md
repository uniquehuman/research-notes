# The Roman telescope and primordial black holes from an early matter era

Sergey Ivliev · version 1, 11 December 2026, with an addition of 31 December 2026 · [report](report.md)

**На русском** (оригинал): [отчёт](report_ru.md)

**Status:** `simulation`

## What it says

NASA's Nancy Grace Roman telescope will watch hundreds of millions of stars toward the center of the Galaxy. A dark object that passes in front of a star makes it brighter for minutes or days. This note asks what such data can say about black holes born in an early matter era, using the thresholds from [the simulations](../early-matter-era-thresholds/).

- **Asteroid-mass black holes, the candidates for dark matter, stay out of reach.** Their lensing is far too weak for stars at that distance.
- **Planet-mass black holes are in range.** Realistically, with free-floating planets as background, Roman could find them if they make up a few ten-thousandths of dark matter. This is 3 to 4 times better than the best present limits over most of the range for a standard halo, and up to 2 times better for a halo with a flat core.
- **Present limits already constrain the early density peaks.** In a matter era the power of the primordial curvature must stay below about 3·10⁻⁵, compared with 0.016 in the radiation era.
- **Roman will tighten this only by 8 to 11%** in the conservative reading of the thresholds. The effect is larger if the threshold rises smoothly from a perfect sphere.

## What was checked

| Claim | Status | How |
|---|---|---|
| Rates of events | `simulation` | Monte Carlo compared with published forecasts for free-floating planets. My number lies between two of them. |
| Limits on black holes with and without background | `simulation` | Two halo models, 30% uncertainty of the background |
| Conversion to primordial power | `simulation` | Seven columns of measured thresholds, two readings of the gap at small ellipticity |

On 31 December 2026 the four figures and the summary tables were rebuilt from the saved results with the public code of the simulations. They were identical. The Monte Carlo itself was not repeated.

**Not updated:** one more simulation finished on 15 December, after this note. It lies between the two readings. The numbers here do not include it, but the tables of the paper do. See the box at the top of the report.

**Not checked:** no astronomer has read it. The stellar model gives about half as many ordinary lensing events as published models. Some volume and page numbers in the reference list were not compared with the journals.

**Where an error is most likely:** the size of the background from free-floating planets, and the density of dark matter near the center of the Galaxy, which changes the limit by a factor of 2 to 2.7.

## Run it

The scripts need NumPy, SciPy, Matplotlib and two public repositories that are not copied here:

```bash
git clone https://github.com/uniquehuman/pbh
git clone https://github.com/bradkav/PBHbounds && git -C PBHbounds checkout 96bc091
export PBH_REPO=$PWD/pbh PBHBOUNDS=$PWD/PBHbounds/bounds
cd scripts
python3 figs_paper2.py              # figures from the saved tables
python3 paper2_numbers.py           # summary tables
```

<details>
<summary>Full computation</summary>

```bash
python3 forecast.py                 # about 20 minutes, writes a 290 MB file of events
python3 ffp_extend.py
python3 f95.py
python3 pzeta_compute.py --only Microlensing OGLE-highcadence HSC --out ../tables/pzeta_limits_current_7col.csv
python3 pzeta_compute.py --only Roman_sys30x_NFW Roman_nobg_NFW Roman_sys30x_cored --out ../tables/pzeta_limits_roman_7col.csv
```

</details>

## AI credits

Anthropic Claude Opus 5.5 through Claude Code, 11 December 2026: code, computation and text. Claude Opus 5.6 translated the report, repeated the quick steps and made the corrections on 31 December 2026.

## Versions

- **v1**, 11 December 2026, in Russian. Published with an English translation on 31 December 2026, with the addition about the later simulation. Corrected in both languages: the temperature range of the photometric channel, the size of the wave-optics effect, the lowest masses at 100 GeV, and a sentence about the paper that no longer matched its published version.
