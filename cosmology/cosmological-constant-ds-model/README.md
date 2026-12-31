# The cosmological constant in an M-theory de Sitter model: how close can one get?

Sergey Ivliev · version 1, 21 December 2026 · [report](report.md)

**На русском** (оригинал): [отчёт](report_ru.md)

**Status:** `verified-computationally` `unverified`

## What it says

The measured energy of empty space is about 10⁻¹²⁰ in natural units, and no theory explains why it is so small. In December 2026 De Luca, Silverstein and Torroba proposed a model in M theory with a positive value of about 7·10⁻³⁵ ([arXiv:2612.30255](https://arxiv.org/abs/2612.30255)). This note takes their formulas and asks how much lower one can go inside the same model.

- **10⁻¹²⁰ is out of reach.** Trying other fluxes gives 6·10⁻³⁹ at leading order, but this is below the size of the neglected corrections. With a sign that survives them, the lowest value is about 2·10⁻³⁵.
- **A larger twist does not help.** The number *N* that looks like a lever is tied by quantization to another parameter. Only *N* = 4, 8, 12, 16 and 24 give a vacuum, and for each *N* above 4 the energy is higher.
- **My first estimate was wrong.** A formal substitution gave 10⁻⁶² at *N* = 32. Section 3.7 shows that this vacuum does not exist. The wrong estimate is kept in Section 3.4 and marked.

## What was checked

| Claim | Status | How |
|---|---|---|
| The published numbers of the authors | `verified-computationally` | Independent code gives the same values |
| Lowest values over 152 flux ladders at *N* = 4 | `verified-computationally` | `s3_flux_scan.py`, leading order only |
| Which *N* are allowed (Section 3.7) | `unverified` | Own derivation. The arithmetic is checked in exact fractions. No specialist has read it. |
| Energies for *N* = 8 to 24 | `verified-computationally` | Two solvers and a second search. The bundle on the wall was not constructed. |

The whole computation was repeated on 31 December 2026. All checks passed and every output file was identical.

**Not checked:** the authors' own code was not run. The corrections were not recomputed for any vacuum except the published one. The paper is itself a recent preprint and has not been peer-reviewed.

**Where an error is most likely:** the quantization conditions in Section 3.7. A single allowed sector with *N* > 4 and an energy below 6·10⁻³⁵ at the same detuning would refute the conclusion.

## Run it

```bash
python3 -m pip install -r requirements.txt
bash run_all.sh       # steps 1 to 6 and the checks, about 6 minutes on 2 cores
bash run_twist.sh     # steps 7 to 11, about 5 minutes on 8 cores
```

The results go to `out/` and are compared with `expected/`.

## Credits

The potential, the quantization rules and the reference numbers come from the paper and from the authors' [public repository](https://github.com/gbdl/ds-frontier) (MIT licence, see [NOTICE.txt](NOTICE.txt)). Their code is not included.

Anthropic Claude: derivation, code and text, 21 December 2026. The model version was not recorded. Claude Opus 5.6 repeated the computation and translated the report on 31 December 2026.

## Versions

- **v1**, 21 December 2026, in Russian. Published with an English translation on 31 December 2026. The published text leaves out working notes, and says more precisely that every *N* above 4 is worse than *N* = 4: the energy does not grow with *N* at every step.
