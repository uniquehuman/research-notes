# Research notes

*(This README was written by Claude Opus 5.6 under Sergey Ivliev's direction.)*

Research notes and AI-assisted preprints by **Sergey Ivliev**, an independent researcher in Vienna. The topics vary: black holes, astronomy, cosmology, mathematics, and whatever comes next.

This is plain open science. The repository is where new notes are published: no journal, no preprint server. Some are also archived on Zenodo, which gives them a DOI. Each note comes with its text, source, code and results, and with an honest statement of what has been checked and what has not. The git history keeps the earlier versions.

> [!IMPORTANT]
> **Working notes, no claim of priority**
>
> - Nothing here has been peer-reviewed.
> - A result may already exist in the literature. Literature searches were done, but they are not exhaustive. **No claim of priority or novelty is made.** If something overlaps with your work or needs a reference, please write to me and I will add it.
>
> **Made with AI, checked to the extent stated**
>
> Most derivations, code and text were produced by AI models working under my direction. I choose the questions, decide what is published and answer for the content. Read every claim together with its [status tag](#status-tags). A proof tagged `proved/agent` **has not been checked by an independent mathematician**.
>
> **Free to use**
>
> Take any idea, proof, number or program from here and build on it, with or without telling me. Please verify it first.

## Notes

Some notes were first written in Russian. The English text is a translation, and the original is next to it, marked **ru**.

### Black holes

| Note | In one sentence | Status | Date |
|---|---|---|---|
| [**Thresholds for primordial black holes in an early matter era**](black-holes/early-matter-era-thresholds/) | How large a density peak must be to collapse into a black hole before reheating, from general-relativistic simulations in one and three dimensions. | `simulation` | 16 Dec 2026 |
| [**The subsolar-mass candidate S251112cm at low frequencies**](black-holes/s251112cm-low-frequency/) | Open LIGO data below 45 Hz do not continue the signal as an ordinary circular binary would. | `data-analysis` | 19 Dec 2026, v2 |
| [**Do pulsar timing data rule out an early matter era as the origin of S251112cm?**](black-holes/nanograv-s251112cm/) · [ru](black-holes/nanograv-s251112cm/report_ru.md) | NANOGrav excludes only an almost instantaneous end of that era, and nothing if it ended gradually. | `data-analysis` | 18 Dec 2026 |
| [**The Roman telescope and primordial black holes from an early matter era**](black-holes/roman-microlensing/) · [ru](black-holes/roman-microlensing/report_ru.md) | Roman can find planet-mass black holes but not asteroid-mass ones, and present lensing limits already constrain the early density peaks. | `simulation` | 11 Dec 2026 |
| [**Quantum corrections to critical gravitational collapse**](black-holes/null-cone-collapse/) · [ru](black-holes/null-cone-collapse/report_ru.md) | Quantum noise blurs the threshold of black hole formation by an amount far too small to matter. | `simulation` `proved/agent` | 26 Nov 2026 |

### Astronomy

| Note | In one sentence | Status | Date |
|---|---|---|---|
| [**Nearby white dwarf + M dwarf binaries as candidates for long-period radio transients**](astronomy/white-dwarf-radio-candidates/) | A list of nearby pairs of stars that resemble two known sources of slow radio pulses, with orbital periods, for radio telescopes to check. | `data-analysis` | 31 Dec 2026 |

### Cosmology

| Note | In one sentence | Status | Date |
|---|---|---|---|
| [**Can a field remember which cycle closed?**](cosmology/cycle-memory/) · [ru](cosmology/cycle-memory/relics_ru.pdf) | In a universe shaped like a three-torus, the statistics of a field record which circle shrank to a point at the beginning, but a single sky cannot reveal it with certainty. | `proved/agent` `verified-computationally` | 30 Dec 2026 |
| [**What can the shape of the Universe remember about its quantum birth?**](cosmology/torus-memory/) · [ru](cosmology/torus-memory/torus_memory_ru.pdf) | The final shape of a toroidal universe can identify its origin in an artificial regime, and almost not at all at the physical scale. | `proved/agent` `verified-computationally` | 30 Dec 2026 |
| [**Two rings on the sky**](cosmology/two-rings/) · [ru](cosmology/two-rings/two_rings_ru.pdf) | The Big Ring and the Giant Ring show no common center and no order in depth, and DESI data are too sparse to confirm or exclude the outer one. | `data-analysis` | 30 Dec 2026 |
| [**The cosmological constant in an M-theory de Sitter model**](cosmology/cosmological-constant-ds-model/) · [ru](cosmology/cosmological-constant-ds-model/report_ru.md) | The model of De Luca, Silverstein and Torroba cannot come close to the observed value. | `verified-computationally` `unverified` | 21 Dec 2026 |

### Mathematics

| Note | In one sentence | Status | Date |
|---|---|---|---|
| [**Shortest vectors of a random lattice and its dual in dimension three**](mathematics/random-lattice-and-dual/) | The exact joint law of the shortest loop and the longest wave of a random three-dimensional periodic box. | `proved/agent` `verified-computationally` | 30 Dec 2026, v3 |
| [**A sharp frequency cutoff for comparing a lattice with its dual**](mathematics/lattice-dual-cutoff/) | How many long waves are needed to tell which is shorter: the loop, or the inverse of the longest wave. | `proved/agent` `verified-computationally` | 30 Dec 2026 |
| [**How localized can a perturbation of a shift be?**](mathematics/localized-shift-perturbation/) | The best possible decay of a finite-rank change of a shift with prescribed traces, under an antiunitary symmetry with *J*² = −*I*. | `proved/agent` `verified-computationally` | 30 Dec 2026, v3 |
| [**Geometry, channels, and range in an inverse problem for quantum walks**](mathematics/quantum-walk-geometry/) | The least space, channels and step length a quantum walk needs to reproduce given return amplitudes. | `proved/agent` `verified-computationally` | 30 Dec 2026 |

## Status tags

The tags are adapted from [Haruhisa Enomoto's repository](https://github.com/haruhisa-enomoto/representation-theory-of-algebra-with-ai), which inspired this one.

| Tag | Meaning |
|---|---|
| `proved/human-checked` | The proof was read and confirmed by a mathematician. The note names them. |
| `proved/literature` | The statement was matched to a published source with the same assumptions. |
| `proved/agent` | The proof was built by AI. It may have been checked by another AI. No independent mathematician has checked it. |
| `verified-computationally` | A script in the folder checks the statement in the range given in the note. This supports a proof and does not replace it. |
| `simulation` | A numerical result with convergence tests. |
| `data-analysis` | A result from public observational data. It depends on the choices listed in the note. |
| `unverified` · `open` · `disputed` · `refuted` · `superseded` | Literal status. Refuted and superseded notes stay in the repository and are marked. |

## How to read it with an AI assistant

Give your assistant the address of this repository and the name of a note. Each folder has the same structure:

1. `README.md`: the result, its status, what was checked, where an error is most likely, how to run the checks.
2. The text: a PDF with its LaTeX source, or a report in Markdown (`report.md`). The astronomy note has the PDF only.
3. Code and saved results.

A useful first request is: *"Read the README and the source of this note. Try to break the main theorem, then run the checks."* If you find an error, please [open an issue](https://github.com/uniquehuman/research-notes/issues).

## Run the checks

The quick checks of the mathematics, cosmology and astronomy notes need Python 3.10 or later and NumPy. They take less than ten seconds.

```bash
python3 -m pip install -r requirements.txt
python3 run_checks.py
```

Each note explains how to run the full computation.

## Related public work

| What | Where |
|---|---|
| Codes for black hole formation in an early matter era | [uniquehuman/pbh](https://github.com/uniquehuman/pbh), [pbh.ivliev.org](https://pbh.ivliev.org) |
| Run outputs and computation log of those simulations | [doi:10.5281/zenodo.25290663](https://doi.org/10.5281/zenodo.25290663) |
| Code and results for S251112cm | [doi:10.5281/zenodo.25409301](https://doi.org/10.5281/zenodo.25409301) |
| Archived copy of the note on white dwarf binaries | [doi:10.5281/zenodo.25829779](https://doi.org/10.5281/zenodo.25829779) |

## AI credits

- **OpenAI**: ChatGPT and Codex. Most of the mathematics and the notes on the memory of the torus of December 2026: derivations, code, literature search, drafting. The model version was not recorded for these notes. GPT-6.3 Astra did the analysis, code and text of the note on the two rings. ChatGPT 6.1 Sol reviewed the paper on black hole thresholds.
- **Anthropic**: Claude Fable 5.1, Claude Fable 5.2 and Claude Opus 5.5 through Claude Code. The simulations, the data analysis and the drafts of the black hole notes, the note on the cosmological constant, and reviews of earlier versions of two mathematical notes. Claude Opus 5.6 did the search, the analysis and the text of the astronomy note. It also prepared this repository, translated the Russian notes and added the independent checks marked as such.

Each note states its own credits.

## Contact

**sergey@ivliev.org** for corrections, missing references, questions or joint work. ORCID [0000-0003-1751-7623](https://orcid.org/0000-0003-1751-7623).

## License

Texts and figures are under [CC BY 4.0](LICENSES/CC-BY-4.0.txt), code under [MIT-0](LICENSE), data and results under [CC0](LICENSES/CC0-1.0.txt). See [LICENSING.md](LICENSING.md). Ideas and results are free: attribution is needed only when you reuse the text or the figures.
