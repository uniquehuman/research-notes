# Research notes

*(This README was written by Claude Opus 5.6 under Sergey Ivliev's direction.)*

Research notes and AI-assisted preprints by **Sergey Ivliev**, an independent researcher in Vienna. The topics vary: black holes, cosmology, mathematics, and whatever comes next.

This is plain open science. The repository is where new notes are published: no journal, no preprint server. Each note comes with its text, source, code and results, and with an honest statement of what has been checked and what has not. The git history keeps the earlier versions.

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

### Black holes

| Note | In one sentence | Status | Date |
|---|---|---|---|
| [**Thresholds for primordial black holes in an early matter era**](black-holes/early-matter-era-thresholds/) | How large a density peak must be to collapse into a black hole before reheating, from general-relativistic simulations in one and three dimensions. | `simulation` | 16 Dec 2026 |
| [**The subsolar-mass candidate S251112cm at low frequencies**](black-holes/s251112cm-low-frequency/) | Open LIGO data below 45 Hz do not continue the signal as an ordinary circular binary would. | `data-analysis` | 19 Dec 2026, v2 |

### Cosmology

| Note | In one sentence | Status | Date |
|---|---|---|---|
| [**Can a field remember which cycle closed?**](cosmology/cycle-memory/) | In a universe shaped like a three-torus, the statistics of a field record which circle shrank to a point at the beginning, but a single sky cannot reveal it with certainty. | `proved/agent` `verified-computationally` | 30 Dec 2026 |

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
2. The PDF, and the LaTeX source next to it or in `source/`.
3. Code and saved results.

A useful first request is: *"Read the README and the source of this note. Try to break the main theorem, then run the checks."* If you find an error, please [open an issue](https://github.com/uniquehuman/research-notes/issues).

## Run the checks

The quick checks of the mathematics and cosmology notes need Python 3.10 or later and NumPy. They take less than ten seconds.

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

## AI credits

- **OpenAI**: ChatGPT and Codex. Most of the mathematics and the cosmology note of December 2026: derivations, code, literature search, drafting. The model version was not recorded for these notes. ChatGPT 6.1 Sol reviewed the paper on black hole thresholds.
- **Anthropic**: Claude Fable 5.1, Claude Fable 5.2 and Claude Opus 5.5 through Claude Code. The simulations, the data analysis and the drafts of the black hole notes, and reviews of earlier versions of two mathematical notes. Claude Opus 5.6 prepared this repository and added the independent checks marked as such.

Each note states its own credits.

## Contact

**sergey@ivliev.org** for corrections, missing references, questions or joint work. ORCID [0000-0003-1751-7623](https://orcid.org/0000-0003-1751-7623).

## License

Texts and figures are under [CC BY 4.0](LICENSES/CC-BY-4.0.txt), code under [MIT-0](LICENSE), data and results under [CC0](LICENSES/CC0-1.0.txt). See [LICENSING.md](LICENSING.md). Ideas and results are free: attribution is needed only when you reuse the text or the figures.
