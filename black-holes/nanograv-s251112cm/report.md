# NANOGrav 15-year data and the origin of S251112cm in an early matter-dominated era

Sergey Ivliev · 18 December 2026 · calculation done by Claude

**In short.** The NANOGrav 15-year data do not close the EMD channel of S251112cm if the matter era ends gradually (constant Γ and the law with n ≥ 0.6 are not constrained at any of the 24 grid points). They exclude at 95% only an almost instantaneous end (n below 0.004–0.30, depending on the point) at 9 points with T_RH ≤ 17 MeV. The rough estimate of R made the day before overstated the strength of the constraint by a factor of about 4.

EMD (early matter-dominated era) is an early epoch when the Universe was dominated by matter with almost no pressure. PBHs are primordial black holes. The rough estimate of R of 17 December is the power of the line, collected into one frequency bin 1/T, divided by the NANOGrav power law (A = 6.4·10⁻¹⁵, γ = 3.2).

The plan of the calculation was written on 17 December, before the computation. The deviations from it are collected in section 6. The main one is the window through which the signal power enters the frequency bins.

## 1. Question

If S251112cm is a pair of PBHs with masses of 0.35–1 M☉ from an early matter-dominated era (EMD), the same curvature perturbations produce an induced gravitational-wave background at 2–15 nHz. The question: which laws for the end of the EMD era, ρ_m a³ ∝ (1 − t/t_e)^n, are compatible with the posteriors of the NANOGrav 15-year free spectrum, if σ_ζ² is taken from `ssm.csv` and not fitted.

## 2. What was done

**Step 0.** The scripts of the 17 December calculation (`src/`) were run again and reproduced its table byte for byte.

**Data.**
- The NANOGrav record on Zenodo has three versions. The current one is **v2.0.0, [zenodo 21844115](https://zenodo.org/records/21844115), 7 August 2026**. In it the free spectra were recomputed after an error in the parallel tempering of PTMCMCSampler.
- The erratum [ApJL 1006 L67](https://doi.org/10.3847/2041-8213/ae8764) concerns the paper on the population of binaries. According to its abstract (via Crossref), the background analysis [2306.16213](https://arxiv.org/abs/2306.16213) is not affected.
- Main data set: v2.0, `30f_fs{hd}_ceffyl` (Hellings–Downs correlations), 14 bins. T = 16.030 years, f₁ = 1.977 nHz.
- The units and the grid edges are taken from the code of ceffyl 1.41.2: ρ_i² = S(f_i)/T, S = h_c²/(12π²f³). The log10ρ grid from −9 to −4 matches the prior of Table 1 in 2306.16213.

**Likelihood.**
- Factorized likelihood based on KDE (Lamb et al. 2023), my own implementation in numpy.
- Marginalization over the background is done by integration on a grid, without MCMC.
- Background B1: A and γ are free. Background B2: γ = 13/3. The background priors are from Table 1 in 2306.16213.

**Signal.**
- Ω_GW from `emd_sigw.py` and `emd_decay.py`, unchanged. The accelerated wrapper agrees with the original `omega_logn` to 3·10⁻¹³.
- A lognormal curvature peak of width 0.03, 0.1 and 0.3. Thirteen laws for the end of the EMD era: instantaneous, n = 0.03…3, constant Γ.
- 24 grid points (M, γ_M, D) from `ssm.csv` at f_PBH = 1%. Three points with T_RH < 5.96 MeV ([arXiv:2501.01369](https://arxiv.org/abs/2501.01369)) were removed.
- 117 spectrum templates in total.

**Statistics.**
- The 95% upper limit μ95 on μ = Ω_true/Ω_predicted, with a prior uniform in μ.
- "Excluded at 95%" ⇔ μ95 < 1.
- Bayes factor BF = Z(background + prediction)/Z(background).
- For each point and law: 2 backgrounds × 3 widths × 2 windows = 12 combinations.

**Verdict** (the criterion of the plan; the requirement "both windows" was added, and it only makes the criterion stricter):

| Verdict | Condition |
|---|---|
| "Excluded" | μ95 < 0.5 in all 12 combinations (a factor of 2 downwards for nonlinearity) |
| "In tension" | μ95 < 1 in at least one combination |
| "Not constrained" | Neither of the two |

**Computing time.** About 3.5 h on 4 cores, in separate runs shorter than an hour each: templates ~1.6 h, scans ~1.5 h, convergence study ~0.5 h. This is more than the estimate in the plan (< 3 h) because of the number of quadrature nodes and the second window.

## 3. Result

### 3.1. Limit on the line power as a function of frequency

File [results/ul_line_vs_freq.csv](results/ul_line_vs_freq.csv), figure [figures/fig1_ul_line_vs_freq.png](figures/fig1_ul_line_vs_freq.png). Top-hat window, background B1, width 0.1; Ω_line h² = ∫Ωh² d ln f:

| f_c, nHz | 1.5 | 2 | 2.5 | 3 | 4 | 5 | 7 | 10 | 12 | 15 | 20 | 25 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| UL95, 10⁻⁹ | 0.15 | 0.47 | 1.3 | 0.69 | 0.86 | 1.3 | 1.6 | 4.4 | 13 | 18 | 30 | 23 |

- The width (0.03 against 0.3) changes the limit within ×2.
- Background B2 instead of B1 changes it by up to ×1.3.
- The window with the quadratic fit agrees within ×2 above 3 nHz; at 2–3 nHz it is 2–4 times stricter.
- For a pure line this limit corresponds to a rough R ≈ 2–6 at 2–9 nHz and R ≈ 7–26 at 10–15 nHz. The threshold R = 1 was too strict.

**Is there a line in the data.** The Bayes factor for a line with free power (log-uniform, Ω_line h² ∈ [10⁻¹², 10⁻⁸]) with the main window is at most ln BF = 0.66 against B1 and 2.2 against B2, at 15.8 nHz. In the other windows the maximum is different and at other frequencies. There is no correction for multiple trials (150 frequencies × 3 widths). **There is no robust indication of a line.**

### 3.2. Which n are excluded

Full tables: [results/emd_exclusion.csv](results/emd_exclusion.csv) (μ95 and ln BF for all 12 combinations, verdict) and [results/n95_boundaries.csv](results/n95_boundaries.csv). Figure: [figures/fig2_n_boundary.png](figures/fig2_n_boundary.png).

Number of grid points by verdict (out of 24):

| End of the EMD era | excluded | in tension | not constrained |
|---|---|---|---|
| instantaneous | 9 | 9 | 6 |
| n = 0.03 | 8 | 9 | 7 |
| n = 0.1 | 8 | 8 | 8 |
| n = 0.2 | 3 | 10 | 11 |
| n = 1/3 (evaporation of PBHs of a single mass) | 0 | 9 | 15 |
| n = 0.45 | 0 | 4 | 20 |
| n ≥ 0.6, and also constant Γ | 0 | 0 | 24 |

**By point** (columns: instantaneous, n = 0.03, 0.1, 0.2, 1/3, 0.45, 0.6, 0.8, 1, 1.5, 2, 3, constant Γ; E means excluded, T in tension, · not constrained):

| M, M☉ | γ_M | D | T_RH, MeV | line, nHz | verdicts | n below which "excluded" | upper edge of "tension" |
|---|---|---|---|---|---|---|---|
| 0.35 | 1 | 100 | 60 | 15.1 | · · · · · · · · · · · · · | — | — |
| 0.35 | 1 | 250 | 39 | 13.1 | · · · · · · · · · · · · · | — | — |
| 0.35 | 1 | 500 | 28 | 11.8 | T T · · · · · · · · · · · | — | 0.06 |
| 0.35 | 0.2 | 100 | 28 | 6.9 | · · · · · · · · · · · · · | — | — |
| 0.35 | 0.2 | 250 | 18 | 5.9 | T T T T · · · · · · · · · | — | 0.22 |
| 0.35 | 0.2 | 500 | 13 | 5.3 | E E E T T · · · · · · · · | 0.13 | 0.38 |
| 0.35 | 0.05 | 100 | 15 | 3.5 | T T T T · · · · · · · · · | — | 0.30 |
| 0.35 | 0.05 | 250 | 9.3 | 3.0 | E E E E T · · · · · · · · | 0.23 | 0.41 |
| 0.35 | 0.05 | 500 | 6.5 | 2.7 | E E E E T T · · · · · · · | 0.25 | 0.54 |
| 0.5 | 1 | 100 | 51 | 12.7 | · · · · · · · · · · · · · | — | — |
| 0.5 | 1 | 250 | 33 | 11.0 | · · · · · · · · · · · · · | — | — |
| 0.5 | 1 | 500 | 24 | 9.9 | T T T · · · · · · · · · · | — | 0.12 |
| 0.5 | 0.2 | 100 | 24 | 5.8 | T · · · · · · · · · · · · | — | 0.02 |
| 0.5 | 0.2 | 250 | 15 | 5.0 | T T T T · · · · · · · · · | — | 0.22 |
| 0.5 | 0.2 | 500 | 11 | 4.4 | E E E T T · · · · · · · · | 0.18 | 0.35 |
| 0.5 | 0.05 | 100 | 12 | 2.9 | T T T T T · · · · · · · · | — | 0.33 |
| 0.5 | 0.05 | 250 | 7.7 | 2.5 | E E E T T T · · · · · · · | 0.16 | 0.49 |
| 1 | 1 | 100 | 37 | 9.0 | · · · · · · · · · · · · · | — | — |
| 1 | 1 | 250 | 24 | 7.8 | T T T · · · · · · · · · · | — | 0.10 |
| 1 | 1 | 500 | 17 | 7.0 | E T T T · · · · · · · · · | 0.004 | 0.25 |
| 1 | 0.2 | 100 | 17 | 4.1 | T T T · · · · · · · · · · | — | 0.14 |
| 1 | 0.2 | 250 | 11 | 3.5 | E E E T T · · · · · · · · | 0.14 | 0.37 |
| 1 | 0.2 | 500 | 7.7 | 3.1 | E E E E T T · · · · · · · | 0.30 | 0.51 |
| 1 | 0.05 | 100 | 8.7 | 2.1 | E E E T T T · · · · · · · | 0.11 | 0.47 |

**What follows from this:**
- **Almost instantaneous end.** Excluded at 9 points: all of them have T_RH ≤ 17 MeV, and of the 9 points with T_RH ≤ 13 MeV, 8 are excluded. The boundary of the exclusion is n ≈ 0.004–0.30, and the "tension" extends up to n ≈ 0.54. At 6 points, all with T_RH ≥ 28 MeV, even an instantaneous end is not constrained.
- **Evaporation of PBHs of a single mass (n = 1/3).** Excluded nowhere; in tension at 9 points, all with T_RH ≤ 13 MeV.
- **Ordinary scalar decay (constant Γ) and all laws with n ≥ 0.6** are not constrained at any point. The smallest μ95 over all points and 12 combinations: 1.45 at n = 0.6, 4.1 at n = 0.8, 9.8 at n = 1, 161 for constant Γ. So n = 0.6 is not constrained, but without a large margin: with σ_ζ² +20% it is on the edge, and with a factor of 2 upwards it is in tension at some of the points. The conclusion of the 17 December calculation ("PTAs do not close the channel for ordinary reheating") is confirmed with the real likelihood.

### 3.3. Bayes factors

Predicted signal against background only, B1, width 0.1, top-hat window:

| End of the EMD era | median ln BF | ln BF < −3 | −3 ≤ ln BF < −1 | \|ln BF\| ≤ 1 | ln BF > 1 |
|---|---|---|---|---|---|
| instantaneous | −6.4 | 13 | 5 | 6 | 0 |
| n = 0.2 | −1.3 | 8 | 4 | 12 | 0 |
| n = 1/3 | −0.3 | 2 | 6 | 16 | 0 |
| n ≥ 0.6, constant Γ | 0.0 | 0 | 0 | 24 | 0 |

- The most negative values (down to −490) hit the lower edge of the KDE densities (about −36 per bin), so everything below ≈ −30 should be read simply as "decisively against".
- **A numerical indication, not evidence.** With a wide peak (0.3), γ_M = 1, D = 250–500 and an almost instantaneous end, the predicted signal improves the fit: ln BF up to 2.7 against B1 and up to 4.6 against B2 (M = 0.5, D = 500, line at 9.9 nHz), posterior median μ ≈ 1.1. This is the same known feature of NG15 (a spectrum shallower than 13/3, γ ≈ 3.2) that many models of new physics describe ([2306.16219](https://arxiv.org/abs/2306.16219)). 1872 combinations were checked, and there is no correction for multiple trials.

### 3.4. The rough R against the real limit

File [results/R_vs_limit.csv](results/R_vs_limit.csv), figure [figures/fig3_R_rough_vs_true.png](figures/fig3_R_rough_vs_true.png). For 8 points at M = 0.5 (the ninth is removed by T_RH), R_true ≡ 1/μ95 (B1, width 0.1, top-hat):

| End of the EMD era | R_rough / R_true, median | range |
|---|---|---|
| instantaneous | 3.9 | 2.5–16 |
| law with n = 0.03–3 | 4.5 | 0.7–760 |
| constant Γ | 37 | 0.65–8300 |

- R_rough **overstated** the constraint almost everywhere.
- The effect is strongest at γ_M = 1 and high T_RH: there the line sits at 10–13 nHz, where the data are weaker, while the rough estimate compared it with a power law.
- For constant Γ the overstatement of up to 10³–10⁴ comes from the δ-spectrum: when the suppression depends steeply on k, a narrow but finite peak gives much less power than a δ (see C8).
- An understatement (ratio 0.65–0.7) occurs only where R ~ 10⁻³, and it does not affect the conclusions.
- Specifically: the 17 December calculation had "R = 1 at n ≈ 0.24–0.63" for M = 0.5. The real boundary μ95 = 1 (B1, 0.1, top-hat) for the same points is n ≈ 0.03–0.29, and at three of the eight points even an instantaneous end is not excluded.

## 4. Reliability

### 4.1. What was checked (controls from the plan)

**C1. The background reproduces the published result: passed.**
- v2.0 HD, 14 bins: A = 6.31 [3.47, 10.72]·10⁻¹⁵, γ = 3.25 [2.65, 3.89]. Published: 6.4 [3.7, 10.6] and 3.2 [2.6, 3.8].
- At γ = 13/3: A = 2.29 [1.82, 2.95]·10⁻¹⁵ against 2.4 [1.8, 3.1].
- On v1.1 also passed: 7.59 [4.17, 12.30], γ = 3.08 [2.52, 3.71].
- Comparison with ceffyl: my likelihood in nearest-node mode agrees with ceffyl to 1.7·10⁻¹³; ceffyl + PTMCMCSampler 2.1.4 give A = 6.31 [3.41, 10.79]·10⁻¹⁵, γ = 3.25 [2.65, 3.91].
- Files: `results/c1_*.txt`.

**C2. Line injection: 15 of 16 sub-checks passed, overall result by the criterion of the plan: not passed.**
- One failed: at 15 nHz with an injection of 3 × UL the median is 2.5 times higher than the injected value, while the criterion required ×2. The injected value is still inside the 90% interval.
- An upward bias is present in all injections: synthetic data = real data + shift, and the real data already allow a little extra power (the median for an empty injection is 0.26–0.38 of the UL). In addition, the prior is uniform in μ while the posterior is wide.
- The empty injection agrees with the real limit trivially, by construction.
- `results/c2_injection.txt`; with the original sinc² window all 16 sub-checks passed: `results/c2_injection_sinc2window.txt`.

**C3. Priors** (ratio to μ95 with the uniform prior, all 1872 scans of the main set):

| Variant | Ratio, median | Range | Verdict changes |
|---|---|---|---|
| Uniform in √μ | 0.73 | 0.45–0.97 | in 15 of 312 pairs |
| Profile likelihood, q = 2.71 | 0.51 | 0.20–0.90 | in 33 |
| log10A ∈ [−16, −13] | 1.00 | 0.79–1.00 | in 1 |

The main prior (uniform in power) is the most conservative one: none of the variants gives a weaker limit.

**C4. Number of bins** (width 0.1, B1/B2, μ95 relative to 14 bins):

| Bins | Median (B1) | Range | Verdict (B1+B2, width 0.1) changes |
|---|---|---|---|
| 5 | 1.12 | 0.73–2.4 | in 12 pairs |
| 10 | 1.03 | 0.86–1.10 | in 4 |
| 20 | 1.02 | 0.82–1.05 | in 4 |
| 30 | 1.02 | 0.74–1.06 | in 4 |

The "verdict" here is simplified: only B1 and B2 at width 0.1 and one window, so it may differ from the full one. The changes are transitions at the boundaries of the categories (E↔T, T↔·) for n = 0–0.33; at 10, 20 and 30 bins they are the same 3–4 pairs, where μ95 shifts by a few percent near the threshold 0.5. With 5 bins the limits are weaker (the data above 10 nHz drop out), and some of the "excluded" become "tension". According to the plan this is noted, and the verdict stays with 14 bins.

**C5. ±20% in σ_ζ² and the factor for nonlinearity.** Number of (point, law) pairs with "excluded" out of 312:

| Variant | "Excluded" |
|---|---|
| Main criterion (×0.5) | 28 |
| σ_ζ² −20% (signal ×0.64) | 19 |
| σ_ζ² +20% (×1.44) | 39 |
| Without the factor (×1) | 50 |
| Factor of 2 upwards | 65 |

All columns are in `emd_exclusion.csv`.

**C6. Data version** (width 0.1, B1, μ95 relative to the main one): v1.1 HD: median 1.00, range 0.78–1.34; v2.0 CURN: median 1.10, range 0.82–1.28. The correction of the sampler in v2.0 has practically no effect on this result.

**C7. Window and interpolation.** Ratio of μ95 to the main one (top-hat window):

| Variant | Median | Range | Remark |
|---|---|---|---|
| sinc² + quadratic fit | 0.95 | 0.002–2.6 | extreme values only for constant Γ, where μ95 ~ 10⁶ |
| bin centre (as in ceffyl and PTArcade) | 2.06 | 0.36–790 | a narrow line between bins is lost |
| nearest KDE node | 1.000 | 1.000–1.002 | |
| planned sinc² | 0.047 | | artefact, see section 6 |

**C8. Templates.**
- Number of quadrature nodes: at width 0.1, 21 nodes are needed (21 → 31 changes μ95 by 0.1%); at 0.3, 41 nodes (41 → 61 changes it by 0.4–1.3% for an instantaneous end, n = 1/3, n = 1 and constant Γ); at 0.03, 13 are enough.
- ymax 1500 instead of 1000 changes ∫Ω d ln k by ≤ 0.6%.
- ∫Ω d ln k at width 0.03 against the δ value from the reference: instantaneous end 0.989, n = 1/3 0.986, n = 1 0.962. The 5% criterion is met. For constant Γ it is 0.70; at width 0.1 it is 0.906 for n = 1 and 0.29 for constant Γ: **the criterion is not met**. These values have converged in the nodes (13 → 21 nodes: 12.27 → 12.28), so this is physics and not a numerical error: for a gradual decay the suppression depends very steeply on k, and the δ-spectrum is not representative.
- Files: `results/c8_*.txt`. The node study was done with the sinc² window, which is more sensitive to the IR tail; it was not repeated with the top-hat window.

**C9. f_PBH.** At 0.1%, μ95 is multiplied by 1.21–1.28 (R by 0.78–0.82); at 3%, by 0.88–0.91. The expectation was R ∝ f^{0.09–0.11}; this agrees.

**C10. Neutrino viscosity** (a rough model from `emd_sigw_pta.py`, instantaneous end only, width 0.1): μ95 grows by a factor of 1.5 (median), and by 1.03–3.1 across the points. It is not included in the verdict.

### 4.2. What is proved, what is indicated numerically, what is a hypothesis

- **Proved within the model**, that is, with the factorized KDE likelihood, the top-hat window or the window with the quadratic fit, linear theory and σ_ζ² from `ssm.csv`:
  - for constant Γ and n ≥ 0.8 the channel is not constrained at all 24 points with a margin of μ95 ≥ 4 (for constant Γ ≥ 160); n = 0.6 is not constrained, but with a margin of only ≥ 1.45;
  - an almost instantaneous end is excluded at 9 points with T_RH ≤ 17 MeV, robustly against the background, the width, the window and the factor of 2.
- **Numerical indication:** the boundary in n between "excluded" and "not constrained" lies in the interval 0.1–0.5, and its exact position depends on the window, the width, σ_ζ² (±20%) and the number of bins.
- **Hypothesis / not taken into account:**
  - nonlinearity (contrast 0.4–0.75 by the end of the EMD era; the factor of 2 is an estimate, not a calculation);
  - gravitational waves from the collapse itself and from halos;
  - the real NANOGrav window: different pulsar baselines, uneven sampling, the full timing model;
  - correlations between bins, which the factorized likelihood ignores.

## 5. Next step

1. **Window.** The largest systematic question is how the power outside the bins (below 1/T and between the bins) enters the free spectrum. The final answer would come from a full enterprise analysis of the open NG15 data with this spectrum (PTArcade on top of enterprise, without KDE).
2. **Nonlinearity.** The factor of 2 is the main uncertainty for the points "in tension". It can be narrowed only by a calculation of the end of the EMD era at a contrast of 0.4–0.75.

## 6. Deviations from the plan

1. **The main window is a top-hat (∫S df over the bin), not sinc².**
   - The planned idealized sinc² (projection onto cos/sin on [0, T] without a timing model) is incompatible with the way the free spectrum and the true one are related.
   - The power law of the background with γ = 3.2 gives in sinc² a ρ² that is 15–310 times larger than the convention ρ² = S(f_i)/T, with which the published A and γ are reproduced; at γ = 13/3 it is up to 3·10⁵ times larger.
   - For the signal, the result is produced almost entirely by the IR tail below 1/(2T) with weight 1/f⁵, which leaks through the tails of sinc² into the 14th bin. In a real analysis this power is absorbed by the fit of the quadratic spin-down.
   - With sinc² there would be 102 "excluded" out of 312 instead of 28 (the median μ95 is 21 times smaller).
   - The top-hat agrees with the convention S(f_i)/T for smooth spectra in all bins except the first (a factor of 1.9–3), and it does not lose a narrow line between bins.
   - The leakage into neighbouring bins (which the plan asked for) is taken into account by the second window: sinc² with the quadratic fit subtracted (numerical projection; with the fit switched off it reproduces sinc² to 10⁻⁵). This window was added to the "excluded" criterion, which only makes the criterion stricter. The price was an inflated weight of bin 1 (∫W₁ dx = 7.7) and a "red" leakage into the higher bins for steep spectra (a factor of 100 for γ = 13/3 in the 14th bin); for this reason it was not made the main one.
   - The results with the planned sinc² are kept (`emd_scans_sinc2.csv`, columns `verdict_planned_sinc2`, `R_planned_sinc2_B1_w0p1`).
2. **The step of the background grid is 0.04 instead of 0.02.** The limits at steps 0.04, 0.02 and 0.01 agree to 10⁻⁴ (the criterion of the plan is 2%).
3. **Quadrature nodes.** 21 at width 0.1 (plan: 13; with 13 nodes the error of μ95 is 2–3.5%) and 41 at 0.3 (plan: choose the converged one from 13/21/31; none converged).
4. **Scope of the checks.** C4, C6, C7 and C10 were done only at width 0.1; C6 and C7 only with background B1.
5. **The C8 run over the templates** was stopped by hand at n = 1 at width 0.1, to free the cores. The convergence in the nodes for n = 1 at width 0.3 was checked separately (`c8_nodes_decay.txt`).
6. **Grid in μ:** 60 logarithmic points + 60 points near the limit + a plateau, about 130 in total (plan: ≥ 80). The accuracy of the limit is ≤ 0.4% relative to 400 points.

## 7. Files and reproduction

- `make all` reproduces everything (about 4 h on 4 cores; first `make venv` and `make data`).
- Code: `analysis/`. Original code of 17 December: `src/`.
- Tables: `results/ul_line_vs_freq.csv`, `results/emd_exclusion.csv`, `results/n95_boundaries.csv`, `results/R_vs_limit.csv`, `results/emd_scans_*.csv` (all scans; the intermediate templates and the chunks of the scans are not attached, `make` creates them), `results/controls_summary.txt`.
- Figures: `figures/` (labels in English) and `figures/ru/` (in Russian).
- The NANOGrav data are downloaded by `scripts/fetch_nanograv.sh` with an md5 check. Environments: `requirements.txt`, `requirements-ceffyl.txt`.
