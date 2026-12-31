# Roman and primordial black holes: what NASA's new data give and what follows for the early matter era model

Sergey Ivliev · analytical note, 11 December 2026 · calculation done by Claude

"Paper I" is [Primordial black hole formation from collisionless matter in an early matter-dominated era](../early-matter-era-thresholds/README.md). A pair such as (0.04, 0.005) denotes the run with peak amplitude μ = 0.04 and ellipticity e = 0.005. D is the deadline, that is, the length of the early matter era in units of the horizon-entry time.

> **Addition of 31 December 2026.** The run (0.04, 0.001), which is described below as a future one, finished on 15 December: the full sphere forms by 161 t_H. This is between the two cases named in § 6 (200–216 t_H for a step, 130–146 t_H for smooth growth). Neither of the two limiting shapes of the threshold was confirmed. The numbers of this note have not been recomputed with the new run; the tables of Paper I take it into account.

## 0. In short

1. **What the "new data" are.** Roman was launched on 30 August 2026. On 7 December NASA showed the first images, including a mosaic of the Galactic core from 28 fields (≈300 million stars) as a preview of the bulge survey. Since 8 December all data, including the commissioning data, are open in MAST with no proprietary period. Science operations begin on 1 January 2027. The first season of the bulge survey (GBTDS) is planned for 12 February – 24 April 2027. **There are no microlensing data for a PBH search yet.** The only time series of the bulge now is the commissioning Dataset J: 8 hours, taken before the final focusing. There are also ~26 hours of one field in the Large Magellanic Cloud (Dataset M), but this too is not enough for limits on PBHs (§ 8).
2. **The window 10¹⁹–10²⁰ g (the dark matter candidate of Paper I) is out of reach for Roman in every mode.** The sources in the bulge at 8 kpc have an angular size ~10⁴ times larger than the Einstein radius of such lenses. The peak magnification is then 1 + 3·10⁻⁸. In addition, the wavelength of 1.46 μm is 10⁴–10⁵ times larger than the gravitational radius, and wave optics sets in. The lower threshold of Roman is ≈ 10⁻⁹–10⁻⁸ M☉ (2·10²⁴–2·10²⁵ g), five orders of magnitude above the window.
3. **But the mass range of Roman falls exactly on the deadlines simulated in Paper I.** The deadline D = 100–1000 corresponds to two Roman zones: the photometric one, 10⁻⁸–10⁻² M☉, at T_RH ≈ 30 MeV – 30 GeV, and the astrometric one, 0.1–10 M☉, at T_RH ≈ 4–30 MeV. This is exactly the region where the thresholds are measured and not extrapolated (Fig. 1). The example from the paper itself (D = 300, T_RH = 1 GeV → 1.5–7·10²⁸ g = 3–12 M⊕) is at the maximum of Roman's sensitivity.
4. **Conversion to the spectrum (I found no such conversion in the literature).** With the measured thresholds, the present microlensing limits (OGLE 2024, HSC) already constrain 𝒫_ζ ≲ 3·10⁻⁵ at k ≈ 10⁶–10¹¹ Mpc⁻¹ for any T_RH from 4 MeV to ~100 GeV (up to (2–6)·10⁻⁴ at the edges of the mass range, where D ~ 100). This is the "conservative" variant: the upper edges of the thresholds and a step below e = 0.005. In the radiation era the same limits give only ~0.016. Roman will improve the limit on f by a factor of 3–5 (with the background of free-floating planets), but the limit on 𝒫_ζ will shift in different ways:
   - in the conservative variant by only 8–11 % (by 20–24 % without the background);
   - with smooth growth of the threshold below e = 0.005 (q = 1/2…2) and a long deadline D ≳ 10³, by a factor of 1.4–4.

   **How much Roman matters for this model is decided by the shape of the threshold at e ~ 10⁻³, that is, by the continuation of the low-e series.** The run (0.04, 0.005) of 10 December, where 71 % of the delay is already reached at e = 0.005, rather favours a step, that is, a small effect. The run (0.04, 0.001), which will decide the question, was queued on 11 December; the result is expected around 16 December.
5. **My GBTDS forecast** (§ 5): a Monte Carlo calibrated on the published numbers of free-floating planets; my number lies between ROTAC and Johnson+2020, and at 0.01 M⊕ it agrees with Johnson+2020 (1.29 against 1.22).
   - Without the background Roman is sensitive down to f ≈ 2·10⁻⁶ at 5·10⁻⁸–10⁻⁶ M☉.
   - With the background of free-floating planets f ≈ (1.3–5)·10⁻⁴ at 5·10⁻⁸–10⁻⁴ M☉ is realistic. This is 3–4 times better than OGLE high-cadence (1.3·10⁻³) at 10⁻⁷–10⁻³ M☉ and 20–24 times better at (1–5)·10⁻⁸ M☉ for an NFW halo; with an isothermal core it is 1.4–2 times better.
   - Above 10⁻² M☉ Roman's photometry is limited by the stellar background, and astrometry is needed.
6. **What to do.** (a) In autumn 2027: pass the event catalogue of the first season (it comes out ≈6 months after the season) through the same pipeline. (b) If Roman sees an excess of short events with halo kinematics, the model has testable consequences: a mass function about a decade wide and induced GWs at the frequency c·k/2π. For T_RH ≈ 4–100 MeV this is the PTA band, for 1–10 GeV it is the μHz gap. (c) My own pipeline for Roman raw frames and an analysis of the commissioning data are not needed: Dataset J gives only f ≲ 10⁻², 5–20 times worse than OGLE; Dataset M (LMC) is about a hundred times worse by a rough estimate.

---

## 1. The state of Roman on 11 December 2026

**Confirmed** (links in § 10):

- Launch on 30 August 2026 (Falcon Heavy, LC-39A). Commissioning is under way: on 14 October the WFI was checked and the telescope focused, on 13 November the instruments were aligned.
- On 7 December 2026 (AGU) the first images were shown: the Galactic core (28 fields, ≈300 million stars, "a GBTDS preview"), Carina, the LMC, Orion, Fornax A, Abell 3128, β Car (coronagraph).
- 8 December 2026: "All Roman data are now publicly available". The commissioning datasets were processed with romancal 1.2.0 (levels L1/L2 and single-visit L3/L4). Raw and processed frames are available through MAST and the Roman Research Nexus (AWS); the volume is ≈1.4 TB per day, ≈20 PB in 5 years.
- Science operations from 1 January 2027.

**Plans** (official, with the caveat "subject to change"):

- GBTDS: 5 adjacent WFI fields at b ≈ −1.2…−1.4° and a field on the Galactic centre, 1.7 sq. deg. F146 every 12.1 min (exposure 66.9 s, S/N ≈ 100 at F146 = 21.2 AB). F087 and F213 once every 6 h. Six high-cadence seasons of 70.5 days each (the first three and the last three) plus 4 low-cadence seasons; 438 days in total.
- Seasons of the first two years: spring 2027, **12 February – 24 April 2027**; autumn 2027, 16 August – 27 October 2027; spring 2028, 12 February – 25 April 2028 (high cadence); autumn 2028, 16 August – 27 October 2028 (low cadence).
- Microlensing products (MSOS): a daily catalogue of light curves and a quality report within 2 days; a new reference image once every 7–8 days; **catalogues of variables and events with MCMC chains ≈6 months after the end of a season**; at the end of the survey a full reprocessing with proper motions and parallaxes. There are no official real-time alerts (the RAPID group at IPAC plans general difference-photometry alerts, but their status for the GBTDS is not confirmed).
- Parallel ground-based and space observations: PRIME (1.8 m, H, South Africa), where 3 fields cover the 6 Roman fields with a cadence of ~7 min; the approved programme Roman Cycle 1 No. 19004 (joint Roman+PRIME satellite parallaxes). OGLE, MOA, KMTNet, Subaru/HSC and DECam are announced in talks, but no formal agreements were found. A simultaneous Euclid programme is not approved.

**Commissioning time series** (already open):

- Dataset J "GBTDS Time Series" (PID 1054): the 6 GBTDS fields, two runs.
  - 15–16 September: 2.26 h, without guiding.
  - 29–30 September: 8.26 h, with guiding.
  - Each field has 47 F146 exposures with an interval between visits of 20–47 min.
  - Everything was taken before the final focusing (wavefront 89 nm rms against 54 nm after it).
- Dataset B: 28 fields of the Galactic core, three epochs in 12 days, without F146.
- **Dataset M**: one dense field in the Large Magellanic Cloud, programme 1018, F146 with a cadence of ~2 min, two continuous series: 17 November (216 frames, ~7 h, before the detectors were dried) and 29–30 November (579 frames, ~19 h); taken after the final focusing. It is discussed in § 8.
- Two more time series have nothing to do with PBHs: K (the ecliptic plane, moving objects) and L (the globular cluster M13, 2 October – 5 November, 29.5 h).
- MAST check on 11 December at about 10:30 UTC: ~698.6 thousand Roman records, the most recent observations are of 1–2 December (calibration: dark frames, the focus field, spectral modes, Vega). There is nothing on the bulge or the Magellanic Clouds after 30 November.
- There are no analyses of these data for time variability or microlensing.

## 2. Roman channels for PBHs

| Channel | Masses | Forecast (literature) | Relation to the early matter era model |
|---|---|---|---|
| Photometric microlensing, GBTDS | ~5·10⁻⁹–10⁻² M☉ (above this the stellar background interferes) | down to f ≈ 10⁻⁴ at the maximum of sensitivity with the background of free-floating planets (DeRocco+2024); down to ~10⁻⁶ without the background for extended lenses (DeRocco–Smyth–Takhistov 2024). This forecast (§ 5): (1.3–5)·10⁻⁴ and 2·10⁻⁶ | The main channel: T_RH ≈ 30 MeV – 30 GeV at D = 100–1000 (§ 4) |
| Astrometric microlensing, GBTDS | 0.1–10³ M☉ | f ≈ 10⁻³ with ideal separation of the populations, ~0.2–0.5 without it (Fardeen+2024) | Stellar masses: T_RH ≈ 4–30 MeV |
| Isolated BHs (background and check) | 3–30 M☉ | ~500 astrometric events (Kaczmarek & McGill, November 2026) | Background for the previous channel |
| Magnification statistics of type Ia supernovae, HLTDS | ≳ 10⁻² M☉ | There is no separate forecast for Roman; scaling from DES gives ~0.02–0.05 (estimate, not checked) | Only T_RH ≲ 0.1 GeV, stellar masses |
| Strong lensing, subhaloes | ≳ 10⁴ M☉ | Roman finds the lenses, the flux anomalies are measured by JWST and AO | Not relevant |
| High z, SMBH seeds | 10³–10⁶ M☉ | Only qualitative | Not relevant |
| Microhaloes of the early matter era | ≲ 10⁻³ M☉, k > 5·10⁴ Mpc⁻¹ | No Roman channel sees them (size ≫ R_E) | None: pulsar timing and caustics work here |

## 3. Why the window 10¹⁹–10²⁰ g is out of reach

Take a lens of 10¹⁹ g (5·10⁻¹⁵ M☉) at D_L = 4 kpc and a source in the bulge at D_S = 8 kpc:

- The Einstein radius is θ_E ≈ 1 μas · (M/10⁻⁶ M☉)^{1/2} ≈ 7·10⁻⁵ μas.
- A Sun-like source has θ_* ≈ 0.6 μas, the ratio is ρ = θ_*/θ_E ≈ 8·10³.
- The maximum magnification of a finite source is 1 + 2/ρ² ≈ 1 + 3·10⁻⁸, while Roman's photometric precision is ~10⁻³ per epoch at best.
- The dimensionless frequency of wave optics is w = 2π·(4GM/c²)/λ ≈ 10⁻⁴ at λ = 1.46 μm. At w ≪ 1 there is no geometric lens at all.

HSC, observing M31, reaches ~10⁻¹¹ M☉ only because its sources are ~100 times farther away. The lower threshold of Roman (finite source plus the requirement of ≥ 6 points above 3σ) is 10⁻⁹–10⁻⁸ M☉. The window is five orders of magnitude lower.

There is no indirect link either: at the window point of the paper (T_RH = 3·10⁴ GeV) the early matter era can make only holes lighter than γ_M·M_H(T_RH) ≈ 10²² g. In this model Roman's masses form already in the radiation era and require 𝒫_ζ ~ 10⁻². So Roman does not test the scenario "PBHs = all DM in the window", either directly or through the tail of the spectrum. At T_RH ≤ 100 GeV (D ≳ 4·10⁶ for the window) a wide plateau of the spectrum up to Roman's scales would give holes in its range, but this variant is already closed by HSC at 10²²–10²⁸ g.

## 4. Where Roman meets the model

The lifetime of the dust in units of the entry time is D = γ_M M_H(T_RH)/M (Paper I, Eq. D). The wavenumber of the peak is k = √6·k_RH·D^{1/3}, the frequency of the induced GWs is f ≈ c·k/2π.

| T_RH | M_H(T_RH), g | M at D = 1000…100 (γ_M = 0.1) | k, Mpc⁻¹ | f_GW |
|---|---|---|---|---|
| 4 MeV | 1.9·10³⁷ | 0.9–9 M☉ | 0.5–1.1·10⁶ | 0.8–1.8 nHz |
| 10 MeV | 3.0·10³⁶ | 0.15–1.5 M☉ | 1.3–2.9·10⁶ | 2–4 nHz |
| 30 MeV | 2.9·10³⁵ | 0.015–0.15 M☉ | 4–9·10⁶ | 6–14 nHz |
| 100 MeV | 2.4·10³⁴ | 1.2–12·10⁻³ M☉ | 1.4–3.1·10⁷ | 22–48 nHz |
| 300 MeV | 1.4·10³³ | 0.7–7·10⁻⁴ M☉ | 0.5–1.1·10⁸ | 80–180 nHz |
| 1 GeV | 1.2·10³² | 0.6–6·10⁻⁵ M☉ (2–20 M⊕) | 1.8–3.9·10⁸ | 0.3–0.6 μHz |
| 3 GeV | 1.2·10³¹ | 0.6–6·10⁻⁶ M☉ (0.2–2 M⊕) | 0.6–1.2·10⁹ | 0.9–1.9 μHz |
| 10 GeV | 1.1·10³⁰ | 0.5–5·10⁻⁷ M☉ | 1.9–4.1·10⁹ | 3–6 μHz |
| 100 GeV | 9.9·10²⁷ | 0.5–5·10⁻⁹ M☉ | 1.9–4.1·10¹⁰ | 30–64 μHz |

The main peak of Roman's sensitivity, 10⁻⁷–10⁻⁵ M☉, corresponds to T_RH ≈ 1–10 GeV. Stellar masses (the astrometric channel) correspond to T_RH ≈ 4–30 MeV. Outside the table:

- At larger D (a longer matter era) the same masses require a lower T_RH.
- At D < 100 the "3 t_C(0)" thresholds come in, for which the paper has only estimates.
- At D < 30 no calculation is made: the hole forms right at reheating.

![Fig. 1](figures/L1_mass_trh.png)

*Fig. 1. The mass of the hole at the deadline and the reheating temperature (γ_M = 0.1). The blue band is the deadlines simulated in Paper I, D = 100–1000; the dotted lines are D = 30, 10⁶ and 10¹². Grey: holes that would have formed only after reheating (upper right), and reheating below 4 MeV (bottom). The bars are the mass ranges where HSC, OGLE high-cadence and the Roman forecast with the background of free-floating planets give f < 10⁻². Yellow: the asteroid-mass window and the window point of Paper I. The dashed lines are the frequency of the induced GWs of the peak today.*

## 5. Forecast of the GBTDS sensitivity (this calculation)

**Why do my own calculation.** All published forecasts were made for the old design of the survey (7 fields, 1.97 sq. deg, cadence 15 min, 6 × 72 days). Besides, I needed a model where the halo, the background and the criteria can be changed and the limits for the conversion to 𝒫_ζ come out at once.

**Model** (`scripts/roman_rate.py`, `forecast.py`, `f95.py`).

Lenses:
- PBHs with density f·ρ_DM: NFW (0.4 GeV/cm³ at the Sun, r_s = 20 kpc) or an isothermal core of 4 kpc. The optical depth to the field at f = 1 is 3.1·10⁻⁷ and 2.0·10⁻⁷; for stars it is 2.1·10⁻⁶.
- The velocities are Maxwellian, σ = 156 km/s per component. The motion of the Sun (245 km/s across the sightline) and of the sources (σ = 110 km/s) is included.

Sources:
- The Dwek G2 bar along the sightline (l, b) = (1°, −1.5°).
- Four classes from the counts of Penny+2019, scaled to 1.7 sq. deg:

| Class | W149 | Number | R | Precision per epoch |
|---|---|---|---|---|
| Giants | < 18 | 2.6·10⁶ | 10 R☉ | 0.4 % |
| Subgiants and turnoff | 18–21 | 3.0·10⁷ | 1.5 R☉ | 0.5 % |
| Upper MS | 21–23 | 6.2·10⁷ | 0.8 R☉ | 1.8 % |
| Lower MS | 23–25 | 1.1·10⁸ | 0.5 R☉ | 7 % |

Lensing and detection:
- The magnification of a uniform disc is computed as an exact one-dimensional integral and is checked on limiting cases. The wave limit at 1.46 μm is included.
- The detection criterion is as in Johnson+2020: ≥ 6 consecutive epochs above 3σ and Δχ² ≥ 300 within a season. Seasons: 6 × 70.5 days, cadence 12.1 min.

Backgrounds in bins of t_E:
- free-floating planets with the mass function of Sumi+2023 (2.18·(M/8 M⊕)^{−0.96} per decade per star);
- stellar lenses (bar, disc, Kroupa IMF and remnants).

95 % limits:
- **without the background:** 3/N;
- **with the statistical background:** Σ s²/b = 2.71;
- **with a 30 % systematic uncertainty of the background in each bin.**

**Calibration.**
- Free-floating planets, one per star: 11.8 events at 0.1 M⊕ and 50 at 1 M⊕. ROTAC (the adopted design) has 8.7 and 38, Johnson+2020 (the old design) has 18 and 88.
- Stellar events with u₀ < 1: ~9·10³ against ~1.7·10⁴ in Penny+2019 with the ROTAC correction. My stellar model underestimates them by a factor of ~2; for PBHs the density of DM matters, not that of stars.

**Result** (`tables/roman_f95.csv`; Fig. 2). N is the expected number of recorded events at f = 1. The column "with background" is the background of free-floating planets from Sumi+2023, extended by a power law down to 0.01 M⊕ (+2900 events to the 1400 from the Sumi range), plus 14 thousand stellar events, with a 30 % systematic uncertainty in each t_E bin.

| M, M☉ | N(f = 1), NFW / core | t_E (median) | f₉₅ without background | f₉₅ with background, NFW (core) | Now (envelope) |
|---|---|---|---|---|---|
| 2·10⁻⁹ | 2.4·10³ / 2.4·10³ | 10 min | 1.2·10⁻³ | 5.8·10⁻² | 5.8·10⁻³ (HSC) |
| 10⁻⁸ | 2.0·10⁵ / 1.8·10⁵ | 9 min | 1.5·10⁻⁵ | 4.8·10⁻⁴ (5.2·10⁻⁴) | 9.7·10⁻³ |
| 5·10⁻⁸ | 1.6·10⁶ / 7.3·10⁵ | 11 min | 1.9·10⁻⁶ | 1.3·10⁻⁴ (3.6·10⁻⁴) | 3.1·10⁻³ |
| 2·10⁻⁷ | 1.8·10⁶ / 6.8·10⁵ | 17 min | 1.7·10⁻⁶ | 2.9·10⁻⁴ (7.9·10⁻⁴) | 1.6·10⁻³ |
| 10⁻⁶ | 1.2·10⁶ / 4.9·10⁵ | 33 min | 2.5·10⁻⁶ | 3.9·10⁻⁴ (8.9·10⁻⁴) | 1.3·10⁻³ |
| 5·10⁻⁶ | 7.1·10⁵ / 3.0·10⁵ | 1.1 h | 4.2·10⁻⁶ | 4.2·10⁻⁴ (9.3·10⁻⁴) | 1.3·10⁻³ |
| 10⁻⁴ | 1.9·10⁵ / 7.9·10⁴ | 4.8 h | 1.6·10⁻⁵ | 5.0·10⁻⁴ (1.1·10⁻³) | 2.0·10⁻³ |
| 2·10⁻³ | 4.1·10⁴ / 1.7·10⁴ | 22 h | 7.3·10⁻⁵ | 1.4·10⁻³ (3.3·10⁻³) | 3.5·10⁻³ |
| 10⁻² | 1.9·10⁴ / 8.0·10³ | 2 days | 1.6·10⁻⁴ | 7.1·10⁻³ (1.9·10⁻²) | 2.8·10⁻³ |
| 1 | 1.9·10³ / 8.0·10² | 20 days | 1.6·10⁻³ | 0.8 (> 1) | 5.5·10⁻³ |

Conclusions.

- **Without the background** Roman is sensitive down to f ≈ 2·10⁻⁶ at 5·10⁻⁸–10⁻⁶ M☉. This is the limiting sensitivity ("there is not a single candidate"), similar to DeRocco–Smyth–Takhistov (3.6·10⁻⁶).
- **Realistically**, with the background of free-floating planets: f ≈ (1.3–5)·10⁻⁴ at 5·10⁻⁸–10⁻⁴ M☉. This is close to the estimate of DeRocco+2024 (down to f ≈ 10⁻⁴ at the maximum; they separate by the shape of the distribution of durations) and **3–4 times better** than OGLE high-cadence at 10⁻⁷–10⁻³ M☉ and 20–24 times better at (1–5)·10⁻⁸ M☉ for an NFW halo (1.4–2 times better with an isothermal core). An isothermal core instead of NFW weakens the limit by a factor of 2–2.7, because Roman looks at the centre of the Galaxy, where the shape of the halo is known worst of all. This is the main astrophysical systematic uncertainty specifically for the bulge.
- In this setup (30 % per bin) the systematic uncertainty of the background does not decrease as data accumulate. So already **the first season gives almost the final limit with the background**; six seasons improve mainly the variant without the background (∝ 1/N). In reality the mass function of free-floating planets will itself be measured more and more precisely, so this is pessimistic.
- **Below ~5·10⁻⁹ M☉** the finite size of the sources and the requirement of six points cut off everything: HSC remains better.
- **Above ~10⁻² M☉** the photometry is limited by the stellar background, and Roman loses to the 20-year OGLE survey of the Magellanic Clouds. Here the astrometric channel is needed (Fardeen+2024: f ~ 10⁻³ with ideal separation).

![Fig. 2](figures/L2_f95.png)

*Fig. 2. 95 % limits on f_PBH. Grey: excluded by present microlensing (the lines are HSC and OGLE high-cadence). This GBTDS forecast: the blue line is without the background (3 events, NFW halo), the orange line is with the background of free-floating planets and stars, with a 30 % systematic uncertainty in each t_E bin (the band extends to a halo with an isothermal core). The points are the commissioning Dataset J with the loose criterion.*

## 6. Conversion to a limit on 𝒫_ζ(k)

**Scheme.** For T_RH and mass M:
- the deadline is D = γ_M M_H(T_RH)/M;
- β_max = f_max(M)/(1.7·10⁹ T_RH/GeV);
- 𝒫_ζ,max = σ_ζ² at β_*(σ_ζ, D) = β_max.

Here β_* is computed by the recipe of Paper I (BBKS peaks, the distribution of e from Sheth–Mo–Tormen) with the measured thresholds: the columns e = 0.005, 0.015, 0.03, 0.065, 0.13, 0.2 plus the spherical law D^{−2/3} (seven columns; `scripts/pzeta_map.py` on top of `scripts/abundance_low_e.py`). Two variants are used.

- **Conservative.** The upper edges of all columns. Below e = 0.005 a step: the threshold equals the threshold at e = 0.005 for all e > 0. No collapse at e > 0.2; γ_M = 0.04 both in D and in β; C = 0.30. Each choice lowers β at a given σ_ζ, so the result is the largest 𝒫_ζ compatible with the measured thresholds. The only assumption is that the threshold below e = 0.005 is not higher than at e = 0.005. A strict "staircase" along the upper edges instead of linear interpolation between the columns changes the limit by no more than 1.5 %.
- **Band.** q = 1/2, 1, 2 below e = 0.005; both edges of the columns (for D > 1000 only the upper ones); γ_M = 0.04–0.2.

**What the present data give** (the microlensing envelope from PBHbounds: HSC, OGLE high-cadence, OGLE LMC, EROS, ...):

| T_RH | k, Mpc⁻¹ (masses 10⁻¹¹–10 M☉) | Conservative limit on 𝒫_ζ | Band q = 1/2…2 | At f = 1 (conservative) | The same f in the radiation era |
|---|---|---|---|---|---|
| 4 MeV | 5·10⁵ – 5·10⁹ | 3.7·10⁻⁵ (up to 6·10⁻⁴ at D ~ 100) | from 1.2·10⁻⁵ | 5.5·10⁻⁵ | 0.016–0.025 |
| 10 MeV | 1.5·10⁶ – 7·10⁹ | 3.5·10⁻⁵ | from 1.3·10⁻⁵ | 5.1·10⁻⁵ | 0.016–0.023 |
| 100 MeV | 1.5·10⁷ – 1.5·10¹⁰ | 3.2·10⁻⁵ | from 3.5·10⁻⁶ | 4.4·10⁻⁵ | 0.016–0.020 |
| 1 GeV | 2·10⁸ – 3·10¹⁰ | 2.9·10⁻⁵ | from 1.0·10⁻⁶ | 3.9·10⁻⁵ | 0.016–0.018 |
| 10 GeV | 2·10⁹ – 7·10¹⁰ | 2.8·10⁻⁵ | from 4·10⁻⁷ | 3.6·10⁻⁵ | 0.016–0.017 |
| 100 GeV | 2·10¹⁰ – 1.5·10¹¹ | 2.6·10⁻⁵ | from 6.6·10⁻⁷ | 3.2·10⁻⁵ | 0.016–0.017 |

(The minimum of the conservative limit is reached at 10⁻⁶–10⁻⁵ M☉, where now f ≲ 1.3·10⁻³; towards the edges of the mass range, where D falls to ~100, the limit weakens to (2–6)·10⁻⁴.)

Three conclusions.

1. **The early matter era with the measured thresholds is constrained by microlensing at the level 𝒫_ζ ≲ 3·10⁻⁵, two and a half orders of magnitude more strictly than the radiation era.** This is a direct consequence of the thresholds of Paper I (μ_th ≈ 0.04 instead of δ_c ≈ 0.45). The number refers to k ≈ 10⁶–10¹¹ Mpc⁻¹ and to T_RH from 4 MeV to 100 GeV. For comparison: the peak that gives f = 1 lies only 1.2–1.5 times higher. So for the early matter era "PBHs are a part of dark matter at the level of 10⁻³" and "PBHs are all of dark matter" hardly differ in 𝒫_ζ.
2. **The lower edge of the band is 3–70 times below the conservative limit.** Until the shape of the threshold at e < 0.005 is measured, the honest limit is the conservative one. If the threshold rises from the spherical value smoothly (q ≥ 1), the real limit is 4·10⁻⁷–10⁻⁵. Without the run at e = 0.005 (with the step and the band below e = 0.015) the lower edge would be another 10–70 times lower: it is this run that narrows the band.
3. **Response to an improvement of f** (Fig. 4). In the radiation era 𝒫_ζ,max depends on f logarithmically: an improvement of f from 1.3·10⁻³ to 2.5·10⁻⁴ (the expected Roman with the background) shifts the limit by 5 %. In the early matter era the shift depends on the shape of the threshold:
   - the conservative variant: 7 %;
   - q = 1/2 and D → ∞: by a factor of 1.4;
   - q = 1: by a factor of 1.9 (at D = 10³ by a factor of 1.4, at D = 300 by 7 %);
   - q = 2: by a factor of 3.8.

   Without the background (f ~ 4·10⁻⁶) it is 22 %, ×3, ×10 and ~×100 respectively. The reason is that for a long deadline and a smooth q the fraction of collapsing peaks is a power law (β ∝ σ_ζ^{5/q}) and not a Gaussian tail.

**Which peaks decide the matter and what the low-e runs say.** I computed which peaks collapse at the microlensing limit at T_RH = 1 GeV (f = 1.3·10⁻³ now and 2.5·10⁻⁴ for Roman, C = 0.30, upper edges of the columns, γ_M = 0.1).

| Deadline D | Shape of the threshold | 𝒫_ζ now → Roman | Median ν | e of the collapsing peaks (10/50/90 %) |
|---|---|---|---|---|
| 300 | step (conservative) | 2.87 → 2.70·10⁻⁵ | 7.6 | 0.036 / 0.056 / 0.072 |
| 300 | q = 1 | 2.86 → 2.68·10⁻⁵ | 7.6 | 0.026 / 0.054 / 0.071 |
| 10³ | step | 2.81 → 2.66·10⁻⁵ | 7.6 | 0.041 / 0.068 / 0.099 |
| 10³ | q = 1 | 2.35 → 1.65·10⁻⁵ | 4.2 | 0.0010 / 0.0016 / 0.0020 |
| 10⁴ | q = 1/2 | 2.79 → 2.52·10⁻⁵ | 7.7 | 0.0011 / 0.057 / 0.094 |
| 10⁴ | q = 1 | 1.38 → 0.80·10⁻⁵ | 3.9 | 0.0009 / 0.0014 / 0.0019 |

Two competing populations are seen: high peaks (ν ≈ 7.5–8) of ordinary ellipticity and low ones (ν ≈ 3–5) that are almost round, with e ~ 10⁻³. The latter win only with smooth growth of the threshold and a long deadline. Their e is several times lower than in the run (0.04, 0.005) of 10 December.

That run itself favours a step. At e = 0.005 the full sphere forms by 216 t_H: this is already 71 % of the delay accumulated at e = 0.065 (129 t_H for the sphere, 252 t_H for e = 0.065). The published version of Paper I says that most of the rise lies below e = 0.005. If this stays so, then:

- the conservative variant is realistic, with the limiting 𝒫_ζ ≈ (2.5–3)·10⁻⁵;
- Roman will shift this limit by only 8–24 %;
- on the other hand, it hardly depends on T_RH and D: for e ≲ 0.2 the threshold is ≈ 0.04, and peaks with ν ≈ 7.5–8 collapse.

Here I do not choose an abundance model but show both variants. The run at e = 0.001 (queued on 11 December) will decide: the full sphere by ~200–216 t_H will mean a step, by 130–146 t_H smooth growth (q ≥ 1).

**With Roman** (the forecast of § 5; table `tables/pzeta_limits_roman_7col.csv`). The minimum of the conservative limit over masses:

| T_RH | Now | Roman with background, NFW (core) | Roman without background |
|---|---|---|---|
| 4 MeV | 3.7·10⁻⁵ | 3.3·10⁻⁵ (3.4·10⁻⁵) | 2.8·10⁻⁵ |
| 10 MeV | 3.5·10⁻⁵ | 3.2·10⁻⁵ (3.3·10⁻⁵) | 2.7·10⁻⁵ |
| 100 MeV | 3.2·10⁻⁵ | 2.9·10⁻⁵ (3.0·10⁻⁵) | 2.5·10⁻⁵ |
| 1 GeV | 2.9·10⁻⁵ | 2.7·10⁻⁵ (2.75·10⁻⁵) | 2.3·10⁻⁵ |
| 10 GeV | 2.8·10⁻⁵ | 2.5·10⁻⁵ (2.55·10⁻⁵) | 2.2·10⁻⁵ |
| 100 GeV | 2.6·10⁻⁵ | not better than the present one | not better than the present one |

In the conservative variant Roman improves the limit on 𝒫_ζ by 8–11 % (by 5–10 % with an isothermal core), and in the ideal case without a single candidate by 20–24 %. The minimum shifts to masses of 2–5·10⁻⁸ M☉ (k ~ 10⁹ Mpc⁻¹ at 1 GeV), where Roman improves f most of all.

At 100 GeV the masses with D ≥ 30 lie below 7·10⁻⁹ M☉ (γ_M = 0.04). There Roman is not better than HSC, so T_RH ≳ 100 GeV is the domain of HSC, not of Roman.

The lower edge of the band of threshold shapes goes down more, by a factor of 1.5–7 at 4 MeV – 1 GeV: to 1.4·10⁻⁷ at 1 GeV.

![Fig. 3](figures/L3_pzeta_k.png)

*Fig. 3. Upper limits on 𝒫_ζ(k) in the early matter era for T_RH = 10 MeV, 1 GeV and 100 GeV (conservative variant, seven threshold columns). Solid lines: the present microlensing envelope; dashed lines: with the Roman forecast with the background of free-floating planets. The shading under the solid line is the band of threshold shapes below e = 0.005 (q = 1/2…2) for the present data. The grey band is the same limits in the radiation era.*

![Fig. 4](figures/L4_leverage.png)

*Fig. 4. How the limit on 𝒫_ζ at T_RH = 1 GeV (normalised to the value at f = 1) responds to a tighter limit on f_PBH: the step at D = 10³, the shapes q = 1/2, 1, 2 in the limit of a long era (D → ∞), q = 1 at D = 10³ and the radiation era. The grey band is the present level, the pink one is Roman with the background, the vertical line is Roman without the background.*

## 7. If Roman sees an excess of short events

The present limits leave room for PBHs at the level f ~ 10⁻³ at 10⁻⁸–1 M☉. Roman will be the first instrument to see such a population as a signal and not as an upper limit. The signs by which it can be separated from free-floating planets and stellar remnants (literature, § 10):

1. **The shape of the t_E distribution.** Free-floating planets give a smooth power law dN/dlog M ∝ M^{−0.96} (Sumi+2023, ~21 planets per star). A narrow peak of 𝒫_ζ gives a hump about a decade wide in mass. In the model of Paper I the holes at a deadline D ~ 10³ have masses of 0.01–0.5 M_H, and 10–90 % of the mass falls on 0.02–0.4 M_H. The Anderson–Darling test (DeRocco+2024) and the reconstruction of the mass function from the histograms of t_E and ρ (DeRocco+2026) are ready methods.
2. **Kinematics.** Most events of Earth mass have ρ ~ 1, so θ_E is measured from the finite source, and with it μ_rel = θ_E/t_E. Halo lenses move with a dispersion of ~150 km/s, bulge and disc planets with ~100 and ~30 km/s. The separation is statistical; Perkins+2025 have already found in OGLE-IV a hint (ln B = 20) of a population with halo kinematics, but they attribute it to systematics.
3. **Parallax.** The Roman–Earth separation of ≈ 0.01 AU gives a shift of the light curves by ~4 hours relative to PRIME (approved programme 19004). A Euclid–Roman combination would give the mass to within a factor of 2 for ~40 % of the events of Earth mass (Ban 2023), but a simultaneous Euclid programme is not approved yet.
4. **The absence of a host star** in the Roman images excludes wide orbits.

**What is specific to the early matter era.** The same hump in the mass function also comes out in the radiation era, but there 𝒫_ζ ~ 10⁻² is needed, and in the early matter era ~10⁻⁵. Only the induced GWs (IGWs) from the same peak can tell them apart, and their frequency is determined (§ 4):

- T_RH ≈ 4–100 MeV (stellar and substellar masses): the PTA band, 1–50 nHz.
- T_RH ≈ 1–10 GeV (Earth-scale masses): the μHz gap.

The μHz gap has an unexpected ally: Roman itself. The relative astrometry of GBTDS stars is sensitive to GWs at 7.7·10⁻⁸–5.6·10⁻⁴ Hz (Pardo, Chang, Doré, Wang 2023, arXiv:2306.14968). On the NASA pages this topic is listed as a Wide-Field Science programme (led by T.-C. Chang, JPL); I have not checked its funding status. There is a caveat (2025): the pointing system may subtract the mean signal. At the nominal parameters a background at the level of the PTA signal (Ω ~ 10⁻⁸–10⁻⁹) gives S/N ~ 1; with small changes to the survey, S/N ~ 70.

Order of magnitude:

- **Radiation era.** 𝒫_ζ ~ 10⁻² gives Ω_GW h² ~ 10⁻⁹, at the threshold of this astrometry.
- **Early matter era with smooth reheating** (constant Γ): the IGWs are suppressed, nothing is visible.
- **Early matter era with sudden reheating** ("poltergeist"): at 𝒫_ζ ~ 10⁻⁵ and kη_R ≈ 2√6·D^{1/3} ≈ 50 an estimate from the formula in the review 2511.07266 gives Ω ~ 10⁻¹⁰–10⁻⁹. But at D ~ 10³ and 𝒫_ζ ~ 10⁻⁵ the contrast by reheating is δ_rms ≈ 2.4·D^{2/3}·√𝒫_ζ ≈ 0.8, that is, the edge of linearity; the estimate must be redone with a full calculation and for a narrow peak.

Hence the scheme:

- A detection of PBHs by Roman without IGWs at the corresponding frequency speaks against the radiation era and for the early matter era with smooth reheating.
- IGWs at the level of ~10⁻⁹ speak for the radiation era.
- An intermediate signal points to sudden reheating.

This is a qualitative scheme; the quantitative one has to be done separately.

## 8. Commissioning data (Dataset J and M): is it worth taking them up now

The idea is the same as for HSC in M31: in one night on ~10⁸ stars, events lasting hours accumulate quickly. At f = 1 and Earth mass Roman would see ~100 events per hour over all fields. I ran the same model for the second (guided) run of Dataset J with the following parameters:
- 8.26 h, a visit once every ~45 min, 6 fields, the same sources;
- the precision per visit equals the precision of a single exposure of the survey: the gain from 2–5 exposures per visit is cancelled by the pre-focus PSF.

| M, M☉ | 10⁻⁸ | 10⁻⁷ | 10⁻⁶ | 10⁻⁵ | 10⁻⁴ | 10⁻³ |
|---|---|---|---|---|---|---|
| N(f = 1), strict criterion (6 visits > 3σ, Δχ² > 300) | 2.7 | 53 | 116 | 184 | 107 | 39 |
| f₉₅ strict | > 1 | 0.056 | 0.026 | 0.016 | 0.028 | 0.077 |
| f₉₅ loose (4 visits, Δχ² > 100) | 0.11 | 0.011 | 0.0085 | 0.0095 | 0.021 | 0.062 |
| Now (OGLE high-cadence 2024) | 0.015 | 0.0021 | 0.0013 | 0.0014 | 0.0020 | 0.0038 |

Even in the ideal case the limit is 5–20 times weaker than the existing one. There are also real disturbances:
- the first run without guiding;
- failed dithers;
- throughput drift due to ice on the detectors;
- false "jump" detections due to 0.1 Hz oscillations.

With them the result would be even worse. **For PBH science the commissioning data are useless.** They have only one value: practice for a difference-photometry pipeline on real Roman frames before February 2027. The L2 volume of Dataset J alone is 1–3 TB by a rough estimate.

**Dataset M (LMC).** The direction to the Magellanic Clouds is the classic one for a search for PBHs in the halo. It does not have the two main obstacles of the bulge: the uncertain density of dark matter at the centre of the Galaxy (a factor of 2–2.7 in § 5) and the dense background of free-floating planets. But there are few data: one Roman field with about 10⁷ stars (my estimate) for ~26 h. The OGLE high-cadence survey followed 35 million stars in the same direction for a year and a half and did not find a single short event. By a rough estimate, without a model calculation, at f = 1 Dataset M would give of the order of ten events of Earth mass, that is, f₉₅ ~ 0.1–0.3. This is about a hundred times weaker than the present limit. Like J, it is good only for debugging photometry in crowded fields on real Roman frames.

A separate Roman proposal for frequent observations of the Magellanic Clouds would give a limit almost free of the uncertainty of the halo profile. I have not checked the dates of the second call for proposals.

## 9. Plan

**What the forecast lacks.** The conversion "microlensing → 𝒫_ζ in the early matter era" was not found in the literature (arXiv search up to the beginning of December 2026). To bring it to a reliable result, it is necessary to:
   - replace my crude model of the Galaxy (the Dwek G2 bar plus a disc) with a standard one: genulens (Koshimoto) or PopSyCLE (Lam/Lu);
   - or take the published curves of DeRocco+2024 as input;
   - instead of monochromatic limits, use the mass function of Paper I (0.01–0.5 M_H) and the integral ∫ψ/f_max ≤ 1.

**The season of 12 February – 24 April 2027.** Do nothing with the raw frames: the GBTDS data flow is large, and the official MSOS pipeline produces the light curves itself.

**≈ October 2027 (~6 months after the first season).** The public event catalogue of the spring season. The same scripts give from it:
- the distribution of t_E and ρ;
- f(M) with backgrounds;
- 𝒫_ζ(k; T_RH).

One season is 1/6 of the events of the full survey. But the limit with the background is set by how well the mass function of free-floating planets is known, not by the number of events. So already the first season can give a limit 2–4 times better than OGLE high-cadence (with an NFW halo; with an isothermal core, at its level). The geometry of this limit is different (the bulge instead of the Magellanic Clouds), and so are the systematics (the density of DM at the centre of the Galaxy). This is the first independent check.

**2028–2031.** Six seasons. The final catalogue with parallaxes and proper motions comes after the end of the survey. In parallel, for T_RH ≈ 4–100 MeV, compare the peak of 𝒫_ζ with the PTA data (NANOGrav 15-year, IPTA), where its induced GWs lie.

## 10. Assumptions, limitations, sources

**Limitations of this analysis.**

GBTDS forecast:
- The model of the Galaxy is simplified: NFW or an isothermal core of 4 kpc for DM; the Dwek G2 bar of 1.6·10¹⁰ M☉ plus an exponential disc for stars.
- One line of sight (l, b) = (1°, −1.5°) for all 1.7 sq. deg.
- Four source classes from Penny+2019, scaled to the new area; a uniform disc without limb darkening.
- The detection criterion is as in Johnson+2020; the seasons are independent, long events that extend beyond a season are not joined.
- Background: free-floating planets (Sumi+2023) and stars, by t_E only. θ_E and parallax would separate the populations better, so the limit with the background is conservative.

Checks:
- The number of events from stars with u₀ < 1 is ~2 times lower than in Penny+2019 (with the ROTAC correction).
- Free-floating planets (one per star): 11.8 and 50 events at 0.1 and 1 M⊕ against 8.7/38 in ROTAC and 18/88 in Johnson+2020.
- The limit without the background agrees with DeRocco–Smyth–Takhistov 2024 within ~×2.

Conversion to 𝒫_ζ:
- Seven threshold columns (the sphere and e = 0.005, 0.015, 0.03, 0.065, 0.13, 0.2); the slope of the three new one-point columns is borrowed from e = 0.065 (it will be refined by the runs at μ = 0.045).
- The thresholds do not depend on p; Gaussian BBKS peaks; the distribution of shapes from Sheth–Mo–Tormen.
- f_PBH = 1.7·10⁹ β (T_RH/GeV); monochromatic mass function.
- D < 30 is not considered.
- This is not a table of Paper I but its continuation with the December runs; the numbers of Paper I were not changed.

**Sources** (checked on 11 December 2026 through arXiv, NASA, STScI and IPAC).

Mission:
- Launch: https://www.nasa.gov/news-release/nasas-dark-universe-seeking-nancy-grace-roman-space-telescope-launches/
- First images: https://science.nasa.gov/mission/roman-space-telescope/first-images/
- Roman news hub (data open on 8 December 2026): https://roman-docs.stsci.edu/roman-news-hub
- Commissioning datasets: https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets
- Time series J, K, L, M: https://roman-docs.stsci.edu/roman-news-hub/roman-commissioning-datasets/high-cadence-time-series-datasets
- MAST archive (queries through https://mast.stsci.edu/api/v0/invoke, collection ROMAN)
- Description of the GBTDS (18 November 2026): https://roman-docs.stsci.edu/roman-community-defined-surveys/galactic-bulge-time-domain-survey
- Schedule of the first two years: https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations
- MSOS pipelines: https://roman-docs.ipac.caltech.edu/data-handbook/roman-wfi-data-pipelines/galactic-bulge-survey-pipelines
- ROTAC report: arXiv:2505.10574
- Roman+PRIME programme: https://roman.ipac.caltech.edu/cycle1-approved-programs/19004

Forecasts for PBHs:
- DeRocco, Frangipane, Hamer, Profumo, Smyth, PRD 109, 023013 (arXiv:2311.00751)
- DeRocco, Smyth, Takhistov, ApJL 965, L3 (arXiv:2312.14782)
- Fardeen et al., ApJ 965, 138 (arXiv:2312.13249)
- Pruett et al., ApJ 970, 169 (arXiv:2211.06771)
- DeRocco, Johnson et al. 2026, AJ 172, 7 (arXiv:2505.00092)
- Gould, Yee, Dong (arXiv:2406.14531)
- Kaczmarek & McGill (arXiv:2611.17410)

Free-floating planets:
- Johnson et al. 2020 (arXiv:2006.10760)
- Penny et al. 2019 (arXiv:1808.02490)
- Sumi et al. 2023, AJ 166, 108
- Koshimoto et al. 2023
- Gould et al. 2022 (arXiv:2204.03269)

Current limits:
- Mróz et al. 2024, Nature 632, 749
- Mróz et al. 2024, ApJL 976, 19 (arXiv:2410.06251)
- Niikura et al. 2019 (arXiv:1701.02151, 1901.07120)
- Smyth et al. 2020
- Croon et al. 2020 (arXiv:2007.12697)
- Green 2026 (arXiv:2602.15974)
- Carr et al. 2026 (arXiv:2601.06024)
- Tables bradkav/PBHbounds (August 2026)

GWs from Roman astrometry:
- Pardo, Chang, Doré, Wang (arXiv:2306.14968)
- NASA page: https://science.nasa.gov/mission/roman-space-telescope/detecting-microhertz-gravitational-waves-with-the-nancy-grace-roman-space-telescope/

Other channels:
- Zumalacárregui & Seljak (arXiv:1712.02240)
- Shah et al. (arXiv:2410.07956)
- Croon, Sevillano Muñoz, Zumalacárregui (arXiv:2609.04308)
- Wedig et al. (arXiv:2506.03390)
- Delos & Franciolini (arXiv:2301.13171)
- Erickcek & Sigurdson (arXiv:1106.0536)

The volume and page numbers of some of the references are taken from summaries and have not been rechecked against the journals. Before use in a paper they must be verified.
