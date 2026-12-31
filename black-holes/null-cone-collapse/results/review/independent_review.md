# Independent referee report: `null_cone_collapse`

26 Nov 2026. Files reviewed as they stood at 18:35 UTC (several were edited during the review, so line numbers refer to that state): `derivations.tex` (303 lines), `theory_audit.md`, `src/ncc/{choptuik_null,vacuum_kernel,normal_form,quantum_toy}.py`, `scripts/run_choptuik_calibration.py` (512 lines). Every analytic claim was re-derived from the action. Numbers marked *mine* come from checks I ran (quadratures and three 20 s evolutions at N = 400) on the stage A–E and G files of the calibration then in progress. Not available or not checked: stages F, M, T; N = 800/1600; the source preprint beyond its §3 (I confirmed (3.18), (3.19), (3.26) and the turning-point sentence in the arXiv HTML).

## 1. Confirmed

**Solver.** Garfinkle's eqs (1)–(9) are what `cone_fields`/`evolve` integrate. I re-derived them from □φ = 0, R_rr and R_θθ, and 2m/r = 1 − ḡ/g from g^{rr}. The centre expansions in the code are correct; eqs (13)–(14) as printed in gr-qc/9412008v1 are not (g − 1 and ḡ − 1 are (π/2)h₁²r² and (π/6)h₁²r², not linear in r). The midpoint step, the step limits and the drop rule are consistent. Quadrature is trapezoid (Garfinkle: Simpson), hence second order. Nothing in dropping or regridding biases p_* beyond truncation error. Discrete events make ln W piecewise smooth, with noise (*mine*: rms 1.2·10⁻⁶ in second differences of the dense curve) at 10⁻⁴ of the smallest accepted shift.

**(a)–(c).** The matter action is exactly 4π∫du dr[χ_uχ_r − ½ḡr²φ_r²] plus a total derivative, for any g, ḡ. Hence Ω = 4π∫δχ_r∧δχ and, as a Dirac bracket, [χ(r), χ'(r')] = iħδ/8π. The mode sum gives [h, h'] = (iħ/8π)δ' and ⟨hh'⟩_sym = (ħ/16π²)∫k cos k(r−r')dk = −(ħ/16π²)/(r−r')². Σ + iħJ/2 is the Gram matrix stated, so the state is pure. σ_p² and its real-space form follow. Gravity adds no bulk term in Bondi gauge because the induced metric of the cone is not varied; I did not chase corner terms.

**(d), (f), (g), (i)** and the type-I paragraph: the algebra agrees. **(e)**: both shifts agree (Cornish–Fisher with κ₃ gives the same median).

**(h).** dx/dτ = x − ḡ/2 and ∂_rḡ = (g−ḡ)/r give λ_x = 2 − ⟨g/ḡ⟩. For a DSS background the average is uniform in ln r along the ray, and ḡ = 2x_lc holds only for CSS. δh dr is conserved (it is δF'(v)dv). Scaling then forces q = (κ−1)/λ_x, and a non-analytic mode e^{(2−κ)τ} has the same edge exponent. *Mine:* separation rate of neighbouring rays 0.52 per unit τ over one echo; 2 − ⟨g/ḡ⟩ = 0.56 on the tracked ray; ray-label fit 0.53–0.59; 2m/r on the light cone 0.22–0.38. So q ≈ 3.0 ± 0.2.

**Calibration.** K_j is ∂p_*/∂ε_j. The Gram solve is the L² projection of K on the spline space and is the right operation. Three exact identities that the authors do not use hold for the measured kernel (*mine*, s = 0.2):

| Identity | Exact | Measured |
|---|---|---|
| amplitude, ∫K h_unit dr | −1 | −1.000100 |
| dilation, ∫K r h_unit' dr | 0 | −2.6·10⁻⁴ (terms ±3.19) |
| time translation, ∫K ∂_u h dr | 0 | −2.5·10⁻⁸ (terms 3·10⁻²) |

The first two residuals are the method-B systematics, −(1+δ₁) and −δ₁/0.35 = −2.9·10⁻⁴ (W ∝ 1/length). So the inversion through ln W(δ) needs no universality of the curve, only that W is singular at the threshold; its error for early rays is δ₁ × O(1–3). Against the direct bisections of the superseded run (old regridding rule) the new method-B values differ by 0.8–5·10⁻⁴ at centres 2, 4, 5, 6.

**Width.** *Mine:* I = 0.2808, N = 0.8983 (s = 0.2) and 0.8982 (s = 0.4); stage G gives 0.8980. Half of I lies below k = 2.5/σ, 99 % below 4.5/σ. The amplitude identity and Cauchy–Schwarz give N ≥ 1/(4p_*√J) = 0.595, with J = ∫|h̃_unit|²dk/k. So σ_p/p_* = 1.51/(2√N_quanta), N_quanta = 0.71(σ/ℓ_P)²: coherent-state shot noise times a geometric factor.

**Sampler.** `VacuumNoise` has the stated covariance; the antiperiod 2π/dk = 31 exceeds 2r_max.

## 2. Errors and misstatements

1. `vacuum_kernel.py:86` (formula) and `:111` (code): wrong sign of the vertex cross term. Correct: I = −∫∫K'K'L − 2K(0)∫K' ln r dr + K(0)²(ln k_max + γ_E). *Mine:* for a single cut bump the spectral integral gives 1.4178, the code 0.8920, the code with the sign flipped 1.4177. No test covers it. The effect on the present N is below 10⁻⁴ because K(0) ≈ 5·10⁻⁵.
2. `run_choptuik_calibration.py:275`, `:433`; `vacuum_kernel.py:115`: with centres s, 2s, … the spline space lacks the functions centred at 0 and −s, so K(0) ≡ a₁/6 and K'(0)/K(0) ≡ 3/s. `K_at_vertex` is not a measurement (5.1·10⁻⁵ at s = 0.2, 1.0·10⁻⁴ at 0.4). The "uncertainty from the vertex term" of `derivations.tex:169` is therefore not established, though it is negligible for r₀/σ = 5.
3. `run_choptuik_calibration.py:254–266`: method B is valid only for rays that reach the centre before the reference run leaves the critical solution. *Mine:* at δ₁ = 10⁻⁴ max|h₁| occurs at τ = 2.4, when the ray labelled 7.50 arrives (r_lc = 8.727); 90 % of W is accumulated when 7.83 arrives. Consistently, method B differs from the superseded bisections by +1.2 % at centre 7 and −8 % at centre 8, and bumps wholly outside r_lc return K_j ≠ 0 (centre 9.2: −1.2·10⁻⁷, the bump's own contribution to W). The unresolved zone shrinks only as δ₁^{γλ_x} ≈ δ₁^{0.2}. This is negligible for N, but it rules out a test of eq. (edge) with these data.
4. `derivations.tex:176–182`: to first order in b the argument of Φ is Ḡ + ½Tr(bΣ_⊥) + ½(vΣbΣv)Ḡ²/σ_G⁴. The dropped term is of the order of the kept one at Ḡ ~ σ_G. The median and w₁₀₋₉₀ are unaffected; the curve is skewed. Line 185: the shifts coincide iff vΣbΣv = 0, not "only if bΣv = 0" (also `normal_form.py:105`, `:124`).
5. `derivations.tex:255–259`: the ε^{4/3} "floor" is the optimum of one family, not a bound. U is defined up to U → U + w with {G, w} = 0, so b_UU can generically be tuned to zero (cross terms then give σ₀^{3/2}). The state e^{ibÛ³/6ħ}|squeezed⟩ makes Ĝ exactly Gaussian with arbitrary width.
6. `derivations.tex:279–283`: "all stable modes have amplitudes O(σe^{−|λ|τ})" is false for the continuum of rays near the light cone, whose amplitude at the core scale is ℓ_P/L(τ) ∝ e^{τ}. The conclusion needs only that they are down by e^{−(κ−1)τ} (first order) and e^{−(κ−2)τ} (second order) relative to the growing mode.
7. `derivations.tex:155–157`: "(ℓ_P/λ)(λ/L₀)^κ" is right if λ is the core size at arrival. In the initial wavenumber the spectrum is k^{−1−2q} ≈ k^{−7}.
8. Minor. `choptuik_null.py:229` uses `im`, `tm` of the previous cone after a drop (wrong mass, possible IndexError); `:23–26` describes a regridding rule the code no longer uses. `run_choptuik_calibration.py:267`: a failed bump enters stages G, M, T as K = 0; `:67` cites eq. (4), the covariance is eq. (5); stages M and T predict with uncut bumps.

## 3. Doubtful or unproven

- **Edge law.** The derivation is sound; the data are only compatible with it. *Mine:* ratios of the distances of successive zeros from r_lc 1.46, 1.55, 1.99, 2.27 (asymptote e^{λ_xΔ/2} ≈ 2.4–2.8); ratios of successive extrema 4.7, 12, 23 (asymptote 17.9).
- **λ₁ + λ₂ = 2** (`derivations.tex:274–277`). Ω on an outgoing cone is not conserved: in flat space dΩ_u/du ≠ 0, because radiation leaves through the centre. For two regular modes the rule does not hold, and at λ₁ + λ₂ = 2 the integral over the cone diverges logarithmically. It holds only for the dual, non-analytic partner whose χ vanishes at x_lc.
- **Grid convergence.** Only N = 400 exists. Bumps of s = 0.1 and k = 24 noise get 4 and 10 points per scale, second-order quadrature and about 150 spline regrids per run. Numerical damping of high k would mimic ultraviolet convergence. Δ = 3.34 ± 0.11 (true 3.445) shows the echo is marginally resolved.
- **State.** In geometric optics the in-vacuum on the cone is positive frequency in advanced time, dv/dr = 2g/ḡ for a Vaidya past; it is neither areal nor affine. *Mine:* N = 0.8980 (areal), 0.8988 (affine), 0.8989 (advanced time), with max 2m/r = 0.124.
- **A1 on the support of the measure.** Samples have ⟨δh²⟩ = ∞; only the linear functional extends (K ∈ H^{1/2}). Every later term is divergent before renormalisation, so "corrections O(σ_G)" is an assumption about the renormalised theory.
- **Stage T** assumes universality of M(C₀) and reuses the kernel; it tests eq. (nonanalytic), not N.

## 4. Strongest objections, ranked

1. **(i) Serious.** The calculation gives the distribution of the quadrature K·δh in a coherent state. That this is the probability of a trapped surface rests on A4, which is asserted; the audit itself says the late-time projector is not constructed. N scales with any squeezing of the state, so it characterises the state, not gravity. The cone discards rays with v < 0 and their correlations with v > 0 (numerically nil here).
2. **(iv) Serious.** The exponent 2 is dimensional analysis. s is not computed and is not predicted by Einstein-scalar theory (R² counterterms survive on shell; logarithms give τe^{2τ}). Brady and Ottewill call β < 1/2 inconclusive, so "only shifts the threshold" goes beyond the cited source. Within |δ| < Nε the mean-field equation is invalid, so an O(ε²) shift of a threshold of width ε is not a prediction; sec. 5's −Tr(bΣ)/2a is the same loop in other words. Berczi, Saffin and Zhou (2022) report deviations that decrease towards criticality (abstract only; regularisation not examined).
3. **(ii) Serious as a claim, harmless for N.** At this order B = C = D is one Gaussian integral. Beyond it they differ: the classical ensemble gravitates its zero-point energy, and one-loop theory about a single mean geometry does not define P_trap near threshold. The toy gives P_Q − P_TWA ∝ ħ, which supports the leading order only.
4. **(vi) Serious in general, cosmetic here.** True by symmetry for an exactly spherical background and state. Asphericity η restores a linear coupling, with variance η²ε². The second-order variance converges only for κ > 2, by the scaling of sec. 4. The least-damped non-spherical mode is weakly damped (from memory: Martín-García and Gundlach 1999). For vacuum collapse the statement is empty.
5. **(iii) Cosmetic.** Correct for l = 0 at linear order in geometric optics; untested numerically.
6. **(v) Cosmetic.** Wrong coordinate in principle, 0.1 % in N.
7. **(vii) Cosmetic.** The source says v = ϱ/ϱ_S fails at a turning point ∂_uϱ = 0 on a generator. That is a marginally trapped cut only if it holds on a whole cut, as in spherical symmetry. In general the chart fails no later, and it can fail with no trapped surface at all (lensing caustics). Cones from the regular centre before the horizon never contain such a cut, so the chart boundary is not the event "a black hole formed".

## Bottom line

No error found affects σ_p/p_* = Nℓ_P/σ: N = 0.898 at N = 400 for the areal-radius coherent state, pending grid convergence. There is one real bug (2.1) and one unstated limit of method B (2.3). Claims (i), (ii) and (iv) are leading-order semiclassical statements whose extension is argued, not derived.
