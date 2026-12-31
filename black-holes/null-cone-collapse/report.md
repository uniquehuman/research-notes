# Quantum corrections to critical gravitational collapse in the formalism of null quantization

Sergey Ivliev · 26 November 2026 · analysis, code and text prepared by Claude

**Stages A (audit of the theory and the literature) and V0 (minimal experiment) with the calibration V0b on real collapse.** "Reviewer" in the text means a separate instance of the same AI model with a clean context, not a human (§8.3). Source paper: V. Chandrasekaran, "An algebraic quantization of gravity from the null cone", arXiv:2611.34924v1 (25 November 2026; there are no other versions).

Status of the statements: **[done]** means computed and checked by an independent method; **[derived]** means derived analytically under the stated assumptions; **[proposed]** means not checked; **[blocker]** means that the text states what blocks it.

## 0. Short answer

**Main question.** Can the quantization of gravity on null boundaries give a controlled prediction of quantum corrections to critical collapse, and can these corrections, amplified by the critical dynamics, affect the formation of black holes far from the Planck scale?

1. **The formalism of the paper is not directly applicable to critical collapse**, neither in vacuum nor, all the more, with matter. Its reduced phase space is defined where the area of the cross-sections of the cone is monotonic along the generators and there are no caustics. The marginally trapped cut lies on the boundary of this chart, and outside spherical symmetry the chart fails even earlier. The formalism is applicable only on the input cone in a weak field, to set the state and the covariance of the initial data. *Confidence: high (follows from formulas (3.18), (3.26), (C.16b) of the paper).*
2. **In the implemented (one-loop) approximation the formalism gives nothing beyond the usual semiclassical theory.** According to the statements of the paper itself, the one-loop mean is determined by the classical evolution of the fluctuations of the input data, and the generating functional coincides with the functional of GR with constraints. Hypothesis H2 (a distinctive contribution of the formalism) is **not confirmed**: the candidates for a difference require order $`\hbar^2`$ or non-perturbative terms and have not been computed. *Confidence: high for "not confirmed", medium for "there are no differences": we have not checked the one-loop statement of the paper independently.*
3. **A controlled quantum effect at the threshold exists, but it is the usual effect of zero-point fluctuations of the initial data** (hypothesis H1 in the weak form, H0 in substance). The collapse threshold is smeared into a layer of relative width

   $`\displaystyle \frac{w_{10\text{–}90}}{p_*}=2.563\,N\,\frac{\ell_P}{L_0},`$

   where $`N`$ is a number of order one that depends on the state and on the family of data. For the Choptuik threshold (a Gaussian shell of a scalar field, in-vacuum on the null cone) the result is $`N=`$ 0.90 (grid of 400 points; the values on the grids of 400 and 800 points differ by 0.002%; for the same shell at twice the radius $`N`$ = 0.91). The number is confirmed by direct evolution of an ensemble with vacuum noise, by an independent recomputation by the reviewer and by three exact identities for the response kernel. In its meaning this is the shot noise of a coherent state: $`\sigma_p/p_*=`$ 1.51$`\times1/(2\sqrt{\bar N})`$, where $`\bar N\approx`$ 0.71$`(\sigma_{\rm pulse}/\ell_P)^2`$ is the number of quanta in the pulse, and the bound $`\sigma_p/p_*\ge1/(2\sqrt{\bar N})`$ holds for any family whose parameter is the overall amplitude of the pulse. The critical dynamics does not amplify the effect relative to the distance to the threshold. It turns an uncertainty $`\sim\ell_P/L_0`$ in the initial data into an uncertainty of order one at the scale $`L_q=L_0(N\ell_P/L_0)^\gamma`$, which is many orders of magnitude larger than the Planck scale (for $`L_0=1`$ m: $`L_q\sim10^{-13}`$ m). The mean backreaction, by a dimensional estimate, gives a shift of the threshold of order $`(\ell_P/L_0)^2`$ (not computed). All this rests on the assumption that after the growing mode enters the nonlinear regime the outcome is determined by the classical evolution (A4 in §3.1). This assumption is justified by power counting and by a toy model, but it is not derived for gravity. *Confidence: high for a scalar field in spherical symmetry under this assumption; for vacuum the structure is the same; the number $`N`$ has not been computed.*
4. **For PBHs of mass $`10^{19}`$–$`10^{20}`$ g the effect is negligible:** the upper bound on the relative change of the collapse fraction and of $`f_{\rm PBH}`$ is from 5·10⁻⁵⁰ to 3·10⁻⁴⁴ for the power laws of the early matter-dominated era (for a Gaussian tail, given for comparison, up to 10⁻⁴¹), while the uncertainties of the classical model are of order one or more. *Confidence: high; the conclusion is robust to a change of $`N`$ by many orders of magnitude.*
5. **Recommendation: STOP for the PBH line and for the expensive vacuum computation V1; PIVOT for the theoretical line** (a short note on the zero-point width of the threshold; an analytical test of hypothesis H2). Details are in §9.

**One new verifiable result** of this stage: a formula for the threshold width with a computed coefficient, a criterion for its ultraviolet convergence ($`\gamma<1`$), and consequences: the limit of fine-tuning $`M_q\simeq M_0(N\ell_P/L_0)^\gamma`$ and the non-analyticity $`\langle M\rangle\propto\hbar^{\gamma/2}`$ at the threshold. As far as the literature search shows, this had not been computed before; the idea of a smeared threshold itself is known (§2.3).

**What this report does not contain:** numerical vacuum collapse (V1), null reconstruction for vacuum (V1b), an extension of the formalism to a scalar field and cosmology (F). For these, blockers and resource estimates are given.

## 1. What is established in the source paper and what is proposed here

| | Source paper (v1) | This study |
|---|---|---|
| Theory | Vacuum GR in 4D, first-order formulation; matter only in the two-dimensional prologue | The same vacuum construction is used only on the weak-field input cone; the computations are done for a scalar field in spherical symmetry |
| Phase space | Reduced data on the intersecting null cones of a diamond, (3.18)–(3.19), (3.26), (3.42), (A.14), (A.36) | It is shown that the chart (3.26) is no longer valid at turning points of the area along the generators (in spherical symmetry, at the marginally trapped cut); it is proposed to define the event as a functional of the input data (`theory_audit.md`, §3–4) |
| States | Gaussian with arbitrary centers and widths (4.7); example (4.32) | A specific state: the in-vacuum on the weak-field cone; its covariance is derived and checked for admissibility |
| Probabilities | Born rule for an effect (4.19b); Wigner estimate (5.9) | The effect $`E_{\rm trap}=\mathbf 1_{(0,\infty)}(\mathcal Q(G))`$ on the input algebra; $`P_{\rm trap}=\Phi(\bar G/\sigma_G)`$ at leading order, and the conditions under which this is the probability of forming a trapped surface |
| One loop | (6.9a)–(6.16); agreement with one-loop GR with constraints is claimed, (D.11)–(D.12) | Accepted as a statement of the paper. It is shown where the expansion (6.9a) is not applicable (the neighbourhood of the threshold) and what to replace it with |
| Critical collapse | Not considered | Threshold width, mass statistics, convergence over modes, dependence on the state; the number $`N`$ for the Choptuik threshold |
| Trapped surfaces | Entropy of an already existing marginally trapped surface (§5.3) | Formation of a trapped surface as an event; the blockers are listed |
| PBHs | Not considered | Order-of-magnitude estimate of the effect on the abundance |

The full table "statement → formula → assumptions → applicability → open problem" is in `theory_audit.md`. The paper itself nowhere claims applicability to collapse; all conclusions about collapse in this report are ours.

## 2. State of the literature (stage A)

The abstracts of sixteen key papers were downloaded directly from arXiv and checked. The bibliography is `literature.bib` (168 entries, 166 of them a verbatim export from INSPIRE). Below is only what affects the conclusions.

### 2.1. The source paper

- There is one version (v1). As of 26 November 2026 there are no citations in INSPIRE; no response papers and no independent checks were found.
- The only public objection found is a blog post by J. Oppenheim of 26 November 2026 (not peer-reviewed, without references to formulas): the choice of the reduced phase space is not unique; agreement with Dirac quantization has not been checked; diffeomorphism invariance is imposed as an axiom; the proof of finite dimensionality assumes a finite trace; the semiclassical limit relies on a Hamiltonian that has not been constructed. The last point coincides with our independent observation: unitarity is proved for bounded generators, (C.7).
- Related programmes of quantization on null surfaces (Reisenberger; Ciambelli–Freidel–Leigh; Ciambelli–Klinger 2607.07785; Wieland) work on patches without caustics and with perturbative matter or without matter. The coefficient of the logarithmic correction (5.69) coincides with Sen's result for the mixed ensemble (fixed mass, summation over angular momenta): $`\tfrac{106}{45}\ln A_H`$.

### 2.2. Classical critical collapse

| System | What is known | Source | What it means for us |
|---|---|---|---|
| Massless scalar field, spherical | $`\gamma=0.374\pm0.001`$, $`\Delta=3.4453\pm0.0005`$; exactly one growing mode; all non-spherical perturbations decay (the slowest: $`l=2`$, $`\mathrm{Re}\,\lambda\simeq-0.02`$) | Choptuik 1993; Gundlach gr-qc/9604019; Martín-García–Gundlach gr-qc/9809059 | The model with one mode is justified; the threshold is a hypersurface of codimension one in the full phase space as well |
| Vacuum, axial symmetry | According to current data there is no universal critical solution: $`\gamma`$ from 0.19 to 0.51 and $`\Delta`$ from 0.1 to 1.3, depending on the family; the precision of tuning is no better than $`10^{-6}`$–$`10^{-7}`$; the spectrum of perturbations has not been constructed | Baumgarte et al. 2305.17171; Baumgarte–Gundlach–Hilditch 2606.27431; Adhikari et al. 2607.10843; review by Gundlach–Hilditch–Martín-García 2507.07636 | A normal form with one mode cannot be assumed for vacuum; the formula for the threshold width does not need it |
| Perfect fluid $`p=k\rho`$ | $`\gamma(k)`$ from 0.11 to 0.82 ($`k=0.888`$) and $`\approx0.94`$–1 in the stiff limit; $`\gamma=\tfrac12`$ at $`k\simeq0.53`$; at $`k>0.49`$ there are non-spherical growing modes | Maison gr-qc/9504008; Neilsen–Choptuik gr-qc/9812053; Gundlach gr-qc/9906124 | The convergence criterion $`\gamma<1`$ holds everywhere; in the stiff limit it is at the boundary |
| Massive scalar field | Type II only when the width of the pulse is smaller than the Compton wavelength; otherwise type I with a mass gap | Brady–Chambers–Gonçalves gr-qc/9709014 | For an oscillating inflaton with $`m\gg H`$ the type I regime is realized |

Resources and codes for vacuum: one run near the threshold takes of the order of $`10^4`$ CPU hours (the Prague code), a campaign for one family takes $`10^6`$–$`10^7`$ core hours (bamps). No publicly available code was found for which tuning of vacuum collapse to the threshold has been demonstrated (the standard gauge of the Einstein Toolkit fails near the threshold; bamps and sphGR are not published; the licence status of the Prague repository has not been established). Null coordinates for non-spherical collapse (the series by Gundlach–Baumgarte–Hilditch 2404.15105, 2404.15839) so far work only with a scalar field and break down when the divergence of the generators is about to change sign; the authors state directly that vacuum will require a different radial coordinate.

### 2.3. Quantum and semiclassical work; what has already been done

| Work | What was done | Difference from this study |
|---|---|---|
| Brady–Ottewill gr-qc/9804058; Zahn 2509.10360 | The renormalized $`\langle T_{ab}\rangle`$ on a self-similar background grows as $`e^{2\tau}`$; a mass gap at $`\gamma\ge\tfrac12`$, at $`\gamma<\tfrac12`$ the result is inconclusive | Mean field of order $`\hbar`$; fluctuations of the initial data are not considered |
| Tomašević–Wu 2509.03584, 2509.03587; Wu 2606.17135 | One-loop vacuum polarization on the solutions of Garfinkle (2+1) and Roberts (3+1): a shift of the threshold, a gap $`M_{\rm gap}\propto\sqrt\hbar`$; a qualitative remark about PBHs without numbers | The same: a mean-field effect, it appears at the Planck scale |
| Berczi–Saffin–Zhou 2111.11400 | Semiclassical simulation with a quantum field: the scaling is preserved, the deviation decreases towards the threshold | Mean field; an ensemble of initial data is not sampled |
| Bose–Parker–Peleg hep-th/9606152 | In 2D dilaton gravity near the threshold the fluctuations of the energy-momentum tensor are large, and the semiclassical approximation breaks down | Two-dimensional model; the threshold width is not computed |
| Bak et al. gr-qc/9907032; Kim–Moon–Yee gr-qc/0108071 | Minisuperspace of self-similar scalar collapse: the probability of black hole formation near the threshold, $`P=\tfrac12`$ at $`\delta=0`$ | One degree of freedom, no field modes and no response kernel |
| Lange–Reall 2611.33264 (24 November 2026); Turiaci–Wu 2609.26875 | Extremal threshold of a charged shell: the critical surface is replaced by a critical layer, probability $`\tfrac12`$ at the threshold | A shell model without field degrees of freedom; extremal, not self-similar, criticality |
| Niemeyer–Jedamzik astro-ph/9709072 | The PBH mass function under critical scaling with a classical Gaussian spread | The same mathematics as in §3.5, but the spread is classical and set externally |
| Polarski–Starobinsky gr-qc/9504030; papers on tachyonic preheating | Squeezed modes are equivalent to a classical stochastic ensemble; the classical-statistical approximation for unstable modes | Used by us as the justification for the agreement of models B and C |

Result of the novelty search: no estimates of the type II threshold width from zero-point fluctuations of the **initial data** (of the form $`|p-p_*|/p_*\gtrsim\ell_P/L`$), no computation of the amplification of vacuum noise by the unstable mode and no computation of the response kernel of the threshold were found. A full-text search in INSPIRE with eighteen phrasings gave no matches in substance. The idea of a smeared quantum threshold is not new in itself (rows 5–6 of the table). The result of the search is strong, but not exhaustive.

### 2.4. The characteristic problem, caustics, trapped surfaces

- The theorems of Christodoulou (0805.3880) and of his followers (Klainerman–Rodnianski; Klainerman–Luk–Rodnianski; An–Luk 1409.6270; An 1903.02967) give **sufficient** conditions for the formation of a trapped surface in terms of the shear flux on the initial cone in every direction, $`\int|u|^2|\hat\chi|^2\ge{\rm const}`$. No threshold theorems (necessary and sufficient) were found outside spherical symmetry; in spherical symmetry with a scalar, the 1991 criterion of Christodoulou is sharp up to a logarithm.
- Caustics are the main drawback of the stand-alone characteristic approach (Winicour, review); in all the schemes found for the quantization of null data the region is bounded by the first caustic.
- No connection of these theorems with threshold (critical) collapse was found in the literature.

### 2.5. PBHs in the early matter-dominated era

- The collapse fraction in the dust stage is a power law: $`\beta\simeq0.05556\,\sigma^5`$ (Harada et al. 1609.01588), with inhomogeneity taken into account it is $`0.2055\,\sigma^{13/2}`$ (Kokubu et al. 1810.03490); thresholds from the velocity dispersion (Harada et al. 2211.13950); three-dimensional computations (Yoo et al. 2609.14218, the base paper of the project).
- For an oscillating field: the unstable band $`aH<k<a\sqrt{3Hm}`$, the Jeans scale $`k_J/a\simeq6^{1/4}\sqrt{mH}`$, the criteria for a perfect fluid are not applicable (Jedamzik–Lemoine–Martin 1002.3039; Martin et al. 1907.04236, 2002.01820). The authors call the status of modes that never left the horizon unclear.
- No papers were found that estimate the effect of quantum fluctuations of gravity or of the vacuum **at the moment of collapse** on the threshold or on the abundance of PBHs at horizon masses much larger than the Planck mass. The closest are Papanikolaou 2301.11439 (loop quantum cosmology, only near the bounce, $`M<10^3`$ g) and the qualitative remark of Tomašević–Wu.

### 2.6. The quantum-to-classical transition

Polarski–Starobinsky and Kiefer–Polarski–Starobinsky: a strongly squeezed state is indistinguishable from a classical stochastic ensemble for all observables that are not sensitive to the decaying mode. For a free unstable mode the truncated Wigner approximation is exact (Polkovnikov 0905.3384); for the tachyonic instability it has been checked by comparison with quantum computations (García-Bellido et al.; Arrizabalaga–Smit–Tranberg). The comparison of models B and C in §3.8 is based on this.

## 3. Analytical results of V0

The full derivations are in `derivations.tex` (PDF: `derivations.pdf`, in English). Here are the formulas, the assumptions and the range of applicability.

### 3.1. Setting and assumptions

A one-parameter family of initial data $`\phi(p)`$ with a classical threshold $`p_*`$ is considered. Assumptions:

- **A1 (smooth threshold).** In a neighbourhood of $`\phi_*=\phi(p_*)`$ the set of data that lead to a trapped surface is $`\{G(\phi)>0\}`$, where $`G`$ is twice differentiable and $`\delta G\ne0`$. Universality and self-similarity are not required.
- **A2 (one growing mode).** Needed only for the statistics of scales and masses: the threshold is the stable manifold of a self-similar solution with exponent $`\kappa=1/\gamma`$; then $`G=C_0`$, $`L_*=L_0|C_0|^\gamma`$, $`M_{\rm BH}=M_0C_0^\gamma`$.
- **A3 (Gaussian state).** The canonical data on the input cone are in a Gaussian state with covariance $`\Sigma^{IJ}=O(\hbar)`$ that satisfies $`\Sigma+\tfrac{i\hbar}{2}J\succeq0`$.
- **A4 (classical decision on the outcome).** After the growing mode enters the nonlinear regime, the outcome is determined by the classical evolution; loop corrections in the course of the evolution are of relative order $`(\ell_P/L)^2`$.

Expansion: $`G(\phi_*+x)=v_Ix^I+\tfrac12b_{IJ}x^Ix^J+\dots`$, $`\bar G(p)=a\,(p-p_*)`$, $`v_I=\delta_IG`$, $`b_{IJ}=\delta_I\delta_JG`$.

### 3.2. Threshold width **[derived; checked on synthetic data, on the toy model and in GR]**

At leading order $`\mathcal Q(G)`$ is one quadrature with exactly Gaussian statistics, therefore

```math
P_{\rm trap}(p)=\Phi\!\left(\frac{a\,(p-p_*)}{\sigma_G}\right),\qquad \sigma_G^2=v_I\Sigma^{IJ}v_J,\qquad
w_{10\text{–}90}=2z_{0.9}\frac{\sigma_G}{|a|}=2.5631031311\,\frac{\sigma_G}{|a|}.
```

In terms of the response of the threshold itself, $`\delta p_*=K_Ix^I`$ with $`K_I=-v_I/a`$: $`\sigma_p^2=K_I\Sigma^{IJ}K_J`$ and $`w_{10\text{–}90}=2.5631\,\sigma_p`$. The coefficient 2.5631 is the rounded value of $`2\Phi^{-1}(0.9)`$.

There is no universal lower bound on $`\sigma_G`$: the condition $`\Sigma+\tfrac{i\hbar}2J\succeq0`$ limits only the products of the variances of conjugate quadratures (see §3.7).

### 3.3. Convergence over modes and the edge of the domain of influence **[derived; the convergence and the identities are checked numerically for a scalar field, the edge law is not]**

For a spherical scalar field on a null cone the free data are the function $`h(r)=\partial_r(r\varphi)`$, the symplectic form is $`\Omega=4\pi\int dr\,\delta(\partial_r\chi)\wedge\delta\chi`$ ($`\chi=r\varphi`$), and the in-vacuum on the weak-field cone has

```math
\tfrac12\langle\{\hat h(r),\hat h(r')\}\rangle=\frac{\hbar}{16\pi^2}\int_0^\infty k\cos k(r-r')\,dk .
```

For the linear response $`\delta p_*=\int K(r)\,\delta h(r)\,dr`$ this gives

```math
\sigma_p^2=\frac{\hbar}{16\pi^2}\int_0^\infty k\,|\tilde K(k)|^2dk=-\frac{\hbar}{16\pi^2}\iint K'(r)K'(r')\ln|r-r'|\,dr\,dr' ,
```

that is, the $`H^{1/2}`$ norm of the response kernel. It is finite if $`K`$ has no jumps. At the past light cone of the accumulation point ($`r\to r_{\rm lc}`$), under assumption A2, one obtains

```math
K(r)\propto(r_{\rm lc}-r)^{q}\times(\text{periodic function of }\ln(r_{\rm lc}-r)),\qquad q=\frac{\kappa-1}{\lambda_x},\qquad
\lambda_x=1-\Big\langle\frac{g-\bar g}{2x}\Big\rangle_{\rm lc},
```

where $`\lambda_x`$ is the Floquet exponent with which ingoing rays move away from the past light cone in the self-similar coordinates $`x=r/(u_*-u)`$ (without redshift $`\lambda_x=1`$; for a continuously self-similar solution $`\lambda_x=2-(1-2m/r)^{-1}`$ on the cone). The derivation relies on the fact that for a narrow perturbation the product of the amplitude and the width is conserved along the rays: the blueshift of the amplitude exactly compensates the compression of the beam. Hence the criterion: **the vacuum variance of the threshold converges in the ultraviolet if and only if $`\kappa>1`$, that is, $`\gamma<1`$.** It holds for the known four-dimensional type II solutions (for a fluid in the stiff limit, where $`\gamma\to1`$, it is at the boundary). Consequence:

```math
\frac{\sigma_p}{p_*}=N\,\frac{\ell_P}{L_0},
```

with a finite number $`N`$ that depends on the state and on the family and is accumulated at wavelengths of order $`L_0`$. Trans-Planckian modes of the initial state do not enter $`N`$: the kernel filters them out.

**Shot noise.** The kernel satisfies three exact identities: $`\int K\,h_{\rm unit}\,dr=-1`$ (a perturbation along the family is a shift of $`p`$), $`\int K\,r\,h_{\rm unit}'\,dr=0`$ (scale invariance) and $`\int K\,\partial_uh\,dr=0`$ (the threshold surface is invariant under the evolution). From the first one and the Cauchy–Schwarz inequality follows a lower bound that does not depend on the dynamics:

```math
\frac{\sigma_p}{p_*}\ \ge\ \frac{1}{2\sqrt{\bar N}},\qquad \bar N=\frac{4p_*^2}{\ell_P^2}\int_0^\infty\frac{|\tilde h_{\rm unit}(k)|^2}{k}\,dk,
```

where $`\bar N`$ is the mean number of quanta of the coherent state that carries the classical pulse. This is the usual amplitude uncertainty of a coherent state. The zero-point width of the threshold is the shot noise of the pulse multiplied by a geometric factor $`\ge1`$, which is set by the direction of the normal to the threshold surface. (The identities and the bound were proposed by the independent reviewer and checked numerically, §4.3.)

Normalization for gravitons: from (A.14), (A.36) of the source paper it follows that $`z^\alpha=\sqrt{16\pi G}\times`$(canonically normalized massless field on the cone), that is, the vacuum amplitude of a packet of size $`\lambda`$ is $`\delta z\sim\sqrt{16\pi}\,\ell_P/\lambda`$, in agreement with (5.27) and (4.32) of the paper. For vacuum collapse the structure of the result is the same; the number $`N`$ was not computed.

### 3.4. Second order: shift of the mean and shift of the median **[derived; checked by Monte Carlo]**

```math
\Delta p_{50}=-\frac{\mathrm{Tr}(b\,\Sigma_\perp)}{2a},\qquad
\Delta p_{\langle G\rangle=0}=-\frac{\mathrm{Tr}(b\,\Sigma)}{2a},\qquad
\Sigma_\perp=\Sigma-\frac{\Sigma vv^{T}\Sigma}{v^{T}\Sigma v}.
```

The point where the probability equals $`\tfrac12`$ is shifted by the trace of the threshold curvature with the covariance **conditioned** on the growing mode; the point where $`\langle G\rangle`$ vanishes is shifted by the trace with the full covariance (this is the analogue of formula (6.9a) of the paper applied to $`G`$). They coincide if and only if $`v\Sigma b\Sigma v=0`$; $`\langle C\rangle=0`$ must not be identified with $`P=\tfrac12`$. The full formula to first order in the curvature:

```math
P_{\rm trap}=\Phi\!\left(\frac{\bar G+\tfrac12\mathrm{Tr}(b\Sigma_\perp)+\tfrac12\beta\,\bar G^2}{\sigma_G}\right),\qquad \beta=\frac{v\Sigma b\Sigma v}{\sigma_G^4};
```

the last term does not shift the median and at this order does not change the 10–90% width, but it makes the curve asymmetric (it was missing in the first version of the derivation; it was pointed out by the reviewer and confirmed by Monte Carlo, §4.1). Both shifts are of order $`\hbar`$, that is, $`(\ell_P/L_0)^2`$, and both require the same renormalization of the sum over modes as $`\langle E^{(2)}[h,h]\rangle`$ in (6.13)–(6.14).

### 3.5. Mass statistics and the scale $`L_q`$ (under A2) **[derived; the law $`\langle M\rangle\propto\hbar^{\gamma/2}`$ is checked by direct evolution of an ensemble]**

For $`C_0\sim\mathcal N(\bar C,\sigma_C^2)`$ and $`m=M_{\rm BH}/M_0=C_0^\gamma`$:

```math
\frac{dP}{d\ln m}=\frac{m^{1/\gamma}}{\gamma}\,\frac{e^{-(m^{1/\gamma}-\bar C)^2/2\sigma_C^2}}{\sqrt{2\pi}\,\sigma_C},\qquad
\langle m\rangle_{p=p_*}=\sigma_C^{\gamma}\,\frac{2^{\gamma/2}\Gamma\!\big(\tfrac{\gamma+1}2\big)}{2\sqrt\pi}\ \propto\ \hbar^{\gamma/2}.
```

The form of the distribution is the same as that of the Niemeyer–Jedamzik mass function, but with the vacuum spread instead of the classical one. The mean mass at the threshold is non-analytic in $`\hbar`$ (the power is $`\gamma/2\approx0.19`$): no finite order of the expansion (6.9a) reproduces it. The typical scale of exit from the critical solution under exact classical tuning, and the probability of reaching Planckian curvature:

```math
L_q=L_0\Big(\frac{N\ell_P}{L_0}\Big)^{\gamma},\qquad
P(L_*<\ell_P)\simeq\sqrt{\frac2\pi}\,\frac1N\Big(\frac{\ell_P}{L_0}\Big)^{\frac1\gamma-1}.
```

For type I criticality it is the lifetime of the intermediate state that scales, not the masses, and this lifetime cannot be tuned to be longer than $`T_q\simeq\lambda_{\rm I}^{-1}\ln(L_0/N\ell_P)`$; small masses do not arise.

Numbers (with the value of $`N`$ measured in §4.3; for vacuum families $`\gamma`$ depends on the family, and $`N`$ was not computed; the rows are given as an illustration of the scale):

| $`L_0`$ | system ($`\gamma`$) | $`L_q`$, m | $`L_q/\ell_P`$ | $`M_q`$, kg | curvature at $`L_q`$ in Planck units | $`P`$(Planck scale) | echoes before smearing / before the Planck scale |
|---|---|---|---|---|---|---|---|
| 1 fm | scalar field (0.374) | 3.81·10⁻²³ | 2.4·10¹² | 5.13·10⁴ | 1.8·10⁻²⁵ | 6.6·10⁻³⁴ | 5.0 / 13.2 |
| 1 fm | radiation, $`p=\rho/3`$ (0.3558) | 8.74·10⁻²³ | 5.4·10¹² | 1.18·10⁵ | 3.4·10⁻²⁶ | 1.3·10⁻³⁶ | — |
| 1 fm | vacuum (depends on the family) (0.25) | 1.10·10⁻²⁰ | 6.8·10¹⁴ | 1.48·10⁷ | 2.2·10⁻³⁰ | 3.8·10⁻⁶⁰ | — |
| $`1.5\cdot10^{-10}`$ m ($`R_H`$ at $`M_H\approx10^{20}`$ g) | scalar field (0.374) | 6.62·10⁻²⁰ | 4.1·10¹⁵ | 8.91·10⁷ | 6.0·10⁻³² | 1.4·10⁻⁴² | 6.3 / 16.7 |
| $`1.5\cdot10^{-10}`$ m ($`R_H`$ at $`M_H\approx10^{20}`$ g) | radiation, $`p=\rho/3`$ (0.3558) | 1.89·10⁻¹⁹ | 1.2·10¹⁶ | 2.54·10⁸ | 7.3·10⁻³³ | 5.5·10⁻⁴⁶ | — |
| $`1.5\cdot10^{-10}`$ m ($`R_H`$ at $`M_H\approx10^{20}`$ g) | vacuum (depends on the family) (0.25) | 8.37·10⁻¹⁷ | 5.2·10¹⁸ | 1.13·10¹¹ | 3.7·10⁻³⁸ | 1.1·10⁻⁷⁵ | — |
| 1 mm | scalar field (0.374) | 1.24·10⁻¹⁵ | 7.7·10¹⁹ | 1.67·10¹² | 1.7·10⁻⁴⁰ | 5.4·10⁻⁵⁴ | 8.0 / 21.2 |
| 1 mm | radiation, $`p=\rho/3`$ (0.3558) | 4.70·10⁻¹⁵ | 2.9·10²⁰ | 6.33·10¹² | 1.2·10⁻⁴¹ | 2.4·10⁻⁵⁸ | — |
| 1 mm | vacuum (depends on the family) (0.25) | 1.10·10⁻¹¹ | 6.8·10²³ | 1.48·10¹⁶ | 2.2·10⁻⁴⁸ | 3.8·10⁻⁹⁶ | — |
| 1 m | scalar field (0.374) | 9.34·10⁻¹⁴ | 5.8·10²¹ | 1.26·10¹⁴ | 3.0·10⁻⁴⁴ | 5.2·10⁻⁵⁹ | 8.7 / 23.3 |
| 1 m | radiation, $`p=\rho/3`$ (0.3558) | 4.02·10⁻¹³ | 2.5·10²² | 5.42·10¹⁴ | 1.6·10⁻⁴⁵ | 9.0·10⁻⁶⁴ | — |
| 1 m | vacuum (depends on the family) (0.25) | 1.95·10⁻⁹ | 1.2·10²⁶ | 2.63·10¹⁸ | 6.9·10⁻⁵³ | 3.8·10⁻¹⁰⁵ | — |
| 3 km ($`r_s`$ of the Sun) | scalar field (0.374) | 1.39·10⁻¹¹ | 8.6·10²³ | 1.87·10¹⁶ | 1.4·10⁻⁴⁸ | 8.1·10⁻⁶⁵ | 9.6 / 25.6 |
| 3 km ($`r_s`$ of the Sun) | radiation, $`p=\rho/3`$ (0.3558) | 6.92·10⁻¹¹ | 4.3·10²⁴ | 9.32·10¹⁶ | 5.5·10⁻⁵⁰ | 4.7·10⁻⁷⁰ | — |
| 3 km ($`r_s`$ of the Sun) | vacuum (depends on the family) (0.25) | 7.82·10⁻⁷ | 4.8·10²⁸ | 1.05·10²¹ | 4.3·10⁻⁵⁸ | 1.5·10⁻¹¹⁵ | — |
| 1 au | scalar field (0.374) | 9.25·10⁻⁷ | 5.7·10²⁸ | 1.25·10²¹ | 3.1·10⁻⁵⁸ | 1.0·10⁻⁷⁷ | 11.5 / 30.7 |
| 1 au | radiation, $`p=\rho/3`$ (0.3558) | 6.36·10⁻⁶ | 3.9·10²⁹ | 8.56·10²¹ | 6.5·10⁻⁶⁰ | 5.3·10⁻⁸⁴ | — |
| 1 au | vacuum (depends on the family) (0.25) | 4.70·10⁻¹ | 2.9·10³⁴ | 6.32·10²⁶ | 1.2·10⁻⁶⁹ | 1.1·10⁻¹³⁸ | — |

Physical meaning: by tuning initial data of scale $`L_0`$ to the threshold, one cannot deterministically obtain a black hole lighter than $`M_q`$, and one cannot observe more than $`\gamma\ln(L_0/N\ell_P)/\Delta`$ echoes of the self-similar solution. The evolution reaches Planckian curvature only with the probability given in the table, however precise the classical tuning is.

### 3.6. Regimes and non-commuting limits **[derived; the item on the mean field is a dimensional estimate]**

Let $`\varepsilon=\ell_P/L_0`$, $`\delta=|p-p_*|/p_*`$.

1. **The critical dynamics does not amplify the quantum effect relative to the distance to the threshold.** The Lyapunov factor $`e^{\kappa\tau}`$ multiplies the offset and the fluctuation equally; the ratio $`\bar C/\sigma_C`$ is conserved. The dynamics only turns an uncertainty $`O(\varepsilon)`$ in the initial data into an uncertainty $`O(1)`$ of the geometry at the scale $`L_q\gg\ell_P`$.
2. **The expansion parameter of (6.9a) near the threshold is $`(N\varepsilon/\delta)^2`$, not $`(\ell_P/L)^2`$.** For $`O=C_0^\gamma`$: $`\tfrac12O''\sigma_C^2/O=\tfrac12\gamma(\gamma-1)(\sigma_C/\bar C)^2`$. The expansion in fluctuations breaks down at $`\delta\lesssim N\varepsilon`$, when the curvature is still $`(L_q/\ell_P)^2`$ times smaller than Planckian. The loss of accuracy of the expansion near the separatrix and the reaching of Planckian curvature are different events.
3. **Mean field (a dimensional estimate, not a computation).** The one-loop source has relative size $`\varepsilon^2e^{2\tau}`$ (quantum exponent 2). If its projection on the growing mode is modelled as $`\dot C=\kappa C+\varepsilon^2s\,e^{2\tau}`$ with constant $`s`$, then at $`\kappa>2`$ ($`\gamma<\tfrac12`$) the only result is a shift of the threshold $`\Delta p_*=-\varepsilon^2s/((\kappa-2)a)`$, and at $`\kappa\le2`$ the quantum term wins at late times (a mass gap at the Planck scale, $`M_{\rm gap}\propto\sqrt\hbar`$). Limitations of the estimate: the coefficient $`s`$ has not been computed and in the theory "gravity + scalar" it depends on the scheme; Brady and Ottewill themselves call the case $`\gamma<\tfrac12`$ inconclusive; inside the layer $`\delta<N\varepsilon`$ the mean-field equation about a single geometry is not applicable, so a shift of order $`\varepsilon^2`$ for a threshold of width $`\varepsilon`$ moves the center of the layer by a fraction $`\varepsilon`$ of its width and is not separately observable.
4. **Boundaries in the $`(\delta,\varepsilon)`$ plane:** $`\delta\simeq N\varepsilon`$ (the spread equals the offset), $`\delta\simeq c_s\varepsilon^2`$ (the shift equals the offset), $`\delta\simeq\varepsilon^{1/\gamma}`$ (exit at the Planck scale). At $`\gamma<\tfrac12`$: $`\varepsilon^{1/\gamma}\ll\varepsilon^2\ll\varepsilon`$. The prepared offset controls the outcome only above the first line; below it the realized $`C_0`$ is random with spread $`N\varepsilon`$, and the two lower lines are reached with probabilities of order $`\varepsilon`$ and $`\varepsilon^{1/\gamma-1}`$.
5. **The limits do not commute.** At fixed $`p\ne p_*`$: $`\lim_{\hbar\to0}P_{\rm trap}=\theta(p-p_*)`$. At fixed $`\hbar`$: $`\lim_{p\to p_*}P_{\rm trap}=\tfrac12+O(\sqrt\hbar)`$ and $`\lim_{p\to p_*}\langle M\rangle\propto\hbar^{\gamma/2}\ne0`$.

### 3.7. Dependence on the state **[derived; the squeezing optimum is checked by Monte Carlo and on the toy model]**

- A mixed or excited Gaussian state increases the variances by a factor of $`2\bar n+1`$.
- Squeezing of the quadrature $`G`$ by a factor of $`e^{-r}`$ narrows the threshold by the same factor at linear order, but the anti-squeezed conjugate quadrature $`U`$ comes back through the curvature of the threshold: $`\mathrm{Var}\,G=\sigma_0^2e^{-2r}+\tfrac12b_{UU}^2\sigma_0^4e^{4r}`$, with the minimum

  $`\displaystyle \sigma_{G,\rm opt}=\sqrt{\tfrac32}\,|b_{UU}|^{1/3}\sigma_0^{4/3}\quad\Rightarrow\quad w_{\rm opt}\sim\varepsilon^{4/3}.`$

  This is the optimum of the given one-parameter family of Gaussian states, **but not a bound**: the conjugate variable is defined up to $`U\to U+w`$, $`\{G,w\}=0`$, and $`b_{UU}`$ can, generally speaking, be made zero (then a Gaussian state is limited by the cross terms at the level $`\sigma_0^{3/2}`$), while the non-Gaussian state $`e^{ib\hat U^3/6\hbar}|{\rm squeezed}\rangle`$ makes $`\hat G`$ an exactly Gaussian quantity of arbitrarily small width (a remark of the reviewer). There is no lower bound on the width that is independent of the state, even with the curvature of the threshold taken into account: $`N`$ characterizes the pair "family of data + state", and the vacuum value is a natural reference for coherent states.
- The inflationary squeezed state has occupation numbers $`\bar n\sim(\sigma_{\rm prim}/N\varepsilon)^2/2`$, and its covariance **is** the spectrum of the primordial perturbations; adding a zero-point term to it would mean counting the same modes twice (see §6).

### 3.8. Quantum evolution versus a classical ensemble **[derived; checked on the toy model]**

At the linear stage the Hamiltonian is quadratic, the Moyal bracket equals the Poisson bracket, and the Wigner function is transported by the classical flow exactly. By the time of nonlinearity everything else is small **relative to the growing mode**: the stable discrete modes have decayed, and the continuum of late-arriving rays (whose amplitude at the core scale grows as $`\ell_P/L(\tau)`$) is suppressed by the factor $`e^{-(\kappa-1)\tau}`$ at first order and $`e^{-(\kappa-2)\tau}`$ at second order. The residual effect of non-commutativity is of relative order $`\hbar\propto\varepsilon^2`$. Therefore, **at leading order**:

| Model | What it gives for $`P_{\rm trap}`$ and for the distributions of commuting late-time observables |
|---|---|
| A: classical GR | The step $`\theta(p-p_*)`$ |
| B: classical ensemble with covariance $`\Sigma`$ | $`\Phi(a(p-p_*)/\sigma_G)`$ with the corrections of §3.4 |
| C: one-loop effective theory with resummation of the growing mode | The same as B, plus a shift of the threshold $`O(\varepsilon^2)`$ from the renormalized mean field |
| D: the formalism of the paper in the implemented approximation | The same as C: by (6.1a) and the first paragraph of §6.2 of the paper the one-loop mean is determined by the classical evolution of the fluctuations of the input data, and by (D.11)–(D.12) the generating functional coincides with the functional of GR with constraints |

Only non-commuting observables can distinguish a quantum state from a classical ensemble with the same covariance: interference of the "collapse/dispersal" branches, negativity of the Wigner function after the nonlinear stage, sub-vacuum variances. They do not enter $`P_{\rm trap}`$ at this order.

Caveats. (1) The agreement B = C = D is a leading-order statement: at this order all three models reduce to one Gaussian integral. Beyond it the models, generally speaking, differ (an unrenormalized classical ensemble gravitates with its zero-point energy; a one-loop theory about a single mean geometry does not define $`P_{\rm trap}`$ inside the layer), and this was not checked here. (2) Assumption A4 is justified by power counting and by a toy model (§4.2), but it is not derived for gravity. (3) The Gaussian measure of the field is concentrated on generalized functions ($`\langle\delta h^2\rangle=\infty`$); only the linear functional $`K\cdot\delta h`$ extends to it, and the estimates of the corrections refer to the renormalized theory. (4) For strongly squeezed states the discrepancy between the quantum computation and the ensemble in the toy model grows noticeably (§4.2).

### 3.9. When $`P_{\rm proxy}`$ is the probability of forming a trapped surface **[derived under A1–A4; equivalence to a late-time observable is not proved]**

$`P_{\rm proxy}=\Phi(\bar C/\sigma_C)`$ coincides with $`P_{\rm trap}`$ at leading order when the following conditions hold together: (i) A1; (ii) A3 for the state that is actually prepared; (iii) A4; (iv) the event is the classical dichotomy of the maximal development (a trapped surface exists or not), not a property of a particular slice: the presence of a MOTS on a slice depends on the foliation, while the existence of a trapped surface in the development does not; for supercritical type II data it forms at the scale $`L_*`$, and the global event horizon is a separate, nonlocal characteristic; (v) $`\sigma_G<\infty`$ with all modes taken into account (§3.3). The effect $`E_{\rm trap}=\mathbf 1_{(0,\infty)}(\mathcal Q(G))`$ is a projector of the input algebra; normalization and positivity are obvious; composition and global unitarity are not used, because the event is assigned to the input cone. Equivalence to an operationally defined late-time observable ("the corner of the late diamond is marginally trapped") is not proved; this is blocker B1 of §8.

A remark on the choice of the effect. The anti-Wick (Husimi) quantization of the indicator function also gives an admissible effect $`0\le E\le1`$, but it corresponds to a simultaneous measurement of both quadratures and adds one unit of vacuum noise (the width is larger by a factor of $`\sqrt2`$ for a coherent state). Physically the outcome is determined by one growing quadrature, so the right choice is the spectral projector.

## 4. Numerical experiments

Everything was computed on a CPU (4 cores), without a GPU or external resources. The environment is `environment.yml`; random numbers use fixed seeds; the tests are in `tests/` (31 tests, including symbolic checks of the formulas). The raw results are JSON files in `results/`; all numbers below were transferred from them by the script `scripts/make_report_tables.py`.

### 4.1. Normal form and synthetic flow (not GR)

The goal is to check the formulas of §3 and the computational pipeline (bisection of the threshold → sensitivity by finite differences → probability over an ensemble) on a system where the answer is known. The flow is three-dimensional: one growing mode with $`\kappa=1/0.374`$, two decaying modes, and quadratic couplings that curve the separatrix.

- threshold $`p_*`$ = -0.0410108921; exponent from the escape time: 0.37400 (expected $`1/\kappa`$ = 0.37400)
- sensitivity $`v/a`$ by finite differences: [0.958, 0.2341, -0.0478]; from the analytic second-order surface: [0.957, 0.2391, -0.0478]
- $`\sigma_p`$ = 0.00565; shift of the median -2.99·10⁻⁵, shift of the mean -7.66·10⁻⁵ (in units of $`p`$)

| $`(p-p_*)/\sigma_p`$ | direct integration of the ensemble | $`\Phi`$ (linear) | with the median shift |
|---|---|---|---|
| -2.0 | 0.0227 ± 0.0024 | 0.0228 | 0.0249 |
| -1.0 | 0.1595 ± 0.0058 | 0.1587 | 0.1620 |
| -0.5 | 0.3113 ± 0.0073 | 0.3085 | 0.3111 |
| +0.0 | 0.5050 ± 0.0079 | 0.5000 | 0.5021 |
| +0.5 | 0.6930 ± 0.0073 | 0.6915 | 0.6940 |
| +1.0 | 0.8450 ± 0.0057 | 0.8413 | 0.8446 |
| +2.0 | 0.9825 ± 0.0021 | 0.9772 | 0.9792 |

The scaling exponent from the escape time is reproduced; the sensitivity found by finite differences from the shift of the threshold agrees with the analytic second-order surface up to cubic terms; direct integration of the ensemble agrees with the formula within the statistical error. This ensemble (4000 realizations per point) cannot distinguish the linear formula from the formula with the median shift: the difference between them is smaller than its statistical error. The Monte Carlo of the next table does this.

- $`\sigma_G`$ = 0.04352; formula: mean +1.791·10⁻³, median +2.782·10⁻³
- Monte Carlo (4·10⁶ samples): mean +1.803·10⁻³, median +2.789·10⁻³ ± 2.7·10⁻⁵

| $`\bar G/\sigma_G`$ | Monte Carlo | linear | with the mean shift | with the median shift | full first-order (median shift and asymmetry) |
|---|---|---|---|---|---|
| -1.50 | 0.06924 ± 0.00013 | 0.06681 | 0.07230 | 0.07549 | 0.06847 |
| -0.75 | 0.24342 ± 0.00021 | 0.22663 | 0.23921 | 0.24633 | 0.24231 |
| +0.00 | 0.52530 ± 0.00025 | 0.50000 | 0.51641 | 0.52549 | 0.52549 |
| +0.75 | 0.78718 ± 0.00020 | 0.77337 | 0.78557 | 0.79216 | 0.78847 |
| +1.50 | 0.93401 ± 0.00012 | 0.93319 | 0.93836 | 0.94108 | 0.93482 |

The median of the fluctuation follows the formula with the trace over the conditional covariance, not over the full one: the difference between the two shifts here is tens of standard errors. Far from the median the shift alone is not enough: the asymmetry term $`\tfrac12\beta\bar G^2`$ from §3.4 is needed (its absence in the first version of the formula was found by an independent reviewer). The full first-order formula differs from the Monte Carlo by no more than $`1.3\cdot10^{-3}`$. This is the expected size of the terms of second order in the curvature, $`(b\sigma)^2\sim4\cdot10^{-3}`$; the formula with the median shift alone is wrong by up to $`7\cdot10^{-3}`$.

- $`\sigma_0`$ = 0.001, $`b_{UU}`$ = 0.8: the minimum spread in this family is 1.1370·10⁻⁴ = 0.1137 $`\sigma_0`$ at $`r`$ = 2.377; Monte Carlo: the minimum over a grid of $`r`$ values with step 0.25: 1.1676·10⁻⁴

### 4.2. Quantum toy model: exact evolution against a classical ensemble (not gravity)

One degree of freedom, $`H=p^2/2+V(x)`$, $`V=V_0\,\mathrm{sech}^2x\,(1+\beta\tanh x)`$ with $`V_0=0.5`$, $`\beta=0.3`$: a barrier with one maximum, a growth exponent $`\kappa\approx1.04`$ and free motion at infinity ("went to the right" is an absorbing outcome, like "a black hole formed"). The cubic term curves the separatrix. A Gaussian packet is placed at the top of the barrier and shifted along the unstable direction. The following are compared: $`P_Q`$, the exact solution of the Schrödinger equation (Strang splitting on a Fourier grid; convergence in the steps checked to $`10^{-7}`$); $`P_{\rm ens}`$, a classical ensemble with the Wigner covariance of the same state and the exact classical separatrix (model B); $`\Phi`$, the linear formula of §3.2.

| state | $`\hbar`$ | $`\sigma_G`$ (lin.) | max\|$`P_Q-P_{\rm ens}`$\| | max\|$`P_Q-\Phi`$\| | max\|$`P_{\rm ens}-\Phi`$\| | width / linear |
|---|---|---|---|---|---|---|
| coherent | 0.16 | 0.3921 | 6.64·10⁻³ | 6.78·10⁻³ | 4.01·10⁻⁴ | 0.9733 |
| coherent | 0.08 | 0.2773 | 3.37·10⁻³ | 3.52·10⁻³ | 2.81·10⁻⁴ | 0.9864 |
| coherent | 0.04 | 0.1961 | 1.69·10⁻³ | 1.81·10⁻³ | 2.03·10⁻⁴ | 0.9932 |
| coherent | 0.02 | 0.1386 | 8.43·10⁻⁴ | 9.30·10⁻⁴ | 1.45·10⁻⁴ | 0.9966 |
| coherent | 0.01 | 0.0980 | 4.21·10⁻⁴ | 4.83·10⁻⁴ | 1.03·10⁻⁴ | 0.9983 |
| squeezed, r = 0.5 | 0.02 | 0.0595 | 2.88·10⁻³ | 4.94·10⁻³ | 5.40·10⁻³ | 1.0024 |
| squeezed, r = 1 | 0.02 | 0.0361 | 1.30·10⁻² | 4.58·10⁻² | 3.28·10⁻² | 1.1750 |
| squeezed, r = 1.5 | 0.02 | 0.0219 | 4.13·10⁻² | 1.77·10⁻¹ | 1.40·10⁻¹ | 2.1363 |

Conclusions. (1) For coherent states the difference $`P_Q-P_{\rm ens}`$ decreases in proportion to $`\hbar`$ (by half when $`\hbar`$ is halved), and the width of the transition tends to the linear prediction: the quantum calculation differs from the classical ensemble by a relative amount of order $`\hbar\propto\varepsilon^2`$, as stated in §3.8. (2) For squeezed states the linear formula stops working: the packet is stretched along the stable direction and feels the curvature of the separatrix, and the width of the transition exceeds the linear prediction by factors of 1.002, 1.18 and 2.14 at $`r=0.5`$, 1.0 and 1.5. Simple squeezing along the growing mode stops paying off, as in §3.7. (3) The classical ensemble with the exact separatrix departs from the quantum result under squeezing: $`\max|P_Q-P_{\rm ens}|=2.9\cdot10^{-3}`$, $`1.3\cdot10^{-2}`$ and $`4.1\cdot10^{-2}`$ against $`8.4\cdot10^{-4}`$ for the coherent state at the same $`\hbar`$. The equality of models B and C is a property of states close to coherent ones; for strongly squeezed states it loses accuracy.

### 4.3. Real collapse: scalar field on null cones (V0b)

**What this is and what it is not.** The spherically symmetric system of Einstein gravity with a massless scalar field is real GR with a real critical solution (Choptuik's). This is a check of the "B/C" side of the model comparison and a calibration of the number $`N`$. It is not a test of the vacuum theory of the paper: at $`l=0`$ gravity has no propagating degrees of freedom, and the threshold width at leading order is set entirely by the zero-point fluctuations of matter.

**Setup.** Bondi coordinates on outgoing null cones from a regular center (Christodoulou's formulation), $`G=c=1`$:

```math
ds^2=-g\bar g\,du^2-2g\,du\,dr+r^2d\Omega^2,\quad h=\partial_r(r\varphi),\quad \varphi=\bar h\equiv\frac1r\int_0^rh\,dr,\quad
g=\exp\Big[4\pi\int_0^r\frac{(h-\bar h)^2}{r}dr\Big],
```

$`\bar g=\frac1r\int_0^rg\,dr`$, $`2m/r=1-\bar g/g`$; along ingoing rays $`dr/du=-\bar g/2`$ and $`dh/du=(g-\bar g)(h-\bar h)/(2r)`$. The free data on a cone are one function $`h(r)`$: this is exactly the structure of the reduced phase space of the paper (data on $`\mathscr H_p`$ in the area coordinate, with the Raychaudhuri constraint solved explicitly), with matter in place of shear. The family is a Gaussian shell $`\varphi(u{=}0,r)=p\,\exp[-((r-r_0)/\sigma)^2]`$, $`r_0=5\sigma`$; on the initial cone $`\max 2m/r\approx`$ 0.12, that is, the field is weak and the state "positive frequencies with respect to the areal radius" is close to the in-vacuum.

**Algorithm.** The grid nodes are ingoing rays (Garfinkle's algorithm); a node that has reached the center is removed; the integration is second order (Runge–Kutta, midpoint). Unlike in the original, every 40 steps the grid is re-interpolated onto $`r_j=r_c\sinh(sj/n)`$ with $`r_c`$ tied to a smooth functional of the size of the strong-field core. This removes the need to tune the outer boundary to the past light cone of the accumulation point and makes all diagnostics smooth functions of the initial data. A black hole is recorded by $`2m/r>0.9`$ (or by the "freezing" of the evolution), dispersal by the exhaustion of the grid with a weak remaining field.

**Measurement of the response kernel.** The perturbation $`\delta h=\epsilon\,B_3((r-c_j)/s)`$ (a cubic B-spline) shifts the threshold by $`K_j\epsilon`$, $`K_j=\int K(r)B_3((r-c_j)/s)dr`$. There are two independent methods:

- *method A (bisection):* the threshold of the perturbed family is searched for again to a relative accuracy of $`10^{-11}`$;
- *method B (tangent):* one run per sign at a fixed amplitude $`p_1=p_*(1-10^{-4})`$; the shift of the threshold is read from a dense calibration curve of the smooth diagnostic $`\ln W(\delta)`$, $`W=\int(\partial_rh|_{r=0})^2du\propto1/L_*`$. The method needs only that $`W`$ diverges at the threshold: then near the threshold $`W`$ depends on the perturbation only through the shift of the threshold, with a relative error of order $`\delta_1=10^{-4}`$ times a number from 1 to 3. This is true for perturbations that have time to enter the critical solution before the reference run at $`p_1`$ leaves it. For rays that reach the center later (bump centers $`r\gtrsim7\sigma`$, at the edge of the domain of influence) the method underestimates or overestimates the response; there the measure is bisection (the limitation was formulated by an independent reviewer, the check by bisection confirms it).

The kernel is reconstructed as a spline $`K(r)=\sum a_iB_i(r)`$, $`a=M^{-1}K_{\rm bump}`$ ($`M`$ is the Gram matrix), and the variance of the threshold as a quadratic form $`a^{T}Qa`$ with $`Q_{ij}=\int_0^\infty k\tilde B_i\tilde B_j^*dk`$. The form is computed in two ways: in Fourier space and in coordinate space through $`-\iint K'K'\ln|x-x'|`$ with boundary terms at the vertex; the second way works for any choice of the "positive-frequency coordinate" $`x(r)`$, that is, for other states.

**Three exact identities for the kernel** (proposed by the reviewer; they serve as an independent check of the measurement):

```math
\int K\,h_1\,dr=-1,\qquad \int K\,r\,h_1'\,dr=0,\qquad \int K\,\partial_uh\,dr=0 ,
```

where $`h_1=h/p`$ is the profile of the family. The first expresses the fact that a perturbation along the family is a shift of $`p`$; the second, the scale invariance of the system; the third, the invariance of the threshold surface under the evolution.

**End-to-end check.** An ensemble is drawn independently of the kernel: a realization of the vacuum noise $`\delta h(r)=\sum_m\sqrt{\hbar k_m\Delta k/16\pi^2}\,[a_m\cos k_mr+b_m\sin k_mr]`$ with the cutoff $`k\le k_{\max}`$ is added to the data at $`p_1`$, each realization is evolved with the full nonlinear code, and the spread of the threshold over the ensemble is compared with the linear-response prediction $`\frac{\hbar}{16\pi^2}\int_0^{k_{\max}}k|\tilde K|^2dk`$.

**Check of the solver** (Fig. 2).

| grid | $`p_*`$ | $`\gamma`$ from masses | $`\gamma`$ from $`\max\lvert h_1\rvert`$ | modulation period | $`\Delta`$ | $`\max 2m/r`$ (subcrit.) |
|---|---|---|---|---|---|---|
| 400 | 0.0469416355753 | 0.3738 ± 0.0050 | 0.3743 ± 0.0064 | 4.71 / 4.58 | 3.335 ± 0.111 | 0.533 |
| 800 | 0.0469409448512 | 0.3737 ± 0.0050 | 0.3744 ± 0.0064 | 4.72 / 4.59 | 3.336 ± 0.111 | 0.533 |
| 1600 | 0.0469407842901 | 0.3736 ± 0.0050 | 0.3744 ± 0.0064 | 4.71 / 4.59 | 3.336 ± 0.111 | 0.533 |

Reference values: $`\gamma`$ = 0.374, $`\Delta`$ = 3.4453, modulation period $`\Delta/2\gamma`$ = 4.61.
Convergence of the threshold: the differences between the grids 400→800 and 800→1600 are +6.907·10⁻⁷ and +1.606·10⁻⁷; observed order 2.10; Richardson extrapolation (second order) $`p_*`$ = 0.0469407308.

The exponent $`\gamma`$, the modulation period of the mass law and the echoing period agree with the reference values for the Choptuik solution. The estimate of $`\Delta`$ from the zeros of the central field has a spread of 0.11 and does not change when the grid is doubled: its 3% difference from the reference value is a property of the estimation method (the positions of the zeros are sensitive to the accumulation time $`u_*`$), not a sign of insufficient resolution. Tests: flat limit, scale invariance of the threshold, monotonicity of the mass function.

| what is changed | points | $`p_*`$ | relative difference from the reference run |
|---|---|---|---|
| horizon criterion $`2m/r>0.80`$ instead of 0.90 | 400 | 0.0469416355755 | +3.0·10⁻¹² |
| horizon criterion $`2m/r>0.95`$ instead of 0.90 | 400 | 0.0469416355755 | +3.0·10⁻¹² |
| outer boundary $`12\sigma`$ instead of $`10\sigma`$, grid step as for 400 points | 480 | 0.0469415130534 | -2.6·10⁻⁶ |
| outer boundary $`12\sigma`$ instead of $`10\sigma`$, grid step as for 800 points | 960 | 0.0469409161326 | -6.1·10⁻⁷ |

The threshold does not depend on the criterion for detecting the horizon (the difference is within the width of the bisection bracket). It depends on the position of the outer boundary only through the discretization error: the difference falls by a factor of four when the grid is doubled and is six times smaller than the grid error itself. The condition is that the boundary must lie beyond the past light cone of the accumulation point ($`r_{\rm lc}\approx`$ 8.7 $`\sigma`$ for this family, far beyond the pulse itself); otherwise the bisection converges to a false threshold. Numerical uncertainty of the threshold: the differences between the grids 400→800 and 800→1600 are 6.91·10⁻⁷ and 1.61·10⁻⁷, the observed order of convergence is 2.10 (a second-order scheme); the estimate of the relative error of the threshold on the grid of 1600 points is 1.1·10⁻⁶.

**Response kernel** (Fig. 3). $`K(r)`$ changes sign: a perturbation on the inner slope of the pulse lowers the threshold, a perturbation on the outer slope raises it, and damped oscillations follow further out; beyond the past light cone of the accumulation point the response vanishes, as causality requires (this is an independent check: the position of the cone was found from the map of rays, not from the kernel). The response near the vertex is small. The value of the spline at zero is not a measurement (the basis has no functions centered at the vertex), so $`K(0)`$ was estimated by linear extrapolation of the first responses: $`|K(0)|/\max|K|\lesssim`$ 9·10⁻⁴. The logarithmic vertex term from §3.3 with a cutoff at the Planck scale ($`\ln(\sigma_{\rm pulse}/\ell_P)\approx80`$) gives a relative contribution of no more than 9·10⁻⁶ and does not enter the error budget.

| grid | bump center | $`K_j`$ by bisection | $`K_j`$ from the curve | relative difference |
|---|---|---|---|---|
| 400 | 2.0 | +1.31460·10⁻³ | +1.31463·10⁻³ | +2.24·10⁻⁵ |
| 400 | 4.0 | -1.34895·10⁻² | -1.34912·10⁻² | +1.25·10⁻⁴ |
| 400 | 5.0 | -1.19148·10⁻² | -1.19198·10⁻² | +4.19·10⁻⁴ |
| 400 | 6.0 | +2.73848·10⁻² | +2.73976·10⁻² | +4.70·10⁻⁴ |
| 400 | 7.0 | -6.99871·10⁻³ | -7.08549·10⁻³ | +1.24·10⁻² |
| 400 | 8.0 | +4.49912·10⁻⁴ | +4.13694·10⁻⁴ | -8.05·10⁻² |
| 800 | 4.0 | -1.34895·10⁻² | -1.34912·10⁻² | +1.24·10⁻⁴ |
| 800 | 6.0 | +2.73856·10⁻² | +2.73985·10⁻² | +4.70·10⁻⁴ |
| 800 | 7.0 | -6.99840·10⁻³ | -7.08520·10⁻³ | +1.24·10⁻² |

The two methods agree to $`5\cdot10^{-4}`$ at $`r\le6\sigma`$. At $`r=7\sigma`$ the discrepancy reaches one percent, at $`r=8\sigma`$ eight percent: these are rays that reach the center after the reference run has left the critical solution, and method B is not applicable to them (see the description of the method above). The response there is small, and this affects $`N`$ weakly: recomputing the responses at $`r>6.5\sigma`$ with the measured ratios "bisection / curve" changes $`N`$ by −0.03% (grid of 400 points); −0.04% (grid of 800 points). The values found by bisection themselves agree between the grids of 400 and 800 points to $`10^{-5}`$–$`10^{-4}`$, and the discrepancy between the two methods is the same on both grids: this is a systematic error of the tangent method, not numerical noise.

**The exact identities** hold on the measured kernel without any fitting:

| grid | basis step $`s`$ | $`\int K h_1dr`$ (exactly $`-1`$) | $`\int K\,r h_1'dr`$ (exactly 0) | scale of the terms | $`\int K\,\partial_uh\,dr`$ (exactly 0) | scale of the terms | $`K(0)/\max\lvert K\rvert`$, linear extrapolation |
|---|---|---|---|---|---|---|---|
| 400 | 0.1 | -1.00010 | -2.6·10⁻⁴ | 6.38 | -5.2·10⁻¹⁰ | 2.9·10⁻² | -7.1·10⁻⁴ |
| 400 | 0.2 | -1.00010 | -2.6·10⁻⁴ | 6.38 | -2.5·10⁻⁸ | 2.9·10⁻² | -9.0·10⁻⁴ |
| 400 | 0.4 | -1.00009 | -3.4·10⁻⁴ | 6.41 | -3.9·10⁻⁷ | 3.0·10⁻² | — |
| 800 | 0.2 | -1.00010 | -3.2·10⁻⁴ | 6.38 | -1.8·10⁻⁷ | 2.9·10⁻² | -9.0·10⁻⁴ |

The residuals of the first two identities ($`10^{-4}`$ and $`3\cdot10^{-4}`$) match the expected systematic error of method B, $`\delta_1`$ and $`\delta_1/0.35`$; the third holds to $`10^{-5}`$ of the scale of the terms.

**Threshold width.**

| grid | basis step $`s`$ | $`N`$ (positive frequencies with respect to the areal radius) | $`N`$ (the same, without truncating the bumps at the vertex) | $`N`$ (affine parameter) | $`N`$ (advanced time) | $`k_{1/2}\sigma`$ | $`k_{99}\sigma`$ |
|---|---|---|---|---|---|---|---|
| 400 | 0.4 | 0.8979 | 0.8982 | 0.8987 | 0.8988 | 2.51 | 4.5 |
| 400 | 0.2 | 0.8980 | 0.8983 | 0.8988 | 0.8989 | 2.51 | 4.5 |
| 400 | 0.1 | 0.8980 | 0.8983 | 0.8988 | 0.8989 | 2.51 | 4.5 |
| 800 | 0.2 | 0.8981 | 0.8983 | 0.8989 | 0.8990 | 2.51 | 4.5 |

Result: $`N=`$ 0.898 for the in-vacuum (positive frequencies with respect to the areal radius; grid of 400 points; the values on the grids of 400 and 800 points differ by 0.002%), that is,

```math
\frac{\sigma_p}{p_*}=N\,\frac{\ell_P}{\sigma_{\rm pulse}},\qquad \frac{w_{10\text{–}90}}{p_*}=2.30\,\frac{\ell_P}{\sigma_{\rm pulse}} .
```

Half of the variance is accumulated at $`k\lesssim`$ 2.5$`/\sigma`$, 99% at $`k\lesssim`$ 4.5$`/\sigma`$ (Fig. 4): the sum over modes converges at wavelengths of the order of the pulse size, and the contribution of shorter waves is negligible.

**The meaning of the number $`N`$: shot noise.** The first identity and the Cauchy–Schwarz inequality give an estimate that does not depend on the dynamics (§3.3):

- $`J=\int_0^\infty\lvert\tilde h_1\rvert^2dk/k`$ = 80.110 $`\sigma^2`$; the number of quanta in the pulse at the threshold $`\bar N=4p_*^2J/\ell_P^2`$ = 0.706 $`(\sigma_{\rm pulse}/\ell_P)^2`$
- lower bound: $`\sigma_p/p_*\ge1/(2\sqrt{\bar N})`$, that is, $`N\ge`$ 0.595
- measured: $`N`$ = 0.898; ratio to the lower bound 1.51

In other words, the classical pulse is a coherent state with $`\bar N`$ quanta, its amplitude is defined with a relative accuracy of $`1/(2\sqrt{\bar N})`$, and the threshold cannot be narrower. The dynamics of critical collapse adds a factor of 1.51 to this estimate: the threshold is sensitive not only to the amplitude of the pulse but also to its shape. There is no enhancement of the threshold width due to closeness to the critical solution.

**End-to-end check with an ensemble** (Fig. 8).

| grid | $`k_{\max}\sigma`$ | samples | spread $`\delta p_*/p_*`$ (measured) | predicted by linear response | ratio | mean shift | skewness | Shapiro–Wilk $`p`$ |
|---|---|---|---|---|---|---|---|---|
| 400 | 6 | 240 | 4.607·10⁻⁶ ± 2.1·10⁻⁷ | 4.917·10⁻⁶ | 0.937 ± 0.043 | -1.8·10⁻⁷ ± 3·10⁻⁷ | -0.09 | 0.63 |
| 400 | 12 | 240 | 4.938·10⁻⁶ ± 2.3·10⁻⁷ | 4.920·10⁻⁶ | 1.004 ± 0.046 | +2.6·10⁻⁸ ± 3·10⁻⁷ | +0.36 | 0.03 |
| 400 | 24 | 240 | 4.931·10⁻⁶ ± 2.3·10⁻⁷ | 4.920·10⁻⁶ | 1.002 ± 0.046 | +2.0·10⁻⁷ ± 3·10⁻⁷ | +0.36 | 0.13 |
| 800 | 12 | 160 | 4.961·10⁻⁶ ± 2.8·10⁻⁷ | 4.920·10⁻⁶ | 1.008 ± 0.057 | -9.3·10⁻⁸ ± 4·10⁻⁷ | -0.02 | 0.87 |

The spread of the threshold in an ensemble of vacuum-noise realizations evolved with the full nonlinear code agrees with the prediction "kernel × vacuum covariance" within the statistical error (about 5% per set; grid of 400 points: the "measured / predicted" ratio averaged over 3 independent sets is 0.979 ± 0.026; grid of 800 points: one set, the "measured / predicted" ratio is 1.008 ± 0.057). This is a check of the linear response and of the normalization of the vacuum covariance that is independent of the spline reconstruction of the kernel. A mean shift (a second-order effect) is not detected within the error, as it should be at the chosen noise amplitude. What needs caveats:

- The skewness of the distribution in two sets out of three is $`+0.36`$ with a statistical error of 0.16; the Shapiro–Wilk test gives $`p=0.03`$ and $`0.13`$. The skewness expected from the curvature of the threshold is two orders of magnitude smaller. On the grid of 800 points (160 realizations, $`k_{\max}=12/\sigma`$) the skewness is −0.02 with a statistical error of 0.19, and the Shapiro–Wilk test gives $`p=0.87`$: the skewness of the grid of 400 points is not reproduced. The most likely explanation is a random deviation or insufficient resolution of the short-wave noise on the grid of 400 points. It does not affect the threshold width within the error.
- When $`k_{\max}`$ is doubled from 12 to 24, the spread does not change. This agrees with convergence over modes, but it is weaker than it seems: noise with $`k=24/\sigma`$ on the grid of 400 points is resolved by only a few points per wavelength, and numerical damping of short waves would give the same result (the reviewer's remark). The grounds for considering the sum convergent are the analytic criterion of §3.3 and the spectrum of the measured kernel, 99% of which lies at $`k<4.5/\sigma`$, where the resolution of the grid is sufficient.

**Ensemble exactly at the classical threshold** (Fig. 9). The most direct consequence of §3.5 was checked in full nonlinear evolution: the initial data are taken at $`p=p_*`$, vacuum noise of four amplitudes (two on the grid of 800 points) is added to them, and the outcome is decided by the noise alone.

| grid | $`\ell_P/\sigma`$ | realizations | collapses (fraction) | predicted from the kernel for the same realizations | $`\langle M\rangle/\sigma`$ (measured) | predicted: Gaussian mean | ratio | predicted for the same realizations | ratio |
|---|---|---|---|---|---|---|---|---|---|
| 400 | 10⁻³ | 200 | 101 (0.505 ± 0.035) | 99 | 2.756·10⁻² ± 2.1·10⁻³ | 2.545·10⁻² | 1.08 | 2.680·10⁻² | 1.028 |
| 400 | 10⁻⁴ | 200 | 102 (0.510 ± 0.035) | 102 | 1.115·10⁻² ± 8.7·10⁻⁴ | 1.056·10⁻² | 1.06 | 1.096·10⁻² | 1.017 |
| 400 | 10⁻⁵ | 200 | 97 (0.485 ± 0.035) | 98 | 4.559·10⁻³ ± 3.6·10⁻⁴ | 4.561·10⁻³ | 1.00 | 4.567·10⁻³ | 0.998 |
| 400 | 10⁻⁶ | 200 | 117 (0.585 ± 0.035) | 117 | 2.161·10⁻³ ± 1.5·10⁻⁴ | 1.887·10⁻³ | 1.15 | 2.126·10⁻³ | 1.016 |
| 800 | 10⁻³ | 100 | 53 (0.530 ± 0.050) | 51 | 2.871·10⁻² ± 3.0·10⁻³ | 2.550·10⁻² | 1.13 | 2.787·10⁻² | 1.030 |
| 800 | 10⁻⁵ | 100 | 44 (0.440 ± 0.050) | 44 | 3.946·10⁻³ ± 4.9·10⁻⁴ | 4.547·10⁻³ | 0.87 | 3.937·10⁻³ | 1.002 |

Grid of 400 points: in the sets where the number of collapses matched the predicted one, the ordered lists of masses were compared element by element; median of $`\lvert\ln(M_{\rm meas}/M_{\rm pred})\rvert`$: 1.2% at $`\ell_P/\sigma`$ = 10⁻⁴; 0.9% at $`\ell_P/\sigma`$ = 10⁻⁶.

Grid of 800 points: the outcome was predicted from the kernel for each realization separately; 98 of 100 matched at $`\ell_P/\sigma`$ = 10⁻³ (median mass deviation 1.2%); 100 of 100 at $`\ell_P/\sigma`$ = 10⁻⁵ (median mass deviation 0.4%).

Grid of 400 points: the exponent in the law $`\langle M\rangle\propto(\ell_P/\sigma)^x`$: $`x`$ = 0.369 ± 0.014 (the exponent of the classical mass law on this grid is 0.374; noise with $`k\le`$ 12$`/\sigma`$).

Grid of 800 points: the exponent in the law $`\langle M\rangle\propto(\ell_P/\sigma)^x`$: $`x`$ = 0.431 ± 0.035 (the exponent of the classical mass law on this grid is 0.374; noise with $`k\le`$ 12$`/\sigma`$).

What follows from this.

- The mean mass of the black hole follows a power law in the noise amplitude with an exponent compatible with $`\gamma=0.374`$ (grid of 400 points: 0.369 ± 0.014 (4 amplitudes with 200 realizations each); grid of 800 points: 0.431 ± 0.035 (2 amplitudes with 100 realizations each)): this is the non-analytic dependence $`\langle M\rangle\propto\hbar^{\gamma/2}`$, observed in GR dynamics.
- Linear response predicts the outcome of **each** realization: noise with a given seed shifts the threshold by $`K\cdot x`$, and a run at $`p=p_*`$ must collapse if and only if $`K\cdot x<0`$, with a mass given by the classical mass law at $`\delta=-K\cdot x/p_*`$. The number of collapses predicted in this way from the measured kernel agrees with the observed number to within one or two realizations in each set; the mean mass agrees with the prediction for the same realizations within 3%; the ordered lists of masses agree to about one percent. On the grid of 800 points, where the outcome and the mass were saved for each realization: at $`\ell_P/\sigma=`$10⁻³ the outcome matched the predicted one in 98 realizations out of 100, and the mass of an individual black hole is predicted with a median error of 1.2%; at $`\ell_P/\sigma=`$10⁻⁵ the outcome matched the predicted one in 100 realizations out of 100, and the mass of an individual black hole is predicted with a median error of 0.4%.
- In the set with the smallest noise amplitude on the grid of 400 points the fraction of collapses $`0.585\pm0.035`$ differs from $`\tfrac12`$ by 2.4 standard errors. This is a property of the particular sample of random numbers, not a systematic error: for these same realizations the kernel predicts exactly the same number of collapses.
- The comparison with the Gaussian mean (the seventh and eighth columns) is limited by statistics: 7–12% per set.

The reviewer's caveat remains in force: this stage uses the same kernel and checks the mass law and the normalization; it does not give an independent value of $`N`$. The independent check of $`N`$ is the ensemble of the previous item. What is new here is that the universality of the mass law $`M(C_0)`$ for perturbations by noise was checked directly, at the level of one percent.

**Edge of the domain of influence** (Fig. 4, right).

- the past light cone of the accumulation point crosses the initial cone at $`r_{\rm lc}`$ = 8.91 ± 0.10 $`\sigma`$ (grid of 1600 points; from the label of the ray that reaches the center at the time $`u_*`$: 8.73)
- the rate at which rays move away, by the method of three rays over the period of the metric $`\Delta/2`$: $`\lambda_x`$ = 0.46 ± 0.06 (spread over the starting point; when $`u_*`$ is shifted by $`\mp3\cdot10^{-5}`$: 0.46 and 0.46)
- a rough estimate from the formula of continuous self-similarity $`2-\langle g/\bar g\rangle`$ at the instantaneous fixed point $`x=\bar g/2`$ (averaged over three periods of the metric; inaccurate for a discretely self-similar solution): $`\langle g/\bar g\rangle`$ = 1.368 (from 1.20 to 1.68 over a period), $`\lambda_x`$ = 0.63; the mean $`2m/r`$ on the cone is 0.26
- the decay exponent of the kernel $`q=(\kappa-1)/\lambda_x`$: prediction from the measured $`\lambda_x`$: 3.7 (from 3.3 to 4.2); fit to the extrema of $`\lvert K\rvert`$ beyond the pulse: 4.0 ± 0.2 (number of extrema: 5; grid of 400 points, $`s`$ = 0.1)
- the distance between the zeros of the kernel in $`\ln(r_{\rm lc}-r)`$: measured [0.61, 0.68], predicted $`\lambda_x\Delta/2`$ = 0.78 ± 0.10 (the zeros near the very edge lie in the region where the response is smaller than the measurement noise)

The edge law $`K\propto(r_{\rm lc}-r)^q`$ with $`q=(\kappa-1)/\lambda_x`$ (§3.3) is **not checked** by these data. The fit to the extrema is formally compatible with the prediction, but it rests on a few points measured by method B exactly where it is not applicable, and the estimates of $`\lambda_x`$ obtained in different ways disagree (the reviewer has $`\lambda_x\approx0.52`$–$`0.59`$, $`q\approx3.0\pm0.2`$). Status: derived, does not contradict the data, not confirmed. A check needs responses near the edge measured by bisection on a grid no coarser than 800 points.

**Error budget for $`N`$.**

| Source | Estimate |
|---|---|
| Grid resolution | 400→800 points at s = 0.2: 0.002% |
| Step of the bump basis | grid of 400 points: s = 0.4→0.2: 0.013%, 0.2→0.1: 0.001% |
| Method of measuring the kernel (curve against bisection) | grid of 400 points: up to 0.05% for individual bumps at $`r\le6\sigma`$; grid of 800 points: up to 0.05% for individual bumps at $`r\le6\sigma`$ |
| Statistics of the ensemble check | grid of 400 points: measured/predicted = 1.002 ± 0.046 (240 realizations); grid of 800 points: measured/predicted = 1.008 ± 0.057 (160 realizations) |
| Edge of the domain of influence (method B against bisection at $`r>6.5\sigma`$) | −0.03% (grid of 400 points); −0.04% (grid of 800 points) |
| Vertex term | no more than 9·10⁻⁶ |
| Choice of the state (not an error but a dependence): positive frequencies with respect to the affine parameter or the advanced time instead of the areal radius | 0.10% |

The number $`N`$ is not universal: it depends on the shape of the initial data and on the state. For a second family (the same Gaussian shell at $`r_0=10\sigma`$, threshold $`p_*`$ = 0.022899, on the initial cone $`\max2m/r`$ = 0.068) the result is $`N`$ = 0.906 (grid of 400 points, basis step 0.2); with the affine parameter 0.906, with the advanced time 0.906. The shot-noise lower bound for it is 0.614, the geometric factor 1.47. Identities: amplitude −1.00010, scale −2.9·10⁻⁴ (scale of the terms 12.3), time shift −2.7·10⁻⁸ (scale of the terms 1.4·10⁻²). For this family only the threshold, the mass law, the kernel and the width were checked; the ensemble checks were not repeated. When the radius of the shell was doubled, $`N`$ changed by +0.9%: for Gaussian shells with $`r_0\gg\sigma`$ the number depends weakly on the radius. For pulses of another shape it was not computed.

### 4.4. What was not done

- **V1 (vacuum axisymmetric collapse).** Not run: there is no publicly available code with confirmed tuning to the threshold, one run costs about $`10^4`$ CPU hours, and the response kernel needs hundreds of them (§8.2). The published open data on vacuum collapse contain thresholds and exponents (§2.2), but not the responses of the threshold to perturbations, so they cannot be used for V1b.
- **V1b (light-like reconstruction and covariance for the vacuum).** Only the normalization of the modes (§3.3) and the structure of the state on the weak-field cone were obtained; the full covariance over tensor harmonics $`j\ge2`$ is a standard flat-space problem, not done. Blockers B1–B3 for the strong-field region are in §8.
- **Hessian $`b_{IJ}`$.** Only the diagonal in the bump basis was measured, as a by-product of method B. The second derivative of the threshold with respect to the bump amplitude is negative almost everywhere (44 of 48 bumps at $`s=0.2`$, positive at $`r`$ from 5.8 to 7.2; 93 of 96 bumps at $`s=0.1`$, positive at $`r`$ from 7.0 to 7.2; grid of 400 points): a bump of either sign makes collapse easier. The accuracy of these values was not estimated; the full Hessian and the renormalized shift of the threshold were not computed.
- **Edge law of the response kernel.** Derived but not checked (see above).
- **Response kernel on the grid of 1600 points.** Not measured: on this grid only the threshold, the mass law and the echo were obtained (threshold: grids of 400, 800, 1600 points; mass law: grids of 400, 800, 1600 points; echo: grids of 400, 800, 1600 points; kernel: grids of 400, 800 points; ensemble: grids of 400, 800 points; ensemble at the threshold: grids of 400, 800 points).

## 5. Figures

All figures were made by the script `scripts/make_figures.py` from the files in `results/` only; the numbers behind each figure are in the named JSON files and in `results/report_tables.md`.

| Figure | What is shown | Status of the curves |
|---|---|---|
| ![fig1](figures/fig1_threshold_probability.png) | **Fig. 1.** Probability of collapse near the threshold. Left: synthetic flow, with the linear formula, the formula with the median shift and direct integration of the ensemble (the two formulas are indistinguishable within the ensemble error). Center and right: quantum toy model, the difference of the exact quantum evolution and of the classical ensemble from $`\Phi`$ and its decrease as $`\hbar`$ | All curves are computed; not GR |
| ![fig2](figures/fig2_choptuik_scaling.png) | **Fig. 2.** Critical scaling in the collapse of a scalar field on null cones: black hole mass, inverse core scale and modulation of the mass law | Computed (GR, sphere, scalar) |
| ![fig3](figures/fig3_response_kernel.png) | **Fig. 3.** Initial data on the null cone and the response kernel of the threshold $`K(r)`$; the vertical line is the past light cone of the accumulation point | Computed |
| ![fig4](figures/fig4_uv_convergence.png) | **Fig. 4.** Left: convergence of the vacuum variance of the threshold in wavenumber. Right: modulus of the kernel at the edge of the domain of influence; in the shaded band the tangent method is not applicable, the points are control bisections | Computed; the decay law at the edge is not checked by these data |
| ![fig5](figures/fig5_regime_diagram.png) | **Fig. 5.** Diagram of regimes in the plane ($`\ell_P/L_0`$, $`\lvert p-p_*\rvert/p_*`$) for $`\gamma=0.374`$ | The "width" boundary uses the measured $`N`$; the "shift" boundary is a sketch (the coefficient was not computed and is set to 1); the "Planck scale" boundary is exact under A2 |
| ![fig6](figures/fig6_mass_statistics.png) | **Fig. 6.** Mass distribution for a smeared threshold and the mean mass as a function of the distance to the threshold | Closed formulas of §3.5 |
| ![fig7](figures/fig7_squeezing.png) | **Fig. 7.** Narrowing of the threshold by simple Gaussian squeezing and its optimum: normal form (formula and Monte Carlo) and an exact quantum calculation in the toy model. The optimum refers to one family of states and is not a lower bound | Computed; not GR |
| ![fig8](figures/fig8_model_comparison.png) | **Fig. 8.** Comparison of models for the Choptuik threshold: A is a step; B is linear response with the vacuum covariance and direct evolution of an ensemble with noise | A and B are computed; C and D coincide with B at this order by construction and were not computed separately |
| ![fig9](figures/fig9_threshold_ensemble.png) | **Fig. 9.** Ensemble exactly at the classical threshold: mean black hole mass and fraction of collapses as functions of the vacuum-noise amplitude. Green points (shifted to the right for readability) are the prediction from the measured kernel for the same noise realizations | Computed by direct evolution (GR, sphere, scalar); the line and the green points are predictions without fitting |

## 6. Estimate of the effect on PBHs with a mass of $`10^{19}`$–$`10^{20}`$ g

This section is an order-of-magnitude estimate, not a calculation of PBH formation. The formalism was not extended to matter and a cosmological background (blockers B4, B5); the estimate rests only on the universal structure of §3 and on the number $`N`$ from §4.3, which for an oscillating massive field should be understood as "of order one".

### 6.1. Scales

$`N`$ = 0.898 (calibration at the Choptuik threshold, grid of 800 points).

| $`M_{\rm PBH}`$ | $`r_s`$, m | $`\ell_P/r_s`$ | $`\epsilon_{\rm hor}`$ | $`f`$ | $`M_H`$, g | $`R_H`$, m | $`\hbar H`$, eV | $`\varepsilon_0=\ell_P/R_H`$ | threshold width in amplitude |
|---|---|---|---|---|---|---|---|---|---|
| $`10^{19}`$ g | 1.485·10⁻¹¹ | 1.09·10⁻²⁴ | 1.18·10⁻⁴⁸ | 0.15 | 6.67·10¹⁹ | 9.90·10⁻¹¹ | 1.99·10³ | 1.63·10⁻²⁵ | 1.47·10⁻²⁵ |
| $`10^{19}`$ g | 1.485·10⁻¹¹ | 1.09·10⁻²⁴ | 1.18·10⁻⁴⁸ | 1.0 | 1.00·10¹⁹ | 1.49·10⁻¹¹ | 1.33·10⁴ | 1.09·10⁻²⁴ | 9.77·10⁻²⁵ |
| $`10^{20}`$ g | 1.485·10⁻¹⁰ | 1.09·10⁻²⁵ | 1.18·10⁻⁵⁰ | 0.15 | 6.67·10²⁰ | 9.90·10⁻¹⁰ | 1.99·10² | 1.63·10⁻²⁶ | 1.47·10⁻²⁶ |
| $`10^{20}`$ g | 1.485·10⁻¹⁰ | 1.09·10⁻²⁵ | 1.18·10⁻⁵⁰ | 1.0 | 1.00·10²⁰ | 1.49·10⁻¹⁰ | 1.33·10³ | 1.09·10⁻²⁵ | 9.77·10⁻²⁶ |

Here $`R_H=c/H=2GM_H/c^2`$ is the Hubble radius when the region enters the horizon, $`\varepsilon_0=\ell_P/R_H=m_P/(2M_H)`$, $`f=M_{\rm PBH}/M_H`$ (0.15 is the characteristic mass of the first horizon in the project's calculations, 1 is an upper estimate). The usual Planck suppression at the horizon scale, $`\epsilon_{\rm hor}=(\ell_P/r_s)^2\sim10^{-48}`$–$`10^{-50}`$, is indeed not an upper bound on the effect: **the threshold width is linear in $`\ell_P/L_0`$**, that is, of order $`\sqrt{\epsilon_{\rm hor}}\sim10^{-24}`$–$`10^{-25}`$. This is 24 orders of magnitude larger than the naive estimate and still negligible.

### 6.2. Which type of criticality is realized

For an oscillating field with $`m\gg H`$ the size of the collapsing region ($`\sim H^{-1}`$) is much larger than the Compton length, and this is the type I regime with a mass gap (Brady–Chambers–Gonçalves), not the self-similar type II; in the dust limit the threshold is set by non-sphericity, velocity dispersion and the finite duration of the era, and this is a multidimensional boundary, not a single number $`\delta_c`$. There is no scaling to small masses, so "critical enhancement" in the sense of $`L_q`$ does not arise here at all. What remains is only the smearing of the boundary itself by an amount $`\sim N\varepsilon_0`$ in the dimensionless amplitude of the perturbation. The formula of §3.2 is universal for it (assumption A1).

### 6.3. What the standard calculation already includes

Primordial perturbations are a squeezed vacuum state of the very modes whose fluctuations are discussed here. Their covariance is the spectrum $`\mathcal P_\zeta`$; the occupation numbers are $`\bar n\sim(\sigma/N\varepsilon_0)^2/2\sim10^{44}`$–$`10^{49}`$ (table below). To add a zero-point contribution to them as independent noise is double counting: the "half" is already contained in $`\bar n+\tfrac12`$. So the estimate below, in which the zero-point variance is added in full, is an **upper bound**. Modes that never left the horizon remain in the vacuum, but they are shorter than the Hubble scale of the end of inflation, and their contribution to the threshold shift is additionally suppressed (for type II, by the factor $`(\lambda/L_0)^{\kappa-1}`$).

For comparison, the hierarchy of other contributions "of quantum origin" at the scale $`L_0`$: primordial scalar perturbations $`\sigma\sim10^{-2}`$–$`10^{-1}`$; primordial tensor modes $`h\lesssim10^{-5}`$ (a classical stochastic background, affects the shape of the region); zero-point fluctuations $`\sim10^{-25}`$.

### 6.4. Change in the collapse fraction

The number of collapsing regions in a given class of initial configurations is $`F_{\rm coll}=\int d\mathbf x\,f(\mathbf x)P_{\rm coll}(\mathbf x)`$. Replacing the sharp boundary by one smeared with width $`w`$ gives (§10 of `derivations.tex`) $`\Delta F=-\tfrac12w^2\partial_nf|_{\rm boundary}`$, integrated over the boundary; for a Gaussian $`f`$ this is $`\Delta F/F=\tfrac12\nu^2(w/\sigma)^2`$, for a power law $`\beta\propto\sigma^n`$ it is $`\tfrac n2(w/\sigma)^2`$. A threshold shift by $`\Delta x_c\sim\varepsilon_0^2`$ gives $`\Delta F/F\simeq\nu^2\Delta x_c/x_c`$.

| $`M_{\rm PBH}`$ | $`f`$ | $`\sigma`$ | occupation number $`\bar n`$ | $`\Delta\beta/\beta`$, $`\beta\propto\sigma^5`$ | $`\beta\propto\sigma^{13/2}`$ | Gaussian tail: variance | Gaussian tail: shift |
|---|---|---|---|---|---|---|---|
| $`10^{19}`$ g | 0.15 | 0.01 | 2.3·10⁴⁵ | 5.4·10⁻⁴⁶ | 7.0·10⁻⁴⁶ | 2.2·10⁻⁴³ | 1.2·10⁻⁴⁶ |
| $`10^{19}`$ g | 0.15 | 0.03 | 2.1·10⁴⁶ | 6.0·10⁻⁴⁷ | 7.8·10⁻⁴⁷ | 2.7·10⁻⁴⁵ | 1.3·10⁻⁴⁷ |
| $`10^{19}`$ g | 0.15 | 0.1 | 2.3·10⁴⁷ | 5.4·10⁻⁴⁸ | 7.0·10⁻⁴⁸ | 2.2·10⁻⁴⁷ | 1.2·10⁻⁴⁸ |
| $`10^{19}`$ g | 1.0 | 0.01 | 5.2·10⁴³ | 2.4·10⁻⁴⁴ | 3.1·10⁻⁴⁴ | 9.7·10⁻⁴² | 5.3·10⁻⁴⁵ |
| $`10^{19}`$ g | 1.0 | 0.03 | 4.7·10⁴⁴ | 2.7·10⁻⁴⁵ | 3.4·10⁻⁴⁵ | 1.2·10⁻⁴³ | 5.9·10⁻⁴⁶ |
| $`10^{19}`$ g | 1.0 | 0.1 | 5.2·10⁴⁵ | 2.4·10⁻⁴⁶ | 3.1·10⁻⁴⁶ | 9.7·10⁻⁴⁶ | 5.3·10⁻⁴⁷ |
| $`10^{20}`$ g | 0.15 | 0.01 | 2.3·10⁴⁷ | 5.4·10⁻⁴⁸ | 7.0·10⁻⁴⁸ | 2.2·10⁻⁴⁵ | 1.2·10⁻⁴⁸ |
| $`10^{20}`$ g | 0.15 | 0.03 | 2.1·10⁴⁸ | 6.0·10⁻⁴⁹ | 7.8·10⁻⁴⁹ | 2.7·10⁻⁴⁷ | 1.3·10⁻⁴⁹ |
| $`10^{20}`$ g | 0.15 | 0.1 | 2.3·10⁴⁹ | 5.4·10⁻⁵⁰ | 7.0·10⁻⁵⁰ | 2.2·10⁻⁴⁹ | 1.2·10⁻⁵⁰ |
| $`10^{20}`$ g | 1.0 | 0.01 | 5.2·10⁴⁵ | 2.4·10⁻⁴⁶ | 3.1·10⁻⁴⁶ | 9.7·10⁻⁴⁴ | 5.3·10⁻⁴⁷ |
| $`10^{20}`$ g | 1.0 | 0.03 | 4.7·10⁴⁶ | 2.7·10⁻⁴⁷ | 3.4·10⁻⁴⁷ | 1.2·10⁻⁴⁵ | 5.9·10⁻⁴⁸ |
| $`10^{20}`$ g | 1.0 | 0.1 | 5.2·10⁴⁷ | 2.4·10⁻⁴⁸ | 3.1·10⁻⁴⁸ | 9.7·10⁻⁴⁸ | 5.3·10⁻⁴⁹ |

The energy fraction $`\beta`$ differs from $`F_{\rm coll}`$ by the mass weight and by the measure for counting regions, but the relative correction to it is of the same order: the smearing changes neither the mass of the PBHs that form (type I gap) nor the time of formation. The present-day fraction $`f_{\rm PBH}`$ is obtained from $`\beta`$ by multiplying by factors of the cosmological history, which the quantum correction does not affect, so $`\Delta f_{\rm PBH}/f_{\rm PBH}=\Delta\beta/\beta`$. The value $`f_{\rm PBH}=1`$ is not assumed here.

### 6.5. Statistical weight of the region of strong effect

The strong effect (the outcome is not determined by the classical data) is localized in a layer of thickness $`\sim N\varepsilon_0`$ around the boundary. The fraction of collapsing configurations in this layer is of order $`N\varepsilon_0\,x_c/\sigma^2\sim10^{-21}`$–$`10^{-23}`$. Even if something qualitatively new happened in the layer, its contribution to the integrated abundance would be of this order. For comparison, in a hypothetical type II scenario in the radiation era the smearing would affect only the tail of the mass function below $`M_q=M_H(N\varepsilon_0)^\gamma\sim10^{-9}M_H`$.

### 6.6. Comparison with the uncertainties of the classical model, and conclusion

The classical uncertainties of the project are the amplitude and shape of the spectrum, the thresholds in non-sphericity and velocity dispersion (tens of percent in the threshold, orders of magnitude in $`\beta`$), the duration of the era, and the model of dispersion release. They exceed the quantum correction by more than forty orders of magnitude. **The effect is justifiably negligible within the project.** A separate conclusion on the applicability of classical numerical GR: it describes the outcome of collapse as long as the relative distance to the threshold is much larger than $`N\ell_P/L_0\sim10^{-25}`$; this is nine orders of magnitude below the resolution of double precision ($`10^{-16}`$), so no calculation of the project comes close to this limit.

What could change the conclusion: (a) preparation of the initial data with a relative accuracy better than $`10^{-24}`$, for which there is no cosmological mechanism; (b) horizon masses comparable to the Planck mass; (c) a difference of the formalism from the effective theory at higher orders (hypothesis H2), which was not found.

## 7. Novelty matrix

| Statement | Status | Comment |
|---|---|---|
| The one-loop limit of the formalism coincides with one-loop GR and with a classical ensemble with the Wigner covariance | Known result (stated in the paper itself, §6.2, D.1) | We did not recheck it independently; it is used as a premise |
| Classical-statistical description of an unstable mode; equivalence of a squeezed state to a stochastic ensemble | Known result | Polarski–Starobinsky; the literature on tachyonic preheating |
| Mean field in critical collapse: quantum exponent 2, gap at $`\gamma\ge\tfrac12`$, shift of the threshold | Known result | Brady–Ottewill; Zahn; Tomašević–Wu. We only reproduce it in the normal form |
| Smearing of the threshold in quantum theory, probability $`\tfrac12`$ at the threshold | Known idea | Minisuperspace (Bak et al.; Kim et al.), a shell (Lange–Reall), without field modes |
| Mass function $`dP/d\ln M\propto M^{1/\gamma}`$ for a Gaussian spread of the parameter | Known result | Niemeyer–Jedamzik, with a classical spread |
| $`\gamma`$, $`\Delta`$, period of the modulation for the scalar field in null coordinates | Reproduction | Garfinkle 1995; Gundlach 1997; our code with a modified regridding |
| Width of the type II threshold from zero-point fluctuations of the initial data through the response kernel: $`\sigma_p/p_*=N\ell_P/L_0`$, the number $`N`$ for the Choptuik threshold, convergence over modes, end-to-end check with ensembles | **New result (as far as the search shows)** | The search over INSPIRE full texts gave no matches; the search result is not exhaustive |
| Criterion of ultraviolet convergence $`\gamma<1`$ and the decay law of the kernel $`q=(\kappa-1)/\lambda_x`$ | **New result (as far as the search shows)**; the decay law is derived, not checked numerically | Convergence over wavenumbers is shown numerically; the data near the edge are compatible with the decay law but are not a check of it (§4.3) |
| Scale $`L_q=L_0(N\ell_P/L_0)^\gamma\gg\ell_P`$; probability of reaching Planckian curvature $`\propto\varepsilon^{1/\gamma-1}`$; non-analyticity $`\langle M\rangle\propto\hbar^{\gamma/2}`$; hierarchy "width $`\varepsilon`$ ≫ shift $`\varepsilon^2`$" | **New result (as far as the search shows)** | Consequences of the previous result under A2 |
| Shift of the median of the transition through the conditional covariance $`\Sigma_\perp`$; lower bound by shot noise $`1/(2\sqrt{\bar N})`$; optimum of simple Gaussian squeezing $`\varepsilon^{4/3}`$ (not a bound) | Generalization | Elementary statistics and the Cauchy–Schwarz inequality; as far as was found, they had not been formulated in this context |
| The place where the paper's derivation breaks off for collapse: the chart (3.26) at the turning points of the area (in spherical symmetry, on a marginally trapped cut), the covering that depends on the solution, the localization condition of §6.1, the boundedness of the generators (C.7) | New result of the audit | Needs a check by the author of the paper or by an independent specialist |
| Distinctive contribution of the formalism (hypothesis H2): edge modes, the finite dimension of $`\mathcal H_{\mathscr D}`$ and the composition conditions give an observable difference from the effective theory | **Hypothesis, not confirmed** | At the implemented order there are no differences by construction; the candidates require order $`\hbar^2`$ or non-perturbative terms $`\sim e^{-\mathscr A/4G\hbar}`$ |
| Influence on the PBH abundance | New estimate (upper bound) | §6; the closest literature is a qualitative remark by Tomašević–Wu |

No result should be considered ready for publication without an independent check of the derivations by a human and a repeated novelty search.

## 8. Blockers and critical review

### 8.1. Mathematical blockers

| No. | Blocker | What is needed to remove it |
|---|---|---|
| B1 | There is no description of the passage through marginal trapping in the reduced phase space: the chart $`v=\varrho/\varrho_S`$ requires $`\partial_u\varrho>0`$ | A chart that is regular at $`\Theta_{(\ell)}=0`$ (for example, in the affine parameter with the constraint taken into account explicitly) and an expansion operator; or a proof that the effect defined on the input cone equals the late-time observable |
| B2 | The covering by diamonds is chosen separately for each solution; for a state spread over both sides of the threshold, no construction of the amplitudes is given | A quantum formulation of the gluing that does not depend on the solution |
| B3 | Unitary dynamics is proved for bounded generators; for $`\mathcal Q(H_c)`$ it is an assumption | Self-adjointness and the continuum limit over modes |
| B4 | Matter in 4D is not included; for "gravity + scalar" the one-loop divergences do not vanish on the equations of motion | An extension of the symplectic reduction (classically straightforward, §5 of `theory_audit.md`) and a renormalization scheme |
| B5 | The asymptotically flat region and the in-state on $`\mathscr I^-`$ are outside the formalism (finite diamonds, fixed corner area) | A relation between the Gaussian state (4.7) and the Fock vacuum; here it is replaced by the weak-field condition on the input cone |
| B6 | For the vacuum, neither a critical solution nor the spectrum of its perturbations has been constructed; there is no universality | Not needed for the threshold width (A1), needed for the mass statistics (A2) |
| B7 | The shift of the threshold of order $`\varepsilon^2`$ (coefficient $`c_s`$) is not computed | A renormalized one-loop calculation on the critical background; for the scalar it exists in part in Tomašević–Wu on other backgrounds |

### 8.2. Computational blockers

| No. | Blocker | Estimate |
|---|---|---|
| C1 | Vacuum collapse near the threshold (V1): there is no publicly available code with confirmed tuning to the threshold; one run takes ~$`10^4`$ CPU hours | The response kernel needs 50–2000 such runs: $`5\cdot10^5`$–$`2\cdot10^7`$ CPU hours. Not feasible with the resources available to the project (4–8 cores) |
| C2 | Null coordinates for the vacuum fail when the null generators refocus | There is no ready solution in the literature |
| C3 | Our solver is a spherical scalar; non-spherical modes and gravitons are not computed | On an exactly spherical background and in a spherically symmetric state they enter at second order by symmetry. A non-sphericity $`\eta`$ of the background brings back a linear coupling with a variance of order $`\eta^2\varepsilon^2`$. The second-order variance, by the scaling arguments of §3.3, converges only for $`\kappa>2`$ (for the scalar $`\kappa=2.67`$). The linear perturbation theory on the Choptuik background is known (all modes decay); the second order is a separate problem |

### 8.3. Independent critical review

**How it was done.** The review was carried out by a separate instance of the AI model with a clean context. It was given the files of the package (`derivations.tex`, `theory_audit.md`, the source code, the calibration script, the result files) and the instruction to look for errors, not to confirm the conclusions. The reviewer derived the equations of the solver and the symplectic form from the action again, recomputed the threshold width with its own code and carried out three evolutions of its own. The full text is in `results/review/independent_review.md`. This does not replace a check by a human specialist: the reviewer and the author are the same model, and they may have common blind spots.

**What is confirmed.**

- The equations of the solver, the expansions at the center, the rules for the step and for dropping rays; along the way a misprint was found in formulas (13)–(14) of Garfinkle's original paper (it does not affect our code).
- The matter action on the cone, the symplectic form, the commutator, the vacuum correlator, the purity of the state (items of §3.3).
- The algebra of §3.2, 3.5, 3.6 and the paragraph on type I; both second-order shifts (independently, through the Cornish–Fisher expansion).
- The number $`N`$: the reviewer has 0.8983 ($`s=0.2`$) and 0.8982 ($`s=0.4`$) against our 0.8980 at the same grid resolution (the reviewer computed without truncating the bumps at the vertex; in this variant we also have 0.8983).
- The sampling of the vacuum noise has the stated covariance.

**What the reviewer added.** Three exact identities for the response kernel and the lower bound by shot noise (§3.3, §4.3). This changed the interpretation of the result: $`N`$ is not a "critical" number but the shot noise of a coherent pulse with a geometric factor of about one and a half.

**Errors found and what was done about them.**

| No. | Error | Effect | Correction |
|---|---|---|---|
| 1 | Wrong sign of the cross vertex term in the coordinate-space formula for $`I[K]`$ | On $`N`$, less than $`10^{-4}`$ ($`K(0)`$ is small), but the formula was wrong | Corrected in the code and in the derivation; a test with a comparison with the spectral integral was added |
| 2 | The value of the spline at the vertex was presented as a measurement of $`K(0)`$ | The estimate of the vertex term was not justified | $`K(0)`$ is estimated by linear extrapolation of the responses; the statement is weakened to "at most" |
| 3 | Method B is not applicable to rays that arrive after the reference run has left the critical solution | On $`N`$, fractions of a percent; but a check of the edge law with these data is impossible | The limitation is described in §4.3; the edge law was moved to the status "not checked"; an estimate of the systematic error was added |
| 4 | In the first-order formula for $`P`$ the asymmetry term $`\tfrac12\beta\bar G^2`$ was missing; the condition for the two shifts to coincide was inaccurate | The median and the width do not change, the shape of the curve does | The formula was completed (§3.4) and checked by Monte Carlo |
| 5 | The "squeezing limit" $`\varepsilon^{4/3}`$ was called a lower bound | The statement is wrong: it is the optimum of one family | Reworded everywhere; there is no state-independent bound |
| 6 | The statement "all stable modes decay as $`e^{-\lvert\lambda\rvert\tau}`$" is wrong for the continuum of rays near the light cone | The conclusion remains, the justification is different | Corrected in the derivation (§3.8) |
| 7 | The spectrum in the initial wavenumber was written inaccurately | Cosmetic | Corrected |
| 8 | Minor defects of the code (the mass after a ray is dropped, an outdated comment, a reference to a formula number) | Did not affect the results | Corrected |

In addition, our statement about the pairing rule for the exponents $`\lambda_1+\lambda_2=2`$ was withdrawn: the symplectic form on an outgoing cone is not conserved (radiation leaves through the center), and for two regular modes the rule is wrong.

**What the reviewer considers not proved** (and we agree with this):

- A4, that the distribution of the quadrature on the input cone is exactly the probability of forming a trapped surface. This is an assumption, not a result; the late-time projector is constructed neither by us nor in the original paper.
- A1 on the support of the measure: realizations of the vacuum field are generalized functions, and "corrections of order $`\sigma_G`$" is an assumption about the renormalized theory.
- The mean-field shift of the threshold: the exponent 2 is a dimensional estimate, the coefficient is not computed and is not predicted by Einstein's theory with a scalar without counterterms; inside a band of width $`N\varepsilon`$ a shift of order $`\varepsilon^2`$ is unobservable.
- The equality B = C = D is one Gaussian integral at leading order; beyond it the models differ.
- Grid convergence: at the time of the review there was one grid (400 points); numerical damping of short waves could have imitated ultraviolet convergence. After the review a grid of 800 points (kernel, width, both ensembles) and a grid of 1600 points (threshold, mass law, echoes) were added: the threshold converges at second order, and $`N`$ on the grids of 400 and 800 points agrees to 0.002% (§4.3). The remark about short-wave noise in the ensemble remains valid and is stated in the same place.
- The edge law: the derivation is correct, the data are only compatible with it.

**The reviewer's ranking of the objections.** Serious: (1) the interpretation through A4 and the dependence of $`N`$ on the state; (2) the mean field is only a dimensional estimate; (3) B = C = D as a statement beyond leading order. Serious in the general case but not essential here: non-spherical modes (on a spherical background they are second order). Cosmetic: the choice of the positive-frequency coordinate (0.1% in $`N`$), the wording about the boundary of the chart of the phase space.

**Result of the review.** None of the errors found changes $`\sigma_p/p_*=N\ell_P/\sigma_{\rm pulse}`$ or the value of $`N`$. One real error in the code (a sign) and one unstated limitation of the method have been corrected and described. The statements about A4, about the equality of the models and about the mean field are leading semiclassical order; their extension beyond it is argued but not derived.

### 8.4. The strongest counterarguments (our own analysis)

| No. | Objection | Assessment and answer |
|---|---|---|
| 1 | "The result is trivial: the initial data have a quantum uncertainty, so the threshold is smeared; this is not quantum gravity." | Correct in essence, and the report says so directly: the effect is an ordinary semiclassical one, and the formalism of the paper adds nothing to it. The value is quantitative: the number $`N`$, convergence over modes, the scale $`L_q`$, the hierarchy "width ≫ shift", and the negative answer to hypothesis H2. |
| 2 | "The state is not determined by the dynamics; $`N`$ can be made anything." | Yes: $`N`$ is a characteristic of the pair "family of data + state". The vacuum value is a reference point for coherent states, for which there is a lower bound by shot noise; real ways of preparing the data add classical noise, which is much larger. Squeezing can make the threshold narrower; simple Gaussian squeezing has the optimum $`\varepsilon^{4/3}`$, but there is no state-independent bound. |
| 3 | "Assumption A4 (after the nonlinearity the outcome is classical) is not proved: particle creation in the rapidly changing geometry of the critical solution may be significant." | A dimensional estimate: the energy created in one e-fold at scale $`L`$ is of order $`\hbar/L`$ against the core mass $`\sim L/G`$, the ratio is $`\ell_P^2/L^2`$, the same counting as for the mean field ($`\varepsilon^2e^{2\tau}`$). It is small down to the Planck scale. There is no rigorous calculation (blocker B7). |
| 4 | "The coincidence B = C = D is taken on trust from the paper." | Yes. Only the part B = C was checked independently, on a toy model (difference $`\propto\hbar`$) and by the general argument of §3.8. We did not rederive the one-loop statement of the paper (D.11)–(D.12). |
| 5 | "The end-to-end ensemble checks (stages M and T) only check model B against itself." | Correct: they check the linear response and the normalization of the vacuum covariance against the full nonlinear classical evolution, not the quantum theory. There is no quantum calculation of collapse in GR here. |
| 6 | "For the vacuum everything may be different: there is no universal solution, and the basin boundary may be non-smooth (fractal)." | If A1 is violated, the width formula changes. This can be checked only numerically, by measuring the response of the threshold to several independent perturbations (linearity and additivity). This is part of V1b, which was not carried out. |
| 7 | "The vacuum on the cone is not the in-vacuum: on the initial cone $`2m/r\sim0.1`$, and the vertex truncates the data." | Taken into account as a systematic error: variants with positive frequencies in the affine parameter and in the advanced time (the geometric-optics image of the in-vacuum) change $`N`$ by 0.1%; the vertex term is bounded from above and is negligible. Rays with $`v<0`$ and their correlations with the data on the cone are discarded; for a shell at $`r_0=5\sigma`$ this is not essential, in the general case it is. |
| 8 | "Spherical symmetry excludes gravitons; the calculation has nothing to do with the subject of the paper." | Yes, and this is stated everywhere. The calculation calibrates the matter contribution and checks the general structure; on a spherical background the graviton contribution appears only at second order, and for the vacuum threshold it is not computed. |
| 9 | "The estimate for PBHs uses $`N`$ from a massless scalar and type II, while in the matter-dominated era the regime is different." | For the conclusion, $`N=O(1)`$ and smoothness of the boundary are enough; even with $`N`$ larger by ten orders of magnitude the correction remains negligible. No model of PBH formation was built here. |
| 10 | "Novelty is not proved." | The search is strong but not exhaustive; unindexed papers and oral results are possible. Before publication a repeated search and the opinion of specialists in critical collapse are needed. |

## 9. Recommendation

**STOP for the PBH line.** The effect is smaller than the uncertainties of the classical model by more than 40 orders of magnitude (§6); none of the amplification mechanisms found changes this conclusion. Classical numerical GR is sufficient for the tasks of the project; the quantum uncertainty of the initial data limits the meaningful precision of tuning to the threshold to $`\sim N\ell_P/L_0\sim10^{-25}`$, which is nine orders of magnitude finer than double precision.

**STOP for V1 in its original formulation.** The expensive vacuum calculation is not justified: the structure of the result is known from V0, there is no universal critical solution in the vacuum, and the number $`N`$ for the vacuum has the same order and the same unobservable size of the effect. The resources are $`5\cdot10^5`$–$`2\cdot10^7`$ CPU hours, with no open code available.

**PIVOT for the theoretical line**, if it is of interest in itself, in order of increasing cost:

1. *A short note "zero-point width of the threshold of critical collapse"* based on the material of §3–4: the formulas, the number $`N`$ for the Choptuik threshold, the end-to-end check with an ensemble. Before submission: an independent check of the derivations by a human, a repeated novelty search, pulses of a different shape, and a state prepared dynamically rather than specified on the cone. The cost is days of work on a CPU.
2. *A decisive test of hypothesis H2* (the difference of the formalism from the effective theory): find in the formalism of the paper an observable for which the term of order $`\hbar^2`$ in the Moyal product (C.9) or the contribution of the edge modes is not reproduced by a classical ensemble, and compute it on an exactly solvable background (for example, the variance of the reading of the "gravitational clock" (3.27) of a diamond in a weak field, with (5.12) taken into account). If there is no such observable, H2 is closed. The cost is analytical work, without HPC.
3. *The vacuum without V1:* come to an agreement with one of the groups that have vacuum calculations near the threshold (bamps, the Prague code, sphGR) about the tangent method: one additional run for each direction of the perturbation at a fixed amplitude, as in our method B; this gives the response kernel without repeated bisections. The cost is $`10^4`$ CPU hours per direction, with someone else's code.

Criterion for a return to GO: the appearance of a computable difference of D from C (item 2), or of a physical scenario in which the initial data are prepared with a relative precision better than $`N\ell_P/L_0`$.

**The minimal decisive experiment** is item 2: it is the only one able to confirm or refute the statement about new physics of the formalism, and it does not require computing resources.

### 9.1. Additional directions (briefly, outside the main test)

- *Correlators of the fluctuations of the area of a dynamical horizon.* The paper has a ready object, the two-point function of the second derivatives of the area of the horizon cross-sections (5.77b). A computable continuation is the variance of the area and mass of the first marginally trapped surface in near-critical collapse. At leading order it follows from §3.5: $`\mathrm{Var}(\ln M)=\gamma^2\,\mathrm{Var}(\ln C_0)`$, that is, the mass distribution is entirely set by the vacuum spread of the growing mode; corrections from graviton fluctuations of the horizon are of order $`(\ell_P/L_*)^2`$.
- *Spectra of area and mass.* The discreteness of the area of the corner of the diamond (5.40) was obtained under an imposed restriction on the clock reading and with an exponentially small distance between the levels; it does not imply discreteness of the mass of a real evaporating black hole.
- *Evaporation and correlations of the radiation.* Not considered; the problem of information conservation and the Page curve are outside the scope of this stage.

A concrete computable object for a possible next study is the mass distribution of the first trapped surface with the one-loop shift of the threshold taken into account; the necessary assumptions are A1–A4 and the renormalized $`\langle T_{ab}\rangle`$ on the critical background (blocker B7).

## 10. Answers to the five questions

**1. Can Chandrasekaran's formalism be used in a physically correct way for the problem of critical collapse, and in what region?**
Only partly. It is correct on the input null cone in a weak field (before the null generators focus), for specifying the reduced data, their brackets and a Gaussian state. It is incorrect or undefined in the strong-field region: the chart (3.26) loses validity at the turning points of the area along the null generators (in spherical symmetry, on a marginally trapped cut), the covering by diamonds depends on the solution, unitary dynamics for the real Hamiltonian is assumed, and there is no matter and no asymptotic region in 4D. The event "a trapped surface has formed" can be defined as a projector in the input algebra (§3.9), but this is a workaround, not an application of the formalism to the collapse itself.

**2. Was a controlled critical amplification of quantum fluctuations obtained before Planckian curvatures are reached? How much does it depend on the preparation of the state?**
There is no amplification relative to the distance to the threshold: the fluctuation and the offset grow in the same way. Something else was obtained: a controlled smearing of the threshold with a width of $`2.563\,N\ell_P/L_0`$ and, as a consequence, a loss of predictability of the outcome at the scale $`L_q\gg\ell_P`$, where the curvature is still $`(L_q/\ell_P)^2`$ times smaller than Planckian. The dependence on the state is direct: $`N\propto\sqrt{2\bar n+1}`$ for excited states; squeezing can make the threshold narrower (simple Gaussian squeezing down to $`\sim(\ell_P/L_0)^{4/3}`$, more elaborate states by more; there is no state-independent bound); the choice of another "natural" vacuum on the cone (the affine parameter or the advanced time instead of the areal radius) changes $`N`$ by 0.10%. For coherent states there is a lower bound by shot noise, $`\sigma_p/p_*\ge1/(2\sqrt{\bar N})`$.

**3. Is there a difference from standard EFT and from a classical statistical ensemble? Which statement exactly is new?**
At the computed order there are no differences: a classical ensemble with the Wigner covariance (B), the one-loop effective theory (C) and the formalism of the paper (D) give the same probability; in the toy model the exact quantum calculation differs from the ensemble by an amount of order $`\hbar`$. What is new (as far as the search shows) is quantitative: the width of the type II threshold through the response kernel with a computed $`N`$ and its relation to shot noise, the convergence criterion $`\gamma<1`$, the scale $`L_q`$, the non-analyticity in $`\hbar`$, the shift of the median through the conditional covariance. The coincidence of models B, C and D is a leading-order statement; it was not checked beyond leading order. No new physics of the formalism was found.

**4. Can the effect significantly change the PBH abundance in the chosen mass range?**
No. The upper bound on $`\Delta\beta/\beta=\Delta f_{\rm PBH}/f_{\rm PBH}`$ is from 5·10⁻⁵⁰ to 3·10⁻⁴⁴, depending on the mass and on the amplitude of the spectrum, for the power laws of the matter-dominated era; for a Gaussian tail (given for comparison) it is up to 10⁻⁴¹. Assumptions: the scale $`L_0`$ equals the Hubble radius at horizon entry; $`N`$ is of order one; the zero-point variance is added as an independent one (in fact it is already contained in the squeezed primordial state, so the estimate is too high); the one-loop shift is of order $`\varepsilon_0^2`$. The uncertainty of the estimate is one to two orders of magnitude, which does not affect the conclusion: the margin is more than forty orders of magnitude.

**5. Which next experiment with minimal cost is best able to confirm or refute the conclusion obtained?**
The analytical test of H2 (§9, item 2): find in the formalism of the paper an observable for which the correction of order $`\hbar^2`$ from the Moyal product or the contribution of the edge modes is not reproduced by a classical ensemble, and compute it on a weak-field diamond. Among the numerical ones: pulses of a different shape (not Gaussian shells) and a state prepared dynamically, for the number $`N`$ (hours of CPU time), and, if there are partners with a vacuum code, a tangent measurement of the response kernel for the vacuum threshold.
