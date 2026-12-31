# The cosmological constant in the model of arXiv:2612.30255: how close can one get to the observed value

Sergey Ivliev · 21 December 2026 · calculation done by Claude · status: exploratory, leading order, not peer reviewed. Section 3.7 refutes the first estimate for large N (section 3.4), which is kept as an example of an error.

**Question.** The De Luca–Silverstein–Torroba model ("A Frontier de Sitter model in M theory") gives Λ/M₄² ≈ 7×10⁻³⁵. The observed value is ≈ 10⁻¹²⁰. How close can one get to it without leaving the model?

**Answer.** 10⁻¹²⁰ is out of reach. A choice of fluxes gives ≈ 6×10⁻³⁹, but this is leading order and below the authors' own error. Above that error the value is ≈ 2×10⁻³⁵. Increasing the twist N does not help: quantization ties the twist to the tilt of the winding lattice, only N = 4, 8, 12, 16, 24 are allowed, and Λ grows in the process (section 3.7). The earlier estimate of ≈ 10⁻⁶² at N = 32 was a formal substitution and is wrong. The remaining ≈ 81 orders of magnitude require a landscape of vacua, which the model does not have.

## 1. Results

| Vacuum | Λ/M₄² | Status |
|---|---|---|
| Published, g = 79968 | 7.02×10⁻³⁵ | reproduced; margin 1008.5 ppm with an estimate of corrections ≤ 279 ppm |
| Same ladder, g = 79896 | 2.60×10⁻³⁵ | the last rung where the sign of Λ survives 279 ppm |
| Same ladder, g = 79864 | 4.42×10⁻³⁶ | below the estimate of corrections |
| Best rung above 279 ppm among 152 ladders | 1.97×10⁻³⁵ | n₁ = −42, g_eff = 72630; the estimate of corrections was not recomputed for this ladder (section 3.8) |
| Best over fluxes at N = 4 | 6.14×10⁻³⁹ | leading order; the estimate of corrections is 4000 times larger |
| N = 8 (tilt 2/3, n₂ = 4/3) | 1.9×10⁻³⁰ | leading order, lattice derived (section 3.7); worse than N = 4 |
| N = 12, 16, 24 | 7.6×10⁻²⁸, 2.3×10⁻²⁹, 3.0×10⁻²⁷ | the same; the bundle on the wall is not constructed |
| N = 32, 48 | — | no vacuum; other N are forbidden by quantization |
| Formally N = 8, 24, 32 (section 3.4) | 6.5×10⁻⁴⁴, 3.1×10⁻⁵⁸, 5.6×10⁻⁶² | **wrong**: the tilt and the fluxes are taken from N = 4 |
| Observed | ~10⁻¹²⁰ | |

The values for N > 4 are given at the same detuning of the flux g as in the paper, minimized over n₁.

The scaling law at fixed tilt, derived and checked numerically:

    Λ/M₄² ∝ ε · n₂¹⁴ · w⁷ · N⁻³⁰,      g* ∝ N⁴ / (n₂·√w)

Here ε = g_eff/g* − 1 is the relative detuning of the flux g from the critical value g*, at which the vacuum energy is zero; n₂ is one of the fluxes (the minimal value 2/3 is already used); w is the coefficient of the magnetic energy on the E8 wall (w = 1 in the paper); N is the twist of the nilmanifold (N = 4 in the paper).

The tilt does not stay fixed here: quantization ties it to N (section 3.7). If δ = |1 − tilt| is small, then Λ ∝ δ³¹, and δ = N·|h + m|/4, where h is the Chern–Simons invariant of the wall and m is an integer. Together:

    Λ/M₄² ∝ ε · N · |h + m|³¹ · n₂¹⁴ · w⁷

The gain N⁻³⁰ cancels exactly. The authors have |h + m| = 1/6, n₂ = 2/3 and w = 1, the smallest values allowed in this family.

## 2. The model: what exactly is computed

The quantity computed is the homogeneous leading-order potential from sections 2–4 of the paper. The fields are seven lengths X, Y, U, V, F, W, Z (in units of the 11-dimensional Planck length ℓ₁₁), three shifts dx, dy, dw and the amplitude β of the field on the wall, 11 in total.

    q  = (2π)³
    a  = N·F/(X·Y)                    curvature of the nilmanifold
    ℓ  = |c0|·q/(U·V·F·Z)             flux that cancels the charge of the OM5 planes; N·c0 = −32
    r1 = q·n1/(X·V·W·Z)
    r2 = q·n2/(Y·U·W·Z)
    r3 = q·(g_eff + 16β²)/(X·Y·F·Z)

    P  = (a − ℓ)²/4                               "square": curvature + flux + OM5 tension
       + ℓ²·(dx² + dy² + dw²)/4                   shifts
       + (r1 − ℓ·dw·dx)²/4 + (r2 + ℓ·dw·dy)²/4 + (r3 − ℓ·dx·dy)²/4      fluxes
       + w·(2q/Z)·[1/(3·(X·U)²) + (4β/(X·Y))²]    magnetic energy on the E8 wall
       − D(U, V, F, W, Z, dw)                     Casimir energy

    D  = C · Σ |A·n|⁻¹¹  over n ∈ (ℤ + ½)⁵,   C = 256·((2π)⁸/2)·Γ(11/2)/(2·π^(11/2))
    A  = diag(U, V, F, W, Z) with the addition A[f,s] = −(5/6)·F + dw·W        ("tilt" 5/6)

    M₄² = 2·Vol₇/(2π)⁸,  Vol₇ = X·Y·U·V·F·W·Z/16
    Λ/M₄² = V/M₄⁴ = P/M₄²;   the quantity minimized is P/Vol₇

The sum D is computed by the Ewald method (Mellin splitting and Poisson resummation), and the gradient is analytic. "ppm" everywhere means millionths of the Casimir scale D at the given point.

In the published vacuum the three positive terms (flux n₂, flux g, wall) give ≈ 1/3 of D each; the residual is positive and equals 1008.5 ppm. This is Λ.

**The flux lattice** (notes `Sector.md`, `Exact.md` of the authors' repository). Six integer fluxes p₁, p₂, p₁′, p₂′, g, p₃′ change in independent steps of 8; p_i ≡ 4, p_i′ ≡ −4, g ≡ 0 (mod 8), p₃′ = 20/3. Three combinations enter the homogeneous potential:

    n_i = p_i + 5·p_i′/6  ∈  2/3 + (4/3)·ℤ,        g_eff = g + p₁′·p₂′/c0

The published set: (p₁, p₂, p₁′, p₂′, p₃′, g) = (4, 4, −4, −4, 20/3, 79968), that is n₁ = n₂ = 2/3, g_eff = 79966.

**The ladder.** At fixed n₁, n₂ the vacuum energy near zero is linear in g. The step g → g + 8 shifts Λ/M₄² by ≈ 5.6×10⁻³⁶. Below g* the vacuum is anti-de Sitter; above g* it is de Sitter, until the minimum disappears at the upper boundary of the window.

## 3. Steps of the calculation

### 3.1. Reproduction (`s1_reproduce.py`)

The potential was implemented independently, from the formulas; the authors' code was not run.

- Λ/M₄² = 7.0187996348622×10⁻³⁵ against the published 7.0187996348635×10⁻³⁵ (difference 2×10⁻¹³).
- The seven lengths agree to better than 10⁻⁹; the three lowest eigenvalues of the Hessian divided by the energy: 16.269369, 109.311553, 852.721392.
- Scales: 1/(ℓ₁₁M₄) = 5.1924×10⁻⁸, k_x/M₄ = 1.9392×10⁻¹³, H/M₄ = 4.8369×10⁻¹⁸. In GeV: M₁₁ ≈ 1.26×10¹¹, the lightest KK mode k_x ≈ 4.7×10⁵.
- The Ewald sum agrees with the direct sum over windings (cutoff R = 2000) to 8×10⁻⁸, which is the tail of the direct sum; the analytic gradient agrees with finite differences to 10⁻¹⁰.

### 3.2. The ladder in g (`s2_ladder.py`)

| g | Λ/M₄² | net, ppm | sign survives 279 ppm |
|---|---|---|---|
| 79968 (paper) | 7.02×10⁻³⁵ | 1008.5 | yes |
| 79936 | 5.13×10⁻³⁵ | 695.8 | yes |
| 79912 | 3.63×10⁻³⁵ | 473.2 | yes (and above the tolerance of 405 ppm) |
| 79896 | 2.60×10⁻³⁵ | 329.7 | yes |
| 79888 | 2.07×10⁻³⁵ | 259.3 | no |
| 79864 | 4.42×10⁻³⁶ | 53.4 | no |
| 79856 | −1.15×10⁻³⁶ | −13.7 | AdS |

The values at g = 79864 and 79856 and the steps 4.55×10⁻³⁶ (from 79968 to 79976) and 5.57×10⁻³⁶ (from 79856 to 79864) agree with the authors' numbers. The critical flux: g* = 79857.64; it corresponds to g_eff* = 79855.643 (in section 3.5, g* means g_eff*). The de Sitter window: g_eff from 79855.6 to ≈ 80204 (ratio 1.0044), 43 rungs; at the upper boundary Λ/M₄² ≈ 1.7×10⁻³⁴.

Conclusion: staying within the authors' own estimate of corrections, Λ can be reduced only by a factor of 2–3.

### 3.3. Scan over fluxes at N = 4 (`s3_flux_scan.py`)

The scan covers n₁ = 2/3 + 4m₁/3 with m₁ from −76 to 75 (n₁ from −100.7 to +100.7), n₂ = 2/3; 152 ladders in total. The transformation (n₁, n₂) → (−n₁, −n₂) is an exact symmetry of the potential, so n₂ = −2/3 gives no new values. Values |n₂| > 2/3 raise the energy scale as n₂¹⁴ and were not considered. For each ladder the critical flux g*(n₁) and the lowest allowed rung above it were found.

All 152 lowest rungs are stable minima in the 11 fields. The step of the ladders: median 5.4×10⁻³⁶, from 4.8×10⁻³⁶ to 1.25×10⁻³⁵. For 27 ladders the lowest rung is below 10⁻³⁶, for two it is below 10⁻³⁷.

| n₁ | (p₁, p₁′, p₂, p₂′) | g | g_eff | Λ/M₄² | net, ppm |
|---|---|---|---|---|---|
| −202/3 | (−84, 20, 4, −4) | 64456 | 64466 | 6.14×10⁻³⁹ | 0.069 |
| −54 | (−44, −12, 4, −4) | 68912 | 68906 | 7.43×10⁻³⁸ | 0.97 |
| +22/3 | (4, 4, 4, −4) | 79584 | 79586 | 1.03×10⁻³⁷ | 1.25 |
| +254/3 | (68, 20, 4, −4) | 58400 | 58410 | 1.70×10⁻³⁷ | 1.40 |
| +130/3 | (60, −20, 4, −4) | 72216 | 72206 | 1.81×10⁻³⁷ | 2.49 |
| +70 | (60, 12, 4, −4) | 63544 | 63550 | 1.89×10⁻³⁷ | 2.05 |
| −62 | (−52, −12, 4, −4) | 66280 | 66274 | 1.94×10⁻³⁷ | 2.34 |
| +134/3 | (28, 20, 4, −4) | 71800 | 71810 | 1.97×10⁻³⁷ | 2.70 |

The minimum expected from statistics is the step divided by the number of ladders, ≈ 3.6×10⁻³⁸; the 6×10⁻³⁹ that was found is luck within the spread. Extending the scan in n₁ is almost useless: beyond |n₁| ≈ 100 the step of the ladders grows fast (2.5×10⁻³⁵ at n₁ ≈ 121, 6×10⁻³⁴ at n₁ ≈ 179, 3×10⁻³¹ at n₁ = 234). This was checked by running `python3 s3_flux_scan.py --mmax 140`: 282 ladders up to |n₁| = 187, all stable, the three best candidates are the same.

### 3.4. Scaling with the twist N (`s4_twist.py`): formal, refuted by section 3.7

**This calculation does not describe allowed vacua.** Only N and c0 change here, while the tilt, the fluxes and the wall are taken from N = 4. Such a set of data is forbidden by quantization at any N > 4 (section 3.7). The section is kept as a check of the similarity laws of the potential.

The stiff direction of the potential fixes a = ℓ, that is X·Y = N²·F²·U·V·Z/(32q). After the ratio X/Y is eliminated, what remains is a potential in the common scale λ of the small lengths:

    V ∝ (n₂·√w/N²)·λ^(−19.5) − B·λ^(−21) + (g/N²)²·λ^(−24)        (wall and flux n₂; Casimir; flux g)

The substitution λ → λ·(N²/(n₂√w))^(2/3) together with g → g·N⁴/(n₂√w) maps this family to itself. Hence the small lengths ∝ N^(4/3), X ∝ N^(16/3), Y ∝ N^(10/3), 1/(ℓ₁₁M₄) ∝ N^(−23/3), k_x/M₄ ∝ N⁻¹³ and Λ/M₄² ∝ ε·n₂¹⁴·w⁷·N⁻³⁰.

Numerical check, at the same detuning ε = 1.382×10⁻³ as in the paper:

| N | c0 | g* | Λ/M₄² | M₁₁, GeV | k_x, GeV |
|---|---|---|---|---|---|
| 4 | −8 | 7.99×10⁴ | 7.02×10⁻³⁵ | 1.26×10¹¹ | 4.7×10⁵ |
| 8 | −4 | 1.28×10⁶ | 6.48×10⁻⁴⁴ | 6.2×10⁸ | 58 |
| 12 | −8/3 | 6.46×10⁶ | 3.38×10⁻⁴⁹ | 2.8×10⁷ | 0.30 |
| 16 | −2 | 2.04×10⁷ | 6.03×10⁻⁵³ | 3.1×10⁶ | 7.0×10⁻³ |
| 20 | −8/5 | 4.99×10⁷ | 7.46×10⁻⁵⁶ | 5.5×10⁵ | 3.9×10⁻⁴ |
| 24 | −4/3 | 1.03×10⁸ | 3.14×10⁻⁵⁸ | 1.4×10⁵ | 3.6×10⁻⁵ |
| 28 | −8/7 | 1.92×10⁸ | 3.08×10⁻⁶⁰ | 4.2×10⁴ | 4.9×10⁻⁶ |
| 32 | −1 | 3.27×10⁸ | 5.61×10⁻⁶² | 1.5×10⁴ | 8.6×10⁻⁷ |
| 48 | −2/3 | 1.65×10⁹ | 2.93×10⁻⁶⁷ | 6.7×10² | 4.4×10⁻⁹ |
| 64 | −1/2 | 5.23×10⁹ | 5.22×10⁻⁷¹ | 74 | 1.0×10⁻¹⁰ |
| 96 | −1/3 | 2.65×10¹⁰ | 2.72×10⁻⁷⁶ | 3.3 | 5.4×10⁻¹³ |

Measured exponents between N = 4 and N = 96: −30.003 (Λ), 4.000 (g*), −7.667 (M₁₁), −13.001 (k_x), 5.334 (X), 3.333 (Y), 1.334 (small lengths).

Formally, to obtain 10⁻¹²⁰ by scaling alone at the same detuning, one needs N ≈ 2900. Then M₁₁ ≈ 0.015 eV, k_x ≈ 3×10⁻³² GeV, and the size of the X dimension is ≈ 4×10¹⁶ m, that is about 4.4 light years. Such an N is forbidden by quantization: only N ≤ 24 are allowed (section 3.7).

**Why the table must not be read as a result.** This is a formal substitution of N and c0 = −32/N into the potential for N = 4. The tilt −p₃′/c0 is left equal to 5/6, but quantization gives 1 − tilt = −N(h + m)/4: at N = 8 the tilt is 2/3, at N = 12 it is 1/2, at N = 24 it is 0. The minimal n₂ also grows: 4/3, 2 and 4. The real dependence Λ(N) is in section 3.7.

### 3.5. Sensitivity (`s5_sensitivity.py`)

Everything is at N = 4 and the same detuning ε.

- Flux n₂: 2/3 → 2 multiplies Λ by 5.2×10⁶ (exponent 14.08); 2/3 → 10/3, by 8.3×10⁹.
- Coefficient of the wall energy w: 1 → 0.5 multiplies Λ by 7.8×10⁻³ (exponent 7.01); 1 → 0.25, by 6.1×10⁻⁵.
- Tilt of the winding lattice: 5/6 → 0.80 (−4.0%) multiplies Λ by 287, and g* falls from 79856 to 32119.

| tilt | g* | Λ/M₄² |
|---|---|---|
| 0.8333 | 79856 | 7.02×10⁻³⁵ |
| 0.830 | 72333 | 1.30×10⁻³⁴ |
| 0.823 | 59126 | 4.54×10⁻³⁴ |
| 0.812 | 43749 | 2.95×10⁻³³ |
| 0.800 | 32119 | 2.01×10⁻³² |

Conclusion: Λ is very sensitive to the tilt (at small δ = 1 − tilt, Λ ∝ δ³¹) and to the wall energy. This is why the formal extrapolation of section 3.4 is wrong: the tilt and the wall are determined by quantization (section 3.7). At N = 4 the tilt is fixed by the fluxes (5/6 = −p₃′/c0); it is not a free parameter.

### 3.6. Check of the best candidate (`s6_verify_best.py`)

The candidate: (p₁, p₂, p₁′, p₂′, p₃′, g) = (−84, 4, 20, −4, 20/3, 64456); n₁ = −202/3, n₂ = 2/3, g_eff = 64466.

- Λ/M₄² = 6.14498×10⁻³⁹ with four different settings of the Ewald sum; the spread is 2×10⁻⁸.
- All 11 eigenvalues of the Hessian are positive: from 0.018 to 2.1×10⁴ in units of D.
- The lengths (X, Y, U, V, F, W, Z) = (1.816×10⁶, 6731.6, 176.9, 128.9, 1174.4, 107.2, 192.8); k_x/H = 4.1×10⁶; M₁₁ ≈ 1.3×10¹¹ GeV.
- The symmetric partner (−n₁, −n₂) gives the same energy.
- The authors' estimate of corrections (279 ppm of D) at this point equals 2.5×10⁻³⁵, which is 4035 times larger than the value itself.

### 3.7. The real model for N > 4 (`s7_twist_lattice.py`, `s8_twist_table.py`, `s9_verify_twist.py`, `s11_wall_orientation.py`)

The paper defines the maps A_N, B_N, Ω for any N = 4k (k = N/4) and the Gauss law N·c0 = −32. The Hořava–Witten condition: the flux G₄/q through a cycle at the wall equals the Chern–Simons invariant of the E8 bundle modulo 1. Applying these data to N > 4 gives three constraints. This derivation is original to this note; the paper does not have it for N > 4.

1. **Twist.** On the torus (u, v, t) the invariant equals c0/4 = −2/k modulo 1, or modulo 1/2 if there are additional discrete holonomies on the OM5 links. For flat E8 connections on a three-dimensional torus the invariant equals j/n with n ≤ 6 (Borel–Friedman–Morgan). The magnetic flux on the wall needs continuous moduli, and these exist only at n ≤ 4: the ranks are 8, 4, 2, 1, 0, 0 for n = 1…6. What remains is N = 4, 8, 12, 16, 24, 32, and with additional holonomies also 48.
2. **Tilt.** On the small cycle at the cone (c0 + p₃′)/8 = h + m, where h is an invariant of order at most 6 and m is an integer. Hence 1 − tilt = −k(h + m). The Casimir sum depends on the tilt modulo 2 and up to sign, that is on δ, the distance from the number k(h + m) to the nearest even number. The smallest nonzero |h + m| is 1/6, and this is what the authors chose (p₃′ = 20/3).
3. **Fluxes and the wall.** If the flux shifts are multiples of 4, as at N = 4, the smallest |n₂| equals 4 divided by the denominator of the tilt: 2/3 at N = 4, 4/3 at N = 8, 2 at N = 12, 4 at N = 24. The energy of the flux on the wall for a triple of order n is not less than w = 3/n; the authors have n = 3 and w = 1.

Numerically, at small δ one gets Λ ∝ δ³¹ and F ∝ 1/δ (measured from δ = 1/6 to 1/20). Together with N⁻³⁰ this gives Λ ∝ ε·N·|h + m|³¹·n₂¹⁴·w⁷. Check: from N = 4 to N = 8 the law predicts a factor of 3.28×10⁴, the calculation gives 3.29×10⁴.

The extreme values of δ:

- **δ = 0: no vacuum.** A vacuum needs −∂lnD/∂lnF ≥ 2, while the Casimir sum gives at most 1 (checked on 4000 random lattice shapes). This is why N = 32 and N = 48 drop out: they have no other δ.
- **δ = 1: only at large n₁.** The flux n₁ must give at least a third of the sum of the energies of n₁ and the wall. At δ > 0.35 and small n₁ the vacuum with zero energy disappears in a fold: the lowest eigenvalue of the Hessian goes to zero.

For each N the best allowed sector is shown. The detuning is ε = 1.382×10⁻³, as in the paper, and the minimum is taken over n₁ (`out/twist_true.csv`, all sectors in `out/twist_sectors.csv`).

| N | c0 | tilt | δ | min. n₂ | w | Λ/M₄² | formal, section 3.4 | M₁₁, GeV |
|---|---|---|---|---|---|---|---|---|
| 4 | −8 | 5/6 | 1/6 | 2/3 | 1 | 5.9×10⁻³⁵ | 7.0×10⁻³⁵ | 1.3×10¹¹ |
| 4, odd m | −8 | 1/6 | 5/6 | 2/3 | 1 | 2.9×10⁻²⁷ | — | 1.2×10¹³ |
| 8 | −4 | 2/3 | 1/3 | 4/3 | 1 | 1.9×10⁻³⁰ | 6.5×10⁻⁴⁴ | 1.8×10¹² |
| 12 | −8/3 | 1/2 | 1/2 | 2 | 1 | 7.6×10⁻²⁸ | 3.4×10⁻⁴⁹ | 8.4×10¹² |
| 16 | −2 | 1/3 | 2/3 | 4/3 | 1 | 2.3×10⁻²⁹ * | 6.1×10⁻⁵³ | 4.4×10¹² |
| 24 | −4/3 | 0 | 1 | 4 | 1 | 3.0×10⁻²⁷ | 3.2×10⁻⁵⁸ | 1.2×10¹³ |
| 32, 48 | −1, −2/3 | — | 0 | — | — | no vacuum | 5.6×10⁻⁶², 2.9×10⁻⁶⁷ | — |

\* Requires an additional discrete holonomy at the OM5. Without it the best sector at N = 16 gives 9.9×10⁻²¹.

**Checks.**

- The Casimir sum was computed in a second way, through theta functions. It differs from the Ewald sum by 4×10⁻¹³.
- The full 11-field model at quantized n₁ and n₂ confirms all sectors of the table that have a vacuum (`out/twist_full.csv`): all 11 eigenvalues are positive, and g* differs from the simplified solver by 0.2–1.7%.
- A second search with other starting points, including very short W, found no lower branches for any δ.
- Flux on the wall along x–v and x–s gives a larger Λ than the authors' x–u in all ten sectors, at N = 4 by factors of 24 and 55 (`out/wall_orientation.csv`).
- The maps A, B and the half-integer shifts at both cones were checked in exact fractions for N = 4…240. The ranks of the E8 triples were obtained from the Dynkin labels and checked with the identity Σ(rank + 1) = 30.

**Not established.**

- For N = 12, 16, 24 the bundle on the wall is not constructed; it is only shown that the necessary conditions do not forbid it. For N = 8 the gluing table of the paper goes through without changes, but the full C-field is not constructed either.
- The flux shifts for N > 4 are assumed to be multiples of 4, as at N = 4.
- The family is fixed: one E8 wall, four OM5, factors A, B, P, Ω. One mobile M5-brane reduces |N·c0| from 32 to 16 and, by the similarity law, increases Λ; other factors were not considered.

### 3.8. The sign of Λ above the estimate of corrections over all ladders (`s10_sign_safe.py`)

For each of the 152 ladders at N = 4 the lowest rung was found at which the residual exceeds the threshold (`out/sign_safe.csv`).

| Threshold | Published ladder | Best of 152 |
|---|---|---|
| 279 ppm | 2.60×10⁻³⁵ (g_eff = 79894, 330 ppm) | 1.97×10⁻³⁵ (n₁ = −42, (p₁, p₁′) = (−52, 12), g_eff = 72630, 286 ppm) |
| 405 ppm | 3.63×10⁻³⁵ (g_eff = 79910, 473 ppm) | 2.74×10⁻³⁵ (n₁ = 98/3, (p₁, p₁′) = (36, −4), g_eff = 75198, 406 ppm) |

The gain of about 24% is conditional: the authors estimated the corrections only for |n₁| ≤ 2/3.

### 3.9. Statistics of the lowest rungs (part of `s9_verify_twist.py`)

The position of g* between neighbouring rungs over the 152 ladders is uniform: the Kolmogorov–Smirnov distance is 0.061 with a threshold of 0.110 at the 5% level. The density of vacua at Λ = 0 is 2.6×10³⁷ per unit of Λ/M₄². Hence the expected minimum is 3.9×10⁻³⁸; the 6.1×10⁻³⁹ that was found is luck with a probability of 15%. For one vacuum below 10⁻¹²⁰ with such a step, ≈ 6×10⁸⁴ ladders are needed (`out/twist_checks.json`).

## 4. Three barriers on the way to 10⁻¹²⁰

1. **Control.** The authors' estimate of the neglected corrections is up to 279 ppm of the Casimir scale, which is ≈ ±2×10⁻³⁵ in Λ/M₄² (27.7% of the energy of the published vacuum). Everything below this is a leading-order candidate: the sign and the size of its Λ are not established. The smallest Λ above this estimate is 1.97×10⁻³⁵, and even that is conditional (section 3.8). To present a specific vacuum with 10⁻¹²⁰, the potential has to be known 85 orders of magnitude more precisely.
2. **Scale.** The twist is not a lever. Only N = 4, 8, 12, 16, 24 are allowed, and for every N > 4 Λ is larger than for N = 4 (section 3.7). The authors' tilt, wall energy and n₂ are already minimal in this family, and their orientation of the flux on the wall is the best of those checked.
3. **Cancellation.** ≈ 81 orders of magnitude remain (from 6×10⁻³⁹ to 10⁻¹²⁰), and they can be obtained only by a fine cancellation of contributions. At N = 4 the step of the ladder is ≈ 5×10⁻³⁶, and one vacuum below 10⁻¹²⁰ needs ≈ 6×10⁸⁴ ladders, with 152 available (section 3.9). The model has six integer fluxes; the Bousso–Polchinski mechanism needs hundreds of independent fluxes.

## 5. What is established and what is not

Established and reproduced by running the code:

- the independent implementation of the potential agrees with the authors' published numbers;
- the leading-order values of Λ for 152 flux ladders at N = 4;
- the scaling exponents of the leading potential in N, n₂, w and the tilt;
- with the derived lattice only N = 4, 8, 12, 16, 24 are allowed, for every N > 4 Λ is larger than for N = 4, and the authors' sector gives the smallest scale of Λ among those checked (section 3.7);
- an odd m at N = 4 (tilt 1/6, δ = 5/6) gives Λ ≈ 3×10⁻²⁷, 10⁷–10⁸ times larger than the even m chosen by the authors.

Not established:

- KK stability and the budget of corrections for any vacua other than the published one (section 5 of the paper checks only |n₁| ≤ 2/3 and g_eff from 79964 to 79972);
- the constraints of section 3.7 were derived by us, and no specialist has checked them;
- the existence of the bundle on the wall and of the full C-field for N = 8…24: only the necessary conditions were checked;
- bundles on the wall outside the classification of flat E8 triples, and geometries outside the family A, B, P, Ω;
- the reference paper itself is a preprint (v1 of 18 December 2026); its conclusions are conditional and not peer reviewed.

## 6. What to do next

1. **Check of the derivation in section 3.7.** This is the main result: it closes the path to a small Λ through large N. It needs a specialist in M-theory or a comparison with the authors' data (`Sector.md`, `Exact.md` of the repository). Criterion: a confirmation or a counterexample, that is an allowed sector with N > 4 and Λ below 6×10⁻³⁵ at ε = 1.4×10⁻³.
2. **Budget of corrections away from the reference point.** Repeat the estimate of section 5.5 of the paper for the ladder n₁ = −42 (g_eff = 72630, 286 ppm) and the five best candidates of step 3. Criterion: a table "net against budget". This is the only path found to lower Λ with a robust sign, and by no more than ≈ 25%.
3. **KK stability of the candidates.** For sets with large p₁′ a dependence on p_i′ remains beyond n_i and g_eff (`Sector.md` of the repository, section "Where dependence can survive").
4. **Statistics over the whole window.** At present only the lowest rungs are included. Count all de Sitter rungs in the window (≈ 43 per ladder) and build the distribution of Λ.
5. **Another geometry.** 10⁻¹²⁰ needs hundreds of independent fluxes. This is outside the present model: look for families of compactifications that have many of them.

## 7. Sources and versions

- Paper: G. B. De Luca, E. Silverstein, G. Torroba, "A Frontier de Sitter model in M theory", arXiv:2612.30255v1, 18 December 2026. https://arxiv.org/abs/2612.30255
- The authors' repository: https://github.com/gbdl/ds-frontier, commit 17e778f1a80e3e3f0ec495c77283360f00e2feb4 (21 December 2026), MIT licence. The formulas of the potential, the flux quantization rules and the numbers for comparison were taken from there. The authors' code is not included in the package and was not run.
- The numbers 279 ppm and 405 ppm are the estimate of corrections and the tolerance from section 5.5 of the paper.
- The calculation was done on 21 December 2026: Python 3.13.18, numpy 2.5.3, scipy 1.18.1, two cores; the full run took about 5 minutes.
- Classification of flat E8 connections on a three-dimensional torus: A. Borel, R. Friedman, J. W. Morgan, "Almost commuting elements in compact Lie groups", https://arxiv.org/abs/math/9907007 (the paper itself was not reread; the ranks were checked from the Dynkin labels).
- Steps 7–11 were done on 21 December 2026: Python 3.14.6, numpy 2.5.5, scipy 1.18.1, 10 cores; on 10 cores they took about 2.5 minutes.
