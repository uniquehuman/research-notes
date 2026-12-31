## V0-1. Synthetic flow with a saddle (not general relativity)

- threshold $`p_*`$ = -0.0410108921; exponent from the departure time: 0.37400 (expected $`1/\kappa`$ = 0.37400)
- sensitivity $`v/a`$ from finite differences: [0.958, 0.2341, -0.0478]; from the analytic second-order surface: [0.957, 0.2391, -0.0478]
- $`\sigma_p`$ = 0.00565; shift of the median -2.99·10⁻⁵, shift of the mean -7.66·10⁻⁵ (in units of $`p`$)

| $`(p-p_*)/\sigma_p`$ | direct integration of the ensemble | $`\Phi`$ (linear) | with the shift of the median |
|---|---|---|---|
| -2.0 | 0.0227 ± 0.0024 | 0.0228 | 0.0249 |
| -1.0 | 0.1595 ± 0.0058 | 0.1587 | 0.1620 |
| -0.5 | 0.3113 ± 0.0073 | 0.3085 | 0.3111 |
| +0.0 | 0.5050 ± 0.0079 | 0.5000 | 0.5021 |
| +0.5 | 0.6930 ± 0.0073 | 0.6915 | 0.6940 |
| +1.0 | 0.8450 ± 0.0057 | 0.8413 | 0.8446 |
| +2.0 | 0.9825 ± 0.0021 | 0.9772 | 0.9792 |

## V0-2. Shift of the mean and shift of the median (Monte Carlo, dimension 6)

- $`\sigma_G`$ = 0.04352; formula: mean +1.791·10⁻³, median +2.782·10⁻³
- Monte Carlo (4·10⁶ samples): mean +1.803·10⁻³, median +2.789·10⁻³ ± 2.7·10⁻⁵

| $`\bar G/\sigma_G`$ | Monte Carlo | linear | with the shift of the mean | with the shift of the median | full first order (shift of the median and asymmetry) |
|---|---|---|---|---|---|
| -1.50 | 0.06924 ± 0.00013 | 0.06681 | 0.07230 | 0.07549 | 0.06847 |
| -0.75 | 0.24342 ± 0.00021 | 0.22663 | 0.23921 | 0.24633 | 0.24231 |
| +0.00 | 0.52530 ± 0.00025 | 0.50000 | 0.51641 | 0.52549 | 0.52549 |
| +0.75 | 0.78718 ± 0.00020 | 0.77337 | 0.78557 | 0.79216 | 0.78847 |
| +1.50 | 0.93401 ± 0.00012 | 0.93319 | 0.93836 | 0.94108 | 0.93482 |

## V0-3. Optimum of simple Gaussian squeezing (not a bound)

- $`\sigma_0`$ = 0.001, $`b_{UU}`$ = 0.8: minimum of the spread in this family 1.1370·10⁻⁴ = 0.1137 $`\sigma_0`$ at $`r`$ = 2.377; Monte Carlo: minimum over the grid of $`r`$ with step 0.25: 1.1676·10⁻⁴

## V0-4. Quantum toy model (one degree of freedom, not gravity)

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

## C-1. Check of the solver (scalar field, null cones)

| grid | $`p_*`$ | $`\gamma`$ from masses | $`\gamma`$ from $`\max\lvert h_1\rvert`$ | modulation period | $`\Delta`$ | $`\max 2m/r`$ (subcrit.) |
|---|---|---|---|---|---|---|
| 400 | 0.0469416355753 | 0.3738 ± 0.0050 | 0.3743 ± 0.0064 | 4.71 / 4.58 | 3.335 ± 0.111 | 0.533 |
| 800 | 0.0469409448512 | 0.3737 ± 0.0050 | 0.3744 ± 0.0064 | 4.72 / 4.59 | 3.336 ± 0.111 | 0.533 |
| 1600 | 0.0469407842901 | 0.3736 ± 0.0050 | 0.3744 ± 0.0064 | 4.71 / 4.59 | 3.336 ± 0.111 | 0.533 |

Reference: $`\gamma`$ = 0.374, $`\Delta`$ = 3.4453, modulation period $`\Delta/2\gamma`$ = 4.61.
Convergence of the threshold: the differences between the grids 400→800 and 800→1600 are +6.907·10⁻⁷ and +1.606·10⁻⁷; observed order 2.10; Richardson extrapolation (second order) $`p_*`$ = 0.0469407308.

## C-1b. Robustness of the threshold to the parameters of the calculation

| what was changed | points | $`p_*`$ | relative difference from the reference |
|---|---|---|---|
| horizon criterion $`2m/r>0.80`$ instead of 0.90 | 400 | 0.0469416355755 | +3.0·10⁻¹² |
| horizon criterion $`2m/r>0.95`$ instead of 0.90 | 400 | 0.0469416355755 | +3.0·10⁻¹² |
| outer boundary $`12\sigma`$ instead of $`10\sigma`$, grid step as for 400 points | 480 | 0.0469415130534 | -2.6·10⁻⁶ |
| outer boundary $`12\sigma`$ instead of $`10\sigma`$, grid step as for 800 points | 960 | 0.0469409161326 | -6.1·10⁻⁷ |

## C-2. Coefficient of the threshold width

| grid | basis step $`s`$ | $`N`$ (positive frequencies in the areal radius) | $`N`$ (the same, bumps not truncated at the vertex) | $`N`$ (in the affine parameter) | $`N`$ (in the advanced time) | $`k_{1/2}\sigma`$ | $`k_{99}\sigma`$ |
|---|---|---|---|---|---|---|---|
| 400 | 0.4 | 0.8979 | 0.8982 | 0.8987 | 0.8988 | 2.51 | 4.5 |
| 400 | 0.2 | 0.8980 | 0.8983 | 0.8988 | 0.8989 | 2.51 | 4.5 |
| 400 | 0.1 | 0.8980 | 0.8983 | 0.8988 | 0.8989 | 2.51 | 4.5 |
| 800 | 0.2 | 0.8981 | 0.8983 | 0.8989 | 0.8990 | 2.51 | 4.5 |

## C-2b. Exact identities for the response kernel

| grid | basis step $`s`$ | $`\int K h_1dr`$ (exactly $`-1`$) | $`\int K\,r h_1'dr`$ (exactly 0) | scale of the terms | $`\int K\,\partial_uh\,dr`$ (exactly 0) | scale of the terms | $`K(0)/\max\lvert K\rvert`$, linear extrapolation |
|---|---|---|---|---|---|---|---|
| 400 | 0.1 | -1.00010 | -2.6·10⁻⁴ | 6.38 | -5.2·10⁻¹⁰ | 2.9·10⁻² | -7.1·10⁻⁴ |
| 400 | 0.2 | -1.00010 | -2.6·10⁻⁴ | 6.38 | -2.5·10⁻⁸ | 2.9·10⁻² | -9.0·10⁻⁴ |
| 400 | 0.4 | -1.00009 | -3.4·10⁻⁴ | 6.41 | -3.9·10⁻⁷ | 3.0·10⁻² | — |
| 800 | 0.2 | -1.00010 | -3.2·10⁻⁴ | 6.38 | -1.8·10⁻⁷ | 2.9·10⁻² | -9.0·10⁻⁴ |

## C-2c. Lower bound by shot noise

- $`J=\int_0^\infty\lvert\tilde h_1\rvert^2dk/k`$ = 80.110 $`\sigma^2`$; number of quanta in the pulse at the threshold $`\bar N=4p_*^2J/\ell_P^2`$ = 0.706 $`(\sigma_{\rm pulse}/\ell_P)^2`$
- lower bound: $`\sigma_p/p_*\ge1/(2\sqrt{\bar N})`$, that is, $`N\ge`$ 0.595
- measured: $`N`$ = 0.898; ratio to the lower bound 1.51

## C-3b. Sensitivity of $`N`$ to the inaccuracy of method B near the edge

| grid | $`N`$ from the curve | $`N`$ after rescaling the responses at $`r>6.5\sigma`$ by the ratios bisection / curve | relative change |
|---|---|---|---|
| 400 | 0.8983 | 0.8980 | -2.9·10⁻⁴ |
| 800 | 0.8983 | 0.8980 | -3.6·10⁻⁴ |

## C-3. Response kernel: bisection (method A) against the calibration curve (method B)

| grid | center of the bump | $`K_j`$ by bisection | $`K_j`$ from the curve | relative difference |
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

## C-4. End-to-end check with an ensemble with vacuum noise

| grid | $`k_{\max}\sigma`$ | samples | spread of $`p_*/p_*`$ (measured) | predicted by the linear response | ratio | mean offset | skewness | Shapiro–Wilk $`p`$ |
|---|---|---|---|---|---|---|---|---|
| 400 | 6 | 240 | 4.607·10⁻⁶ ± 2.1·10⁻⁷ | 4.917·10⁻⁶ | 0.937 ± 0.043 | -1.8·10⁻⁷ ± 3·10⁻⁷ | -0.09 | 0.63 |
| 400 | 12 | 240 | 4.938·10⁻⁶ ± 2.3·10⁻⁷ | 4.920·10⁻⁶ | 1.004 ± 0.046 | +2.6·10⁻⁸ ± 3·10⁻⁷ | +0.36 | 0.03 |
| 400 | 24 | 240 | 4.931·10⁻⁶ ± 2.3·10⁻⁷ | 4.920·10⁻⁶ | 1.002 ± 0.046 | +2.0·10⁻⁷ ± 3·10⁻⁷ | +0.36 | 0.13 |
| 800 | 12 | 160 | 4.961·10⁻⁶ ± 2.8·10⁻⁷ | 4.920·10⁻⁶ | 1.008 ± 0.057 | -9.3·10⁻⁸ ± 4·10⁻⁷ | -0.02 | 0.87 |

## C-4b. Ensemble exactly at the classical threshold ($`p=p_*`$)

| grid | $`\ell_P/\sigma`$ | realizations | collapses (fraction) | predicted from the kernel for the same realizations | $`\langle M\rangle/\sigma`$ (measured) | predicted: Gaussian mean | ratio | predicted for the same realizations | ratio |
|---|---|---|---|---|---|---|---|---|---|
| 400 | 10⁻³ | 200 | 101 (0.505 ± 0.035) | 99 | 2.756·10⁻² ± 2.1·10⁻³ | 2.545·10⁻² | 1.08 | 2.680·10⁻² | 1.028 |
| 400 | 10⁻⁴ | 200 | 102 (0.510 ± 0.035) | 102 | 1.115·10⁻² ± 8.7·10⁻⁴ | 1.056·10⁻² | 1.06 | 1.096·10⁻² | 1.017 |
| 400 | 10⁻⁵ | 200 | 97 (0.485 ± 0.035) | 98 | 4.559·10⁻³ ± 3.6·10⁻⁴ | 4.561·10⁻³ | 1.00 | 4.567·10⁻³ | 0.998 |
| 400 | 10⁻⁶ | 200 | 117 (0.585 ± 0.035) | 117 | 2.161·10⁻³ ± 1.5·10⁻⁴ | 1.887·10⁻³ | 1.15 | 2.126·10⁻³ | 1.016 |
| 800 | 10⁻³ | 100 | 53 (0.530 ± 0.050) | 51 | 2.871·10⁻² ± 3.0·10⁻³ | 2.550·10⁻² | 1.13 | 2.787·10⁻² | 1.030 |
| 800 | 10⁻⁵ | 100 | 44 (0.440 ± 0.050) | 44 | 3.946·10⁻³ ± 4.9·10⁻⁴ | 4.547·10⁻³ | 0.87 | 3.937·10⁻³ | 1.002 |

Grid 400: in the sets where the number of collapses equals the predicted one, the ordered lists of masses were compared element by element; median of $`\lvert\ln(M_{\rm meas}/M_{\rm pred})\rvert`$: 1.2 % at $`\ell_P/\sigma`$ = 10⁻⁴; 0.9 % at $`\ell_P/\sigma`$ = 10⁻⁶.

Grid 800: the outcome was predicted from the kernel for each realization separately; agreement in 98 of 100 at $`\ell_P/\sigma`$ = 10⁻³ (median deviation of the mass 1.2 %); 100 of 100 at $`\ell_P/\sigma`$ = 10⁻⁵ (median deviation of the mass 0.4 %).

Grid 400: exponent in the law $`\langle M\rangle\propto(\ell_P/\sigma)^x`$: $`x`$ = 0.369 ± 0.014 (exponent of the classical mass law on this grid 0.374; noise with $`k\le`$ 12$`/\sigma`$).

Grid 800: exponent in the law $`\langle M\rangle\propto(\ell_P/\sigma)^x`$: $`x`$ = 0.431 ± 0.035 (exponent of the classical mass law on this grid 0.374; noise with $`k\le`$ 12$`/\sigma`$).

## C-5. Edge of the domain of influence

- the past light cone of the accumulation point crosses the initial cone at $`r_{\rm lc}`$ = 8.91 ± 0.10 $`\sigma`$ (grid 1600; from the label of the ray that reaches the center at $`u_*`$: 8.73)
- rate at which the rays diverge, three-ray method over one period of the metric $`\Delta/2`$: $`\lambda_x`$ = 0.46 ± 0.06 (spread over the starting point; with $`u_*`$ shifted by $`\mp3\cdot10^{-5}`$: 0.46 and 0.46)
- rough estimate from the formula of continuous self-similarity $`2-\langle g/\bar g\rangle`$ at the instantaneous fixed point $`x=\bar g/2`$ (average over three periods of the metric; inaccurate for a discretely self-similar solution): $`\langle g/\bar g\rangle`$ = 1.368 (from 1.20 to 1.68 over a period), $`\lambda_x`$ = 0.63; mean $`2m/r`$ on the cone 0.26
- decay exponent of the kernel $`q=(\kappa-1)/\lambda_x`$: prediction from the measured $`\lambda_x`$: 3.7 (from 3.3 to 4.2); fit to the extrema of $`\lvert K\rvert`$ behind the pulse: 4.0 ± 0.2 (number of extrema: 5; grid 400, $`s`$ = 0.1)
- distance between the zeros of the kernel in $`\ln(r_{\rm lc}-r)`$: measured [0.61, 0.68], predicted $`\lambda_x\Delta/2`$ = 0.78 ± 0.10 (the zeros very close to the edge lie where the response is below the measurement noise)

## C-6. Result

```json
{
 "N_width": 0.8980465081535993,
 "from": {
  "n": 400,
  "s": 0.1
 },
 "K_vertex_upper_estimate": 0.00017482542755315996,
 "K_vertex_over_max_abs_K": 0.0009020846557931015,
 "spread_between_resolutions": 2.219883120802013e-05,
 "change_from_finer_basis": 5.29231880275205e-06,
 "N_width_affine_state": 0.8988482314651819,
 "N_width_advanced_time_state": 0.8989344537235653,
 "state_variation_rel": 0.0009887523217384508,
 "shot_noise_bound": 0.5950386702741778,
 "geometric_factor_over_shot_noise": 1.5092237748847543,
 "edge_systematic_rel": -0.00028618064125274234,
 "vertex_log_term_rel_at_planck_cutoff": 8.712952869209062e-06,
 "ensemble_ratio_at_largest_kmax": 1.0021359600966413,
 "width_10_90_in_units_lP_over_sigma": 2.301785816921912
}
```

## C-7. Second family (choptuik_r10)

```json
{
 "p_star": {
  "400": 0.022899331580651053
 },
 "N_width_table": [
  {
   "n": 400,
   "s": 0.2,
   "N_width": 0.9058928529498494,
   "N_width_fourier_uncut": 0.9062791995463102,
   "N_width_affine_state": 0.9060996842472616,
   "N_width_advanced_time_state": 0.9061243701830762,
   "K_vertex": 2.786056424870387e-06,
   "max_abs_K": 0.09377221939648663,
   "k_half": 2.45,
   "k_99": 4.37,
   "I": 0.06795462278362552,
   "max_2m_r_initial_cone": 0.06827327217648305
  }
 ],
 "headline": {
  "N_width": 0.9058928529498494,
  "from": {
   "n": 400,
   "s": 0.2
  },
  "K_vertex_upper_estimate": 4.034501892030718e-06,
  "K_vertex_over_max_abs_K": 4.302448974756675e-05,
  "spread_between_resolutions": 0.0,
  "change_from_finer_basis": null,
  "N_width_affine_state": 0.9060996842472616,
  "N_width_advanced_time_state": 0.9061243701830762,
  "state_variation_rel": 0.00025556800947579283,
  "shot_noise_bound": 0.6144121480432164,
  "geometric_factor_over_shot_noise": 1.4744058297592952,
  "edge_systematic_rel": null,
  "vertex_log_term_rel_at_planck_cutoff": 1.916244087602721e-08,
  "ensemble_ratio_at_largest_kmax": null,
  "width_10_90_in_units_lP_over_sigma": 2.321896807836871
 }
}
```

## P-1. Primordial black holes: scales and orders of the corrections

$`N`$ = 0.898 (calibration at the Choptuik threshold, grid of 800 points).

| $`M_{\rm PBH}`$ | $`r_s`$, m | $`\ell_P/r_s`$ | $`\epsilon_{\rm hor}`$ | $`f`$ | $`M_H`$, g | $`R_H`$, m | $`\hbar H`$, eV | $`\varepsilon_0=\ell_P/R_H`$ | threshold width in amplitude |
|---|---|---|---|---|---|---|---|---|---|
| $`10^{19}`$ g | 1.485·10⁻¹¹ | 1.09·10⁻²⁴ | 1.18·10⁻⁴⁸ | 0.15 | 6.67·10¹⁹ | 9.90·10⁻¹¹ | 1.99·10³ | 1.63·10⁻²⁵ | 1.47·10⁻²⁵ |
| $`10^{19}`$ g | 1.485·10⁻¹¹ | 1.09·10⁻²⁴ | 1.18·10⁻⁴⁸ | 1.0 | 1.00·10¹⁹ | 1.49·10⁻¹¹ | 1.33·10⁴ | 1.09·10⁻²⁴ | 9.77·10⁻²⁵ |
| $`10^{20}`$ g | 1.485·10⁻¹⁰ | 1.09·10⁻²⁵ | 1.18·10⁻⁵⁰ | 0.15 | 6.67·10²⁰ | 9.90·10⁻¹⁰ | 1.99·10² | 1.63·10⁻²⁶ | 1.47·10⁻²⁶ |
| $`10^{20}`$ g | 1.485·10⁻¹⁰ | 1.09·10⁻²⁵ | 1.18·10⁻⁵⁰ | 1.0 | 1.00·10²⁰ | 1.49·10⁻¹⁰ | 1.33·10³ | 1.09·10⁻²⁵ | 9.77·10⁻²⁶ |

## P-1b. Primordial black holes: orders of the corrections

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

## P-2. Limit of fine tuning to the threshold (type II)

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
