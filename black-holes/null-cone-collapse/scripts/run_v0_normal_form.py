"""Stage V0: normal-form statistics, synthetic saddle flow and the quantum toy.

Writes results/v0_normal_form.json.  Nothing here is a simulation of general
relativity; see scripts/run_choptuik_calibration.py for the real collapse.

Usage: python scripts/run_v0_normal_form.py [--quick]
"""
import json
import pathlib
import sys
import time

import numpy as np
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ncc import normal_form as nf  # noqa: E402
from ncc import quantum_toy as qt  # noqa: E402
from ncc import saddle_flow as sf  # noqa: E402

QUICK = "--quick" in sys.argv
SEED = 20261126
out = {"seed": SEED, "quick": QUICK, "provenance": "scripts/run_v0_normal_form.py"}
t_start = time.time()

# ---------------------------------------------------------------- 1. closed forms
out["width"] = {"z90": nf.Z90, "width_10_90_in_sigma_over_a": nf.WIDTH_10_90,
                "width_25_75_in_sigma_over_a": float(nf.width_quantiles(1.0, 1.0, 0.25, 0.75))}
gam = 0.374
sig = 1e-3
out["mean_mass"] = {
    "gamma": gam, "sigma": sig,
    "closed_form_at_threshold": float(nf.mean_mass_at_threshold(sig, gam)),
    "quadrature_at_threshold": float(nf.mean_mass(0.0, sig, gam)),
    "coefficient": float(nf.mean_mass_at_threshold(1.0, gam)),
}
# non-commuting limits: P at fixed offset as sigma -> 0, and at offset = x sigma
out["limits"] = {
    "P_fixed_offset_1e-3": {f"{s:g}": float(nf.p_proxy(1e-3, s)) for s in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5)},
    "P_offset_equal_sigma": float(nf.p_proxy(1.0, 1.0)),
    "P_at_threshold": 0.5,
}

# ---------------------------------------------------------------- 2. curved threshold: mean vs median
rng = np.random.default_rng(SEED)
n = 6
a_ = rng.normal(size=(n, n))
cov = 0.02 ** 2 * (a_ @ a_.T / n + 0.3 * np.eye(n))
v = rng.normal(size=n)
b = rng.normal(size=(n, n))
b = 3.0 * (b + b.T) / 2
st = nf.quadratic_stats(v, b, cov)
sg = np.sqrt(st["sigma2"])
rows = []
nmc = 400_000 if QUICK else 4_000_000
for x in (-1.5, -0.75, 0.0, 0.75, 1.5):
    gbar = x * sg
    pmc, err = nf.p_monte_carlo(gbar, v, b, cov, n=nmc, seed=SEED + 1)
    rows.append({"gbar_over_sigma": x, "P_mc": pmc, "P_mc_err": err,
                 "P_linear": float(nf.p_proxy(gbar, sg)),
                 "P_median_shift": float(nf.p_proxy(gbar + st["median_shift"], sg)),
                 "P_first_order": float(nf.p_second_order(gbar, v, b, cov)),
                 "P_mean_shift": float(nf.p_proxy(gbar + st["mean_shift"], sg))})
# P = 1/2 point by Monte Carlo (bisection on gbar with common random numbers)
x_ = rng.multivariate_normal(np.zeros(n), cov, size=nmc)
gfluct = x_ @ v + 0.5 * np.einsum("ni,ij,nj->n", x_, b, x_)
med = float(np.median(gfluct))
out["second_order"] = {"dimension": n, "sigma_G": sg, "mean_shift": st["mean_shift"],
                       "median_shift_formula": st["median_shift"], "median_of_fluctuation_mc": med,
                       "median_mc_err": float(1.2533 * np.std(gfluct) / np.sqrt(nmc)),
                       "mean_of_fluctuation_mc": float(np.mean(gfluct)), "table": rows, "n_mc": nmc}

# ---------------------------------------------------------------- 3. squeezing floor
sig0, buu = 1e-3, 0.8
rs = np.linspace(0.0, 4.0, 17)
spread_formula = np.sqrt(sig0 ** 2 * np.exp(-2 * rs) + 0.5 * buu ** 2 * sig0 ** 4 * np.exp(4 * rs))
spread_mc = []
for r_ in rs:
    g_ = rng.normal(0, sig0 * np.exp(-r_), 400_000)
    u_ = rng.normal(0, sig0 * np.exp(r_), 400_000)
    q = g_ + 0.5 * buu * u_ ** 2
    spread_mc.append(float(np.std(q)))
floor, r_opt = nf.squeezing_floor(sig0, buu)
jmat = np.array([[0.0, 1.0], [-1.0, 0.0]])
ok, wmin = nf.is_quantum_state(nf.squeezed_pair_cov(sig0, 2.0), jmat, hbar=2 * sig0 ** 2)
bad, wbad = nf.is_quantum_state(np.diag([0.25 * sig0 ** 2, sig0 ** 2]), jmat, hbar=2 * sig0 ** 2)
out["squeezing"] = {"sig0": sig0, "b_uu": buu, "r": rs.tolist(), "spread_formula": spread_formula.tolist(),
                    "spread_mc": spread_mc, "floor_formula": floor, "r_opt": r_opt,
                    "floor_scaling_exponent": 4.0 / 3.0,
                    "uncertainty_check": {"squeezed_r2_is_state": ok, "min_eig": wmin,
                                          "sub_vacuum_both_is_state": bad, "min_eig_bad": wbad}}

# ---------------------------------------------------------------- 4. synthetic saddle flow
fl = sf.Flow()
base = np.array([0.0, 0.3, -0.2])
direction = np.array([1.0, 0.2, 0.1])
p0, grad, hess = sf.sensitivity_by_bisection(fl, base, direction, (-0.5, 0.5), eps=2e-3)
s_c = base + p0 * direction
v_an = np.array([1.0, -2 * fl.alpha * s_c[1] - fl.beta * s_c[2], -fl.beta * s_c[1]])
a_an = float(v_an @ direction)
# exit-time scaling: tau_exit = -(1/kappa) ln|p - p*| + const
offs = 10.0 ** -np.arange(2, 11)
taus = [fl.outcome(base + (p0 + d) * direction)[1] for d in offs]
slope, icpt, *_ = stats.linregress(np.log(offs[2:]), np.array(taus)[2:])
# ensemble: direct integration of noisy data vs the formulas
cov3 = np.diag([0.004, 0.02, 0.03]) ** 2
cov3[1, 2] = cov3[2, 1] = 0.5 * 0.02 * 0.03
va = grad                      # v/a from finite differences
ba = hess                      # b/a
st3 = nf.quadratic_stats(va, ba, cov3)
sp = np.sqrt(st3["sigma2"])    # width in p
ens = []
n_ens = 600 if QUICK else 4000
for x in (-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0):
    p = p0 + x * sp
    pr, err = sf.ensemble_probability(fl, base, direction, p, cov3, n=n_ens, seed=SEED + 7)
    ens.append({"x": x, "p": p, "P_direct": pr, "err": err, "P_linear": float(nf.p_proxy(x * sp, sp)),
                "P_second_order": float(nf.p_second_order(x * sp, va, ba, cov3))})
out["saddle_flow"] = {
    "kappa": fl.kappa, "p_star": p0, "v_over_a_fd": grad.tolist(), "v_over_a_analytic_2nd_order": (v_an / a_an).tolist(),
    "b_over_a_fd": hess.tolist(), "exit_time_offsets": offs.tolist(), "exit_times": taus,
    "fitted_gamma": float(-slope), "expected_gamma": 1.0 / fl.kappa,
    "sigma_p": sp, "median_shift_in_p": -st3["median_shift"], "mean_shift_in_p": -st3["mean_shift"],
    "ensemble": ens, "n_ensemble": n_ens, "note": "synthetic flow, not GR"}

# ---------------------------------------------------------------- 5. quantum toy
xm, vmax, kappa = qt.barrier_top()
cfgs = []
for hbar in ((0.08, 0.02) if QUICK else (0.16, 0.08, 0.04, 0.02, 0.01)):
    cfgs.append({"label": f"coherent hbar={hbar}", "hbar": hbar, "sx": np.sqrt(hbar / (2 * kappa)), "chirp": 0.0})
for r_ in ((1.0,) if QUICK else (0.5, 1.0, 1.5)):
    hbar = 0.02
    cfgs.append({"label": f"squeezed r={r_} hbar={hbar}", "hbar": hbar, "sx": np.exp(r_) * np.sqrt(hbar / (2 * kappa)),
                 "chirp": -kappa, "r": r_})
xs = (-1.5, 0.0, 1.5) if QUICK else (-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0)
qrows = []
for c in cfgs:
    cov2 = qt.gaussian_cov(c["hbar"], c["sx"], c["chirp"])
    _, _, sig_g = qt.p_linear(xm, 0.0, cov2)
    pts = []
    for x in xs:
        # displace along the unstable direction (x, p) ~ (1, kappa)/2 so that G changes by x*sig_g
        xbar = xm + 0.5 * x * sig_g
        pbar = 0.5 * kappa * x * sig_g
        pq, diag = qt.p_schroedinger(c["hbar"], xbar, pbar, c["sx"], c["chirp"], return_diag=True)
        pts.append({"x": x, "P_Q": pq, "P_TWA": qt.p_classical_ensemble(xbar, pbar, cov2),
                    "P_lin": float(qt.p_linear(xbar, pbar, cov2)[0]), "p_mid": diag["p_mid"]})
    pq = np.array([p_["P_Q"] for p_ in pts])
    ptw = np.array([p_["P_TWA"] for p_ in pts])
    pl = np.array([p_["P_lin"] for p_ in pts])
    # effective width from a probit fit of the exact result
    zz = stats.norm.ppf(np.clip(pq, 1e-12, 1 - 1e-12))
    sl, ic, *_ = stats.linregress(np.array(xs), zz)
    qrows.append({**{k: (float(v_) if not isinstance(v_, str) else v_) for k, v_ in c.items()},
                  "sigma_G_linear": float(sig_g), "points": pts,
                  "max_abs_PQ_minus_PTWA": float(np.max(np.abs(pq - ptw))),
                  "max_abs_PQ_minus_Plin": float(np.max(np.abs(pq - pl))),
                  "max_abs_PTWA_minus_Plin": float(np.max(np.abs(ptw - pl))),
                  "effective_width_over_linear": float(1.0 / sl), "probit_offset": float(-ic / sl)})
    print(c["label"], "max|PQ-PTWA| = %.2e" % qrows[-1]["max_abs_PQ_minus_PTWA"],
          "max|PQ-Plin| = %.2e" % qrows[-1]["max_abs_PQ_minus_Plin"],
          "width ratio %.4f" % qrows[-1]["effective_width_over_linear"], flush=True)
out["quantum_toy"] = {"x_m": xm, "V_max": vmax, "kappa": kappa, "v0": 0.5, "beta": 0.3, "configs": qrows,
                      "note": "one degree of freedom, not gravity"}

out["runtime_s"] = time.time() - t_start
(ROOT / "results").mkdir(exist_ok=True)
with open(ROOT / "results" / ("v0_normal_form_quick.json" if QUICK else "v0_normal_form.json"), "w") as f:
    json.dump(out, f, indent=1)
print("written; runtime %.0f s" % out["runtime_s"])
