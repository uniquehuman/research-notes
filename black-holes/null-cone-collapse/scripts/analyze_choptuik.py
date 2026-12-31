"""Collect the Choptuik calibration into results/choptuik/summary.json and print a digest.

Everything is read from the stage files written by run_choptuik_calibration.py.
"""
import json
import pathlib
import sys

import numpy as np
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ncc import vacuum_kernel as vk  # noqa: E402

# optional argument: the configuration file of another family of initial data (its results directory is its "name")
CFG_FILE = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "configs" / "choptuik_calibration.json"
CFG = json.loads(CFG_FILE.read_text())
OUT = ROOT / "results" / CFG.get("name", "choptuik")
GAMMA_REF, DELTA_REF = 0.374, 3.4453          # Gundlach 1997 (gr-qc/9604019)


def load(name, n):
    f = OUT / f"{name}_N{n}.json"
    return json.loads(f.read_text()) if f.exists() else None


def main():
    grids = [n for n in (400, 800, 1600) if load("A_threshold", n)]
    s = {"grids": grids, "reference": {"gamma": GAMMA_REF, "Delta": DELTA_REF}}

    # ---- threshold and its convergence
    ps = {n: load("A_threshold", n)["p_star"] for n in grids}
    s["p_star"] = {str(n): ps[n] for n in grids}
    if len(grids) == 3:
        d1, d2 = ps[400] - ps[800], ps[800] - ps[1600]
        order = float(np.log(abs(d1 / d2)) / np.log(2.0))
        s["p_star_convergence"] = {"diff_400_800": d1, "diff_800_1600": d2, "observed_order": order,
                                   "richardson_2nd_order": ps[1600] - d2 / 3.0,
                                   "rel_error_of_1600": abs(d2 / 3.0) / ps[1600]}
    elif len(grids) == 2:
        s["p_star_convergence"] = {"diff": ps[grids[0]] - ps[grids[1]],
                                   "rel_diff": abs(ps[grids[0]] - ps[grids[1]]) / ps[grids[1]]}

    # ---- scaling exponents and echoing
    s["scaling"] = {}
    for n in grids:
        b, c = load("B_ladder", n), load("C_echo", n)
        if b:
            s["scaling"][str(n)] = {k: {"gamma": abs(v["slope"]), "err": v["slope_err"],
                                        "gamma_with_wiggle": abs(v["slope_with_wiggle"]),
                                        "wiggle_period": v["wiggle_period_ln_delta"]} for k, v in b["fit"].items()}
            s["scaling"][str(n)]["max_2m_r_subcritical"] = b["max_2m_r_subcritical_limit"]
        if c:
            s["scaling"][str(n)]["Delta"] = c["Delta_estimate"]
            s["scaling"][str(n)]["Delta_scatter"] = c["Delta_scatter"]
            s["scaling"][str(n)]["u_star"] = c["u_star"]
            s["scaling"][str(n)]["r_lc_from_ray_map"] = c["label_reaching_centre_at_u_star"]
    s["expected_wiggle_period"] = DELTA_REF / (2 * GAMMA_REF)

    # ---- width coefficient
    table = []
    for n in grids:
        for sp in (0.4, 0.2, 0.1):
            g = load(f"G_width_s{sp:g}", n)
            if g:
                table.append({"n": n, "s": sp, "N_width": g["N_width"], "N_width_fourier_uncut": g["N_width_fourier"],
                              "N_width_affine_state": g["N_width_affine_state"],
                              "N_width_advanced_time_state": g.get("N_width_advanced_time_state"), "K_vertex": g["K_at_vertex"],
                              "max_abs_K": g["max_abs_K"], "k_half": g["k_half"], "k_99": g["k_99"],
                              "I": g["I_realspace_vertex_cut"], "max_2m_r_initial_cone": g.get("max_2m_r_initial_cone")})
    s["N_width_table"] = table

    # ---- exact identities of the response kernel (suggested by the independent review) and the shot-noise bound
    # amplitude:        int K h_unit dr      = -1   (a perturbation along the family is a shift of p)
    # dilation:         int K r h_unit' dr   =  0   (scale invariance of Einstein-massless-scalar)
    # time translation: int K d_u h dr       =  0   (the threshold surface is invariant under the flow)
    from ncc import choptuik_null as cn
    cfg = CFG
    fam = cn.GaussianShell(cfg["r0"], cfg["sigma"])
    s["family"] = {"config": CFG_FILE.name, "r0": cfg["r0"], "sigma": cfg["sigma"], "r_max": cfg["r_max"]}
    s["identities"] = []
    for n in grids:
        for sp in (0.1, 0.2, 0.4):
            e = load(f"E_kernel_s{sp:g}", n)
            if not e:
                continue
            c_, kb = np.array(e["centres"]), np.array(e["K"])
            a_ = vk.spline_coefficients(kb, c_, sp)
            rr = np.linspace(1e-6, c_.max() + 2 * sp, 40001)
            kv = vk.kernel_values(a_, c_, sp, rr)
            hu_ = fam.h_unit(rr)
            dh = np.gradient(hu_, rr)
            hb, g, gb, _, _ = cn.cone_fields(rr, ps[n] * hu_)
            h_u = (g - gb) * (ps[n] * hu_ - hb) / (2 * rr) + 0.5 * gb * ps[n] * dh        # d_u h at fixed r, u = 0
            amp = float(np.trapezoid(kv * hu_, rr))
            dil = float(np.trapezoid(kv * rr * dh, rr))
            dil_scale = float(np.trapezoid(np.abs(kv * rr * dh), rr))
            tt = float(np.trapezoid(kv * h_u, rr))
            tt_scale = float(np.trapezoid(np.abs(kv * h_u), rr))
            # vertex: linear extrapolation of the first responses (K_j/s at r = c_j) to r -> 0
            m = c_ <= 1.0 + 1e-9
            sl_, ic_, *_ = stats.linregress(c_[m], kb[m] / sp) if m.sum() >= 3 else (float("nan"), float("nan"))
            s["identities"].append({"n": n, "s": sp, "amplitude": amp, "dilation": dil, "dilation_scale": dil_scale,
                                    "time_translation": tt, "time_translation_scale": tt_scale,
                                    "K_vertex_linear_extrapolation": float(ic_), "K_slope_near_vertex": float(sl_)})
    # shot-noise bound: Cauchy-Schwarz with the amplitude identity gives I >= pi^2 / J, J = int_0^inf |h_unit~|^2 dk/k,
    # i.e. sigma_p/p_* >= 1/(2 sqrt(Nbar)) with Nbar = 4 p_*^2 J / l_P^2 the mean number of quanta of the coherent state
    rr = np.linspace(0.0, cfg["r_max"] + 6.0, 60001)
    hu_ = fam.h_unit(rr)
    kk = np.linspace(1e-3, 40.0, 8001)
    ht = np.array([np.trapezoid(hu_ * np.exp(1j * q * rr), rr) for q in kk])
    jint = float(np.trapezoid(np.abs(ht) ** 2 / kk, kk))
    nref = max(grids)
    s["shot_noise"] = {"J": jint, "N_bound": 1.0 / (4 * ps[nref] * np.sqrt(jint)),
                       "quanta_coefficient": 4 * ps[nref] ** 2 * jint,
                       "note": "Nbar = quanta_coefficient * (sigma/l_P)^2; sigma_p/p_* >= 1/(2 sqrt(Nbar))"}

    # ---- method A (bisection) against method B (curve)
    s["method_check"] = {}
    for n in grids:
        f = load("F_bisect_check", n)
        if f:
            s["method_check"][str(n)] = [{"centre": r["centre"], "K_bisection": r["K"], "K_curve": r["K_method_B"],
                                          "rel_diff": r["rel_diff"]} for r in f["checks"]]

    # ---- end-to-end ensemble
    s["ensemble"] = {}
    for n in grids:
        m = load("M_ensemble", n)
        if m:
            s["ensemble"][str(n)] = [{k: v for k, v in st.items() if k != "samples"} for st in m["sets"]]
            s["ensemble"][str(n) + "_lP_over_sigma"] = m["lP_over_sigma"]

    # ---- ensemble at the classical threshold
    # Besides the ensemble averages, the linear response predicts the outcome of every single realisation:
    # the noise of seed j shifts the threshold by K.x_j, and the run at p = p_* collapses iff K.x_j < 0, with the
    # mass given by the classical mass law at delta = -K.x_j / p_*.  The noise is regenerated here from its seed.
    s["threshold_ensemble"] = {}
    for n in grids:
        t = load("T_threshold_ensemble", n)
        if not t:
            continue
        sets = [{k: v for k, v in st.items() if k not in ("masses", "outcomes", "mass_by_seed")} for st in t["sets"]]
        e, lad = load("E_kernel_s0.2", n), load("B_ladder", n)
        tcfg = cfg
        fine = ROOT / "configs" / "choptuik_calibration_fine.json"
        if n != 400 and fine.exists():
            tcfg = {**cfg, **json.loads(fine.read_text())}
        if e and lad:
            c_, sp = np.array(e["centres"]), e["s"]
            a_ = vk.spline_coefficients(np.array(e["K"]), c_, sp)
            rr = np.linspace(0.0, c_.max() + 2 * sp, 20001)
            kv = vk.kernel_values(a_, c_, sp, rr)
            kmax, dk = t["kmax"], tcfg["mc_dk"]
            kq = (np.arange(int(round(kmax / dk))) + 0.5) * dk
            kc = np.array([np.trapezoid(kv * np.cos(q * rr), rr) for q in kq])
            ks = np.array([np.trapezoid(kv * np.sin(q * rr), rr) for q in kq])
            sup = sorted([((r["p"] - ps[n]) / ps[n], r["mass"]) for r in lad["runs"] if r["p"] > ps[n] and r["outcome"] > 0])
            ld, lm = np.log([x[0] for x in sup]), np.log([x[1] for x in sup])
            gam = lad["fit"]["mass"]["slope"]

            def mass_law(delta):
                x = np.log(delta)
                y = np.interp(x, ld, lm)
                y = np.where(x < ld[0], lm[0] + gam * (x - ld[0]), y)
                return np.exp(np.where(x > ld[-1], lm[-1] + gam * (x - ld[-1]), y))

            for i, (st, raw) in enumerate(zip(sets, t["sets"])):
                amp = st["lP_over_sigma"]
                am = np.sqrt(amp ** 2 * kq * dk / (16 * np.pi ** 2))
                seed0 = raw.get("seed0", tcfg["mc_seed"] + 7000000 + 100000 * i)
                sh = []
                for j in range(st["n"]):
                    rng = np.random.default_rng(seed0 + j)
                    sh.append(am * rng.normal(size=kq.size) @ kc + am * rng.normal(size=kq.size) @ ks)
                d = -np.array(sh) / ps[n]                       # distance above the shifted threshold
                mp = np.where(d > 0, mass_law(np.abs(d) + 1e-300), 0.0)
                st["n_bh_predicted_for_these_seeds"] = int((d > 0).sum())
                st["mean_mass_predicted_for_these_seeds"] = float(mp.mean())
                st["ratio_to_seedwise_prediction"] = float(st["mean_mass"] / mp.mean())
                if "outcomes" in raw:                                # per-seed comparison where the run stored it
                    out = np.array(raw["outcomes"])
                    st["outcomes_matching_prediction"] = int(((out > 0) == (d > 0)).sum())
                    both = (out > 0) & (d > 0)
                    if both.sum() > 5:
                        st["median_abs_ln_mass_ratio_seedwise"] = float(np.median(np.abs(np.log(np.array(raw["mass_by_seed"])[both] / mp[both]))))
                elif st["n_bh_predicted_for_these_seeds"] == st["n_bh"]:   # same count: compare the sorted mass lists
                    ms, mq = np.array(raw["masses"]), np.sort(mp[mp > 0])
                    st["median_abs_ln_mass_ratio_sorted"] = float(np.median(np.abs(np.log(ms / mq))))
        # statistical error of the fitted exponent from the errors of the mean masses (the regression error of the
        # stage file is undefined for two amplitudes and ignores the error bars anyway)
        la = np.log([st["lP_over_sigma"] for st in sets])
        rel = np.array([st["mean_mass_err"] / st["mean_mass"] for st in sets])
        w = 1.0 / rel ** 2
        xb = np.sum(w * la) / np.sum(w)
        t["fit_exponent_err"] = float(1.0 / np.sqrt(np.sum(w * (la - xb) ** 2)))
        t["fit_exponent_mean_mass_vs_lP"] = float(np.sum(w * (la - xb) * np.log([st["mean_mass"] for st in sets])) / np.sum(w * (la - xb) ** 2))
        s["threshold_ensemble"][str(n)] = {"exponent": t["fit_exponent_mean_mass_vs_lP"], "exponent_err": t["fit_exponent_err"],
                                           "gamma_mass_law": t["gamma_mass_law"], "kmax": t["kmax"], "sets": sets}

    # ---- peel-off rate of rays from the past light cone and edge exponent of the kernel
    # The metric of the scalar critical solution is periodic in tau with Delta/2.  Three rays that
    # reach the centre one period apart have labels l1 < l2 < l3 with (r_lc - l) in geometric
    # progression of ratio exp(-lambda_x Delta/2), so lambda_x = ln[(l2-l1)/(l3-l2)] / (Delta/2)
    # without knowing r_lc.  Starting points s0 are averaged; u_* is varied to show the sensitivity.
    half = DELTA_REF / 2.0
    kappa = 1.0 / GAMMA_REF
    echo_grids = [n for n in grids if load("C_echo", n)]
    if echo_grids:
        ray_map_and_edge(s, grids, ps, cfg, max(echo_grids), half, kappa)
    else:
        s["ray_map"], s["edge"] = None, {}
    finish(s, grids, ps, table)


def ray_map_and_edge(s, grids, ps, cfg, nbest, half, kappa):
    from ncc import choptuik_null as cn
    c = load("C_echo", nbest)
    hu, hl = np.array(c["hit_u"]), np.array(c["hit_label"])
    us = c["u_star"]

    def three_point(u_star):
        m = (u_star - hu > 1.5e-3) & (u_star - hu < 0.37)
        sh, lab = -np.log(u_star - hu[m]), hl[m]
        est = []
        for s0 in np.linspace(sh.min(), sh.max() - 2 * half, 60):
            l1, l2, l3 = np.interp([s0, s0 + half, s0 + 2 * half], sh, lab)
            if l3 > l2 > l1 and (l2 - l1) > (l3 - l2):
                lam = np.log((l2 - l1) / (l3 - l2)) / half
                est.append((lam, l3 + (l3 - l2) / (np.exp(lam * half) - 1.0)))
        return np.array(est)

    e0 = three_point(us)
    lam_x = float(np.mean(e0[:, 0]))
    r_lc = float(np.mean(e0[:, 1]))
    sens = [float(np.mean(three_point(us + d)[:, 0])) for d in (-3e-5, 3e-5)]
    s["ray_map"] = {"n": nbest, "method": "three rays one metric period (Delta/2) apart", "lambda_x": lam_x,
                    "lambda_x_scatter_over_start": float(np.std(e0[:, 0])), "lambda_x_if_u_star_shifted_by_-+3e-5": sens,
                    "r_lc": r_lc, "r_lc_scatter": float(np.std(e0[:, 1])), "r_lc_label_at_u_star": c["label_reaching_centre_at_u_star"]}

    # independent estimate from the formula lambda_x = 2 - <g/gbar> on the past light cone of the accumulation
    # point, averaged over an integer number (3) of metric periods of one near-critical evolution
    acc = []
    tau_lo, tau_hi = 1.0, 1.0 + 3 * half

    def probe(u, r, h, g, gb):
        dt = us - u
        if dt <= 0:
            return
        tau = -np.log(dt)
        if not (tau_lo <= tau <= tau_hi):
            return
        f = 0.5 * gb * dt - r
        i = np.nonzero(f < 0)[0]
        if i.size == 0 or i[0] == 0:
            return
        j = int(i[0])
        w = f[j - 1] / (f[j - 1] - f[j])
        acc.append((tau, (g[j - 1] + w * (g[j] - g[j - 1])) / (gb[j - 1] + w * (gb[j] - gb[j - 1]))))

    cn.run(cn.GaussianShell(cfg["r0"], cfg["sigma"]), ps[nbest] * (1 - 1e-9), r_max=cfg["r_max"], n=nbest,
           margin=cfg["margin"], probe=probe)
    acc = np.array(acc)
    if len(acc) > 50:
        tg = np.linspace(tau_lo, tau_hi, 6000)                   # uniform weight in tau
        rg = np.interp(tg, acc[:, 0], acc[:, 1])
        s["ray_map"].update({"g_over_gbar_on_light_cone_mean": float(rg.mean()),
                             "g_over_gbar_on_light_cone_min_max": [float(rg.min()), float(rg.max())],
                             "two_m_over_r_on_light_cone_mean": float(np.mean(1 - 1 / rg)),
                             "lambda_x_from_formula": float(2.0 - rg.mean()), "tau_window": [tau_lo, tau_hi]})
    lam_use = s["ray_map"].get("lambda_x_from_formula", lam_x)
    s["edge"] = {"q_predicted_three_point": float((kappa - 1.0) / lam_x),
                 "q_predicted_formula": float((kappa - 1.0) / lam_use),
                 "half_period_ln_predicted": [float(min(lam_x, lam_use) * half), float(max(lam_x, lam_use) * half)]}
    ksel = None
    for sp in (0.1, 0.2):
        for n in sorted(grids, reverse=True):
            g = load(f"G_width_s{sp:g}", n)
            if g:
                ksel = g
                break
        if ksel:
            break
    if ksel:
        r = np.array(ksel["r"])
        kv = np.array(ksel["K_of_r"])
        ext = [i for i in range(1, len(r) - 1) if abs(kv[i]) > abs(kv[i - 1]) and abs(kv[i]) >= abs(kv[i + 1])
               and 5.3 < r[i] < r_lc - 0.15 and abs(kv[i]) > 2e-5]
        zeros = [float(r[i] - kv[i] * (r[i + 1] - r[i]) / (kv[i + 1] - kv[i])) for i in range(len(r) - 1)
                 if kv[i] * kv[i + 1] < 0 and 6.0 < r[i] < r_lc - 0.1]
        s["edge"].update({"n": ksel["n"], "s": ksel["s"], "r_lc_used": r_lc, "extrema_r": r[ext].tolist(),
                          "extrema_abs_K": np.abs(kv[ext]).tolist(), "zeros_r": zeros})
        if len(ext) >= 3:
            sl, ic, rv, _, se = stats.linregress(np.log(r_lc - r[ext]), np.log(np.abs(kv[ext])))
            s["edge"].update({"q_fit": float(sl), "q_fit_err": float(se)})
        if len(zeros) >= 2:
            lz = np.log(r_lc - np.array(zeros))
            s["edge"]["half_period_ln_measured"] = [float(x) for x in -np.diff(lz)]



def finish(s, grids, ps, table):
    # ---- sensitivity of N to the known weakness of method B near the edge of the domain of influence:
    # rescale the responses beyond r = 6.5 by the bisection/curve ratios measured in stage F
    s["edge_systematic"] = {}
    for n in grids:
        f, e = load("F_bisect_check", n), load("E_kernel_s0.2", n)
        if not f or not e:
            continue
        cs = np.array([r["centre"] for r in f["checks"]])
        ratio = np.array([r["K"] / r["K_method_B"] for r in f["checks"]])
        c_, kb = np.array(e["centres"]), np.array(e["K"])
        corr = np.where(c_ > 6.5, np.interp(c_, cs, ratio), 1.0)
        q = vk.q_matrix_fourier(c_, 0.2)
        n_raw = vk.sigma_p(vk.width_integral(vk.spline_coefficients(kb, c_, 0.2), q)) / ps[n]
        n_cor = vk.sigma_p(vk.width_integral(vk.spline_coefficients(kb * corr, c_, 0.2), q)) / ps[n]
        s["edge_systematic"][str(n)] = {"N_raw": float(n_raw), "N_with_bisection_ratios_beyond_6.5": float(n_cor),
                                        "rel_change": float(n_cor / n_raw - 1.0)}

    # ---- headline number
    pick = [t for t in table if t["n"] == max(tt["n"] for tt in table if tt["s"] == min(x["s"] for x in table))
            and t["s"] == min(x["s"] for x in table)]
    if pick:
        best_n = pick[0]
        by = {(t["n"], t["s"]): t["N_width"] for t in table}
        err_res = max([abs(by[(a, sp)] - by[(b, sp)]) for sp in (0.4, 0.2, 0.1) for a, b in ((400, 800), (800, 1600))
                       if (a, sp) in by and (b, sp) in by] or [0.0])
        ns = best_n["n"]
        err_basis = abs(by[(ns, 0.1)] - by[(ns, 0.2)]) if (ns, 0.1) in by and (ns, 0.2) in by else None
        mc = s["ensemble"].get(str(ns))
        # K at the vertex: the spline value is not a measurement (no basis function is centred there), so take
        # the larger of it and the linear extrapolation of the first responses as an upper estimate
        kv0 = max([abs(best_n["K_vertex"])] + [abs(it["K_vertex_linear_extrapolation"]) for it in s["identities"]
                                               if it["n"] == ns and np.isfinite(it["K_vertex_linear_extrapolation"])])
        s["headline"] = {"N_width": best_n["N_width"], "from": {"n": ns, "s": best_n["s"]},
                         "K_vertex_upper_estimate": float(kv0), "K_vertex_over_max_abs_K": float(kv0 / best_n["max_abs_K"]),
                         "spread_between_resolutions": err_res, "change_from_finer_basis": err_basis,
                         "N_width_affine_state": best_n["N_width_affine_state"],
                         "N_width_advanced_time_state": best_n.get("N_width_advanced_time_state"),
                         "state_variation_rel": max(abs(best_n["N_width_affine_state"] / best_n["N_width"] - 1.0),
                                                    abs((best_n.get("N_width_advanced_time_state") or best_n["N_width"]) / best_n["N_width"] - 1.0)),
                         "shot_noise_bound": s["shot_noise"]["N_bound"],
                         "geometric_factor_over_shot_noise": best_n["N_width"] / s["shot_noise"]["N_bound"],
                         "edge_systematic_rel": (s["edge_systematic"].get(str(ns)) or {}).get("rel_change"),
                         "vertex_log_term_rel_at_planck_cutoff": float(kv0 ** 2 * 80.0 / best_n["I"]),
                         "ensemble_ratio_at_largest_kmax": (mc[-1]["ratio"] if mc else None),
                         "width_10_90_in_units_lP_over_sigma": 2.5631031311 * best_n["N_width"]}

    (OUT / "summary.json").write_text(json.dumps(s, indent=1))
    # ---- digest
    print("p*:", {k: f"{v:.13f}" for k, v in s["p_star"].items()}, s.get("p_star_convergence"))
    for n, v in s["scaling"].items():
        print(f"N={n}: gamma(mass)={v['mass']['gamma']:.4f}+-{v['mass']['err']:.4f}, gamma(h1)={v['max_h1']['gamma']:.4f}+-{v['max_h1']['err']:.4f}, "
              f"wiggle periods {v['mass']['wiggle_period']:.2f}/{v['max_h1']['wiggle_period']:.2f} (expected {s['expected_wiggle_period']:.2f}), "
              f"Delta={v.get('Delta', float('nan')):.3f}+-{v.get('Delta_scatter', float('nan')):.3f}, max2m/r={v['max_2m_r_subcritical']:.3f}")
    for t in table:
        print(f"N={t['n']} s={t['s']}: N_width={t['N_width']:.5f} (uncut {t['N_width_fourier_uncut']:.5f}, affine {t['N_width_affine_state']:.5f}) "
              f"K(0)/max|K|={t['K_vertex'] / t['max_abs_K']:.1e} k_half={t['k_half']:.2f} k_99={t['k_99']:.1f}")
    for it in s["identities"]:
        print(f"N={it['n']} s={it['s']}: amplitude {it['amplitude']:+.6f} (exact -1), dilation {it['dilation']:+.1e} (terms {it['dilation_scale']:.2f}), "
              f"time translation {it['time_translation']:+.1e} (terms {it['time_translation_scale']:.1e}); K(0) extrapolated {it['K_vertex_linear_extrapolation']:+.1e}")
    print("shot noise:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in s["shot_noise"].items()}, "| edge systematic:", s["edge_systematic"])
    for n, v in s["method_check"].items():
        print(f"N={n} bisection vs curve:", [f"{r['centre']:.1f}:{r['rel_diff']:+.2e}" for r in v])
    for n, v in s["ensemble"].items():
        if isinstance(v, list):
            print(f"N={n} ensemble:", [f"kmax={st['kmax']:g}: ratio {st['ratio']:.3f}+-{st['std_err'] / st['std_predicted']:.3f}, mean {st['mean']:+.1e}+-{st['mean_err']:.0e}" for st in v])
    for n, v in s["threshold_ensemble"].items():
        print(f"N={n} at p*: exponent {v['exponent']:.3f}+-{v['exponent_err']:.3f} (gamma {v['gamma_mass_law']:.3f});",
              [f"{st['lP_over_sigma']:.0e}: collapsed {st['n_bh']} (seedwise prediction {st.get('n_bh_predicted_for_these_seeds')}), <M> ratio {st['ratio']:.3f}, "
               f"to seedwise prediction {st.get('ratio_to_seedwise_prediction', float('nan')):.3f}, sorted masses {st.get('median_abs_ln_mass_ratio_sorted')}" for st in v["sets"]])
    print("ray map:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in (s["ray_map"] or {}).items()})
    print("edge:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in s["edge"].items()})
    print("headline:", s.get("headline"))


if __name__ == "__main__":
    main()
