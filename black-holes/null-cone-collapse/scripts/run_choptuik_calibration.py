"""Zero-point width of the Choptuik threshold from null-cone data (stage V0b).

Real GR (spherical Einstein-massless-scalar on outgoing null cones), but matter
and l = 0 only: a calibration of the state-dependent coefficient N in

    sigma_p / p_* = N * l_Planck / sigma_pulse ,

not a test of the vacuum null-cone quantization.

Stages (each cached in results/choptuik/<stage>_N<n>.json):
  A  threshold amplitude p_*                                  (bisection)
  B  scaling ladder: mass, max|h1|, W = int h1^2 du           (gamma, wiggle)
  C  echoing of the central field                             (Delta)
  D  calibration curve D(delta) = ln W on the subcritical side
  E  response kernel K_j = d p_*/d eps_j for B-spline bumps   (method B: one run
     per sign at fixed p_1, shift read off the calibration curve)
  F  the same for selected bumps by direct bisection          (method A)
  G  zero-point width integral, ultraviolet convergence, state variants
  T  ensemble at p = p_*: fraction of collapses (expected 1/2) and mean black-hole mass
     versus l_P/sigma (expected exponent gamma, i.e. hbar^(gamma/2))
  M  end-to-end ensemble: evolve data with zero-point noise and compare the spread of
     the threshold with the linear-response prediction (independent of stages E-G
     except for the predicted number)

Usage: python scripts/run_choptuik_calibration.py N [workers] [stages] [bump spacings, comma separated] [config file]
"""
import json
import pathlib
import sys
import time
from multiprocessing import get_context

import numpy as np
from scipy import stats
from scipy.interpolate import PchipInterpolator

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from ncc import choptuik_null as cn  # noqa: E402
from ncc import vacuum_kernel as vk  # noqa: E402

# optional 5th argument: another configuration file (another family of initial data);
# its results go to results/<name>/ with "name" taken from the file
_CFG_FILE = pathlib.Path(sys.argv[5]) if len(sys.argv) > 5 else ROOT / "configs" / "choptuik_calibration.json"
CFG = json.loads(_CFG_FILE.read_text())
FAM = cn.GaussianShell(r0=CFG["r0"], sigma=CFG["sigma"])
R_MAX = CFG["r_max"]
OUT = ROOT / "results" / CFG.get("name", "choptuik")
OUT.mkdir(parents=True, exist_ok=True)


def cache(name, n):
    return OUT / f"{name}_N{n}.json"


def load(name, n):
    f = cache(name, n)
    return json.loads(f.read_text()) if f.exists() else None


def save(name, n, obj):
    cache(name, n).write_text(json.dumps(obj, indent=1))


class VacuumNoise:
    """One draw of band-limited zero-point noise of the null data h(r), eq. (5) of derivations.tex.

    delta h(r) = sum_m sqrt(hbar k_m dk / 16 pi^2) [a_m cos k_m r + b_m sin k_m r],  a, b ~ N(0, 1),
    which has <dh(r) dh(r')> = (hbar/16 pi^2) int_0^kmax k cos k(r - r') dk.
    """

    def __init__(self, seed, hbar, kmax, dk):
        rng = np.random.default_rng(seed)
        self.k = (np.arange(int(round(kmax / dk))) + 0.5) * dk
        amp = np.sqrt(hbar * self.k * dk / (16.0 * np.pi ** 2))
        self.a = amp * rng.normal(size=self.k.size)
        self.b = amp * rng.normal(size=self.k.size)

    def __call__(self, r):
        kr = np.outer(r, self.k)
        return np.cos(kr) @ self.a + np.sin(kr) @ self.b


def one_run(args):
    p, n, bump = args
    if bump is None:
        b = None
    elif bump[0] == "noise":
        b = VacuumNoise(*bump[1:])
    else:
        b = cn.Bump(*bump)
    r = cn.run(FAM, p, r_max=R_MAX, n=n, bump=b, margin=CFG["margin"])
    return {"p": p, "outcome": r.outcome, "reason": r.reason, "u_end": r.u_end, "steps": r.steps,
            "max_2m_r": r.max_2m_r, "mass": r.mass, "w_int": r.w_int, "max_h1": r.max_h1}


def threshold(n, bump=None, guess=None, rel_tol=1e-12):
    b = None if bump is None else cn.Bump(*bump)
    lo, hi = cn.find_threshold(FAM, r_max=R_MAX, n=n, margin=CFG["margin"], bump=b, guess=guess,
                               rel_width=1e-4, rel_tol=rel_tol, lo=CFG["p_lo"], hi=CFG["p_hi"])
    return 0.5 * (lo + hi), hi - lo


# ------------------------------------------------------------------------- A
def stage_a(n):
    got = load("A_threshold", n)
    if got:
        return got
    t0 = time.time()
    ps, width = threshold(n)
    got = {"n": n, "r_max": R_MAX, "p_star": ps, "bracket": width, "seconds": time.time() - t0}
    save("A_threshold", n, got)
    return got


# ------------------------------------------------------------------------- B
def stage_b(n, pool, ps):
    got = load("B_ladder", n)
    if got:
        return got
    ks = np.arange(2.0, 9.0 + 1e-9, 0.25)
    jobs = [(ps * (1 + s * 10.0 ** -k), n, None) for k in ks for s in (-1, +1)]
    res = pool.map(one_run, jobs)
    sub = [r for r in res if r["p"] < ps]
    sup = [r for r in res if r["p"] > ps]
    d_sub = np.array([(ps - r["p"]) / ps for r in sub])
    d_sup = np.array([(r["p"] - ps) / ps for r in sup])
    fit = {}
    for name, d, y, sel in (("mass", d_sup, np.array([r["mass"] for r in sup]), None),
                            ("max_h1", d_sub, np.array([r["max_h1"] for r in sub]), None),
                            ("w_int", d_sub, np.array([r["w_int"] for r in sub]), None)):
        m = (d < 2e-3) & (d > 5e-9)
        sl, ic, rv, _, se = stats.linregress(np.log(d[m]), np.log(y[m]))
        resid = np.log(y[m]) - (sl * np.log(d[m]) + ic)
        # period of the wiggle: scan sinusoid periods in ln(delta)
        best = None
        for per in np.linspace(3.0, 7.0, 801):
            a_ = np.column_stack([np.cos(2 * np.pi * np.log(d[m]) / per), np.sin(2 * np.pi * np.log(d[m]) / per),
                                  np.log(d[m]), np.ones(m.sum())])
            coef, *_ = np.linalg.lstsq(a_, np.log(y[m]), rcond=None)
            rss = float(np.sum((np.log(y[m]) - a_ @ coef) ** 2))
            if best is None or rss < best[0]:
                best = (rss, per, coef)
        fit[name] = {"slope": float(sl), "slope_err": float(se), "rms_resid": float(np.sqrt(np.mean(resid ** 2))),
                     "wiggle_period_ln_delta": float(best[1]), "slope_with_wiggle": float(best[2][2]),
                     "wiggle_amplitude": float(np.hypot(best[2][0], best[2][1])), "rms_resid_with_wiggle":
                     float(np.sqrt(best[0] / m.sum())), "n_points": int(m.sum())}
    got = {"n": n, "p_star": ps, "runs": res, "fit": fit,
           "max_2m_r_subcritical_limit": float(max(r["max_2m_r"] for r in sub))}
    save("B_ladder", n, got)
    return got


# ------------------------------------------------------------------------- C
def stage_c(n, ps):
    got = load("C_echo", n)
    if got:
        return got
    r = cn.run(FAM, ps * (1 - 1e-9), r_max=R_MAX, n=n, margin=CFG["margin"], record=True, track_labels=True)
    h = r.history
    u, phi, h1 = h["u"], h["phi_c"], h["h1"]
    zi = np.where(np.diff(np.sign(phi)) != 0)[0]
    uz = u[zi] - phi[zi] * (u[zi + 1] - u[zi]) / (phi[zi + 1] - phi[zi])
    # u_* from the requirement that the last zero crossings be equally spaced in tau = -ln(u_* - u)
    best = None
    u_peak = r.u_max_h1
    for us in u_peak + np.logspace(-9, -2, 4000):
        tz = -np.log(us - uz[uz < us])
        dd = np.diff(tz)[-6:]
        if dd.size < 4:
            continue
        sc = float(np.std(dd) / np.mean(dd))
        if best is None or sc < best[0]:
            best = (sc, float(us), dd.tolist())
    ext = np.where(np.diff(np.sign(np.diff(phi))) != 0)[0] + 1
    r_lc = float(np.interp(best[1], h["hit_u"], h["hit_label"])) if best[1] < h["hit_u"][-1] else None
    got = {"n": n, "delta": -1e-9, "u_star": best[1], "half_periods_tau": best[2],
           "Delta_estimate": float(2 * np.mean(best[2])), "Delta_scatter": float(2 * np.std(best[2])),
           "phi_c_extrema_last": phi[ext][-8:].tolist(), "n_zero_crossings": int(len(uz)),
           "u_max_h1": u_peak, "label_reaching_centre_at_u_star": r_lc,
           "u": u[::4].tolist(), "phi_c": phi[::4].tolist(),
           "hit_u": np.asarray(h["hit_u"])[::2].tolist(), "hit_label": np.asarray(h["hit_label"])[::2].tolist()}
    save("C_echo", n, got)
    return got


# ------------------------------------------------------------------------- D
def stage_d(n, pool, ps):
    got = load("D_curve", n)
    if got:
        return got
    xs = np.arange(CFG["curve_x_min"], CFG["curve_x_max"] + 1e-9, 1.0 / 16)
    res = pool.map(one_run, [(ps * (1 - 10.0 ** -x), n, None) for x in xs])
    assert all(r["outcome"] < 0 for r in res), "calibration curve must be subcritical"
    # noise: pairs of runs whose delta differs by a relative 1e-6
    x0 = [3.0, 3.7, 4.0, 4.3, 5.0]
    pair = pool.map(one_run, [(ps * (1 - 10.0 ** -x * f), n, None) for x in x0 for f in (1.0, 1.0 + 1e-6)])
    dlnw = [np.log(pair[2 * i + 1]["w_int"]) - np.log(pair[2 * i]["w_int"]) for i in range(len(x0))]
    # dense local curve around delta_1: the inversion used for the kernel must not carry the
    # interpolation error of the coarse curve (the wiggle makes a 16-points-per-decade curve
    # wrong by ~0.5 per cent in delta, which is comparable to the shifts being measured)
    x1 = -np.log10(CFG["delta_1"])
    xd = np.arange(x1 - CFG["dense_half_width"], x1 + CFG["dense_half_width"] + 1e-9, CFG["dense_step"])
    resd = pool.map(one_run, [(ps * (1 - 10.0 ** -x), n, None) for x in xd])
    assert all(r["outcome"] < 0 for r in resd)
    got = {"n": n, "p_star": ps, "x": xs.tolist(), "lnW": [float(np.log(r["w_int"])) for r in res],
           "ln_max_h1": [float(np.log(r["max_h1"])) for r in res],
           "x_dense": xd.tolist(), "lnW_dense": [float(np.log(r["w_int"])) for r in resd],
           "noise_test_x": x0, "noise_test_dlnW_for_1e-6": [float(v) for v in dlnw]}
    save("D_curve", n, got)
    return got


class Curve:
    """delta as a function of lnW on the subcritical side (monotone interpolation)."""

    def __init__(self, d):
        x = np.array(d["x_dense"])
        y = np.array(d["lnW_dense"])
        o = np.argsort(y)
        assert np.all(np.diff(y[o]) > 0), "lnW is not monotonic in delta"
        self.f = PchipInterpolator(y[o], x[o])
        self.lo, self.hi = float(y[o][0]), float(y[o][-1])
        # self-test: leave-one-out error of the inversion, in units of delta
        errs = []
        for i in range(2, len(x) - 2):
            m = np.ones(len(x), bool)
            m[o[i]] = False
            g = PchipInterpolator(y[o][m[o]], x[o][m[o]])
            errs.append(abs(10.0 ** -g(y[o[i]]) / 10.0 ** -x[o[i]] - 1.0))
        self.loo_rel_err = float(max(errs))

    def delta(self, lnw):
        if not (self.lo < lnw < self.hi):
            return None
        return float(10.0 ** -self.f(lnw))


# ------------------------------------------------------------------------- E
CURVE = None
PS = None


def bump_response(args):
    """Adaptive measurement of the threshold shift produced by +-eps of one bump."""
    j, centre, s, n = args
    p1 = PS * (1 - CFG["delta_1"])
    eps = CFG["eps_0"]
    log = []
    for _ in range(14):
        rp = one_run((p1, n, (centre, s, +eps)))
        rm = one_run((p1, n, (centre, s, -eps)))
        dp = CURVE.delta(np.log(rp["w_int"])) if rp["outcome"] < 0 else None
        dm = CURVE.delta(np.log(rm["w_int"])) if rm["outcome"] < 0 else None
        log.append({"eps": eps, "delta_plus": dp, "delta_minus": dm})
        if dp is None or dm is None:          # outside the dense window (or supercritical): too strong
            eps /= 3.0
            continue
        sp = p1 / (1 - dp) - PS        # threshold shift for +eps
        sm = p1 / (1 - dm) - PS
        if max(abs(sp), abs(sm)) < CFG["min_shift"] * PS and eps < CFG["eps_max"]:
            eps *= 4.0
            continue
        return {"j": j, "centre": centre, "eps": eps, "shift_plus": sp, "shift_minus": sm,
                "K": (sp - sm) / (2 * eps), "b_diag": (sp + sm) / eps ** 2, "log": log, "ok": True}
    return {"j": j, "centre": centre, "eps": eps, "log": log, "ok": False, "K": 0.0, "b_diag": 0.0}


def stage_e(n, pool, s):
    tag = f"E_kernel_s{s:g}"
    got = load(tag, n)
    if got:
        return got
    centres = np.arange(1, int(round(CFG["bump_r_max"] / s)) + 1) * s
    res = pool.map(bump_response, [(j, float(c), s, n) for j, c in enumerate(centres)])
    got = {"n": n, "s": s, "p_star": PS, "delta_1": CFG["delta_1"], "centres": centres.tolist(),
           "K": [r["K"] for r in res], "b_diag": [r["b_diag"] for r in res], "detail": res}
    save(tag, n, got)
    return got


# ------------------------------------------------------------------------- F
def bisect_bump(args):
    j, centre, s, n, eps = args
    out = {"j": j, "centre": centre, "eps": eps}
    for sgn in (+1, -1):
        ps, w = threshold(n, bump=(centre, s, sgn * eps), guess=PS, rel_tol=1e-11)
        out["p_plus" if sgn > 0 else "p_minus"] = ps
    out["K"] = (out["p_plus"] - out["p_minus"]) / (2 * eps)
    out["b_diag"] = (out["p_plus"] + out["p_minus"] - 2 * PS) / eps ** 2
    return out


def stage_f(n, pool, kernel):
    got = load("F_bisect_check", n)
    if got:
        return got
    cs = np.array(kernel["centres"])
    pick = [int(np.argmin(np.abs(cs - c))) for c in CFG["bisect_check_centres"]]
    res = pool.map(bisect_bump, [(j, float(cs[j]), kernel["s"], n, kernel["detail"][j]["eps"]) for j in pick])
    for r in res:
        r["K_method_B"] = kernel["K"][r["j"]]
        r["rel_diff"] = (r["K_method_B"] - r["K"]) / r["K"] if r["K"] != 0 else None
    got = {"n": n, "checks": res}
    save("F_bisect_check", n, got)
    return got


# ------------------------------------------------------------------------- M
def noise_sample(args):
    seed, n, hbar, kmax, dk = args
    p1 = PS * (1 - CFG["delta_1"])
    r = one_run((p1, n, ("noise", seed, hbar, kmax, dk)))
    d = CURVE.delta(np.log(r["w_int"])) if r["outcome"] < 0 else None
    return None if d is None else p1 / (1 - d) - PS


def stage_m(n, pool, kernel):
    """End-to-end check: evolve an ensemble with zero-point noise in the null data and compare the
    spread of the threshold with the linear-response prediction (hbar/16 pi^2) int_0^kmax k |K~|^2 dk."""
    got = load("M_ensemble", n)
    if got:
        return got
    hbar, dk, ns = CFG["mc_hbar"], CFG["mc_dk"], CFG["mc_samples"]
    c = np.array(kernel["centres"])
    a = vk.spline_coefficients(np.array(kernel["K"]), c, kernel["s"])
    kk = np.linspace(0.0, max(CFG["mc_kmax"]), 4001)
    _, cum = vk.spectral_cumulative(a, c, kernel["s"], kk)
    sets = []
    for i, kmax in enumerate(CFG["mc_kmax"]):
        res = pool.map(noise_sample, [(CFG["mc_seed"] + 100000 * i + j, n, hbar, kmax, dk) for j in range(ns)])
        x = np.array([v for v in res if v is not None]) / PS
        pred = np.sqrt(hbar * vk.HBAR_PREF * float(np.interp(kmax, kk, cum))) / PS
        sets.append({"kmax": kmax, "n_ok": int(x.size), "n_out_of_window": int(ns - x.size),
                     "mean": float(x.mean()), "mean_err": float(x.std(ddof=1) / np.sqrt(x.size)),
                     "std": float(x.std(ddof=1)), "std_err": float(x.std(ddof=1) / np.sqrt(2 * (x.size - 1))),
                     "std_predicted": float(pred), "ratio": float(x.std(ddof=1) / pred),
                     "skew": float(stats.skew(x)), "kurtosis_excess": float(stats.kurtosis(x)),
                     "shapiro_p": float(stats.shapiro(x).pvalue), "samples": np.sort(x).tolist()})
    got = {"n": n, "hbar": hbar, "lP_over_sigma": float(np.sqrt(hbar)), "dk": dk, "p_star": PS, "sets": sets}
    save("M_ensemble", n, got)
    return got


# ------------------------------------------------------------------------- T
def threshold_sample(args):
    seed, n, hbar, kmax, dk = args
    r = one_run((PS, n, ("noise", seed, hbar, kmax, dk)))
    return r["outcome"], r["mass"]


def stage_t(n, pool, kernel):
    """Ensemble AT the classical threshold p = p_*: zero-point noise alone decides the outcome.

    Checks, in the full nonlinear evolution, (i) that about half of the realisations collapse and
    (ii) that the mean black-hole mass scales as (l_P/sigma)^gamma, i.e. as hbar^(gamma/2), with the
    normalisation predicted from the response kernel and the classical mass law M(delta) measured
    in stage B."""
    got = load("T_threshold_ensemble", n)
    if got:
        return got
    lad = load("B_ladder", n)
    sup = sorted([((r["p"] - PS) / PS, r["mass"]) for r in lad["runs"] if r["p"] > PS and r["outcome"] > 0])
    ld, lm = np.log([x[0] for x in sup]), np.log([x[1] for x in sup])
    gam = lad["fit"]["mass"]["slope"]

    def mass_law(delta):                       # classical M(delta): ladder inside, power law outside
        x = np.log(delta)
        y = np.interp(x, ld, lm)
        y = np.where(x < ld[0], lm[0] + gam * (x - ld[0]), y)
        y = np.where(x > ld[-1], lm[-1] + gam * (x - ld[-1]), y)
        return np.exp(y)

    c = np.array(kernel["centres"])
    a = vk.spline_coefficients(np.array(kernel["K"]), c, kernel["s"])
    kmax, dk, ns = CFG["t_kmax"], CFG["mc_dk"], CFG["t_samples"]
    kk = np.linspace(0.0, kmax, 4001)
    _, cum = vk.spectral_cumulative(a, c, kernel["s"], kk)
    n_band = np.sqrt(vk.HBAR_PREF * cum[-1]) / PS            # width coefficient for k <= kmax
    sets = []
    for i, amp in enumerate(CFG["t_lp_over_sigma"]):
        hbar = amp ** 2
        res = pool.map(threshold_sample, [(CFG["mc_seed"] + 7000000 + 100000 * i + j, n, hbar, kmax, dk) for j in range(ns)])
        out = np.array([r[0] for r in res])
        mass = np.array([r[1] if r[0] > 0 else 0.0 for r in res])
        sig = n_band * amp                                    # predicted rms of delta = -shift/p*
        d = np.logspace(np.log10(sig) - 7, np.log10(sig) + 0.9, 6000)
        pdf = np.exp(-0.5 * (d / sig) ** 2) / (sig * np.sqrt(2 * np.pi))
        pred = float(np.trapezoid(mass_law(d) * pdf, d))
        nb = int((out > 0).sum())
        sets.append({"lP_over_sigma": amp, "n": ns, "n_bh": nb, "frac_bh": nb / ns, "frac_err": float(0.5 / np.sqrt(ns)),
                     "mean_mass": float(mass.mean()), "mean_mass_err": float(mass.std(ddof=1) / np.sqrt(ns)),
                     "mean_mass_predicted": pred, "ratio": float(mass.mean() / pred),
                     "median_mass_of_bh": float(np.median(mass[out > 0])) if nb else None,
                     "seed0": CFG["mc_seed"] + 7000000 + 100000 * i, "outcomes": [int(x) for x in out],
                     "mass_by_seed": mass.tolist(), "masses": np.sort(mass[out > 0]).tolist()})
    amps = np.array([st["lP_over_sigma"] for st in sets])
    mm = np.array([st["mean_mass"] for st in sets])
    sl, ic, rv, _, se = stats.linregress(np.log(amps), np.log(mm))
    got = {"n": n, "kmax": kmax, "N_width_band_limited": float(n_band), "gamma_mass_law": float(gam), "sets": sets,
           "fit_exponent_mean_mass_vs_lP": float(sl), "fit_exponent_err": float(se)}
    save("T_threshold_ensemble", n, got)
    return got


# ------------------------------------------------------------------------- G
def stage_g(n, kernel, ps):
    s = kernel["s"]
    c = np.array(kernel["centres"])
    kb = np.array(kernel["K"])
    a = vk.spline_coefficients(kb, c, s)
    q_r = vk.q_matrix_realspace(c, s, nq=5000)
    i_r = vk.width_integral(a, q_r)
    q_f = vk.q_matrix_fourier(c, s)
    i_f = vk.width_integral(a, q_f)
    # state variant: positive frequency with respect to the affine parameter of the initial cone
    rr = cn.initial_grid(R_MAX, 8000)
    _, g, _, _, _ = cn.cone_fields(rr, ps * FAM.h_unit(rr))
    lam = np.concatenate(([0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(rr)))) + rr[0]
    # lambda(0) = 0 at the vertex; beyond the grid the field vanishes and g is constant
    rr0 = np.concatenate(([0.0], rr, [rr[-1] + 5.0]))
    lam0 = np.concatenate(([0.0], lam, [lam[-1] + 5.0 * g[-1]]))
    i_aff = vk.width_integral(a, vk.q_matrix_realspace(c, s, x_of_r=lambda r: np.interp(r, rr0, lam0), nq=5000))
    # state variant: positive frequency in the advanced time of a weak-field (Vaidya-like) past,
    # dv/dr = 2 g / gbar along the cone - the geometric-optics image of the in-vacuum (suggested by the review)
    gb = cn.cone_fields(rr, ps * FAM.h_unit(rr))[2]
    adv = np.concatenate(([0.0], np.cumsum(0.5 * (g[1:] / gb[1:] + g[:-1] / gb[:-1]) * np.diff(rr)))) + rr[0]
    adv0 = np.concatenate(([0.0], adv, [adv[-1] + 5.0 * g[-1] / gb[-1]]))
    i_adv = vk.width_integral(a, vk.q_matrix_realspace(c, s, x_of_r=lambda r: np.interp(r, rr0, adv0), nq=5000))
    k = np.linspace(0.0, 60.0, 6001)
    dens, cum = vk.spectral_cumulative(a, c, s, k)
    rs = np.linspace(0.0, c.max() + 2 * s, 2001)
    kv = vk.kernel_values(a, c, s, rs)
    sig = vk.sigma_p(i_r)
    out = {"n": n, "s": s, "p_star": ps, "I_realspace_vertex_cut": i_r, "I_fourier_uncut": i_f,
           "I_affine_state": i_aff, "sigma_p_over_lP": sig, "N_width": sig / ps * CFG["sigma"],
           "N_width_fourier": vk.sigma_p(i_f) / ps * CFG["sigma"],
           "N_width_affine_state": vk.sigma_p(i_aff) / ps * CFG["sigma"],
           "N_width_advanced_time_state": vk.sigma_p(i_adv) / ps * CFG["sigma"],
           "K_at_vertex": vk.vertex_coefficient(a, c, s), "max_abs_K": float(np.max(np.abs(kv))),
           "g_max_initial_cone": float(g.max()),
           "max_2m_r_initial_cone": float(np.max(1.0 - cn.cone_fields(rr, ps * FAM.h_unit(rr))[2] / g)),
           "affine_over_areal_at_r_max": float(lam[-1] / rr[-1]),
           "k": k[::20].tolist(), "spectral_density": dens[::20].tolist(), "spectral_cumulative": cum[::20].tolist(),
           "k_half": float(k[np.searchsorted(cum, 0.5 * cum[-1])]), "k_99": float(k[np.searchsorted(cum, 0.99 * cum[-1])]),
           "r": rs[::5].tolist(), "K_of_r": kv[::5].tolist(), "spline_coefficients": a.tolist()}
    save(f"G_width_s{s:g}", n, out)
    return out


def main():
    global CURVE, PS
    n = int(sys.argv[1])
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    stages = sys.argv[3] if len(sys.argv) > 3 else "ABCDEFG"
    spacings = [float(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else CFG["bump_spacings"]
    t0 = time.time()
    a = stage_a(n)
    PS = a["p_star"]
    print(f"[A] N={n} p* = {PS:.13f} (bracket {a['bracket']:.1e})", flush=True)
    if "D" in stages or "E" in stages:
        with get_context("fork").Pool(workers) as pool:
            d = stage_d(n, pool, PS)
    else:
        d = load("D_curve", n)
    if d:
        CURVE = Curve(d)
        print(f"[D] curve ok; leave-one-out inversion error {CURVE.loo_rel_err:.1e} (relative, in delta); "
              f"dlnW for a 1e-6 change of delta: {np.round(d['noise_test_dlnW_for_1e-6'], 9).tolist()}", flush=True)
    with get_context("fork").Pool(workers) as pool:      # forked after CURVE and PS are set
        if "B" in stages:
            b = stage_b(n, pool, PS)
            for k_, v in b["fit"].items():
                print(f"[B] {k_}: slope {v['slope']:+.4f} +- {v['slope_err']:.4f}; with wiggle {v['slope_with_wiggle']:+.4f}, "
                      f"period {v['wiggle_period_ln_delta']:.2f}, amplitude {v['wiggle_amplitude']:.3f}", flush=True)
        if "C" in stages:
            c = stage_c(n, PS)
            print(f"[C] Delta = {c['Delta_estimate']:.3f} +- {c['Delta_scatter']:.3f}; u_* = {c['u_star']:.8f}; "
                  f"label at u_*: {c['label_reaching_centre_at_u_star']}", flush=True)
        kernels = {}
        if "E" in stages:
            for s in spacings:
                kernels[s] = stage_e(n, pool, s)
                bad = [r["j"] for r in kernels[s]["detail"] if not r["ok"]]
                print(f"[E] s={s}: {len(kernels[s]['K'])} bumps, failed: {bad}", flush=True)
        if "F" in stages and kernels:
            f = stage_f(n, pool, kernels[spacings[0]])
            for r in f["checks"]:
                print(f"[F] centre {r['centre']:.2f}: K bisection {r['K']:+.6e}, method B {r['K_method_B']:+.6e}, "
                      f"rel diff {r['rel_diff']}", flush=True)
    if "M" in stages:
        ker = load(f"E_kernel_s{spacings[0]:g}", n)
        with get_context("fork").Pool(workers) as pool:
            m = stage_m(n, pool, ker)
        for st in m["sets"]:
            print(f"[M] kmax={st['kmax']}: std of p*/p* = {st['std']:.4e} +- {st['std_err']:.1e}, predicted {st['std_predicted']:.4e}, "
                  f"ratio {st['ratio']:.3f}; mean {st['mean']:+.2e} +- {st['mean_err']:.1e}; skew {st['skew']:+.2f}; "
                  f"Shapiro p = {st['shapiro_p']:.2f}; {st['n_out_of_window']} outside window", flush=True)
    if "T" in stages:
        ker = load(f"E_kernel_s{spacings[0]:g}", n)
        with get_context("fork").Pool(workers) as pool:
            t = stage_t(n, pool, ker)
        for st in t["sets"]:
            print(f"[T] l_P/sigma={st['lP_over_sigma']:.0e}: collapsed {st['n_bh']}/{st['n']} = {st['frac_bh']:.3f} +- {st['frac_err']:.3f}; "
                  f"<M> = {st['mean_mass']:.4e} +- {st['mean_mass_err']:.1e}, predicted {st['mean_mass_predicted']:.4e}, ratio {st['ratio']:.3f}", flush=True)
        print(f"[T] <M> ~ (l_P/sigma)^{t['fit_exponent_mean_mass_vs_lP']:.3f} +- {t['fit_exponent_err']:.3f}  (gamma of the mass law {t['gamma_mass_law']:.3f})", flush=True)
    if "G" in stages:
        for s in spacings:
            ker = load(f"E_kernel_s{s:g}", n)
            if ker:
                g = stage_g(n, ker, PS)
                print(f"[G] s={s}: N_width = {g['N_width']:.5f} (Fourier/uncut {g['N_width_fourier']:.5f}, affine state "
                      f"{g['N_width_affine_state']:.5f}); K(0) = {g['K_at_vertex']:.3e}, max|K| = {g['max_abs_K']:.3e}; "
                      f"k_half = {g['k_half']:.2f}, k_99 = {g['k_99']:.2f}", flush=True)
    print(f"done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
