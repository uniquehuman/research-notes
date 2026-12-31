"""Figures for report.md (and, with --ru, for report_ru.md), drawn only from files in results/.

Style follows one fixed, validated categorical order (blue, orange, aqua, yellow),
2 px lines, solid hairline grid, text in ink colours, legends for two or more
series plus sparing direct labels.  The numbers behind every figure are the JSON
files named in each function (they are the table view).

Usage: python scripts/make_figures.py [N]      (N = grid size of the calibration to plot)
"""
import json
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ncc import choptuik_null as cn  # noqa: E402
from ncc import normal_form as nf  # noqa: E402

RUSSIAN = "--ru" in sys.argv
RES, FIG = ROOT / "results", ROOT / "figures" / ("ru" if RUSSIAN else "")
FIG.mkdir(parents=True, exist_ok=True)


def L(en, ru):
    """Label in the chosen language."""
    return ru if RUSSIAN else en


SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
    "axes.edgecolor": INK2, "axes.labelcolor": INK2, "axes.titlecolor": INK, "axes.titlesize": 10.5,
    "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8, "grid.linestyle": "-",
    "lines.linewidth": 2.0, "lines.markersize": 6.5, "legend.frameon": False, "legend.fontsize": 9,
    "mathtext.fontset": "dejavusans",
})


def load(name):
    f = RES / name
    return json.loads(f.read_text()) if f.exists() else None


def finest(n, stem):
    """Stage file for the finest bump spacing available at grid size n."""
    for sp in ("0.1", "0.2", "0.4"):
        d = load(f"choptuik/{stem}_s{sp}_N{n}.json")
        if d is not None:
            return d
    return None


def save(fig, name):
    fig.savefig(FIG / name, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def marker_kw(color):
    return dict(marker="o", ls="none", color=color, markeredgecolor=SURFACE, markeredgewidth=1.2)


# ----------------------------------------------------------------------------- fig 1
def fig_threshold_probability():
    d = load("v0_normal_form.json")
    if d is None:
        return
    fig, ax = plt.subplots(1, 3, figsize=(14.0, 4.1), layout="constrained")
    # (a) synthetic saddle flow
    e = d["saddle_flow"]["ensemble"]
    x = np.array([r["x"] for r in e])
    xx = np.linspace(-2.6, 2.6, 300)
    sp = d["saddle_flow"]["sigma_p"]
    shift = d["saddle_flow"]["median_shift_in_p"] / sp
    ax[0].plot(xx, nf.p_proxy(xx, 1.0), color=S1, label=L("Φ, linear formula", "Φ, линейная формула"))
    ax[0].plot(xx, nf.p_proxy(xx - shift, 1.0), color=S2, label=L("with the shift of the median", "со сдвигом медианы"))
    ax[0].errorbar(x, [r["P_direct"] for r in e], yerr=[2 * r["err"] for r in e], color=S3, ecolor=S3,
                   elinewidth=1.2, capsize=0, label=L("ensemble, ±2σ", "ансамбль, ±2σ"), **{k: v for k, v in marker_kw(S3).items() if k != "color"})
    ax[0].set_xlabel("(p − p*) / σ_p")
    ax[0].set_ylabel(L("probability of collapse", "вероятность коллапса"))
    ax[0].set_title(L("Synthetic flow (not GR)", "Синтетический поток (не ОТО)"))
    ax[0].legend(loc="upper left")
    # (b) quantum toy: differences from the linear formula
    cfg = [c for c in d["quantum_toy"]["configs"] if c["label"].startswith("coherent") and abs(c["hbar"] - 0.04) < 1e-9][0]
    xs = np.array([p["x"] for p in cfg["points"]])
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].plot(xs, [1e3 * (p["P_Q"] - p["P_lin"]) for p in cfg["points"]], color=S1, marker="o", markeredgecolor=SURFACE,
               label=L("quantum evolution − Φ", "квантовая эволюция − Φ"))
    ax[1].plot(xs, [1e3 * (p["P_TWA"] - p["P_lin"]) for p in cfg["points"]], color=S2, marker="o", markeredgecolor=SURFACE,
               label=L("classical ensemble − Φ", "классический ансамбль − Φ"))
    ax[1].set_xlabel(L("offset of the packet centre, in σ_G", "смещение центра пакета, в σ_G"))
    ax[1].set_ylabel(L("difference of probabilities × 10³", "разность вероятностей × 10³"))
    ax[1].set_title(L("Quantum toy model, ħ = 0.04", "Квантовая игрушка, ħ = 0.04"))
    ax[1].legend(loc="lower right")
    # (c) scaling with hbar
    coh = sorted([c for c in d["quantum_toy"]["configs"] if c["label"].startswith("coherent")], key=lambda c: c["hbar"])
    hb = np.array([c["hbar"] for c in coh])
    dq = np.array([c["max_abs_PQ_minus_PTWA"] for c in coh])
    ax[2].loglog(hb, dq, **marker_kw(S1), label=L("max |P_q − P_ens|", "max |P_кв − P_анс|"))
    ax[2].loglog(hb, dq[0] * hb / hb[0], color=INK2, lw=1.0, label="∝ ħ")
    ax[2].set_xlabel(L("ħ (in the units of the problem)", "ħ (в единицах задачи)"))
    ax[2].set_ylabel(L("largest difference of probabilities", "наибольшая разность вероятностей"))
    ax[2].set_title(L("Quantum calculation against ensemble", "Квантовый расчёт против ансамбля"))
    ax[2].legend(loc="upper left")
    save(fig, "fig1_threshold_probability.png")


# ----------------------------------------------------------------------------- fig 2
def fig_choptuik_scaling(n):
    b = load(f"choptuik/B_ladder_N{n}.json")
    if b is None:
        return
    ps = b["p_star"]
    sup = [r for r in b["runs"] if r["p"] > ps and r["outcome"] > 0]
    sub = [r for r in b["runs"] if r["p"] < ps and r["outcome"] < 0]
    fig, ax = plt.subplots(1, 3, figsize=(14.0, 4.1), layout="constrained")
    for a_, runs, key, name, sgn in ((ax[0], sup, "mass", L("black hole mass M / σ", "масса чёрной дыры M / σ"), +1),
                                     (ax[1], sub, "max_h1", L("max |h₁| · σ  (inverse scale of the core)", "max |h₁| · σ  (обратный масштаб ядра)"), -1)):
        dl = np.array([abs(r["p"] - ps) / ps for r in runs])
        y = np.array([r[key] for r in runs])
        f = b["fit"][key]
        a_.loglog(dl, y, **marker_kw(S1))
        m = (dl < 2e-3) & (dl > 5e-9)
        c0 = np.exp(np.mean(np.log(y[m]) - f["slope"] * np.log(dl[m])))
        a_.loglog(dl, c0 * dl ** f["slope"], color=INK2, lw=1.0)
        a_.set_xlabel("|p − p*| / p*")
        a_.set_ylabel(name)
        a_.text(0.04, 0.92 if sgn > 0 else 0.05, L(f"slope {f['slope']:+.3f} ± {f['slope_err']:.3f}", f"наклон {f['slope']:+.3f} ± {f['slope_err']:.3f}").replace("-", "−"), transform=a_.transAxes, color=INK)
    ax[0].set_title(L(f"Above threshold (grid of {n} points)", f"Выше порога (сетка {n} точек)"))
    ax[1].set_title(L("Below threshold", "Ниже порога"))
    # residual wiggle of the mass law
    dl = np.array([abs(r["p"] - ps) / ps for r in sup])
    y = np.array([r["mass"] for r in sup])
    f = b["fit"]["mass"]
    m = (dl < 2e-3) & (dl > 5e-9)
    res = np.log(y[m]) - f["slope"] * np.log(dl[m])
    res -= res.mean()
    ax[2].plot(np.log(dl[m]), res, color=S1, marker="o", markeredgecolor=SURFACE)
    ax[2].axhline(0, color=INK2, lw=0.8)
    ax[2].set_xlabel("ln(|p − p*| / p*)")
    ax[2].set_ylabel(L("ln M − straight line", "ln M − прямая"))
    ax[2].set_title(L(f"Modulation of the mass law, period {f['wiggle_period_ln_delta']:.2f}", f"Модуляция закона масс, период {f['wiggle_period_ln_delta']:.2f}"))
    save(fig, "fig2_choptuik_scaling.png")


# ----------------------------------------------------------------------------- fig 3
def fig_response_kernel(n):
    g = finest(n, "G_width")
    e = finest(n, "E_kernel")
    c = load(f"choptuik/C_echo_N{n}.json")
    cfg = json.loads((ROOT / "configs" / "choptuik_calibration.json").read_text())
    if g is None or e is None:
        return
    fam = cn.GaussianShell(cfg["r0"], cfg["sigma"])
    r = np.array(g["r"])
    fig, ax = plt.subplots(2, 1, figsize=(8.6, 6.2), sharex=True, gridspec_kw={"height_ratios": [1, 1.5]})
    ax[0].plot(r, g["p_star"] * fam.h_unit(r), color=S2)
    ax[0].set_ylabel(L("h(r) = ∂ᵣ(rφ) at p = p*", "h(r) = ∂ᵣ(rφ) при p = p*"))
    ax[0].set_title(L("Initial data on the null cone u = 0", "Начальные данные на нулевом конусе u = 0"))
    ax[1].axhline(0, color=INK2, lw=0.8)
    ax[1].plot(r, g["K_of_r"], color=S1, label=L("spline through the measured responses", "сплайн по измеренным откликам"))
    ax[1].plot(e["centres"], np.array(e["K"]) / e["s"], label=L("response to a single bump, K_j / s", "отклик на отдельный выступ, K_j / s"), **marker_kw(S3))
    r_lc = c["label_reaching_centre_at_u_star"] if c else None
    if r_lc:
        for a_ in ax:
            a_.axvline(r_lc, color=INK2, lw=1.0)
        ax[1].text(r_lc - 0.08, 0.62 * ax[1].get_ylim()[0], L("past light cone of the\naccumulation point", "световой конус прошлого\nточки накопления"), ha="right", va="center", color=INK2, fontsize=9)
    ax[1].set_xlabel(L("areal radius on the initial cone, r / σ", "ареальный радиус на начальном конусе, r / σ"))
    ax[1].set_ylabel(L("K(r) = δp* / δh(r),  in 1/σ", "K(r) = δp* / δh(r),  в 1/σ"))
    ax[1].set_title(L("Response of the threshold to a perturbation of the null data", "Отклик порога на возмущение нулевых данных"))
    ax[1].legend(loc="lower left")
    save(fig, "fig3_response_kernel.png")


# ----------------------------------------------------------------------------- fig 4
def fig_uv_convergence(n):
    g = finest(n, "G_width")
    c = load(f"choptuik/C_echo_N{n}.json")
    if g is None:
        return
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.0), layout="constrained")
    k = np.array(g["k"])
    cum = np.array(g["spectral_cumulative"])
    ax[0].semilogx(k[1:], cum[1:] / cum[-1], color=S1)
    ax[0].axhline(1.0, color=INK2, lw=0.8)
    ax[0].axvline(g["k_half"], color=INK2, lw=0.8)
    ax[0].text(g["k_half"] * 1.1, 0.08, L(f"half of the contribution at k ≈ {g['k_half']:.1f}/σ", f"половина вклада при k ≈ {g['k_half']:.1f}/σ"), color=INK2, fontsize=9)
    ax[0].set_xlabel(L("wave number k · σ", "волновое число k · σ"))
    ax[0].set_ylabel(L("cumulative share  ∫₀ᵏ k′|K̃|² dk′ / I", "накопленная доля  ∫₀ᵏ k′|K̃|² dk′ / I"))
    ax[0].set_title(L("Convergence of the vacuum variance of the threshold", "Сходимость вакуумной дисперсии порога"))
    r_lc = c["label_reaching_centre_at_u_star"] if c else None
    if r_lc:
        r = np.array(g["r"])
        kv = np.abs(np.array(g["K_of_r"]))
        m = (r < r_lc - 0.05) & (r > r_lc - 4.0)
        ax[1].loglog(r_lc - r[m], kv[m], color=S1, label=L("spline through the responses of method B", "сплайн по откликам метода B"))
        f = load(f"choptuik/F_bisect_check_N{n}.json")
        e = load(f"choptuik/E_kernel_s0.2_N{n}.json")
        if f and e:
            fc = np.array([x["centre"] for x in f["checks"]])
            fk = np.abs(np.array([x["K"] for x in f["checks"]])) / e["s"]
            mm = (fc < r_lc - 0.05) & (fc > r_lc - 4.0)
            ax[1].loglog(r_lc - fc[mm], fk[mm], label=L("bisection (method A), |K_j| / s", "бисекция (метод A), |K_j| / s"), **marker_kw(S2))
        # rays that arrive after the reference run has left the critical solution: the tangent method is not valid
        ax[1].axvspan(r_lc - r[m].max(), r_lc - 7.0, color=INK2, alpha=0.10, lw=0)
        ax[1].text(0.03, 0.95, L("method B\nnot applicable", "метод B\nнеприменим"), transform=ax[1].transAxes, color=INK2, fontsize=9, va="top")
        ax[1].set_xlabel(L("distance to the past light cone, (r_lc − r) / σ", "расстояние до светового конуса прошлого, (r_lc − r) / σ"))
        ax[1].set_ylabel(L("|K(r)|, in 1/σ", "|K(r)|, в 1/σ"))
        ax[1].set_title(L("Response near the edge of the domain of influence", "Отклик у края области влияния"))
        ax[1].legend(loc="lower right")
    save(fig, "fig4_uv_convergence.png")


# ----------------------------------------------------------------------------- fig 5
def fig_regime_diagram(n):
    g = finest(n, "G_width")
    nw = g["N_width"] if g else 1.0
    gam = 0.374
    eps = np.logspace(-42, -2, 400)
    b = nf.regime_boundaries(eps, gam, n_width=nw)
    fig, ax = plt.subplots(figsize=(8.8, 6.0))
    lo = 1e-120
    ax.fill_between(eps, b["width"], 1.0, color=S1, alpha=0.10, lw=0)
    ax.fill_between(eps, b["shift"], b["width"], color=S2, alpha=0.10, lw=0)
    ax.fill_between(eps, b["planck"], b["shift"], color=S3, alpha=0.10, lw=0)
    ax.fill_between(eps, lo, b["planck"], color=S4, alpha=0.10, lw=0)
    ax.loglog(eps, b["width"], color=S1, label=L(f"spread of the growing mode = distance to the threshold: δ = N·ε,  N = {nw:.3f} (measured)", f"разброс растущей моды = расстоянию до порога: δ = N·ε,  N = {nw:.3f} (измерено)"))
    ax.loglog(eps, b["shift"], color=S2, label=L("shift of the threshold by mean backreaction: δ ~ ε² (coefficient not computed, set to 1)", "сдвиг порога средней обратной реакцией: δ ~ ε² (коэффициент не вычислен, взят 1)"))
    ax.loglog(eps, b["planck"], color=S3, label=L("departure from the critical solution at the Planck scale: δ = ε^(1/γ)", "уход от критического решения на планковском масштабе: δ = ε^(1/γ)"))
    ax.set_ylim(lo, 1.0)
    ax.set_xlim(eps[0], eps[-1])
    ax.set_xlabel("ε = ℓ_P / L₀")
    ax.set_ylabel(L("δ = |p − p*| / p*  (realised distance to the threshold)", "δ = |p − p*| / p*  (реализованное расстояние до порога)"))
    ax.set_title(L("Regimes near the threshold of scalar-field collapse (γ = 0.374)", "Режимы вблизи порога коллапса скалярного поля (γ = 0.374)"))
    for xt, yt, txt in ((1e-36, 1e-12, L("classical deterministic regime", "классический детерминированный режим")),
                        (1e-22, 1e-33, L("random outcome; semiclassical geometry\n(reached by any preparation with |p − p*| < N·ε·p*)", "исход случаен; геометрия полуклассическая\n(достигается при любой подготовке с |p − p*| < N·ε·p*)")),
                        (1e-16, 1e-58, L("threshold shift comparable to δ (probability ~ ε)", "сдвиг порога сравним с δ (вероятность ~ ε)")),
                        (1e-12, 1e-100, L("Planckian curvature: theory not under control\n(probability ~ ε^(1/γ − 1))", "планковская кривизна: теория не контролируется\n(вероятность ~ ε^(1/γ − 1))"))):
        ax.text(xt, yt, txt, color=INK, fontsize=9, ha="center", va="center")
    for ev, name in ((1.6e-35, L("L₀ = 1 m", "L₀ = 1 м")), (1.1e-25, L("R_H at M_H = 10²⁰ g", "R_H при M_H = 10²⁰ г"))):
        ax.axvline(ev, color=INK2, lw=0.8)
        ax.text(ev * 1.6, 3e-118, name, color=INK2, fontsize=8.5, rotation=90, va="bottom")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.13))
    save(fig, "fig5_regime_diagram.png")


# ----------------------------------------------------------------------------- fig 6
def fig_mass_statistics():
    gam, sig = 0.374, 1.0          # everything in units of sigma_C
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.0), layout="constrained")
    lnm = np.linspace(-9, 1.2, 600)
    m = np.exp(lnm)
    for off, col in ((0.0, S1), (2.0, S2), (5.0, S3)):
        ax[0].plot(lnm, m * nf.mass_pdf(m, off * sig, sig, gam), color=col,
                   label=f"(p − p*)·a = {off:g} σ_C")
    ax[0].set_xlabel("ln( M / (M₀ σ_C^γ) )")
    ax[0].set_ylabel("dP / d ln M")
    ax[0].set_title(L("Mass distribution with a smeared threshold", "Распределение массы при размытом пороге"))
    ax[0].legend(loc="upper left")
    xo = np.linspace(-3, 6, 181)
    mq = np.array([nf.mean_mass(x, sig, gam) for x in xo])
    ax[1].plot(xo, mq, color=S1, label=L("with zero-point fluctuations", "с нулевыми флуктуациями"))
    ax[1].plot(xo, np.where(xo > 0, np.abs(xo) ** gam, 0.0), color=S2, label=L("classical law (p − p*)^γ", "классический закон (p − p*)^γ"))
    ax[1].plot([0], [nf.mean_mass_at_threshold(sig, gam)], **marker_kw(S1))
    ax[1].text(0.25, nf.mean_mass_at_threshold(sig, gam) - 0.07, L(f"⟨M⟩ at threshold = {nf.mean_mass_at_threshold(1.0, gam):.3f} M₀ σ_C^γ ∝ ħ^(γ/2)", f"⟨M⟩ на пороге = {nf.mean_mass_at_threshold(1.0, gam):.3f} M₀ σ_C^γ ∝ ħ^(γ/2)"),
               color=INK, fontsize=9, va="top")
    ax[1].set_xlabel("(p − p*)·a / σ_C")
    ax[1].set_ylabel("⟨M⟩ / (M₀ σ_C^γ)")
    ax[1].set_title(L("Mean mass: non-analytic in ħ at the threshold", "Средняя масса: неаналитичность по ħ на пороге"))
    ax[1].legend(loc="upper left")
    save(fig, "fig6_mass_statistics.png")


# ----------------------------------------------------------------------------- fig 7
def fig_squeezing():
    d = load("v0_normal_form.json")
    if d is None:
        return
    s = d["squeezing"]
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.0), layout="constrained")
    r = np.array(s["r"])
    ax[0].semilogy(r, np.array(s["spread_formula"]) / s["sig0"], color=S1, label=L("formula", "формула"))
    ax[0].semilogy(r, np.array(s["spread_mc"]) / s["sig0"], label=L("Monte Carlo", "Монте-Карло"), **marker_kw(S2))
    ax[0].semilogy(r, np.exp(-r), color=INK2, lw=1.0, label=L("linear order e^(−r)", "линейный порядок e^(−r)"))
    ax[0].axhline(s["floor_formula"] / s["sig0"], color=INK2, lw=0.8)
    ax[0].text(0.1, s["floor_formula"] / s["sig0"] * 0.72, L("optimum of the family: √(3/2)·|b|^(1/3)·σ₀^(4/3)", "оптимум семейства: √(3/2)·|b|^(1/3)·σ₀^(4/3)"), color=INK2, fontsize=9)
    ax[0].set_xlabel(L("squeezing parameter r", "параметр сжатия r"))
    ax[0].set_ylabel(L("spread of G in units of the vacuum σ₀", "разброс G в единицах вакуумного σ₀"))
    ax[0].set_title(L("Gaussian squeezing: an optimum, not a bound", "Гауссово сжатие: оптимум, но не граница"))
    ax[0].legend(loc="upper center")
    q = [c for c in d["quantum_toy"]["configs"] if c["label"].startswith("squeezed")]
    rr = np.array([c["r"] for c in q])
    ax[1].plot(rr, [c["effective_width_over_linear"] for c in q], color=S1, marker="o", markeredgecolor=SURFACE)
    ax[1].axhline(1.0, color=INK2, lw=0.8)
    ax[1].set_xlabel(L("squeezing parameter r", "параметр сжатия r"))
    ax[1].set_ylabel(L("width of the transition / linear estimate", "ширина перехода / линейная оценка"))
    ax[1].set_title(L("Quantum toy model, ħ = 0.02: exact calculation", "Квантовая игрушка, ħ = 0.02: точный расчёт"))
    save(fig, "fig7_squeezing.png")


# ----------------------------------------------------------------------------- fig 8
def fig_model_comparison(n):
    g = finest(n, "G_width")
    if g is None:
        return
    nw = g["N_width"]
    x = np.linspace(-3.5 * nw, 3.5 * nw, 400)
    fig, ax = plt.subplots(figsize=(8.2, 4.4))
    ax.axvspan(-nf.Z90 * nw, nf.Z90 * nw, color=S1, alpha=0.10, lw=0)
    ax.plot(x, (x > 0).astype(float), color=INK2, lw=1.4, label=L("A: classical GR, fixed data", "A: классическая ОТО, фиксированные данные"))
    ax.plot(x, nf.p_proxy(x, nw), color=S1, label=L("B: linear response × vacuum covariance (all k)", "B: линейный отклик × вакуумная ковариация (все k)"))
    m = load(f"choptuik/M_ensemble_N{n}.json")
    if m:
        st = m["sets"][-1]
        xs_ = np.array(st["samples"]) / m["lP_over_sigma"]
        ax.plot(xs_, (np.arange(xs_.size) + 0.5) / xs_.size, color=S2, lw=1.6, drawstyle="steps-mid",
                label=L(f"B: direct evolution of {xs_.size} noise realisations (k ≤ {st['kmax']:g}/σ)", f"B: прямая эволюция {xs_.size} реализаций шума (k ≤ {st['kmax']:g}/σ)"))
    ax.set_xlabel(L("(p − p*) / p*  in units of ℓ_P / σ_pulse", "(p − p*) / p*  в единицах ℓ_P / σ_имп"))
    ax.set_ylabel(L("probability of forming a trapped surface", "вероятность образования захваченной поверхности"))
    ax.set_title(L("Choptuik threshold for a Gaussian shell: models A and B", "Порог Чоптуика для гауссовой оболочки: модели A и B"))
    ax.text(nf.Z90 * nw * 1.08, 0.30, L(f"10–90 % width:\n{nf.WIDTH_10_90 * nw:.3f} ℓ_P/σ_pulse", f"ширина 10–90 %:\n{nf.WIDTH_10_90 * nw:.3f} ℓ_P/σ_имп"), color=INK, fontsize=9)
    ax.legend(loc="upper left")
    fig.text(0.125, -0.04, L("C (one-loop effective theory) and D (the formalism of the paper at the order of (6.9)) agree with B at this order "
             "by construction;\nno separate curves were computed for them. A threshold shift of order (ℓ_P/σ_pulse)² cannot be seen in this plot.", "C (однопетлевая эффективная теория) и D (формализм статьи в порядке (6.9)) в этом порядке совпадают с B "
             "по построению;\nотдельные кривые для них не вычислялись. Сдвиг порога порядка (ℓ_P/σ_имп)² на рисунке неразличим."),
             color=INK2, fontsize=8.5, va="top")
    save(fig, "fig8_model_comparison.png")


# ----------------------------------------------------------------------------- fig 9
def fig_threshold_ensemble(n):
    t = load(f"choptuik/T_threshold_ensemble_N{n}.json")
    if t is None:
        return
    amp = np.array([st["lP_over_sigma"] for st in t["sets"]])
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 4.0), layout="constrained")
    ax[0].errorbar(amp, [st["mean_mass"] for st in t["sets"]], yerr=[2 * st["mean_mass_err"] for st in t["sets"]],
                   ecolor=S1, elinewidth=1.2, label=L("direct evolution of the ensemble (±2σ)", "прямая эволюция ансамбля (±2σ)"), **marker_kw(S1))
    ax[0].plot(amp, [st["mean_mass_predicted"] for st in t["sets"]], color=S2,
               label=L("Gaussian mean: kernel + mass law", "гауссово среднее: ядро + закон масс"))
    # seed-by-seed prediction from the measured kernel (computed by analyze_choptuik.py)
    sm = (load("choptuik/summary.json") or {}).get("threshold_ensemble", {}).get(str(n), {}).get("sets", [])
    sw = [st.get("mean_mass_predicted_for_these_seeds") for st in sm]
    if sw and all(sw):
        ax[0].plot(amp * 1.18, sw, label=L("prediction for the same noise realisations", "предсказание для тех же реализаций шума"), **marker_kw(S3))
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xlabel(L("ℓ_P / σ_pulse  (amplitude of the vacuum noise)", "ℓ_P / σ_имп  (амплитуда вакуумного шума)"))
    ax[0].set_ylabel(L("mean black hole mass ⟨M⟩ / σ_pulse", "средняя масса чёрной дыры ⟨M⟩ / σ_имп"))
    ax[0].set_title(L(f"At the classical threshold: ⟨M⟩ ∝ (ℓ_P/σ)^{t['fit_exponent_mean_mass_vs_lP']:.2f}", f"На классическом пороге: ⟨M⟩ ∝ (ℓ_P/σ)^{t['fit_exponent_mean_mass_vs_lP']:.2f}"))
    ax[0].legend(loc="upper left")
    ax[1].errorbar(amp, [st["frac_bh"] for st in t["sets"]], yerr=[2 * st["frac_err"] for st in t["sets"]],
                   ecolor=S1, elinewidth=1.2, **marker_kw(S1))
    ax[1].axhline(0.5, color=INK2, lw=1.0)
    nb = [st.get("n_bh_predicted_for_these_seeds") for st in sm]
    if nb and all(v is not None for v in nb):
        ax[1].plot(amp * 1.18, np.array(nb) / np.array([st["n"] for st in sm]), label=L("prediction for the same noise realisations", "предсказание для тех же реализаций шума"), **marker_kw(S3))
        ax[1].errorbar([], [], yerr=[], label=L("direct evolution of the ensemble (±2σ)", "прямая эволюция ансамбля (±2σ)"), ecolor=S1, elinewidth=1.2, **marker_kw(S1))
        ax[1].legend(loc="lower right")
    ax[1].set_xscale("log")
    ax[1].set_ylim(0.0, 1.0)
    ax[1].set_xlabel(L("ℓ_P / σ_pulse", "ℓ_P / σ_имп"))
    ax[1].set_ylabel(L("share of realisations with a black hole", "доля реализаций с чёрной дырой"))
    ax[1].set_title(L("At p = p* the noise decides the outcome", "Исход при p = p* решает шум"))
    save(fig, "fig9_threshold_ensemble.png")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--ru"]
    n = int(args[0]) if args else 400  # the grid shown in the report; 800 is also available
    fig_threshold_probability()
    fig_choptuik_scaling(n)
    fig_response_kernel(n)
    fig_uv_convergence(n)
    fig_regime_diagram(n)
    fig_mass_statistics()
    fig_squeezing()
    fig_model_comparison(n)
    fig_threshold_ensemble(n)
