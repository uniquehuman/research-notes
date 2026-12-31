#!/usr/bin/env python3
"""Figures of the note (11 Dec 2026), in the style of paper I (pbhgr/scripts/paper_figures.py of uniquehuman/pbh:
palette, column widths, font sizes). Seven-column thresholds (pzeta_map.py). Output: ../figures/L*.{pdf,png}.
  L1  the (M, T_RH) plane: simulated deadlines, the window, the mass ranges of current microlensing and of Roman, SIGW frequency
  L2  95 % limits on f_PBH: current envelope and the GBTDS forecast of this work (and the commissioning Dataset J)
  L3  upper limits on P_zeta(k) for T_RH = 10 MeV, 1 GeV, 100 GeV: robust (now and Roman) and the band of threshold shapes
  L4  response of the P_zeta limit to the f_PBH limit at T_RH = 1 GeV (step, q-shapes, radiation era)
Usage: figs_paper2.py [L1 L2 L3 L4]
"""
import csv, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pzeta_map as Z                      # noqa: E402
from pzeta_compute import load_bound       # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__)); TAB = os.path.join(HERE, "..", "tables")
OUT = os.path.join(HERE, "..", "figures")
MSUN = 1.989e33
C = dict(blue="#2a78d6", orange="#eb6834", aqua="#1baf7a", yellow="#eda100", magenta="#e87ba4", violet="#6250d6",
         ink="#0b0b0b", muted="#52514e", rule="#c6ced0", band="#e9e8e4", warm="#fbe9e3")
plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7.5, "xtick.labelsize": 8,
                     "ytick.labelsize": 8, "axes.edgecolor": C["muted"], "axes.labelcolor": C["ink"], "xtick.color": C["muted"],
                     "ytick.color": C["muted"], "text.color": C["ink"], "lines.linewidth": 1.8, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "savefig.bbox": "tight"})
SINGLE, DOUBLE = 3.4, 7.0
# commissioning Dataset J, loose criterion (4 visits > 3 sigma, chi2 > 100): commissioning_J.py, tables/commissioning_J.log
DSJ = np.array([[1e-8, 0.11], [1e-7, 0.011], [1e-6, 0.0085], [1e-5, 0.0095], [1e-4, 0.021], [1e-3, 0.062]])


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, name + ".pdf")); fig.savefig(os.path.join(OUT, name + ".png"), dpi=200)
    plt.close(fig); print(f"  {name}.pdf/.png")


def read(path):
    return list(csv.DictReader(open(os.path.join(TAB, path))))


def fl(x):
    try:
        return float(x)
    except ValueError:
        return np.nan


def range_below(m, f, thr):
    ok = np.isfinite(f) & (f < thr)
    return (m[ok].min(), m[ok].max()) if ok.any() else None


def L1():
    T = np.geomspace(1e-3, 1e6, 400)
    MH = np.array([Z.MH_RH_g(t) for t in T]) / MSUN
    fig, ax = plt.subplots(figsize=(SINGLE, 3.35))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-17, 1e3); ax.set_ylim(1e-3, 1e6)
    ax.fill_betweenx(T, 0.1 * MH, 1e5, color=C["band"], lw=0, zorder=0)
    ax.text(3e-1, 2e3, "after\nreheating", color=C["muted"], fontsize=7, ha="center")
    ax.axhspan(1e-3, 4e-3, color=C["band"], lw=0, zorder=0)
    ax.text(2e-17, 2.1e-3, "BBN", color=C["muted"], fontsize=7, va="center")
    ax.fill_betweenx(T, 0.1 * MH / 1000, 0.1 * MH / 100, color=C["blue"], alpha=0.22, lw=0, zorder=1)
    for D, ls in ((100, "-"), (1000, "-")):
        ax.plot(0.1 * MH / D, T, ls, color=C["blue"], lw=0.8, zorder=2)
    ax.plot(0.1 * MH / 30, T, ":", color=C["muted"], lw=0.9, zorder=2)
    for D, Tl in ((1e6, 1e-2), (1e12, 3e-2)):
        ax.plot(0.1 * MH / D, T, ":", color=C["rule"], lw=0.8, zorder=1)
        ax.text(0.1 * Z.MH_RH_g(Tl) / D / MSUN * 1.4, Tl, f"$D=10^{{{int(np.log10(D))}}}$", fontsize=6.3, color=C["muted"], rotation=-38, va="bottom")
    ax.text(1.0e-10, 3.0e2, "$D=100$–$1000$", color=C["blue"], fontsize=6.5, rotation=-38, ha="center", va="center",
            bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.75))
    ax.text(0.1 * Z.MH_RH_g(30.0) / 30 / MSUN * 1.3, 30.0, "$D=30$", color=C["muted"], fontsize=6.3, rotation=-38, va="bottom")
    ax.axvspan(5e-15, 5e-14, color=C["yellow"], alpha=0.35, lw=0, zorder=0)
    ax.plot([1e19 / MSUN], [3e4], "o", ms=5, color=C["magenta"], mec="white", mew=1.0, zorder=5)
    ax.text(1e19 / MSUN * 2.2, 3e4 * 0.55, "window\npoint", fontsize=6.5, va="top")
    # mass ranges with f_PBH < 0.01
    r = read("roman_f95.csv")
    m = np.array([fl(x["M_Msun"]) for x in r])
    rom = range_below(m, np.array([fl(x["f95_sys30x_NFW"]) for x in r]), 1e-2)
    hsc = load_bound("HSC"); og = load_bound("OGLE-highcadence")
    bars = [(range_below(hsc[0], hsc[1], 1e-2), C["orange"], "HSC", 2e5), (range_below(og[0], og[1], 1e-2), C["violet"], "OGLE-HC", 5e4), (rom, C["blue"], "Roman", 1.25e4)]
    for (lo, hi), col, lab, y in bars:
        ax.plot([lo, hi], [y, y], color=col, lw=2.6, solid_capstyle="butt", zorder=4)
        ax.text(lo / 1.6, y, lab, fontsize=6.5, ha="right", va="center")
    # SIGW frequency of the peak (gamma_M = 0.1)
    MM = np.geomspace(1e-17, 1e3, 300); TT = np.geomspace(1e-3, 1e6, 300)
    X, Y = np.meshgrid(MM, TT)
    D = 0.1 * np.array([Z.MH_RH_g(t) for t in TT])[:, None] / MSUN / X
    kRH = np.array([Z.k_RH(t) for t in TT])[:, None] * np.ones_like(X)
    F = np.where(D >= 1, Z.f_gw(np.sqrt(6) * kRH * np.maximum(D, 1e-30) ** (1 / 3)), np.nan)
    cs = ax.contour(X, Y, F, levels=[1e-9, 1e-7, 1e-5, 1e-3], colors=[C["aqua"]] * 4, linewidths=0.8, linestyles="--")
    ax.clabel(cs, fmt={1e-9: "1 nHz", 1e-7: "0.1 μHz", 1e-5: "10 μHz", 1e-3: "1 mHz"}, fontsize=6, inline_spacing=2)
    ax.set_xlabel(r"$M_{\rm PBH}$ at the deadline [$M_\odot$]"); ax.set_ylabel(r"$T_{\rm RH}$ [GeV]")
    sec = ax.secondary_xaxis("top", functions=(lambda x: x * MSUN, lambda x: x / MSUN)); sec.set_xlabel(r"$M_{\rm PBH}$ [g]", fontsize=8)
    ax.set_xticks([1e-15, 1e-11, 1e-7, 1e-3, 1e1]); ax.set_yticks([1e-2, 1, 1e2, 1e4, 1e6])
    save(fig, "L1_mass_trh")


def L2():
    r = read("roman_f95.csv")
    M = np.array([fl(x["M_Msun"]) for x in r]); g = lambda c: np.array([fl(x[c]) for x in r])
    fig, ax = plt.subplots(figsize=(SINGLE, 2.9))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-11, 1e2); ax.set_ylim(1e-6, 1.0)
    env = load_bound("Microlensing")
    ax.fill_between(env[0], env[1], 10, color=C["band"], lw=0, zorder=0)
    for name, ls in (("OGLE-highcadence", "-"), ("HSC", "-")):
        m, f = load_bound(name); ax.plot(m, f, ls, color=C["muted"], lw=0.8, zorder=1)
    ax.text(2e-11, 0.25, "excluded", color=C["muted"], fontsize=7)
    ax.text(3e-7, 2.0e-3, "OGLE-HC", color=C["muted"], fontsize=6.5)
    ax.text(1.6e-11, 1.1e-2, "HSC", color=C["muted"], fontsize=6.5)
    lo, hi = np.minimum(g("f95_sys30x_NFW"), g("f95_sys30x_cored")), np.maximum(g("f95_sys30x_NFW"), g("f95_sys30x_cored"))
    ok = np.isfinite(lo) & np.isfinite(hi)
    ax.fill_between(M[ok], lo[ok], hi[ok], color=C["orange"], alpha=0.25, lw=0, zorder=2)
    ax.plot(M, g("f95_sys30x_NFW"), color=C["orange"], lw=1.6, zorder=3, label="GBTDS, FFP + stellar background (NFW; band: cored halo)")
    ax.plot(M, g("f95_nobg_NFW"), color=C["blue"], lw=1.6, zorder=3, label="GBTDS, no background (3 events, NFW)")
    ax.plot(DSJ[:, 0], DSJ[:, 1], "o", ms=3.5, color=C["violet"], mec="white", mew=0.6, zorder=4, label="commissioning Dataset J (8 h)")
    ax.set_xlabel(r"$M_{\rm PBH}$ [$M_\odot$]"); ax.set_ylabel(r"95 % upper limit on $f_{\rm PBH}$")
    ax.set_xticks([1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1]); ax.set_yticks([1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1])
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), fontsize=6.8, ncol=1, handlelength=1.8)
    save(fig, "L2_f95")


def L3():
    cur = read("pzeta_limits_current_7col.csv"); rom = read("pzeta_limits_roman_7col.csv")
    cols = {0.01: C["orange"], 1.0: C["blue"], 100.0: C["aqua"]}
    fig, ax = plt.subplots(figsize=(SINGLE, 3.0))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e6, 3e11); ax.set_ylim(1e-7, 1e-1)
    ax.axhspan(1.4e-2, 3e-2, color=C["band"], lw=0); ax.text(1.3e6, 3.8e-2, "radiation era, same $f_{\\rm PBH}$ limits", fontsize=6.5, color=C["muted"])
    for T in (0.01, 1.0, 100.0):
        for rows, curve, ls in ((cur, "Microlensing", "-"), (rom, "Roman_sys30x_NFW", "--")):
            sel = [x for x in rows if fl(x["T_RH"]) == T and x["curve"] == curve and np.isfinite(fl(x["P_robust"]))]
            k = np.array([fl(x["k"]) for x in sel]); P = np.array([fl(x["P_robust"]) for x in sel]); lo = np.array([fl(x["P_band_lo"]) for x in sel])
            o = np.argsort(k)
            ax.plot(k[o], P[o], ls, color=cols[T], lw=1.5 if ls == "-" else 1.3)
            if ls == "-":
                ax.fill_between(k[o], lo[o], P[o], color=cols[T], alpha=0.14, lw=0)
    for T, (x, y) in ((0.01, (3.0e6, 9.0e-5)), (1.0, (4.0e8, 9.0e-5)), (100.0, (4.5e10, 9.0e-5))):
        ax.text(x, y, f"{T * 1e3:g} MeV" if T < 1 else f"{T:g} GeV", color=cols[T], fontsize=7)
    ax.plot([], [], "-", color=C["ink"], lw=1.5, label="conservative (step), current microlensing")
    ax.plot([], [], "--", color=C["ink"], lw=1.3, label="conservative (step), Roman forecast (FFP background)")
    ax.fill_between([], [], [], color=C["muted"], alpha=0.2, lw=0, label="band of threshold shapes, current")
    ax.set_xlabel(r"$k$ of the peak [Mpc$^{-1}$]"); ax.set_ylabel(r"upper limit on $\mathcal{P}_\zeta$")
    ax.set_yticks([1e-7, 1e-5, 1e-3, 1e-1])
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), fontsize=6.8, ncol=1, handlelength=2.2)
    save(fig, "L3_pzeta_k")


def L4():
    rows = read("paper2_leverage_1GeV.csv")
    fs = np.array([float(k[2:]) for k in rows[0] if k.startswith("f=")])
    style = {"step, D=1e3": (C["ink"], "-", "step, $D=10^3$"), "q=1/2, D=inf": (C["orange"], "--", r"$q=1/2$, $D\to\infty$"),
             "q=1, D=inf": (C["blue"], "--", r"$q=1$, $D\to\infty$"), "q=2, D=inf": (C["aqua"], "--", r"$q=2$, $D\to\infty$"),
             "q=1, D=1e3": (C["blue"], ":", r"$q=1$, $D=10^3$"), "RD": (C["muted"], "-.", "radiation era")}
    fig, ax = plt.subplots(figsize=(SINGLE, 2.8))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-6, 1); ax.set_ylim(1e-4, 1.5)
    ax.axvspan(1.0e-3, 1.6e-3, color=C["band"], lw=0); ax.text(1.05e-3, 1.7e-4, "now", fontsize=6.5, color=C["muted"], rotation=90)
    ax.axvspan(1.3e-4, 5e-4, color=C["warm"], lw=0); ax.text(1.4e-4, 1.7e-4, "Roman", fontsize=6.5, color=C["orange"], rotation=90)
    ax.axvline(4e-6, color=C["rule"], lw=0.8); ax.text(4.5e-6, 1.7e-4, "no background", fontsize=6.5, color=C["muted"], rotation=90)
    for r in rows:
        if r["case"] not in style:
            continue
        p = np.array([fl(r[f"f={x:.3e}"]) for x in fs]); col, ls, lab = style[r["case"]]
        ax.plot(fs, p / p[-1], ls, color=col, lw=1.4, label=lab)
    ax.set_xlabel(r"95 % upper limit on $f_{\rm PBH}$"); ax.set_ylabel(r"$\mathcal{P}_\zeta$ limit / value at $f_{\rm PBH}=1$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.2), fontsize=6.8, ncol=2, handlelength=2.2)
    save(fig, "L4_leverage")


if __name__ == "__main__":
    for w in (sys.argv[1:] or ["L1", "L2", "L3", "L4"]):
        globals()[w]()
