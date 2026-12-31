"""Figures for report.md, or with --ru for report_ru.md (static PNG, light surface; palette slots 1-3 of the dataviz reference palette)."""
import os, sys, csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ptadata import ROOT, omh2_powerlaw

RUSSIAN = '--ru' in sys.argv
RES = os.path.join(ROOT, 'results'); FIG = os.path.join(ROOT, 'figures', 'ru') if RUSSIAN else os.path.join(ROOT, 'figures')


def L(en, ru):
    return ru if RUSSIAN else en


C = ['#257de0', '#f47230', '#00b894']          # categorical slots 1-3
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6, 'axes.spines.top': False, 'axes.spines.right': False,
                     'legend.frameon': False, 'savefig.dpi': 150})


def rd(fn):
    return list(csv.DictReader(open(os.path.join(RES, fn))))


def fig_ul():
    R = rd('ul_line_vs_freq.csv')
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for i, w in enumerate((0.03, 0.1, 0.3)):
        for b, ls in (('B1', '-'), ('B2', '--')):
            r = [x for x in R if float(x['w']) == w and x['bg'] == b and x['window'] == 'tophat']
            f = np.array([float(x['fc_nHz']) for x in r]); u = np.array([float(x['UL95']) for x in r])
            ax.plot(f, u, ls, color=C[i], lw=2 if b == 'B1' else 1.4,
                    label=L(('width %.2f, background B1' % w), ('ширина %.2f, фон B1' % w)) if b == 'B1' else L(('width %.2f, background B2' % w), ('ширина %.2f, фон B2' % w)))
    f = np.geomspace(1.5e-9, 30e-9, 100)
    ax.plot(f * 1e9, omh2_powerlaw(f, np.log10(6.4e-15), 3.2), color=INK2, lw=1.2, ls=':', label=L('NG15 power law (A = 6.4e-15, γ = 3.2), Ωh²(f)', 'степенной закон NG15 (A = 6.4e-15, γ = 3.2), Ωh²(f)'))
    for i in range(1, 16):
        ax.axvline(i * 1.9768, color=GRID, lw=0.8, zorder=0)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xticks([1.5, 2, 3, 5, 7, 10, 15, 20, 30]); ax.set_xticklabels(['1.5', '2', '3', '5', '7', '10', '15', '20', '30'])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(L('central frequency of the line f_c, nHz  (thin verticals: bins i/T)', 'центральная частота линии f_c, нГц  (тонкие вертикали — бины i/T)'))
    ax.set_ylabel(L('95% limit on Ω_line h² = ∫Ωh² d ln f', '95%-й предел на Ω_line h² = ∫Ωh² d ln f'))
    ax.set_title(L('Limit on the power of a log-normal line (top-hat window over the bin)\nNANOGrav 15 years v2.0, HD, 14 bins', 'Предел на мощность логнормальной линии (окно — ступенька по бину)\nNANOGrav 15 лет v2.0, HD, 14 бинов'), fontsize=10, color=INK)
    ax.legend(fontsize=8, ncol=1, loc='upper left')
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig1_ul_line_vs_freq.png')); plt.close(fig)


def fig_n95():
    B = rd('n95_boundaries.csv')
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.9), sharey=True)
    def val(x):
        x = float(x)
        return 0.0 if x == -1 else (3.3 if not np.isfinite(x) else x)
    for ax, M in zip(axs, (0.35, 0.5, 1.0)):
        for i, g in enumerate((1.0, 0.2, 0.05)):
            r = sorted([x for x in B if float(x['M']) == M and float(x['gamma_M']) == g], key=lambda x: float(x['D']))
            if not r:
                continue
            D = [float(x['D']) for x in r]
            lo = [val(x['n_excluded_robust']) for x in r]; hi = [val(x['n_tension_max']) for x in r]; mid = [val(x['n95_main_B1_w0.10']) for x in r]
            ax.fill_between(D, lo, hi, color=C[i], alpha=0.18, lw=0)
            ax.plot(D, mid, '-o', color=C[i], lw=2, ms=6, label='γ_M = %g' % g)
            ax.plot(D, lo, '--', color=C[i], lw=1.2)
        ax.set_xscale('log'); ax.set_xticks([100, 250, 500]); ax.set_xticklabels(['100', '250', '500'])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_title('M = %g M☉' % M, fontsize=10, color=INK); ax.set_xlabel('D = t_RH / t_H')
        ax.axhline(1 / 3, color=INK2, lw=0.8, ls=':')
    axs[0].set_ylabel(L('boundary n', 'граница n'))
    axs[0].legend(fontsize=8, loc='upper left')
    fig.suptitle(L('Boundary in n of the law ρ_m a³ ∝ (1 − t/t_e)^n. Solid: μ95 = 1 (background B1, width 0.1, top-hat window). Dashed: below it "excluded"\n'
                 '(all 12 combinations background × width × window, signal × 0.5). Band up to the upper edge: "in tension" in at least one. Dotted: n = 1/3.\n'
                 'Value 0 means that even an instantaneous end is not excluded. Points with T_RH < 5.96 MeV are removed.', 'Граница по n закона ρ_m a³ ∝ (1 − t/t_e)^n. Сплошная: μ95 = 1 (фон B1, ширина 0.1, окно-ступенька). Штрих: ниже — «исключено»\n'
                 '(все 12 комбинаций фон × ширина × окно, сигнал × 0.5). Полоса до верхнего края: «в напряжении» хотя бы в одной. Пунктир: n = 1/3.\n'
                 'Значение 0 значит, что не исключён даже мгновенный конец. Точки с T_RH < 5.96 МэВ убраны.'), fontsize=8.5, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.86)); fig.savefig(os.path.join(FIG, 'fig2_n_boundary.png')); plt.close(fig)


def fig_R():
    R = [x for x in rd('R_vs_limit.csv') if x.get('R_rough')]
    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    lab = L({'sudden': 'instantaneous', 'pow': 'law (1 − t/t_e)^n', 'exp': 'constant Γ'}, {'sudden': 'мгновенный', 'pow': 'закон (1 − t/t_e)^n', 'exp': 'постоянная Γ'})
    for i, kind in enumerate(('sudden', 'pow', 'exp')):
        r = [x for x in R if x['law'] == kind]
        x = np.array([float(q['R_rough']) for q in r]); y = np.array([float(q['R_true_B1_w0p1']) for q in r])
        lo = np.array([float(q['R_true_min12']) for q in r]); hi = np.array([float(q['R_true_max12']) for q in r])
        ax.errorbar(x, y, yerr=[y - lo, hi - y], fmt='o', ms=6, color=C[i], ecolor=C[i], elinewidth=1, alpha=0.9,
                    mec='white', mew=1, label=lab[kind])
    lim = (3e-4, 100)
    ax.plot(lim, lim, color=INK2, lw=1, ls='--'); ax.text(30, 50, L('R_true = R_rough', 'R_наст = R_груб'), color=INK2, fontsize=8, ha='right')
    ax.axhline(1, color=INK2, lw=0.8, ls=':'); ax.axvline(1, color=INK2, lw=0.8, ls=':')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(lim); ax.set_ylim(1e-7, 100)
    ax.set_xlabel(L('rough R (17 Dec, δ spectrum, all in one bin)', 'R грубое (17.12, δ-спектр, всё в один бин)'))
    ax.set_ylabel(L('true R = 1/μ95\n(B1, width 0.1, top hat; bar: 12 combinations)', 'R настоящее = 1/μ95\n(B1, ширина 0.1, ступенька; черта — 12 комбинаций)'))
    ax.set_title(L('M = 0.5 M☉, f_PBH = 1%, 8 points', 'M = 0.5 M☉, f_PBH = 1%, 8 точек'), fontsize=10, color=INK)
    ax.legend(fontsize=8, loc='upper left')
    fig.tight_layout(); fig.savefig(os.path.join(FIG, 'fig3_R_rough_vs_true.png')); plt.close(fig)


if __name__ == '__main__':
    os.makedirs(FIG, exist_ok=True)
    which = sys.argv[1:] or ['ul', 'n95', 'R']
    if 'ul' in which: fig_ul()
    if 'n95' in which: fig_n95()
    if 'R' in which: fig_R()
