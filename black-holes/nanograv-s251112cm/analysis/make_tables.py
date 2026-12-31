"""Verdicts (PLAN 5.4), n boundaries (5.2), R table (5.5) and control summaries (C3-C7, C9, C10) from results/emd_scans_*.csv.
Writes results/emd_exclusion.csv, results/n95_boundaries.csv, results/R_vs_limit.csv, results/controls_summary.txt"""
import os, sys, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ptadata import ROOT
from signals import load_points

RES = os.path.join(ROOT, 'results')
COMBOS = [(b, w) for b in ('B1', 'B2') for w in (0.03, 0.1, 0.3)]
POW_N = [0.0, .03, .1, .2, 1 / 3, .45, .6, .8, 1., 1.5, 2., 3.]


def read(v):
    fn = os.path.join(RES, 'emd_scans_%s.csv' % v)
    if not os.path.exists(fn):
        return None
    rows = list(csv.DictReader(open(fn)))
    for r in rows:
        for k in r:
            if k not in ('variant', 'law', 'bg'):
                r[k] = float(r[k])
    return rows


def key(r):
    return (r['M'], r['gamma_M'], r['D'])


def lawkey(r):
    return 'exp' if r['law'] == 'exp' else round(r['n'], 4)


def table(rows):
    T = {}
    for r in rows:
        T[key(r), lawkey(r), r['bg'], round(r['w'], 2)] = r
    return T


def crossing(ns, mus, thr):
    """smallest n at which mu95(n) reaches thr (mu95 grows with n); linear interpolation of ln mu95 in n.
    returns (n_cross, monotonic). n_cross = -1 if mu95 >= thr already at n = 0 (nothing excluded), inf if never reached."""
    lm = np.log(np.asarray(mus, float)); t = np.log(thr)
    mono = bool(np.all(np.diff(lm) >= -1e-9))
    if lm[0] >= t:
        return -1.0, mono
    for i in range(1, len(ns)):
        if lm[i] >= t:
            return float(ns[i - 1] + (t - lm[i - 1]) / (lm[i] - lm[i - 1]) * (ns[i] - ns[i - 1])), mono
    return float('inf'), mono


def fmt_n(x):
    return 'none' if x == -1 else ('>3' if x == float('inf') else '%.2f' % x)


def main():
    pts = load_points()
    M = table(read('main'))                 # top-hat window (main, deviation from PLAN: see REPORT)
    Q = table(read('sinc2q'))               # sinc^2 window with the timing-model quadratic removed
    S = table(read('sinc2'))                # planned window (sinc^2, no timing model): reference only
    out, bnd = [], []
    for p in pts:
        kp = (p['M'], p['gM'], p['D'])
        for lk in POW_N + ['exp']:
            L_ = round(lk, 4) if lk != 'exp' else 'exp'
            mus = {c: M[kp, L_, c[0], c[1]]['mu95'] for c in COMBOS}
            muq = {c: Q[kp, L_, c[0], c[1]]['mu95'] for c in COMBOS}
            mus_s = {c: S[kp, L_, c[0], c[1]]['mu95'] for c in COMBOS}
            bfs = {c: M[kp, L_, c[0], c[1]]['lnBF_mu1'] for c in COMBOS}
            mx = max(max(mus.values()), max(muq.values())); mn = min(min(mus.values()), min(muq.values()))
            verdict = 'excluded' if mx < 0.5 else ('tension' if mn < 1 else 'unconstrained')
            vs = lambda d: 'excluded' if max(d.values()) < .5 else ('tension' if min(d.values()) < 1 else 'unconstrained')
            row = dict(M=p['M'], gamma_M=p['gM'], D=p['D'], T_RH_MeV=p['TRH'], f_line_nHz=1.155 * p['fstar'] * 1e9,
                       law='exp' if lk == 'exp' else ('sudden' if lk == 0 else 'pow'), n=('' if lk == 'exp' else lk))
            for c in COMBOS:
                row['mu95_%s_w%.2f' % c] = mus[c]
            for c in COMBOS:
                row['mu95q_%s_w%.2f' % c] = muq[c]
            for c in COMBOS:
                row['lnBF_%s_w%.2f' % c] = bfs[c]
            row.update(mu95_max12=mx, mu95_min12=mn, verdict=verdict, verdict_tophat_only=vs(mus), verdict_sinc2q_only=vs(muq),
                       verdict_planned_sinc2=vs(mus_s),
                       excl_robust_sigma2_minus20=mx < 0.5 * 0.64, excl_robust_sigma2_plus20=mx < 0.5 * 1.44,
                       excl_all6_nominal=mx < 1, excl_all6_x2up=mx < 2)
            out.append(row)
        # n boundaries
        b = dict(M=p['M'], gamma_M=p['gM'], D=p['D'], T_RH_MeV=p['TRH'], f_line_nHz=1.155 * p['fstar'] * 1e9)
        nonmono = []
        for T_, wl in ((M, 'th'), (Q, 'q'), (S, 'sinc2')):
            for c in COMBOS:
                seq = [T_[kp, round(n, 4), c[0], c[1]]['mu95'] for n in POW_N]
                for s_, lab in ((1.0, 'x1'), (0.5, 'x0.5')):
                    x, mono = crossing(POW_N, seq, s_)
                    b['n95_%s_%s_w%.2f_%s' % (wl, c[0], c[1], lab)] = x
                    if not mono and wl != 'sinc2':
                        nonmono.append('%s_%s_w%.2f' % (wl, c[0], c[1]))
        b['n_excluded_robust'] = min(b['n95_%s_%s_w%.2f_x0.5' % (wl, *c)] for wl in ('th', 'q') for c in COMBOS)   # PLAN 5.4, both windows
        b['n_tension_max'] = max(b['n95_%s_%s_w%.2f_x1' % (wl, *c)] for wl in ('th', 'q') for c in COMBOS)
        b['n95_main_B1_w0.10'] = b['n95_th_B1_w0.10_x1']
        b['n95_planned_sinc2_B1_w0.10'] = b['n95_sinc2_B1_w0.10_x1']
        b['nonmonotonic'] = ';'.join(sorted(set(nonmono)))
        bnd.append(b)
    write(os.path.join(RES, 'emd_exclusion.csv'), out)
    write(os.path.join(RES, 'n95_boundaries.csv'), bnd)

    # R table (PLAN 5.5)
    rough = list(csv.DictReader(open(os.path.join(ROOT, 'reference', 'sigw_pta_2026-12-17.csv'))))
    lawcols = [('sudden', 0.0, 'R_sudden_0')] + [('pow', n, 'R_pow_%.3g' % n) for n in POW_N[1:]] + [('exp', 'exp', 'R_exp_1')]
    Rrows = []
    for p in pts:
        kp = (p['M'], p['gM'], p['D'])
        rr = [r for r in rough if abs(float(r['gamma_M']) - p['gM']) < 1e-9 and int(float(r['D'])) == p['D']] if p['M'] == 0.5 else []
        for kind, n, col in lawcols:
            lk = 'exp' if n == 'exp' else round(n, 4)
            mu = [M[kp, lk, c[0], c[1]]['mu95'] for c in COMBOS] + [Q[kp, lk, c[0], c[1]]['mu95'] for c in COMBOS]
            Rt = 1 / M[kp, lk, 'B1', 0.1]['mu95']
            row = dict(M=p['M'], gamma_M=p['gM'], D=p['D'], T_RH_MeV=p['TRH'], law=kind, n=('' if n == 'exp' else n),
                       R_true_B1_w0p1=Rt, R_true_min12=1 / max(mu), R_true_max12=1 / min(mu),
                       R_planned_sinc2_B1_w0p1=1 / S[kp, lk, 'B1', 0.1]['mu95'])
            if rr:
                Rr = float(rr[0][col]); row.update(R_rough=Rr, ratio_rough_over_true=Rr / Rt)
            Rrows.append(row)
    write(os.path.join(RES, 'R_vs_limit.csv'), Rrows)
    controls(M, pts, Q, S)


def write(fn, rows):
    keys = list(rows[0].keys())
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(fn, 'w', newline='') as fh:
        w = csv.DictWriter(fh, keys); w.writeheader()
        for r in rows:
            w.writerow({k: ('%.4g' % v if isinstance(v, float) and np.isfinite(v) else v) for k, v in r.items()})


def ratio_stats(a, b):
    r = np.array(a) / np.array(b)
    r = r[np.isfinite(r)]
    return 'median %.3f, range %.3f-%.3f (N=%d)' % (np.median(r), r.min(), r.max(), r.size)


def controls(M, pts, Q, S):
    L = []
    main = [r for r in M.values()]
    # C3 priors (all main scans)
    L.append('# C3 priors, ratio to mu95 (uniform in mu), all %d main scans:' % len(main))
    for col, lab in (('mu95_sqrtprior', 'uniform in sqrt(mu)'), ('mu95_profile', 'profile likelihood q=2.71'), ('mu95_narrowA', 'log10A in [-16,-13]')):
        L.append('  %-28s %s' % (lab, ratio_stats([r[col] for r in main], [r['mu95'] for r in main])))
    # verdict changes under prior variants
    for col, lab in (('mu95_sqrtprior', 'sqrt prior'), ('mu95_profile', 'profile'), ('mu95_narrowA', 'narrow A')):
        ch = 0; tot = 0
        for p in pts:
            kp = (p['M'], p['gM'], p['D'])
            for lk in [round(n, 4) for n in POW_N] + ['exp']:
                a = [M[kp, lk, b, w]['mu95'] for b, w in COMBOS]; bb = [M[kp, lk, b, w][col] for b, w in COMBOS]
                v1 = 'E' if max(a) < .5 else ('T' if min(a) < 1 else 'U'); v2 = 'E' if max(bb) < .5 else ('T' if min(bb) < 1 else 'U')
                ch += v1 != v2; tot += 1
        L.append('  verdict changes with %-10s: %d of %d (point, law) pairs' % (lab, ch, tot))
    # windows (C7 + deviation): all widths and both backgrounds
    keys_ = list(M.keys())
    for T_, lab in ((Q, 'window sinc2 + quadratic fit'), (S, 'window sinc2 (planned, no timing model)')):
        L.append('%-40s mu95/main(top-hat): %s' % (lab, ratio_stats([T_[k]['mu95'] for k in keys_], [M[k]['mu95'] for k in keys_])))
    # C4, C6, C7, C10 against main at w = 0.1
    for v, lab in (('nf5', 'C4 5 bins'), ('nf10', 'C4 10 bins'), ('nf20', 'C4 20 bins'), ('nf30', 'C4 30 bins'), ('v11hd', 'C6 data v1.1 HD'),
                   ('v2cp', 'C6 data v2.0 CURN'), ('centre', 'C7 bin-centre value'),
                   ('nearest', 'C7 nearest-node interpolation'), ('nudamp', 'C10 neutrino damping (sudden)')):
        rows = read(v)
        if rows is None:
            L.append('%s: not run' % lab); continue
        for b in sorted({r['bg'] for r in rows}):
            a = [r['mu95'] for r in rows if r['bg'] == b]
            m = [M[key(r), lawkey(r), b, 0.1]['mu95'] for r in rows if r['bg'] == b]
            L.append('%-32s %s: mu95/main %s' % (lab, b, ratio_stats(a, m)))
        if v in ('nf5', 'nf30', 'nf10', 'nf20'):
            V = table(rows); ch = []
            for p in pts:
                kp = (p['M'], p['gM'], p['D'])
                for lk in [round(n, 4) for n in POW_N] + ['exp']:
                    a = [M[kp, lk, b, 0.1]['mu95'] for b in ('B1', 'B2')]; c = [V[kp, lk, b, 0.1]['mu95'] for b in ('B1', 'B2')]
                    f = lambda x: 'E' if max(x) < .5 else ('T' if min(x) < 1 else 'U')
                    if f(a) != f(c):
                        ch.append('%g/%g/%d n=%s %s->%s' % (*kp, lk, f(a), f(c)))
            L.append('   w=0.1 proxy verdict (B1,B2) changes vs 14 bins: %d%s' % (len(ch), (': ' + '; '.join(ch[:12]) + (' ...' if len(ch) > 12 else '')) if ch else ''))
    # C9 f_PBH: mu95 scales as (var_1%/var_f)^2 (shape and f* do not depend on f_PBH)
    L.append('# C9 f_PBH: factor on mu95 = (var(1%)/var(f))^2 per point')
    for f in (0.001, 0.03):
        q = {(p['M'], p['gM'], p['D']): p['var'] for p in load_points(f)}
        fac = [(p['var'] / q[(p['M'], p['gM'], p['D'])]) ** 2 for p in pts]
        L.append('  f_PBH=%g: factor %.3f-%.3f (R changes by 1/factor)' % (f, min(fac), max(fac)))
    txt = '\n'.join(L)
    open(os.path.join(RES, 'controls_summary.txt'), 'w').write(txt + '\n')
    print(txt)


if __name__ == '__main__':
    main()
