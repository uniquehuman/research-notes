"""C1: background-only fits (B1: A, gamma free; B2: gamma = 13/3) on the KDE free spectra, vs 2306.16213.
Writes results/c1_background.txt and results/c1_background.csv."""
import os, sys, csv
import numpy as np
from scipy.special import logsumexp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ptadata import KDEData, ROOT
from gridlike import BgGrid

PUB = dict(B1=dict(A=(6.4e-15, 6.4e-15 - 2.7e-15, 6.4e-15 + 4.2e-15), g=(3.2, 2.6, 3.8)),
           B2=dict(A=(2.4e-15, 1.8e-15, 3.1e-15)))


def wq(x, w, qs=(0.05, 0.5, 0.95)):
    o = np.argsort(x); c = np.cumsum(w[o]); c /= c[-1]
    return [x[o][np.searchsorted(c, q)] for q in qs]


def fit(name, nf, model, step=0.01):
    d = KDEData(name, nf)
    bg = BgGrid(d, model, step=step)
    ll = bg.loglike()
    w = np.exp(ll - ll.max())
    qa = wq(bg.la, w); out = dict(data=name, nf=nf, model=model,
                                 A05=10 ** qa[0], A50=10 ** qa[1], A95=10 ** qa[2], logZ=logsumexp(ll) - np.log(ll.size),
                                 MAP_log10A=bg.la[np.argmax(ll)], MAP_gamma=bg.ga[np.argmax(ll)])
    if model == 'B1':
        qg = wq(bg.ga, w); out.update(g05=qg[0], g50=qg[1], g95=qg[2])
    return out


if __name__ == '__main__':
    os.makedirs(os.path.join(ROOT, 'results'), exist_ok=True)
    rows = []
    for name in ('v2_hd', 'v11_hd', 'v2_cp', 'v11_cp'):
        for model in ('B1', 'B2'):
            for nf in ((5, 10, 14, 20, 30) if name == 'v2_hd' else (14,)):
                rows.append(fit(name, nf, model))
    # step convergence for the main case
    rows.append(dict(fit('v2_hd', 14, 'B1', step=0.005), data='v2_hd(step0.005)'))
    lines = ['# C1: background-only posterior (median, 5-95%) on KDE free spectra; published 2306.16213 (HD, 14 freqs):',
             '#   B1: A = 6.4 (+4.2 -2.7) e-15, gamma = 3.2 +- 0.6 ;  B2 (gamma=13/3): A = 2.4 (+0.7 -0.6) e-15']
    for r in rows:
        s = '%-17s nf=%2d %s  A = %.2f [%.2f, %.2f] e-15' % (r['data'], r['nf'], r['model'], r['A50'] * 1e15, r['A05'] * 1e15, r['A95'] * 1e15)
        if r['model'] == 'B1':
            s += '  gamma = %.2f [%.2f, %.2f]' % (r['g50'], r['g05'], r['g95'])
        s += '  MAP log10A=%.3f gamma=%.2f  logZ=%.2f' % (r['MAP_log10A'], r['MAP_gamma'], r['logZ'])
        lines.append(s)
    # pass criterion (PLAN C1) for the main data and v1.1, 14 bins
    for name in ('v2_hd', 'v11_hd'):
        b1 = [r for r in rows if r['data'] == name and r['nf'] == 14 and r['model'] == 'B1'][0]
        b2 = [r for r in rows if r['data'] == name and r['nf'] == 14 and r['model'] == 'B2'][0]
        okA = PUB['B1']['A'][1] <= b1['A50'] <= PUB['B1']['A'][2]
        okg = PUB['B1']['g'][1] <= b1['g50'] <= PUB['B1']['g'][2]
        okA2 = PUB['B2']['A'][1] <= b2['A50'] <= PUB['B2']['A'][2]
        wA = np.log(b1['A95'] / b1['A05']) / np.log(PUB['B1']['A'][2] / PUB['B1']['A'][1])
        wg = (b1['g95'] - b1['g05']) / 1.2
        wA2 = np.log(b2['A95'] / b2['A05']) / np.log(PUB['B2']['A'][2] / PUB['B2']['A'][1])
        okw = all(1 / 1.5 <= x <= 1.5 for x in (wA, wg, wA2))
        lines.append('%s: medians inside published 5-95%%: A %s, gamma %s, A(13/3) %s; width ratios (ours/published) A %.2f gamma %.2f A(13/3) %.2f -> %s'
                     % (name, okA, okg, okA2, wA, wg, wA2, 'PASS' if (okA and okg and okA2 and okw) else 'FAIL'))
    txt = '\n'.join(lines)
    print(txt)
    open(os.path.join(ROOT, 'results', 'c1_background.txt'), 'w').write(txt + '\n')
    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(ROOT, 'results', 'c1_background.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, keys); w.writeheader(); [w.writerow(r) for r in rows]
