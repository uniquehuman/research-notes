"""C8: numerical convergence of the templates: quadrature nodes (13/21/31), ymax (1000/1500), and the narrow-width
integral against the delta-spectrum power P of emd_sigw_pta.py. Measured on int Omega dlnk and on the per-bin powers
for two representative peak frequencies. Writes results/c8_template_convergence.txt"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from templates import make_bg, kgrid, omega_logn_fast, ROOT
from ptadata import KDEData, rho2_signal

d = KDEData('v2_hd', 14)
PDELTA = {('sudden', 0.0, 250): 6.13e4, ('pow', 1 / 3, 250): 1.252e4, ('exp', 1.0, 250): 17.42,
          ('sudden', 0.0, 100): 7733., ('pow', 1., 250): 313.6}


def binpow(k, om, fstar):
    lnf = np.linspace(np.log(0.05 * fstar), np.log(k[-1] * fstar), 20000)
    o = np.interp(lnf, np.log(k * fstar), om, left=0, right=0)
    return rho2_signal(lnf, o, d.T, 14)


lines = []
for kind, n, D in (('sudden', 0.0, 250), ('pow', 1 / 3, 250), ('exp', 1.0, 250), ('pow', 1., 250)):
    res = {}
    for w in (0.03, 0.1, 0.3):
        for nodes, ymax in ((13, 1000.), (21, 1000.), (31, 1000.), (21, 1500.)):
            if w < 0.2 and nodes == 31:
                continue
            t = time.time()
            bg = make_bg(kind, n, D, ymax)
            k = kgrid(w)
            om = omega_logn_fast(bg, k, w, nodes)
            res[w, nodes, ymax] = (k, om)
            I = np.trapezoid(om, np.log(k))
            P = PDELTA.get((kind, n, D))
            bp = [binpow(k, om, fs) for fs in (4.3e-9, 9.5e-9)]
            ref = res.get((w, 13, 1000.))
            dev = '' if ref is None or (nodes, ymax) == (13, 1000.) else ' | max bin dev vs 13/1000 (bins with >1%% of max): %s' % ', '.join(
                '%.3f' % np.max(np.abs(b / r - 1)[r > 0.01 * r.max()]) for b, r in zip(bp, [binpow(ref[0], ref[1], fs) for fs in (4.3e-9, 9.5e-9)]))
            lines.append('%s n=%.3f D=%d w=%.2f nodes=%d ymax=%.0f: int=%.5g%s  (%.0fs)%s' % (
                kind, n, D, w, nodes, ymax, I, '' if P is None else ' int/P_delta=%.3f' % (I / P), time.time() - t, dev))
            print(lines[-1], flush=True)
open(os.path.join(ROOT, 'results', 'c8_template_convergence.txt'), 'w').write('\n'.join(lines) + '\n')
