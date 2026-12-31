"""C8 (node study, decay laws): mu95 (B1, step 0.04) for w = 0.3 templates with 41 (production) and 61 nodes,
D = 250, laws pow n = 1/3, pow n = 1, exp; two representative peaks (f* = 4.3 and 9.5 nHz). Writes results/c8_nodes_decay.txt"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from templates import make_bg, kgrid, omega_logn_fast, ROOT
from ptadata import KDEData
from gridlike import BgGrid, mu_scan, upper_limit
from signals import emd_r2
d = KDEData('v2_hd', 14); bg = BgGrid(d, 'B1', 0.04); bgc = BgGrid(d, 'B1', 0.1)
PTS = ({'fstar': 4.3e-9, 'var': 3.65e-05, 'TRH': 15.4}, {'fstar': 9.5e-9, 'var': 3.26e-05, 'TRH': 33.3})
L = []
for kind, n in (('pow', 1 / 3), ('pow', 1.0), ('exp', 1.0)):
    k = kgrid(0.3); ref = None
    for nn in (41, 61):
        t = time.time()
        om = omega_logn_fast(make_bg(kind, n, 250), k, 0.3, nn)
        mus = []
        for p in PTS:
            sc = mu_scan(bg, emd_r2(p, k, om, d.T, 14), bgc); mus.append(upper_limit(sc['mus'], sc['logZ']))
        L.append('%s n=%.3f w=0.30 nodes=%d: int=%.5g  mu95(f*=4.3 nHz)=%.4g  mu95(f*=9.5 nHz)=%.4g%s  (%.0fs)' % (
            kind, n, nn, np.trapezoid(om, np.log(k)), *mus, '' if ref is None else '  ratio 61/41: %.3f %.3f' % (mus[0] / ref[0], mus[1] / ref[1]), time.time() - t))
        ref = ref or mus
        print(L[-1], flush=True)
open(os.path.join(ROOT, 'results', 'c8_nodes_decay.txt'), 'w').write('\n'.join(L) + '\n')
