"""PLAN 5.1: 95% upper limit on the integrated power of a lognormal line, Omega_line h^2, vs its centre frequency,
background B1 and B2 marginalized; plus prior variants (C3) and the log-flat Bayes factor (5.3).
Writes results/ul_line_vs_freq.csv"""
import os, sys, csv, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ptadata import KDEData, ROOT
from gridlike import BgGrid, mu_scan, upper_limit, profile_ul, ln_bf_logflat, posterior_quantiles
from signals import line_r2, OM_REF

BGSTEP = 0.04
FC = np.geomspace(1.5e-9, 30e-9, 150)


def one(d, bgs, fc, w, kind='sinc2'):
    s = line_r2(fc, w, d.T, d.nf, kind)
    rows = []
    for name, (bg, bgc) in bgs.items():
        sc = mu_scan(bg, s, bgc)
        m, z = sc['mus'], sc['logZ']
        q = posterior_quantiles(m, z)
        rows.append(dict(fc_nHz=fc * 1e9, w=w, bg=name, window=kind,
                         UL95=upper_limit(m, z) * OM_REF, UL95_sqrtprior=upper_limit(m, z, prior='sqrt') * OM_REF,
                         UL95_profile=profile_ul(m, sc['lprof']) * OM_REF, UL95_narrowA=upper_limit(m, sc['logZn']) * OM_REF,
                         post_q05=q[0] * OM_REF, post_q50=q[1] * OM_REF,
                         lnBF_logflat=ln_bf_logflat(sc, 1e-12 / OM_REF, 1e-8 / OM_REF), kept=sc['kept']))
    return rows


def grids(d):
    return {'B1': (BgGrid(d, 'B1', BGSTEP), BgGrid(d, 'B1', 0.1)), 'B2': (BgGrid(d, 'B2', BGSTEP), None)}


if __name__ == '__main__':
    d = KDEData('v2_hd', 14)
    bgs = grids(d)
    out = os.path.join(ROOT, 'results', 'ul_line_vs_freq.csv')
    rows = []
    t = time.time()
    for kind in ('tophat', 'sinc2q', 'sinc2'):
        for w in (0.03, 0.1, 0.3):
            for fc in FC:
                rows += one(d, bgs, fc, w, kind)
            print('%s w=%.2f done, %.0fs' % (kind, w, time.time() - t), flush=True)
    with open(out, 'w', newline='') as fh:
        wr = csv.DictWriter(fh, list(rows[0].keys())); wr.writeheader()
        for r in rows:
            wr.writerow({k: ('%.5g' % v if isinstance(v, float) else v) for k, v in r.items()})
    print('wrote', out)
