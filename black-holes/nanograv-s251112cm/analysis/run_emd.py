"""PLAN 5.2-5.3 and controls C4, C6, C7, C10 (main window = top-hat, see REPORT deviations): mu95 = 95% upper limit on Omega_true/Omega_pred for the EMD templates,
for the 24 grid points (f_PBH = 1 %, T_RH >= 5.96 MeV), 13 laws, 3 widths, backgrounds B1 and B2.
Usage: python run_emd.py [variant ...] [--procs N]   (writes results/emd_scans_<variant>.csv)"""
import os, sys, csv, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ptadata import KDEData, ROOT, rho2_powerlaw
from gridlike import BgGrid, mu_scan, upper_limit, profile_ul, ln_bf_mu1, posterior_quantiles
from signals import load_points, template, emd_r2
from templates import LAWS, law_tag, WIDTHS

BGSTEP = 0.04
VARIANTS = {
    'main':      dict(data='v2_hd', nf=14, interp='linear', window='tophat', bgs=('B1', 'B2'), widths=WIDTHS),
    'sinc2q':    dict(data='v2_hd', nf=14, interp='linear', window='sinc2q', bgs=('B1', 'B2'), widths=WIDTHS),
    'sinc2':     dict(data='v2_hd', nf=14, interp='linear', window='sinc2', bgs=('B1', 'B2'), widths=WIDTHS),
    'nf5':       dict(data='v2_hd', nf=5, interp='linear', window='tophat', bgs=('B1', 'B2'), widths=(0.1,)),
    'nf10':      dict(data='v2_hd', nf=10, interp='linear', window='tophat', bgs=('B1', 'B2'), widths=(0.1,)),
    'nf20':      dict(data='v2_hd', nf=20, interp='linear', window='tophat', bgs=('B1', 'B2'), widths=(0.1,)),
    'nf30':      dict(data='v2_hd', nf=30, interp='linear', window='tophat', bgs=('B1', 'B2'), widths=(0.1,)),
    'v11hd':     dict(data='v11_hd', nf=14, interp='linear', window='tophat', bgs=('B1',), widths=(0.1,)),
    'v2cp':      dict(data='v2_cp', nf=14, interp='linear', window='tophat', bgs=('B1',), widths=(0.1,)),
    'centre':    dict(data='v2_hd', nf=14, interp='linear', window='centre', bgs=('B1',), widths=(0.1,)),
    'nearest':   dict(data='v2_hd', nf=14, interp='nearest', window='tophat', bgs=('B1',), widths=(0.1,)),
    'nudamp':    dict(data='v2_hd', nf=14, interp='linear', window='tophat', bgs=('B1', 'B2'), widths=(0.1,), laws=('sudden',), suffix='nu'),
}
_cache = {}


def setup(v):
    if v not in _cache:
        V = VARIANTS[v]
        d = KDEData(V['data'], V['nf'], V['interp'])
        g = {'B1': (BgGrid(d, 'B1', BGSTEP), BgGrid(d, 'B1', 0.1)), 'B2': (BgGrid(d, 'B2', BGSTEP), None)}
        _cache[v] = (d, {b: g[b] for b in V['bgs']})
    return _cache[v]


PARTS = os.path.join(ROOT, 'results', 'emd_parts')


def part_file(v, ip):
    return os.path.join(PARTS, '%s_%02d.csv' % (v, ip))


def job(args):
    v, ip = args
    fn = part_file(v, ip)
    if os.path.exists(fn):
        return fn
    V = VARIANTS[v]
    d, bgs = setup(v)
    p = load_points()[ip]
    rows = []
    for kind, n in LAWS:
        tag = law_tag(kind, n)
        if 'laws' in V and tag not in V['laws']:
            continue
        for w in V['widths']:
            suffix = '' if 'suffix' not in V else '_%s_T%.3f' % (V['suffix'], p['TRH'])
            k, om = template(p['D'], tag, w, suffix)
            s = emd_r2(p, k, om, d.T, d.nf, V['window'])
            for b, (bg, bgc) in bgs.items():
                sc = mu_scan(bg, s, bgc)
                m, z = sc['mus'], sc['logZ']
                rows.append(dict(variant=v, M=p['M'], gamma_M=p['gM'], D=p['D'], T_RH_MeV=p['TRH'], fstar_nHz=p['fstar'] * 1e9,
                                 law=kind, n=n, w=w, bg=b, mu95=upper_limit(m, z), mu95_sqrtprior=upper_limit(m, z, prior='sqrt'),
                                 mu95_profile=profile_ul(m, sc['lprof']), mu95_narrowA=upper_limit(m, sc['logZn']),
                                 mu_q50=posterior_quantiles(m, z)[1], lnBF_mu1=ln_bf_mu1(sc), kept=sc['kept'],
                                 bin_drive=int(np.argmax(s / rho2_powerlaw(d.f, d.T, -14.19, 3.23))) + 1))
    write(fn + '.tmp', rows); os.replace(fn + '.tmp', fn)
    return fn


def write(fn, rows):
    with open(fn, 'w', newline='') as fh:
        wr = csv.DictWriter(fh, list(rows[0].keys())); wr.writeheader()
        for r in rows:
            wr.writerow({k: ('%.5g' % x if isinstance(x, float) else x) for k, x in r.items()})


def merge(v, npts):
    rows = []
    for ip in range(npts):
        fn = part_file(v, ip)
        if not os.path.exists(fn):
            return None
        rows += list(csv.DictReader(open(fn)))
    out = os.path.join(ROOT, 'results', 'emd_scans_%s.csv' % v)
    with open(out, 'w', newline='') as fh:
        wr = csv.DictWriter(fh, list(rows[0].keys())); wr.writeheader(); [wr.writerow(r) for r in rows]
    return out


if __name__ == '__main__':
    args = sys.argv[1:]
    procs, Donly = 3, None
    if '--procs' in args:
        i = args.index('--procs'); procs = int(args[i + 1]); del args[i:i + 2]
    if '--D' in args:
        i = args.index('--D'); Donly = int(args[i + 1]); del args[i:i + 2]
    variants = args or ['main']
    os.makedirs(PARTS, exist_ok=True)
    pts = load_points()
    jobs = [(v, ip) for v in variants for ip in range(len(pts)) if Donly is None or pts[ip]['D'] == Donly]
    t = time.time()
    with Pool(procs) as pool:
        for fn in pool.imap_unordered(job, jobs, chunksize=1):
            print('%.0fs %s' % (time.time() - t, os.path.basename(fn)), flush=True)
    for v in variants:
        out = merge(v, len(pts))
        print('%s: %s' % (v, out or 'incomplete'), flush=True)
