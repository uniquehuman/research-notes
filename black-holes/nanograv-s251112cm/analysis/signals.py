"""Per-bin signal powers: model-independent lognormal line (PLAN 4.2) and the physical EMD templates (PLAN 4.1)."""
import os, sys, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, 'src'))
from ptadata import rho2_signal                      # noqa: E402
from emd_sigw_pta import red, nu_damp               # noqa: E402  (unchanged 17 Dec code)

OM_REF = 1e-9          # generic line normalization: mu = 1 <-> Omega_line h^2 = 1e-9
TRH_MIN = 5.96         # MeV, arXiv:2501.01369 (95%)
TDIR = os.path.join(ROOT, 'results', 'templates')


MAIN_WINDOW = 'tophat'    # deviation from PLAN 4.1 (sinc2): see report.md, section 6


def line_r2(fc, w, T, nf, kind=MAIN_WINDOW, om=OM_REF, nsig=7.0, n=6000):
    """lognormal line in Omega h^2: om * N(ln f; ln fc, w), integrated power om."""
    lnf = np.linspace(np.log(fc) - nsig * w, np.log(fc) + nsig * w, n)
    o = om * np.exp(-(lnf - np.log(fc)) ** 2 / (2 * w * w)) / (np.sqrt(2 * np.pi) * w)
    return rho2_signal(lnf, o, T, nf, kind)


def load_points(f_pbh=0.01, drop_low_trh=True):
    rows = [r for r in csv.DictReader(open(os.path.join(ROOT, 'src', 'ssm.csv'))) if abs(float(r['f_PBH']) - f_pbh) < 1e-12]
    pts = []
    for r in rows:
        p = dict(M=float(r['M_PBH']), gM=float(r['gamma_M']), D=int(float(r['D_tH'])), TRH=float(r['T_RH_MeV']),
                 fstar=float(r['f_Hz']), var=float(r['var_zeta_NRfloor']), f_pbh=f_pbh)
        if drop_low_trh and p['TRH'] < TRH_MIN:
            continue
        pts.append(p)
    return pts


def template(D, tag, w, suffix=''):
    z = np.load(os.path.join(TDIR, 'D%d_%s_w%.2f%s.npz' % (D, tag, w, suffix)))
    return z['k'], z['om']


def omh2_today(p, k, om_rd):
    """Omega_GW,0 h^2 on f = k f* : sigma_zeta^4 * red(T_RH) * Omega_RD (as in emd_sigw_pta.py)."""
    return p['var'] ** 2 * red(p['TRH'] / 1e3) * om_rd


def emd_r2(p, k, om_rd, T, nf, kind=MAIN_WINDOW, n=20000):
    f = k * p['fstar']
    lnf = np.linspace(np.log(f[0]), np.log(f[-1]), n)
    o = np.interp(lnf, np.log(f), omh2_today(p, k, om_rd), left=0.0, right=0.0)
    return rho2_signal(lnf, o, T, nf, kind)
