"""Omega_RD(k) templates of the EMD channel for a lognormal curvature peak, from the unchanged 17 Dec code
(src/emd_sigw.py, src/emd_decay.py). omega_logn_fast() is emd_sigw.omega_logn with the Fourier matrix
exp(i k eta) built once per k-chunk instead of once per (p, q) pair; test() checks equality.
Usage: python templates.py test | python templates.py run <D> [<law> ...]   (writes results/templates/*.npz)"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, 'src'))
from emd_sigw import Sudden, omega_logn          # noqa: E402
from emd_decay import Decay                      # noqa: E402

LAWS = [('sudden', 0.0)] + [('pow', n) for n in (.03, .1, .2, 1 / 3, .45, .6, .8, 1., 1.5, 2., 3.)] + [('exp', 1.0)]
WIDTHS = (0.03, 0.1, 0.3)
NODES = {0.03: 13, 0.1: 21, 0.3: 41}     # converged node counts (C8: results/c8_nodes_mu95.txt)
OUT = os.path.join(ROOT, 'results', 'templates')


def law_tag(kind, n):
    return 'sudden' if kind == 'sudden' else ('exp' if kind == 'exp' else 'pow%.3f' % n)


def xr_of(D):
    return 2 * np.sqrt(6) * D ** (1 / 3)


def kgrid(w, nbase=700, npk=900, ncut=300):
    kmax = 2 * np.exp(3 * w) * 1.001
    base = np.geomspace(0.05, kmax, nbase)
    pk = 2 / np.sqrt(3) * np.exp(np.linspace(-4 * w - .03, 4 * w + .03, npk))
    ck = 2 * np.exp(np.linspace(-4 * w - .02, 3 * w + .001, ncut))
    k = np.unique(np.r_[base, pk, ck])
    return k[(k >= 0.05) & (k <= kmax)]


def omega_logn_fast(bg, ks, w, n=13, damp=None, chunk=96, pchunk=300):
    l = np.linspace(-3 * w, 3 * w, n)
    wl = np.exp(-l ** 2 / 2 / w ** 2); wl /= wl.sum()
    pairs_all = [(i, j) for i in range(n) for j in range(i, n)]
    r = bg.yend / bg.a[-1]
    out = np.zeros(ks.size)
    for p0 in range(0, len(pairs_all), pchunk):
        pairs = pairs_all[p0:p0 + pchunk]
        AF = np.empty((bg.eta.size, len(pairs)))
        for c, (i, j) in enumerate(pairs):
            AF[:, c] = bg.w * bg.af(np.exp(l[i]), np.exp(l[j]), damp)
        P = np.exp(l)[[i for i, _ in pairs]]; Q = np.exp(l)[[j for _, j in pairs]]
        coef = np.array([(2 if j > i else 1) * wl[i] * wl[j] for i, j in pairs])
        for s in range(0, ks.size, chunk):
            k = ks[s:s + chunk]
            J = np.exp(1j * np.outer(k, bg.eta)) @ AF                       # (nk, npairs)
            a2 = (k[:, None] * r) ** 2 * k[:, None] ** 2 * np.abs(J) ** 2 / 2
            v, u = P[None, :] / k[:, None], Q[None, :] / k[:, None]
            inside = (k[:, None] < P + Q) & (k[:, None] > np.abs(P - Q))
            K = np.where(inside, (4 * v ** 2 - (1 + v ** 2 - u ** 2) ** 2) / (4 * u * v), 0) ** 2
            out[s:s + chunk] += (coef[None, :] * 4 * K * u * v * a2 / 24).sum(1)
    return out


def make_bg(kind, n, D, ymax=1000., decay_cache={}):
    if kind == 'sudden':
        return Sudden(xr_of(D), ymax)
    key = (kind, n)
    if key not in decay_cache:
        decay_cache[key] = Decay(kind, n)
    return decay_cache[key].setup(xr_of(D), ymax)


def test():
    ks = np.array([.3, .8, 1.1, 1.15, 1.2, 1.6, 2.1])
    for kind, n in (('sudden', 0), ('pow', 1 / 3), ('exp', 1)):
        bg = make_bg(kind, n, 250)
        for w in (0.03, 0.3):
            a = omega_logn(bg, ks, w, 13); b = omega_logn_fast(bg, ks, w, 13)
            print(kind, w, 'max rel diff %.2e' % np.max(np.abs(a - b) / np.maximum(np.abs(a), 1e-300)), flush=True)


def run(D, laws=None, nodes=None, ymax=1000., tag=''):
    os.makedirs(OUT, exist_ok=True)
    for kind, n in LAWS:
        lt = law_tag(kind, n)
        if laws and lt not in laws:
            continue
        for w in WIDTHS:
            nn = nodes or NODES[w]
            fn = os.path.join(OUT, 'D%d_%s_w%.2f%s.npz' % (D, lt, w, tag))
            if os.path.exists(fn):
                continue
            t = time.time()
            bg = make_bg(kind, n, D, ymax)
            ks = kgrid(w)
            om = omega_logn_fast(bg, ks, w, nn)
            np.savez(fn, k=ks, om=om, D=D, kind=kind, n=n, w=w, nodes=nn, ymax=ymax)
            print('D=%d %s w=%.2f nodes=%d int=%.4g  %.0fs' % (D, lt, w, nn, np.trapezoid(om, np.log(ks)), time.time() - t), flush=True)


def run_nu(w=0.1):
    """C10: sudden end with the rough neutrino viscous damping of emd_sigw_pta.nu_damp, per grid point (T_RH)."""
    from emd_sigw_pta import nu_damp
    sys.path.insert(0, HERE)
    from signals import load_points
    os.makedirs(OUT, exist_ok=True)
    for p in load_points():
        fn = os.path.join(OUT, 'D%d_sudden_w%.2f_nu_T%.3f.npz' % (p['D'], w, p['TRH']))
        if os.path.exists(fn):
            continue
        t = time.time()
        dm, gh = nu_damp(p['TRH'] / 1e3); xr = xr_of(p['D'])
        bg = Sudden(xr, 1000.)
        ks = kgrid(w)
        om = omega_logn_fast(bg, ks, w, NODES[w], damp=lambda kk, y: dm(kk, y, xr / 2))
        np.savez(fn, k=ks, om=om, D=p['D'], kind='sudden', n=0., w=w, nodes=NODES[w], ymax=1000., T=p['TRH'], Gnu_over_H=gh)
        print('nu D=%d T=%.3f w=%.2f int=%.4g (Gnu/H %.0f) %.0fs' % (p['D'], p['TRH'], w, np.trapezoid(om, np.log(ks)), gh, time.time() - t), flush=True)


if __name__ == '__main__':
    if sys.argv[1] == 'nu':
        run_nu()
    elif sys.argv[1] == 'test':
        test()
    elif sys.argv[1] == 'run':
        run(int(sys.argv[2]), sys.argv[3:] or None)
