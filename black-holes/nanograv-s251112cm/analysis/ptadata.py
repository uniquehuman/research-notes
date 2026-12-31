"""NANOGrav 15-yr KDE free spectra: loading, factorized likelihood, background and signal per-bin powers.

Conventions (checked against ceffyl 1.41.2, models.powerlaw and Ceffyl.ln_likelihood):
  rho_i^2 [s^2] = S(f_i)/T,  S(f) = h_c^2/(12 pi^2 f^3),  grid variable = log10 rho = 0.5 log10 rho^2.
  density[i] = log pdf of log10 rho_i (uniform prior over the grid range).
  Below the grid the likelihood is the lower-edge value; above it, -inf (as in ceffyl).
"""
import os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, 'data', 'unpacked')
DATASETS = {
    'v2_hd': 'zenodo_21844115/ceffyl_data/30f_fs{hd}_ceffyl ',      # main (note the trailing space in v2.0.0)
    'v2_cp': 'zenodo_21844115/ceffyl_data/30f_fs{cp}_ceffyl',
    'v11_hd': 'zenodo_10344086/ceffyl_data/30f_fs{hd}_ceffyl',
    'v11_cp': 'zenodo_10344086/ceffyl_data/30f_fs{cp}_ceffyl',
}
YR = 365.25 * 86400.0            # Julian year, as enterprise.constants.yr
FYR = 1.0 / YR
H100 = 1e5 / 3.0856775814913673e22   # 100 km/s/Mpc in 1/s


class KDEData:
    def __init__(self, name='v2_hd', nfreq=14, interp='linear'):
        d = os.path.join(DATA, DATASETS[name])
        self.name, self.interp = name, interp
        self.freqs_all = np.load(os.path.join(d, 'freqs.npy'), allow_pickle=False)
        self.T = 1.0 / self.freqs_all[0]
        g = np.load(os.path.join(d, 'log10rhogrid.npy'), allow_pickle=False)
        D = np.load(os.path.join(d, 'density.npy'), allow_pickle=False).reshape(-1, g.size)
        D = np.nan_to_num(D, nan=-36.)
        self.grid_all, self.dens_all = g, D
        self.set_nfreq(nfreq)

    def set_nfreq(self, nfreq):
        self.nf = nfreq
        self.f = self.freqs_all[:nfreq]
        self.dens = self.dens_all[:nfreq]
        self.shift = np.zeros(nfreq)        # per-bin shift of the grid (used for injections)
        return self

    def logpdf(self, i, x):
        """log pdf of bin i at log10 rho = x (any shape)."""
        g = self.grid_all + self.shift[i]
        d = self.dens[i]
        if self.interp == 'linear':
            out = np.interp(x, g, d, left=d[0], right=-np.inf)
            return out
        # nearest node, as ceffyl: searchsorted on bin edges
        db = g[1] - g[0]
        idx = np.searchsorted(g - 0.5 * db, x) - 1
        idx = np.clip(idx, 0, None)
        out = np.where(idx >= g.size, -np.inf, d[np.clip(idx, 0, g.size - 1)])
        return out

    def lnlike_rho2(self, rho2):
        """rho2[..., nf] (s^2) -> sum over bins of log pdf."""
        x = 0.5 * np.log10(rho2)
        tot = 0.0
        for i in range(self.nf):
            tot = tot + self.logpdf(i, x[..., i])
        return tot


def rho2_powerlaw(f, T, log10A, gamma):
    """bin-centre rho^2 [s^2] of h_c = A (f/fyr)^((3-gamma)/2), as ceffyl.models.powerlaw."""
    A = 10.0 ** np.asarray(log10A)
    return (A ** 2 / 12.0 / np.pi ** 2) * FYR ** (np.asarray(gamma) - 3) * f ** (-np.asarray(gamma)) / T


def S_of_omh2(f, omh2):
    """one-sided PSD of residuals [s^3] for Omega_GW h^2: h_c^2 = 3 H100^2 Om h^2/(2 pi^2 f^2), S = h_c^2/(12 pi^2 f^3)."""
    hc2 = 3.0 * H100 ** 2 * omh2 / (2.0 * np.pi ** 2 * f ** 2)
    return hc2 / (12.0 * np.pi ** 2 * f ** 3)


def omh2_powerlaw(f, log10A, gamma):
    A = 10.0 ** log10A
    hc2 = A ** 2 * (f / FYR) ** (3 - gamma)
    return 2 * np.pi ** 2 * f ** 2 * hc2 / (3 * H100 ** 2)


def window_weights(lnf, T, nf, kind='sinc2'):
    """Weights W[i, j] such that rho2_i = sum_j S(f_j) * W[i, j] for S tabulated on f = exp(lnf) (uniform lnf grid).
    sinc2: idealized uniform sampling on [0, T], cos/sin basis f_i = i/T, averaged over cos and sin:
           rho2_i = (1/T) int_0^inf S(x/T) [sinc^2(x-i) + sinc^2(x+i)] dx,  x = f T  (exact for smooth S: S(f_i)/T).
    tophat: rho2_i = int_{(i-1/2)/T}^{(i+1/2)/T} S df.
    centre: not a window; handled by the caller (S(f_i)/T)."""
    f = np.exp(lnf)
    x = f * T
    dln = np.gradient(lnf)
    i = np.arange(1, nf + 1)[:, None]
    if kind == 'sinc2':
        W = (np.sinc(x[None, :] - i) ** 2 + np.sinc(x[None, :] + i) ** 2) * x[None, :] * dln[None, :] / T
    elif kind == 'sinc2q':
        xg, Wq = window_quad(T, nf)
        W = np.array([np.interp(x, xg, Wq[k], left=Wq[k][0], right=0.0) for k in range(nf)]) * x[None, :] * dln[None, :] / T
    elif kind == 'tophat':
        W = ((x[None, :] >= i - 0.5) & (x[None, :] < i + 0.5)) * f[None, :] * dln[None, :]
    else:
        raise ValueError(kind)
    return W


_QCACHE = {}


def window_quad(T, nf, nt=3000, x=None):
    """Window with the timing-model quadratic removed (uniform sampling on [0, T]):
    psi = R phi, R = 1 - projector on {1, t, t^2}, phi = cos / sin(2 pi i t/T); estimator a = <psi, r>/<psi, psi>;
    Var a = int_0^inf S(f) |Psi(f)|^2 / |psi|^4 df, averaged over cos and sin. Tabulated on x = f T.
    Without R this reproduces sinc^2(x - i) + sinc^2(x + i) (checked in tests)."""
    key = (nf, nt)
    fn = os.path.join(ROOT, 'results', 'window_quad_nf%d_nt%d.npz' % (nf, nt))
    if key not in _QCACHE and os.path.exists(fn):
        z = np.load(fn); _QCACHE[key] = (z['x'], z['W'])
    if key not in _QCACHE:
        t = (np.arange(nt) + 0.5) / nt                       # units of T
        dt = 1.0 / nt
        Mx = np.vstack([np.ones(nt), t - .5, (t - .5) ** 2]).T
        Q, _ = np.linalg.qr(Mx)
        xg = np.r_[np.geomspace(1e-3, 0.2, 400)[:-1], np.linspace(0.2, nf + 25, int((nf + 25) * 200))]
        W = np.zeros((nf, xg.size))
        for i in range(1, nf + 1):
            for ph in (np.cos, np.sin):
                phi = ph(2 * np.pi * i * t)
                psi = phi - Q @ (Q.T @ phi)
                n2 = np.sum(psi * psi) * dt
                for s in range(0, xg.size, 2000):
                    xs = xg[s:s + 2000]
                    E = np.exp(2j * np.pi * np.outer(xs, t)) @ psi * dt
                    W[i - 1, s:s + 2000] += 0.5 * np.abs(E) ** 2 / n2 ** 2
        _QCACHE[key] = (xg, W)                                # rho2_i = (1/T) int S(x/T) W_i(x) dx
        os.makedirs(os.path.dirname(fn), exist_ok=True); np.savez(fn, x=xg, W=W)
    return _QCACHE[key]


def rho2_signal(lnf, omh2, T, nf, kind='sinc2'):
    """per-bin rho^2 [s^2] for a signal Omega h^2 tabulated on a fine uniform ln f grid."""
    if kind == 'centre':
        fi = np.arange(1, nf + 1) / T
        om = np.interp(np.log(fi), lnf, omh2, left=0.0, right=0.0)
        return S_of_omh2(fi, om) / T
    S = S_of_omh2(np.exp(lnf), omh2)
    return window_weights(lnf, T, nf, kind) @ S
