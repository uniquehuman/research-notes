"""Deterministic grid marginalization over the background, scans of a signal amplitude, upper limits, Bayes factors.

Speed-up (exact up to e^-PRUNE): for a template s_i and the largest relevant amplitude mu_top, a background point can
only reach ln L <= sum_i max_{x in [x_bg,i, x_hi,i]} dens_i(x); points whose bound is below (max bg-only ln L - PRUNE)
are dropped from the fine pass. Normalization keeps the full prior volume."""
import numpy as np
from scipy.special import logsumexp
from ptadata import rho2_powerlaw

LOG10A_RANGE = {'B1': (-18.0, -11.0), 'B2': (-18.0, -14.0)}   # Table 1 of 2306.16213
NARROW = (-16.0, -13.0)                                        # prior check C3(c)
PRUNE = 50.0


class BgGrid:
    def __init__(self, data, model='B1', step=0.02, gamma_step=None):
        lo, hi = LOG10A_RANGE[model]
        la = np.linspace(lo, hi, int(round((hi - lo) / step)) + 1)
        if model == 'B1':
            gs = gamma_step or step
            ga = np.linspace(0.0, 7.0, int(round(7.0 / gs)) + 1)
            LA, GA = np.meshgrid(la, ga, indexing='ij')
            self.la, self.ga = LA.ravel(), GA.ravel()
        else:
            self.la, self.ga = la, np.full(la.size, 13.0 / 3.0)
        self.model, self.data, self.step = model, data, step
        self.N = self.la.size
        self.narrow = (self.la >= NARROW[0]) & (self.la <= NARROW[1])
        self.Nn = self.narrow.sum()
        self.rho2 = rho2_powerlaw(data.f[None, :], data.T, self.la[:, None], self.ga[:, None])
        self.refresh()

    def refresh(self):
        """recompute cached bg-only quantities (call after changing data.shift)."""
        d = self.data
        self.ll0 = d.lnlike_rho2(self.rho2)
        g = d.grid_all
        self.revmax, self.cummax = [], []
        for i in range(d.nf):
            self.revmax.append(np.maximum.accumulate(d.dens[i][::-1])[::-1])
            self.cummax.append(np.maximum.accumulate(d.dens[i]))
        self.xlo = 0.5 * np.log10(self.rho2)

    def loglike(self, r2sig=None, mu=0.0, idx=None):
        r2 = self.rho2 if idx is None else self.rho2[idx]
        if r2sig is not None and mu != 0:
            r2 = r2 + mu * r2sig[None, :]
        return self.data.lnlike_rho2(r2)

    def keep_mask(self, r2sig, mu_top):
        d = self.data
        xhi = 0.5 * np.log10(self.rho2 + mu_top * r2sig[None, :])
        b = 0.0
        for i in range(d.nf):
            g = d.grid_all + d.shift[i]
            up = np.interp(self.xlo[:, i], g, self.revmax[i], left=self.revmax[i][0], right=-np.inf)
            dn = np.interp(xhi[:, i], g, self.cummax[i], left=self.cummax[i][0], right=self.cummax[i][-1])
            b = b + np.minimum(up, dn)
        return b >= self.ll0.max() - PRUNE

    def summaries(self, logl, keep=None):
        """logZ (uniform prior over the full grid), logZ on the narrow log10A prior, profile max."""
        nar = self.narrow if keep is None else self.narrow[keep]
        z = logsumexp(logl) - np.log(self.N)
        zn = (logsumexp(logl[nar]) - np.log(self.Nn)) if nar.any() else -np.inf
        return z, zn, np.max(logl)


def mu_scan(bg, r2sig, bgc=None, coarse=(-6.0, 10.0, 17), nref=60, ndense=60):
    """Scan mu (signal = mu * r2sig). Stage 1: coarse mu grid on a coarse background grid bgc (locate the fall-off).
    Stage 2: mu = 0, 1 and nref log points on the pruned fine grid. Returns dict(mus, logZ, logZn, lprof, kept)."""
    bgc = bgc or bg
    mus = np.logspace(*coarse)
    zc = np.array([bgc.summaries(bgc.loglike(r2sig, m))[0] for m in mus])
    z0 = bgc.summaries(bgc.ll0)[0]
    top = max(zc.max(), z0)
    while zc[-1] > top - 30 and mus[-1] < 1e30:          # extend upwards until dead
        m = mus[-1] * 10.0 ** 2
        mus = np.r_[mus, m]; zc = np.r_[zc, bgc.summaries(bgc.loglike(r2sig, m))[0]]
    off = np.abs(zc - z0) > 0.01
    lo = mus[off].min() if off.any() else mus.max()
    dead = (zc < top - 30) & (mus > lo)
    hi = mus[dead].min() if dead.any() else mus.max()
    lo = min(lo, hi) / 10.0
    keep = bg.keep_mask(r2sig, hi)
    idx = np.where(keep)[0]
    grid = np.unique(np.r_[0.0, 1.0, np.logspace(np.log10(lo) - 1, np.log10(hi), nref),
                           np.logspace(coarse[0], np.log10(lo) - 1, 8)])
    out = np.array([bg.summaries(bg.loglike(r2sig, m, idx), keep) for m in grid])
    # dense pass around the Bayesian upper limit (uniform prior), where the trapezoid error matters
    ul = upper_limit(grid, out[:, 0])
    if np.isfinite(ul) and ul > 0:
        extra = np.setdiff1d(np.logspace(np.log10(ul) - 0.7, np.log10(ul) + 0.7, ndense), grid)
        out2 = np.array([bg.summaries(bg.loglike(r2sig, m, idx), keep) for m in extra])
        grid = np.r_[grid, extra]; out = np.r_[out, out2]
        o = np.argsort(grid); grid, out = grid[o], out[o]
    return dict(mus=grid, logZ=out[:, 0], logZn=out[:, 1], lprof=out[:, 2], kept=keep.mean())


def upper_limit(mus, logz, q=0.95, prior='uniform'):
    """Bayesian upper limit on mu with prior uniform in mu ('uniform') or in sqrt(mu) ('sqrt')."""
    L = np.exp(logz - logz.max())
    x = mus if prior == 'uniform' else np.sqrt(mus)
    c = np.r_[0.0, np.cumsum(0.5 * (L[1:] + L[:-1]) * np.diff(x))]
    if c[-1] <= 0 or L[-1] > 1e-6:
        return np.nan
    c /= c[-1]
    xq = np.interp(q, c, x)
    return xq if prior == 'uniform' else xq ** 2


def posterior_quantiles(mus, logz, qs=(0.05, 0.5, 0.95)):
    L = np.exp(logz - logz.max())
    c = np.r_[0.0, np.cumsum(0.5 * (L[1:] + L[:-1]) * np.diff(mus))]
    c /= c[-1]
    return [float(np.interp(q, c, mus)) for q in qs]


def profile_ul(mus, lprof, thr=2.71):
    """one-sided profile-likelihood upper limit: q(mu) = 2 (max - lprof(mu)) crosses thr above the best fit."""
    j = int(np.argmax(lprof))
    q = 2 * (lprof[j] - lprof)
    k = np.where((np.arange(mus.size) > j) & (q >= thr))[0]
    if k.size == 0:
        return np.nan
    k = k[0]
    lm = np.log(np.maximum(mus[k - 1:k + 1], 1e-300))
    return float(np.exp(np.interp(thr, q[k - 1:k + 1], lm)))


def ln_bf_mu1(scan):
    """ln Z(bg + predicted signal, mu = 1) - ln Z(bg)."""
    m = scan['mus']
    return float(scan['logZ'][m == 1.0][0] - scan['logZ'][m == 0.0][0])


def ln_bf_logflat(scan, lo, hi):
    """ln BF with mu log-uniform on [lo, hi] against mu = 0 (interpolated in ln mu)."""
    m, z = scan['mus'], scan['logZ']
    pos = m > 0
    lm = np.linspace(np.log(lo), np.log(hi), 400)
    zz = np.interp(lm, np.log(m[pos]), z[pos])
    mx = zz.max()
    return float(mx + np.log(np.trapezoid(np.exp(zz - mx), lm) / (lm[-1] - lm[0])) - z[m == 0.0][0])
