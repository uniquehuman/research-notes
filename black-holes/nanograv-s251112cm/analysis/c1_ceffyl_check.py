"""Cross-check of the direct likelihood against ceffyl 1.41.2 (run with .venv-ceffyl/bin/python).
(1) ln L at 200 random (log10A, gamma) points, B1, 14 bins, v2_hd: ours (linear and nearest) vs ceffyl minus 14 ln(db).
(2) ceffyl + PTMCMCSampler 2.1.4 posterior of (log10A, gamma): median and 5-95%.
Writes results/c1_ceffyl_check.txt."""
import os, sys, warnings, tempfile
warnings.filterwarnings('ignore')
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ptadata import KDEData, DATA, DATASETS, ROOT, rho2_powerlaw
from ceffyl import Ceffyl, models, Sampler
from enterprise.signals import parameter

d = os.path.join(DATA, DATASETS['v2_hd'])
pta = Ceffyl.ceffyl(d)
gw = Ceffyl.signal(N_freqs=14, psd=models.powerlaw,
                   params=[parameter.Uniform(-18, -11)('log10_A'), parameter.Uniform(0, 7)('gamma')])
pta = pta.add_signals([gw])
rng = np.random.default_rng(1)
pts = np.c_[np.r_[rng.uniform(-14.8, -13.6, 150), rng.uniform(-18, -11, 50)], np.r_[rng.uniform(1.5, 5.5, 150), rng.uniform(0, 7, 50)]]
lin, near = KDEData('v2_hd', 14, 'linear'), KDEData('v2_hd', 14, 'nearest')
db = lin.grid_all[1] - lin.grid_all[0]
out = []
for la, g in pts:
    c = pta.ln_likelihood(np.array([la, g]))
    r2 = rho2_powerlaw(lin.f, lin.T, la, g)
    out.append((la, g, c - 14 * np.log(db), lin.lnlike_rho2(r2), near.lnlike_rho2(r2)))
out = np.array(out)
fin = np.isfinite(out[:, 2]) & (out[:, 2] > out[:, 2].max() - 50)
lines = ['# (1) ln L ours vs ceffyl (v2_hd, 14 bins), %d points, %d within 50 of the max' % (len(out), fin.sum()),
         'Tspan ceffyl %.6e s, ours %.6e s' % (pta.Tspan, lin.T),
         'max |nearest - ceffyl| (all finite points)   = %.2e' % np.nanmax(np.abs(out[np.isfinite(out[:, 2]), 4] - out[np.isfinite(out[:, 2]), 2])),
         'max |linear  - ceffyl| (within 50 of max)    = %.2e' % np.max(np.abs(out[fin, 3] - out[fin, 2])),
         'infinite in ceffyl: %d, in ours: %d' % ((~np.isfinite(out[:, 2])).sum(), (~np.isfinite(out[:, 3])).sum())]

# (2) PTMCMC posterior through ceffyl
outdir = tempfile.mkdtemp(prefix='ceffyl_c1_', dir=os.path.join(ROOT, 'runs'))
x0 = np.array([-14.2, 3.2])
sampler = Sampler.setup_sampler(pta, outdir=outdir, logL=pta.ln_likelihood, logp=pta.ln_prior, resume=False)
sampler.sample(x0, 200000, burn=5000)
ch = np.loadtxt(os.path.join(outdir, 'chain_1.txt'))
ch = ch[len(ch) // 4:]
qa = np.quantile(ch[:, 0], (0.05, 0.5, 0.95)); qg = np.quantile(ch[:, 1], (0.05, 0.5, 0.95))
lines += ['# (2) ceffyl + PTMCMCSampler, 200000 steps, %d samples after burn-in' % len(ch),
          'A = %.2f [%.2f, %.2f] e-15   gamma = %.2f [%.2f, %.2f]' % (*(10 ** qa[[1, 0, 2]] * 1e15), *qg[[1, 0, 2]]),
          'chain dir: %s' % os.path.relpath(outdir, ROOT)]
txt = '\n'.join(lines)
print(txt)
open(os.path.join(ROOT, 'results', 'c1_ceffyl_check.txt'), 'w').write(txt + '\n')
