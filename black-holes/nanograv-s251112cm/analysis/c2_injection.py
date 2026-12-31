"""C2: injection of a lognormal line (w = 0.1, main top-hat window) of known power into mock data and its recovery.
Mock data: each bin's KDE density is shifted in log10 rho by D_i = 0.5 log10(rho2_fit,i + rho2_line,i) - 0.5 log10(rho2_fit,i),
with rho2_fit the B1 best fit to the real data (bin centres). Injected powers 0, 0.3, 1, 3 x the real UL95 at 2.5, 5, 10, 15 nHz.
Pass (PLAN): 3 x UL -> injected value inside the 90% interval and median within x2; 0.3 x UL -> mock UL >= injected;
0 x UL -> real UL reproduced (trivial by construction). Writes results/c2_injection.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from ptadata import KDEData, ROOT, rho2_powerlaw
from gridlike import BgGrid, mu_scan, upper_limit, posterior_quantiles
from signals import line_r2, OM_REF

d = KDEData('v2_hd', 14)
bg, bgc = BgGrid(d, 'B1', 0.04), BgGrid(d, 'B1', 0.1)
j = np.argmax(bg.ll0); la, ga = bg.la[j], bg.ga[j]
fit = rho2_powerlaw(d.f, d.T, la, ga)
lines = ['# C2 injections, w = 0.1, B1; bg best fit log10A = %.2f gamma = %.2f; powers in Omega_line h^2' % (la, ga)]
allpass = True
for fc in (2.5e-9, 5e-9, 10e-9, 15e-9):
    s = line_r2(fc, 0.1, d.T, 14)
    d.shift[:] = 0; bg.refresh(); bgc.refresh()
    sc = mu_scan(bg, s, bgc); ul_real = upper_limit(sc['mus'], sc['logZ'])
    for mult in (0.0, 0.3, 1.0, 3.0):
        inj = mult * ul_real
        d.shift[:] = 0.5 * np.log10(fit + inj * s) - 0.5 * np.log10(fit)
        bg.refresh(); bgc.refresh()
        sc = mu_scan(bg, s, bgc)
        q05, q50, q95 = posterior_quantiles(sc['mus'], sc['logZ'])
        ul = upper_limit(sc['mus'], sc['logZ'])
        if mult == 3.0:
            ok = (q05 <= inj <= q95) and (inj / 2 <= q50 <= 2 * inj)
        elif mult == 0.3:
            ok = ul >= inj
        elif mult == 0.0:
            ok = abs(ul / ul_real - 1) < 0.1
        else:
            ok = None
        ok = None if ok is None else bool(ok)
        allpass = allpass and (ok is None or bool(ok))
        lines.append('fc=%4.1f nHz  injected %.3g (%.1f x UL_real=%.3g) | recovered median %.3g, 90%% [%.3g, %.3g], UL95 %.3g | max shift %.3f dex | %s'
                     % (fc * 1e9, inj * OM_REF, mult, ul_real * OM_REF, q50 * OM_REF, q05 * OM_REF, q95 * OM_REF, ul * OM_REF,
                        d.shift.max(), {True: 'PASS', False: 'FAIL', None: 'report'}[ok]))
        print(lines[-1], flush=True)
lines.append('C2 overall: %s' % ('PASS' if allpass else 'FAIL'))
open(os.path.join(ROOT, 'results', 'c2_injection.txt'), 'w').write('\n'.join(lines) + '\n')
print(lines[-1])
