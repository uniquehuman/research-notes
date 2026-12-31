"""C8 (node study): per-bin powers and mu95 (B1, step 0.04, v2_hd, 14 bins) of the sudden-end template, D = 250,
for quadrature nodes 13/21/31 (w = 0.1) and 21/31/41/61 (w = 0.3), at two representative peak frequencies
(f* = 4.3 and 9.5 nHz). Writes results/c8_nodes_mu95.txt"""
import sys,time; sys.path.insert(0,'analysis')
import numpy as np
from templates import make_bg,kgrid,omega_logn_fast
from ptadata import KDEData
from gridlike import BgGrid, mu_scan, upper_limit
from signals import emd_r2
d=KDEData('v2_hd',14); bg=BgGrid(d,'B1',0.04); bgc=BgGrid(d,'B1',0.1)
P={'fstar':4.3e-9,'var':3.65e-05,'TRH':15.4}; P2={'fstar':9.5e-9,'var':3.26e-05,'TRH':33.3}
b=make_bg('sudden',0,250)
L=[]
for w,nodes in ((0.1,(13,21,31)),(0.3,(21,31,41,61))):
    k=kgrid(w)
    for nn in nodes:
        t=time.time(); om=omega_logn_fast(b,k,w,nn); t1=time.time()-t
        res=[]
        for p in (P,P2):
            s=emd_r2(p,k,om,d.T,14); sc=mu_scan(bg,s,bgc,nref=200)
            res.append('mu95=%.4g bins1-8 rel: %s'%(upper_limit(sc['mus'],sc['logZ']),' '.join('%.3f'%x for x in s[:8]/s.max())))
        L.append('w=%.2f nodes=%d (%.0fs) | '%(w,nn,t1)+' || '.join(res)); print(L[-1],flush=True)
open('results/c8_nodes_mu95.txt','w').write('\n'.join(L)+'\n')
