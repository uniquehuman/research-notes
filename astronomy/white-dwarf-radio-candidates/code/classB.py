import sys; sys.path.insert(0,'/tmp/lpt'); from sed import *; import pandas as pd
D=pd.read_parquet('ps.parquet'); m=(D.plxsn>10)&(D.nDetections>20)&(D.pmsn>8)&(D.gMeanPSFMag<21.5)&(D.ri>.7)&(D.dgr<-3*D.egr)&(D.dgr<-.12)&(D.dgr>-1.8)&D.yMeanPSFMag.notna()&(D.gMeanPSFMagErr<.08)
D=D[m].reset_index(drop=True); print('input',len(D)); b=['g','r','i','y']; S=np.arange(2,6.05,.1); T=np.r_[3500:12001:125,12500:30001:500]
c0=np.zeros(len(S)); c1=c0-np.interp(S,SP,GR); c2=c1-np.interp(S,SP,RI); c4=c2-np.interp(S,SP,IZ)-np.interp(S,SP,ZY); M=10**(-.4*np.c_[c0,c1,c2,c4]) # S x4
Wb=np.array([[bb(lam[k],t) for k in b] for t in T])*1e3*np.pi # Tx4
def run(R):
    out=[]
    for i in range(0,len(D),200):
        d=D.iloc[i:i+200]; f=10**(-.4*(d[[k+'MeanPSFMag' for k in b]].values+48.6)); ds=1000/d.parallax.values*3.086e18
        W=(Wb[None]*((R*6.96e10/ds)**2)[:,None,None])/f[:,None,:]      # n,T,4
        A=M[None]/f[:,None,:]                                        # n,S,4
        num=np.einsum('nsk,ntk->nst',A,1-W); a=np.clip(num/ (A**2).sum(-1)[:,:,None],0,None); res=(a[...,None]*A[:,:,None,:]+W[:,None]-1)/.06; chi=(res**2).sum(-1); j=chi.reshape(len(d),-1).argmin(1); s,t=np.unravel_index(j,chi.shape[1:]); n=np.arange(len(d)); out.append(np.c_[chi[n,s,t],S[s],T[t],W[n,t,0]])
    return np.vstack(out)
q=run(.0125); D['chi'],D['SpT'],D['T125'],D['fWDg']=q.T; D['T09']=run(.009)[:,2]; D['d']=1000/D.parallax
D.to_parquet('classB.parquet'); g=(D.chi<4)&(D.SpT>=3.3)&(D.SpT<=5.5)&(D.fWDg>.25); c=g&(D.T125.between(4800,7600)); print('good fits',g.sum(),'cool',c.sum(),{x:(c&(D.d<x)).sum() for x in (60,100,150,200,300)})
print(D[c].sort_values('d')[['source_id','ra','dec','phot_g_mean_mag','bprp','d','vt','SpT','T125','T09','fWDg','chi','var','ruwe']].round(3).head(30).to_string())
print('J1435' ,D[D.source_id==6285270400986331136][['chi','SpT','T125']].values)
