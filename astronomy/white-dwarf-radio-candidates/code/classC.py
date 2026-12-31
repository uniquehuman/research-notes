import sys; sys.path.insert(0,'/tmp/lpt'); from ztf import *
D=pd.read_parquet('classB.parquet'); s=pd.read_parquet('sample.parquet',columns=['phot_g_mean_mag','var','dec']); b=np.arange(12,21.2,.25); md=s.groupby(np.digitize(s.phot_g_mean_mag,b))['var'].median(); D['vr']=D['var']/md.reindex(np.digitize(D.phot_g_mean_mag,b)).values
c=D[(D.chi<6)&(D.SpT>=3)&(D.SpT<=6)&(D.T125.between(4500,8000))&(D.fWDg>.25)].copy(); c['op']=[zpart(r,d) for r,d in zip(c.ra,c.dec)]
done={tuple(map(int,f[:-8].split('_'))) for f in os.listdir('Z') if f.endswith('.parquet')}
c['done']=[k in done for k in c.op]; print(len(c),'done',c.done.sum()); print((c.vr>1.7).sum(),((c.vr>1.7)&~c.done).sum(),((c.d<250)&~c.done).sum())
c.to_pickle('classC.pkl'); print(c[c.vr>1.7].sort_values('vr',ascending=False)[['source_id','ra','dec','phot_g_mean_mag','bprp','gr','ri','d','SpT','T125','chi','var','vr','ruwe','done']].round(3).head(45).to_string())
