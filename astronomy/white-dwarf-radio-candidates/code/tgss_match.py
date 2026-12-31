import numpy as np,pandas as pd
from scipy.spatial import cKDTree
A=206264.8;exec(open('/tmp/lpt/tg4.py').read().split('b=pd.read_csv')[0].split("print('dec range'")[0].replace('print(','(lambda *a,**k:None)('))
def m(ra,de,r): return T.query(v(ra,de),distance_upper_bound=r/A)
s=pd.read_parquet('/tmp/lpt/sample.parquet');print(list(s.columns)[:40]);s=s[s.dec>-53].reset_index(drop=True)
yr=2011-2016.0
ra=s.ra.values+np.nan_to_num(s.pmra.values)*yr/3.6e6/np.cos(np.radians(s.dec.values));de=s.dec.values+np.nan_to_num(s.pmdec.values)*yr/3.6e6
d,i=m(ra,de,15);d=d*A
co=[np.sort(m(ra,de+o,15)[0]*A) for o in(-.4,-.3,-.2,-.1,.1,.2,.3,.4)]
for q in(1,2,3,5,8,15): print('<',q,'real',(d<q).sum(),'control',[int((c<q).sum()) for c in co],np.mean([(c<q).sum() for c in co]))
h=s[d<5].copy();h['sep']=d[d<5];h['S150']=S[i[d<5]];h['dpc']=1000/h.parallax
cW=cKDTree(W0) if 'W0' in globals() else None
w=pd.read_parquet('/tmp/lpt/vlass.parquet');K=cKDTree(v(w.ra.values,w.decl.values));P=T.data[i[d<5]]
q,j=K.query(P);h['vl_sep']=q*A;h['S3']=np.where(q*A<6,w.total_flux.values[np.minimum(j,len(w)-1)]*1e3,np.nan)
al=pd.concat([pd.read_parquet('/tmp/lpt/cool.parquet')[['source_id']].assign(cl='cool'),pd.read_parquet('/tmp/lpt/classB.parquet')[['source_id']].assign(cl='B')]).drop_duplicates('source_id');h=h.merge(al,how='left',on='source_id')
h.to_parquet('/tmp/lpt/tgss_hits.parquet')
pd.set_option('display.width',220);cc=['source_id','ra','dec','phot_g_mean_mag','bprp','MG','dpc','sep','S150','vl_sep','S3','cl']
print(len(h));print(h[h.vl_sep>6][cc].sort_values('sep').head(25).to_string());print(h[(h.vl_sep<6)&((h.cl.notna())|(h.sep<1.5))][cc].sort_values('sep').head(25).to_string())
r=pd.read_csv('/mnt/project-files/lpt-search/cool_wd_mdwarf_pairs_1206.csv');r=r[r.source_id==4562669244603039616]
p=v(r.ra.values,r.dec.values);x,y=T.query(p);print('4562: vlass near TGSS pos',[(round(a*A,1),round(w.total_flux[b]*1e3,2)) for a,b in zip(*[g[0] for g in K.query(T.data[y],k=2)])],'near star',K.query(p)[0]*A)
