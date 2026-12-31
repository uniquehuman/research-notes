import numpy as np,pandas as pd
from scipy.spatial import cKDTree
A=206264.8
z=np.load('/tmp/lpt/cats/tgss.npz',allow_pickle=False)
L=np.c_[z['U_skycatalog'],z['V_skycatalog'],z['W_skycatalog']];S=z['Intensities_skyctalog']
def v(ra,de):
    r,d=np.radians(ra),np.radians(de);return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
def R(a0,d0):
    a,d=np.radians(a0),np.radians(d0)
    return np.array([[-np.sin(a),np.cos(a),0],[-np.sin(d)*np.cos(a),-np.sin(d)*np.sin(a),np.cos(d)],[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]])
M=R(90.83,42.21); T=cKDTree(L@M)
names=dict(C196=(123.4001,48.2172),C295=(212.8356,52.2025),C48=(24.4221,33.1598),C380=(277.3824,48.7461),C123=(69.2682,29.6705))
for n,p in names.items():
    q=T.query(v(*map(np.array,p)));print(n,round(q[0]*A,1),S[q[1]])
# refine the frame on VLASS (bright, compact)
w=pd.read_parquet('/tmp/lpt/vlass.parquet');print(list(w.columns))
ra=[c for c in w if c.lower() in('ra','vra')][0];de=[c for c in w if c.lower() in('dec','vde','decl')][0]
fl=[c for c in w if 'total' in c.lower()][0]
print(w[fl].median());w=w[w[fl]>(200 if w[fl].median()>0.1 else 0.2)];W=v(w[ra].values,w[de].values);X=L@M
for it in range(5):
    T=cKDTree(X);d,i=T.query(W);r=[1500,600,200,60,20][it]/A;g=d<r
    H=X[i[g]].T@W[g];u,_,vt=np.linalg.svd(H);D=np.diag([1,1,np.linalg.det(u@vt)]);X=X@(u@D@vt)
    print(it,g.sum(),len(w),'median sep',np.median(d[g])*A)
T=cKDTree(X);d,_=T.query(W);print('VLASS>200mJy: matched <15" ',(d*A<15).mean(),'median',np.median(d[d*A<15])*A)
for n,p in names.items():
    q=T.query(v(*map(np.array,p)));print(n,round(q[0]*A,1),S[q[1]])
dec=np.degrees(np.arcsin(X[:,2]));print('dec range',dec.min(),dec.max())
np.save('/tmp/lpt/cats/X.npy',X)
b=pd.read_csv('/mnt/project-files/lpt-search/binaries_with_periods.csv');c=pd.read_csv('/mnt/project-files/lpt-search/cool_wd_mdwarf_pairs_1206.csv')
for n in ['J2114-0729','J1435-1747','J1140-1645']:
    r=b[b.name==n];p=v(r.ra.values,r.dec.values);d,i=T.query(p,k=3);nb=T.query_ball_point(p[0],3/57.3)
    print(n,[(round(x*A),round(float(S[j]))) for x,j in zip(d[0],i[0])],'n3deg',len(nb),'flux min,5%',np.percentile(S[nb],[0,5]).round(1))
for nm,t in (('68',b),('1206',c)):
    t=t[t.dec>-53];h=T.query(v(t.ra.values,t.dec.values))[0]*A;j=T.query(v(t.ra.values,t.dec.values))[1]
    print(nm,len(t),'<10,<15,<30',(h<10).sum(),(h<15).sum(),(h<30).sum())
    for k in np.where(h<30)[0]: print('  ',t.iloc[k].source_id,round(t.iloc[k].ra,4),round(t.iloc[k].dec,4),round(h[k],1),S[j[k]])
    print('  control',[tuple(int((T.query(v(t.ra.values,t.dec.values+o))[0]*A<q).sum()) for q in(10,15,30)) for o in(-.4,-.3,-.2,-.1,.1,.2,.3,.4)])
