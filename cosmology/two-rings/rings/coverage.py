from stats import *
# exact conditional mean across all admissible swaps, and an independent-draw power example
p=select()
xyz=project(p)
z=p['Z_MGII']; r=dist(z)
use=(z>=.722)&(z<=.862)
g=np.digitize(p['Z_QSO'],[1.4,1.8,2.2,2.6])*2+(p['TSNR2_QSO']>np.median(p['TSNR2_QSO']))
def angles(x,y):
 u,v=xy(x,y)
 return ((np.degrees(np.arctan2(v/b,u/a)))%360//30).astype(int)
obs=np.zeros(12)
avg=np.zeros(12)
prob=np.zeros(len(z))
for k in np.unique(g):
 j=np.flatnonzero(g==k)
 x,y,w=xyz[j].T[:,:,None]*r[j]
 valid=use[j]&band(*xy(x,y))
 prob[j]=valid.mean(1)
 angle=angles(x,y)
 avg+=np.bincount(angle[valid],minlength=12)/len(j)
 obs+=np.bincount(np.diag(angle)[np.diag(valid)],minlength=12)
cand=obs>0
print("exact conditional E, feasible rows and ids",avg.sum(),sum(prob>0),len(set(p['TARGETID'][prob>0])))
print('obs',obs,'\navg',avg.round(4))
print('top 3, 4 fraction',*[(np.sort(avg)[-m:].sum()/avg.sum()).round(4) for m in (3,4)])
with open('coverage.csv','w') as stream:
 wr=csv.writer(stream)
 wr.writerow(['from_deg','to_deg','N','mean'])
 wr.writerows(zip(range(0,360,30),range(30,361,30),obs,avg))
x,y,w=xyz.T*r
print('hits')
for j in np.flatnonzero(band(*xy(x,y))&use):
 print(*(p[n][j] for n in ('TARGETID','RA','DEC','Z_MGII','LINE_SNR_MIN')))
for fac in [1.,1.25,1.5,2.,2.5,3.,4.,5.]:
 q=prob*fac/(1-prob+prob*fac)
 co=np.ones(1)
 for frac in q[q>0]:co=np.convolve(co,[1-frac,frac])
 print('conditional odds factor, E, P(N>=6), P(N>=2)',fac,q.sum().round(4),co[6:].sum().round(4),co[2:].sum().round(4))
# sensitivity to alternate published, visual ellipse
def visual(s,seed):
 e,n,h=project(s,refined).T
 r=dist(s['Z_MGII'])
 sl=(s['Z_MGII']>=.722)&(s['Z_MGII']<=.862)
 g=np.digitize(s['Z_QSO'],[1.4,1.8,2.2,2.6])*2+(s['TSNR2_QSO']>np.median(s['TSNR2_QSO']))
 rng=np.random.default_rng(seed)
 res=[]
 for t in range(50):
  idx=np.empty((200,len(s)),int)
  for k in np.unique(g):
   j=np.flatnonzero(g==k)
   idx[:,j]=rng.permuted(np.broadcast_to(j,(200,len(j))),axis=1)
  if t==0:idx[0]=np.arange(len(s))
  d=r[idx]
  x,y,w=d*e,d*n,d*h
  ro=np.deg2rad(1.04411)
  u=x*np.cos(ro)+(y-.1*(w-2690))/np.sqrt(1.01)*np.sin(ro)-120
  v=(y-.1*(w-2690))/np.sqrt(1.01)*np.cos(ro)-x*np.sin(ro)-36.7
  xx=np.cos(.304)*u+np.sin(.304)*v
  yy=np.cos(.304)*v-np.sin(.304)*u
  res.extend((sl[idx]&((xx/550)**2+(yy/458)**2<=1)&((xx/510)**2+(yy/418)**2>1)).sum(1))
 v=np.array(res)
 return v[0],v[1:].mean(),(v>=v[0]).mean()
print("Visual ellipse, new, all",visual(p,3916),visual(select('all'),3916))
# rank minP for a shape with highly nonuniform counts and tied ranks across 49 trials
s=np.load('mock_counts.npz')
for mode,raw in zip(['independent','clustered'],s['counts']):
 pooled=np.vstack([s['obs'],raw])
 tails=np.array([np.bincount(col)[::-1].cumsum()[::-1][col] for col in pooled.T]).T
 best=tails.min(1)
 i=tails[0].argmin()
 print('minP',mode,s['shifts'][i],pooled[0,i],raw[:,i].mean(),best[0]/len(best),(best<=best[0]).mean())
