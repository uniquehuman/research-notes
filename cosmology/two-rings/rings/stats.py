from cat_io import *
import itertools,csv
f=np.genfromtxt('field.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
refined=(214.55686,46.09830,5.34558)
a,b,T=588.,442.,.278
rad=(a*b)**.5
x0,y0=5.12,52.2
d0=dist(.792)
hasQ=(f['sdss_qso']>=0).all()
assert hasQ, "This analysis requires the DR16Q mask in field.csv." 
def select(which='base'):
 r=f['LINE_SNR_MIN']>=3
 if which=='loose':r[:]=True
 if which=='strict':r=f['LINE_SNR_MIN']>=5
 if which=='no_warn':r&=f['ZWARN']==0
 if which=='overlap': r&=f['sdss_mg']==1
 elif which!='all':
  r&=f['sdss_mg']==0
  if hasQ and which!='mgonly':r&=f['sdss_qso']==0
 return f[r]
def project(p,reg=initial):
 return sky(p['RA'],p['DEC'])@axes(*reg).T
def xy(x,y):
 return (x-x0)*np.cos(T)+(y-y0)*np.sin(T),(y-y0)*np.cos(T)-(x-x0)*np.sin(T)
def disk(u,v,t):
 return (u/(a+t))**2+(v/(b+t))**2<=1.
def band(u,v,t=0):
 return disk(u,v,t+20)&~disk(u,v,t-20)
def calc(x,y,w,ok,multi=True):
 u,v=xy(x,y)
 rim=ok&band(u,v)
 labels=['GR']
 stats=[rim]
 if multi:
  # Use the comoving distance at the redshift midpoint, approximately corrected for foreshortening.
  wd=w-(d0-rad**2/(2*d0))
  phi=np.arctan2(v/b,u/a)
  stats.extend([ok&band(u,v,-40),ok&band(u,v,40),ok&((np.sqrt((u/a)**2+(v/b)**2+(wd/rad)**2)-1.)**2<(20/rad)**2),
                ok&(np.abs(np.sqrt(u*u+v*v+wd*wd)-rad)<=20),rim&(np.abs(wd)<40),rim&(np.abs(wd-0.1*v)<40),
                rim&(np.abs(wd-150*phi/np.pi)<40),rim&(np.abs(wd+150*phi/np.pi)<40)])
  labels.extend(['inside','outside','ellipsoid','sphere','plane','tilt','helix+','helix-'])
 return labels,stats
def simulate(p,N=19999,reg=initial,mode='multi',seed=241229,block=False):
 rng=np.random.default_rng(seed)
 zz=p['Z_MGII']; rr=dist(zz); ok=(zz>=.722)&(zz<=.862)
 e,n,h=project(p,reg).T
 group=np.digitize(p['Z_QSO'],[1.4,1.8,2.2,2.6])*2+(p['TSNR2_QSO']>np.median(p['TSNR2_QSO']))
 if block:
  key,idx,ct=np.unique(p['TARGETID'],return_inverse=True,return_counts=True)
  group+=10*ct[idx]
 sets=[]
 for g in np.unique(group):
  mask=np.where(group==g)[0]
  if block:
   mask=mask[np.lexsort((zz[mask],p['TARGETID'][mask]))].reshape(-1,int(g//10))
  sets.append(mask)
 frames=[reg]
 if mode=='grid':
  frames=[initial,refined]+[tuple(np.array(initial)+v) for v in itertools.product([-.3,0,.3],[-.3,0,.3],[-1.5,0,1.5]) if any(v)]
  proj=[project(p,k).T for k in frames]
 out=[]
 for start in range(0,N+1,200):
  M=min(200,N+1-start)
  ii=np.empty((M,len(p)),int)
  for j in sets:
   if block:
    ii[:,j.ravel()]=j[rng.random((M,len(j))).argsort(axis=1)].reshape(M,-1)
   else: ii[:,j]=rng.permuted(np.broadcast_to(j,(M,len(j))),axis=1)
  if start==0:ii[0]=np.arange(len(p))
  r=rr[ii]; use=ok[ii]
  if mode=='grid':
   nm=[','.join(map(str,k)) for k in frames]
   tests=[use&band(*xy(r*ex,r*ny)) for ex,ny,hz in proj]
  else:
   nm,tests=calc(r*e,r*n,r*h,use,mode=='multi')
  out.append(np.array([t.sum(1) for t in tests]).T)
 res=np.vstack(out)
 mu=res[1:].mean(0); sig=res[1:].std(0,ddof=1); S=(res-mu)/sig
 pv=(res>=res[0]).mean(0)
 # Ignore the two flanking bands as templates in the morphology family
 fam=[0,*range(3,len(nm))] if mode=='multi' else list(range(len(nm)))
 mx=S[:,fam].max(axis=1)
 adj=(mx[:,None]>=S[0]).mean(0)
 lines=list(zip(nm,res[0],mu,sig,S[0],pv,adj))
 return lines,res,ok,rr,float((mx>=mx[0]).mean())
if __name__=='__main__':
 print('Full QSO mask:',hasQ)
 m=select()
 with open('counts.csv','w') as stream:
  wr=csv.writer(stream)
  wr.writerow(['variant','pool','slice','sightlines_slice','sightlines_rim','shuffles','template','N','mean','sd','z','p','maxT_p'])
  for which,reg,mode,N,block in [('base',initial,'multi',19999,False),('base',initial,'one',9999,True),('base',refined,'multi',9999,False),('base',initial,'grid',3999,False)]+[(s,initial,'one',9999,False) for s in ['loose','strict','no_warn','all','overlap']+(['mgonly'] if hasQ else [])]:
   p=select(which)
   kk=which+('_block' if block else '')+('_ref' if reg==refined else '')+('_grid' if mode=='grid' else '')
   lines,res,ok,r,pmax=simulate(p,N,reg,mode,block=block)
   x,y,w=project(p,reg).T*r
   inside=ok&band(*xy(x,y))
   assert inside.sum()==res[0,0]
   info=[kk,len(p),ok.sum(),len(set(p['TARGETID'][ok])),len(set(p['TARGETID'][inside])),N]
   print(*info,'maxT',round(pmax,4))
   if mode=='grid':print('range',res[0].min(),res[0].max(),min(l[5] for l in lines))
   for l in lines:
    wr.writerow(info+list(l))
    if mode!='grid':print(l[0], *[round(float(a),4) for a in l[1:]])
   if kk=='base':
    np.savetxt('perm_hist.csv',np.c_[*np.unique(res[1:,0],return_counts=True)],delimiter=',',fmt='%d',header='N,freq',comments='')
    with open('points.csv','w') as z:
     t=csv.writer(z)
     t.writerow(['row1','X','Y','W','GR','sector'])
     for j in np.flatnonzero(ok):
      u,v=xy(x[j],y[j])
      t.writerow([p['row1'][j],x[j],y[j],w[j],int(inside[j]),int((np.arctan2(v/b,u/a)/np.pi+1)*6)])
