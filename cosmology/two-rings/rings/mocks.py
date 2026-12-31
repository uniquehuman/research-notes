"""Conditional cosmological diagnostic. Fixed directions with replacement in radial pools.
The largest normalized count includes the preset ellipse. No redshift scan or fit to SDSS."""
from stats import *
from time import time
import sys
nrun=int(sys.argv[1]) if len(sys.argv)>1 else 1024
seed=872347
rng=np.random.default_rng(seed)
p=select()
xyz=project(p)
z=p['Z_MGII']; r=dist(z)
use=(z>=.722)&(z<=.862)
g=np.digitize(p['Z_QSO'],[1.4,1.8,2.2,2.6])*2+(p['TSNR2_QSO']>np.median(p['TSNR2_QSO']))
pp=np.argsort(g)
sizes=np.bincount(g)
starts=np.r_[0,np.cumsum(sizes)[:-1]]
shifts=np.array([(0,0)]+[(i,j) for i in range(-210,211,70) for j in range(-210,211,70) if i or j])
def counts(j):
 m=use[j]
 x,y,w=(xyz[m].T*r[j[m]])
 u,v=xy(x[None,:]-shifts[:,0,None],y[None,:]-shifts[:,1,None])
 return band(u,v).sum(1)
def shape(k):
 q=k/(.27*.7**2)
 s=np.maximum(q,1.e-25)
 t=np.log1p(2.34*s)/(2.34*s)*(1+3.89*s+(16.1*s)**2+(5.46*s)**3+(6.71*s)**4)**(-.25)
 return k**.965*t*t
k=np.geomspace(1.e-6,1.e2,40000)
x=k*8/.7
w=3*(np.sin(x)-x*np.cos(x))/(x*x*x)
A=.81**2/(np.trapezoid(k*k*shape(k)*w*w,k)/(2*np.pi**2))
# grid axes in comoving Mpc, power (Mpc)^3. Linear growth and bias are assumptions.
size=(128,128,80); dx=20.
kx,ky,kz=[np.fft.fftfreq(s,d=dx)*2*np.pi for s in size]
kz=np.fft.rfftfreq(size[-1],d=dx)*2*np.pi
km=np.sqrt(kx[:,None,None]**2+ky[None,:,None]**2+kz[None,None,:]**2)
filter_k=(A*shape(km)/dx**3)**.5*np.exp(-.5*(15*km)**2)*.68*1.5
obs=counts(np.arange(len(p)))
print('N',len(p),'Nruns',nrun,'FITS all Q flag',hasQ,'A',A,'observed',obs[0],flush=True)
rows=np.empty((2,nrun,len(shifts)),int)
begin=time()
sd=[]
for i in range(nrun):
 j=pp[starts[g,None]+rng.integers(sizes[g,None],size=(len(p),32))]
 rows[0,i]=counts(j[:,0])
 den=np.fft.irfftn(np.fft.rfftn(rng.standard_normal(size))*filter_k,s=size,axes=(0,1,2))
 if i%10==0:sd.append(den.std())
 X,Y,Z=[np.floor((xyz[:,a,None]*r[j]-offset)/dx).astype(int) for a,offset in enumerate((-1280,-1280,1960))]
 assert 0<=X.min()<=X.max()<128 and 0<=Y.min()<=Y.max()<128 and 0<=Z.min()<=Z.max()<80
 c=np.exp(den[X,Y,Z]).cumsum(1)
 ind=(c<c[:,-1,None]*rng.random((len(p),1))).sum(1)
 rows[1,i]=counts(j[np.arange(len(p)),ind])
 if i%128==0:print('step',i,'seconds',round(time()-begin,1),flush=True)
print('std ln rho',np.mean(sd))
for results,name in zip(rows,['unclustered','lognormal']):
 # Include observation symmetrically in standardization
 alln=np.vstack([obs,results])
 zz=(alln-alln.mean(0))/alln.std(0,ddof=1)
 ix=zz[0].argmax()
 print(name,'N,mean,sd,Z,p(target)',obs[0],results[:,0].mean(),results[:,0].std(ddof=1),zz[0,0],(zz[:,0]>=zz[0,0]).mean())
 print('best shift,count,mean,Z,p(local),p(scan)',shifts[ix],obs[ix],results[:,ix].mean(),zz[0,ix],(zz[:,ix]>=zz[0,ix]).mean(),(zz.max(1)>=zz[0,ix]).mean())
 print('max >=2 and >=3 (freq)',(zz[1:].max(1)>=2).mean(),(zz[1:].max(1)>=3).mean())
 np.savetxt(name+'.csv',np.c_[shifts,obs,results.mean(0),results.std(0,ddof=1),zz[0],(zz>=zz[0]).mean(0)],fmt='%.8g',delimiter=',',header='dx,dy,N,mean,sd,Z,p',comments='')
np.savez_compressed('mock_counts.npz',counts=rows,shifts=shifts,obs=obs)
