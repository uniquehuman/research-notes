from stats import *
# Defining a 3D centre requires a model. Compare a free sphere fit to the small sample
# with the specified GR transverse centre and a re-fitted depth. Compare sample means too.
import sys,contextlib,io
sys.path.insert(0,'../giantbr')
with contextlib.redirect_stdout(io.StringIO()):
 from inner_geometry import fit
B=np.genfromtxt('../giantbr/inner_matched.csv',delimiter=',',names=True)
H=np.genfromtxt('../giantgr/gr_annulus_sdss.csv',delimiter=',',names=True)
bp=sky(B['RA_QSO'],B['DEC_QSO'])@axes(*refined).T*B['chi_mpc'][:,None]
hp=np.stack([H[n] for n in ('u_mpc','v_mpc','w_mpc')],axis=1)
hi=H['dual_filter']==1
rng=np.random.default_rng(20261230)
def boot(ids,n=4000):
 u,j=np.unique(ids,return_inverse=True)
 return np.vstack((np.ones(len(ids)),rng.multinomial(len(u),np.ones(len(u))/len(u),size=n)[:,j]))
def avg(w,v):
 return (w@v)/w.sum(1,keepdims=True)
def score(v):
 return np.r_[v[0],np.percentile(v[1:],[2.5,50,97.5])]
bwt=boot(B['PARENT_QSO_ID'])
for g in (hi,np.ones(len(H),bool)):
 ht=hp[g];hwt=boot(H['PARENT_QSO_ID'][g])
 print('outer systems,sightlines',len(ht),len(np.unique(H['PARENT_QSO_ID'][g])))
 c=avg(bwt,bp)-avg(hwt,ht)
 print('centroid vector and distance with conditional bootstrap',c[0],score(np.linalg.norm(c,axis=1)))
 r2=np.sum((ht[:,:2]-[x0,y0])**2,axis=1)
 grid=np.arange(2610,3005,5)
 R3=np.sqrt(r2[:,None]+(ht[:,2,None]-grid)**2)
 mr=avg(hwt,R3)
 sr=np.sqrt(np.maximum(0,avg(hwt,R3**2)-mr**2))
 ix=sr.argmin(1)
 center=np.c_[np.full(len(hwt),x0),np.full(len(hwt),y0),grid[ix]]
 radius=mr[np.arange(len(ix)),ix]
 small=[np.vstack([fit(bp[:,:dim],k) for k in np.array_split(bwt,20)]) for dim in [2,3]]
 print('inner xy circle, 3D sphere',small[0][0],small[1][0])
 print('outer depth,R',score(center[:,2]),score(radius))
 print('model 3D separation,ratio',score(np.linalg.norm(small[1][:,:3]-center,axis=1)),score(radius/small[1][:,3]))
 print('2D separation,area ratio radii',score(np.linalg.norm(small[0][:,:2]-[x0,y0],axis=1)),score(rad/small[0][:,2]))
 print('area equivalent R',rad,'max normalized elliptic coordinate of inner',np.max(np.hypot(*(t/k for t,k in zip(xy(*bp[:,:2].T),(a,b))))))
 print('circle ratio among alternative axes',np.array([a,b,rad,np.sqrt(438*530)])/small[0][0,2])
# Robustness of separation to frame perturbations at fixed GR ellipse parameters
z=[]
for shift in itertools.product([-.3,0,.3],[-.3,0,.3],[-1.5,0,1.5]):
 v=sky(B['RA_QSO'],B['DEC_QSO'])@axes(*(initial+np.asarray(shift))).T*B['chi_mpc'][:,None]
 ct=fit(v[:,:2],np.ones((1,len(v))))[0]
 z.append(np.linalg.norm(ct[:2]-[x0,y0]))
print('frame range 2D offsets',min(z),max(z))
