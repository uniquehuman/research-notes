from stats import *
p=select('all')
z=p['Z_MGII'];rr=dist(z)
q=project(p)
x,y,w=q.T*rr
sl=(z>=.722)&(z<=.862)
ring=band(*xy(x,y))&sl
# second implementation in local spherical trig with no call to axes, band, or xy
a0,d0,t=np.deg2rad(initial); d=np.deg2rad(p['DEC']);da=np.deg2rad(p['RA'])-a0
east=np.cos(d)*np.sin(da)
north=np.sin(d)*np.cos(d0)-np.cos(d)*np.sin(d0)*np.cos(da)
ux=rr*(east*np.cos(t)+north*np.sin(t))-5.12
vy=rr*(-east*np.sin(t)+north*np.cos(t))-52.2
ux,vy=ux*np.cos(.278)+vy*np.sin(.278),vy*np.cos(.278)-ux*np.sin(.278)
assert np.all((sl&(np.hypot(ux/608,vy/462)<1)&(np.hypot(ux/568,vy/422)>1))==ring)
print("DESI systems on rim",sum(ring))
for i,j in [(0,0),(0,1),(1,0),(1,1)]:
 m=ring&(p['sdss_mg']==i)&(p['sdss_qso']==j)
 print("Mg,Q flags",i,j,'N',sum(m))
print('initial hits, refined hits, common')
xt,yt,wt=project(p,refined).T*rr
new=(p['sdss_mg']==0)&(p['sdss_qso']==0)
alt=band(*xy(xt,yt))&sl
print(*(sum(m&new) for m in [ring,alt,ring&alt]))
if (root/'dr16subset.csv').exists():
 h=np.loadtxt(root/'dr16subset.csv',delimiter=',',skiprows=1,usecols=(0,1))
 assert h.shape==(175484,2) and len(np.unique(h,axis=0))==len(h)
 assert np.allclose((h[:,0].min(),h[:,0].max(),h[:,1].min(),h[:,1].max()),(180.00063,248.9989682944758,25.000116930291657,66.99639322523939),rtol=0,atol=1.e-10)
 print('NOIRLab COUNT, min and max checks passed, no duplicated coordinates')
 assert np.all((f['RA']>180.01)&(f['RA']<248.99)&(f['DEC']>25.01)&(f['DEC']<66.99))
 for cat,A,D,flag in [(h,h[:,0],h[:,1],'sdss_qso'),(read(sd),read(sd)['RA_QSO'],read(sd)['DEC_QSO'],'sdss_mg')]:
  residual=[]
  for item in p:
   slx=np.abs(D-item['DEC'])<.01
   dra=np.deg2rad(A[slx]-item['RA'])
   dd=np.deg2rad(D[slx]-item['DEC'])
   hav=np.sin(dd/2)**2+np.cos(np.deg2rad(D[slx]))*np.cos(np.deg2rad(item['DEC']))*np.sin(dra/2)**2
   residual.append(np.rad2deg(2*np.arcsin(np.sqrt(min(hav,default=1))))*3600)
  sep=np.array(residual)
  print(flag,'hits vs radius',[(r,int(sum(ring&(sep<=r)))) for r in (1,2,3,5)])
  assert np.all((sep<=2)==p[flag])
# Numerical test for the rank procedure and consistency of saved outputs
P=np.genfromtxt('points.csv',delimiter=',',names=True)
assert np.all(p['row1'][ring&new]==P['row1'][P['GR']==1])
hist=np.loadtxt('perm_hist.csv',delimiter=',',skiprows=1)
assert hist[:,1].sum()==19999
print("conditional sum and probability",hist[:,0]@hist[:,1]/19999,(1+hist[hist[:,0]>=sum(ring&new),1].sum())/20000)
