from stats import *
# Spectroscopic match and sector table. The other files do not require the raw SDSS parent.
H=np.genfromtxt('../giantgr/gr_annulus_sdss.csv',delimiter=',',names=True)
p=select('all')
z=p['Z_MGII']
sl=(z>=.722)&(z<=.862)
x,y,w=project(p).T*dist(z)
ring=band(*xy(x,y))&sl
if (root/sd).exists():
 h=read(sd)
 hh=h[(np.abs(h['RA_QSO']-215)<45)&(np.abs(h['DEC_QSO']-46)<26)]
 with open('paired.csv','w') as stream:
  wr=csv.writer(stream)
  wr.writerow(['desi_row1','sdss_mg','z_desi','n_within300kms','best_dv_kms','in147','in90'])
  for item in p[ring]:
   coord=sky(item['RA'],item['DEC'])
   def find(h):
    ok=np.linalg.norm(sky(h['RA_QSO'],h['DEC_QSO'])-coord,axis=1)<2*np.sin(np.deg2rad(1/3600))
    dv=abs(h['Z_ABS']-item['Z_MGII'])*299792.458/(1+item['Z_MGII'])
    return dv[ok]
   v=find(hh)
   wr.writerow([item['row1'],item['sdss_mg'],item['Z_MGII'],sum(v<=300),min(v) if len(v) else -1,int(any(find(H)<=300)),int(any(find(H[H['dual_filter']==1])<=300))])
r=np.genfromtxt('paired.csv',delimiter=',',names=True)
assert np.all(p['row1'][ring]==r['desi_row1'])
print('all,directions SDSS,same z 300,100,147,90',len(r),r['sdss_mg'].sum(),sum(r['n_within300kms']>0),sum((r['best_dv_kms']>=0)&(r['best_dv_kms']<=100)),sum(r['in147']),sum(r['in90']))
# Alternative visually-selected published contour in tilted plane. The zero of depth is reconstructed.
for label in ['all','base','overlap']:
 p=select(label)
 z=p['Z_MGII']
 sl=(z>=.722)&(z<=.862)
 x,y,w=project(p,refined).T*dist(z)
 ro=np.deg2rad(1.04411)
 u=x*np.cos(ro)+(y-.1*(w-2690))/np.sqrt(1.01)*np.sin(ro)-120
 v=(y-.1*(w-2690))/np.sqrt(1.01)*np.cos(ro)-x*np.sin(ro)-36.7
 xx=np.cos(.304)*u+np.sin(.304)*v
 yy=np.cos(.304)*v-np.sin(.304)*u
 m=sl&((xx/550)**2+(yy/458)**2<=1)&((xx/510)**2+(yy/418)**2>1)
 print('tilted descriptive count',label,sum(m))
# Diagnostic count power under exponential tilt conditional on the empirical null.
t,q=np.loadtxt('perm_hist.csv',delimiter=',',skiprows=1).T
q/=q.sum()
crit=int(t[(1-q.cumsum())<.05][0])+1
print('null threshold, size',crit,sum(q[t>=crit]))
for fac in [1.25,1.5,2.,2.5,3.]:
 u=q*fac**t;u/=u.sum()
 print('approx tilt factor,mean,probability above cut',fac,round(t@u,3),round(sum(u[t>=crit]),4))
