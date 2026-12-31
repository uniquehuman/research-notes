"""Descriptive geometry and sightline bootstrap of the matched Big Ring.
Input inner_matched.csv, output inner_geometry.json. Run with NumPy 2.
No mock selection, null-hypothesis probability or deprojection is assumed.
"""
from pathlib import Path
import numpy as np
import json
base=Path(__file__).resolve().parent
x=np.genfromtxt(base/'inner_matched.csv',names=True,delimiter=',')
q=np.stack([x['gr_u_mpc'],x['gr_v_mpc'],x['gr_w_mpc']],1)
z=x['Z_ABS']
los=x['PARENT_QSO_ID'].astype(int)
rng=np.random.default_rng(20261230)
def fit(data,w):
    """Geometric circle (2D) or sphere (3D), weighted Gauss-Newton.
    All data are row vectors, w is a matrix of bootstrap multiplicities."""
    w=w/w.sum(1,keepdims=True)
    ref=data.mean(0)
    y=data-ref
    # Algebraic initial value, centered before solving.
    A=np.column_stack([2*y,np.ones(len(y))])
    cov=(A.T*w[:,None,:])@A
    p=np.linalg.solve(cov,((w*np.sum(y*y,axis=1))@A)[:,:,None])[:,:,0]
    c=p[:,:-1].copy()
    for _ in range(40):
        v=c[:,None,:]-y
        d=np.linalg.norm(v,axis=2)
        r=(w*d).sum(1)
        g=v/np.maximum(d[:,:,None],1e-10)
        g-=np.sum(g*w[:,:,None],axis=1)[:,None,:]
        Jt=np.swapaxes(g,1,2)*w[:,None,:]
        step=np.linalg.solve(Jt@g,(Jt@(d-r[:,None])[:,:,None]))[:,:,0]
        c-=step
        if np.max(abs(step))<1e-8: break
    d=np.linalg.norm(c[:,None,:]-y,axis=2)
    r=(w*d).sum(1)
    rms=np.sqrt((w*(d-r[:,None])**2).sum(1))
    return np.column_stack([c+ref,r,rms])
def ellipse(uv):
    """Least squares of radial residuals in polar angle, not orthogonal distances."""
    p=fit(uv,np.ones((1,len(uv))))[0]
    t=np.r_[p[:2],np.log(p[2]),0.,0.]
    def res(t):
        v=uv-t[:2]
        theta=np.arctan2(v[:,1],v[:,0])
        denominator=1+t[3]*np.cos(2*theta)+t[4]*np.sin(2*theta)
        return np.linalg.norm(v,axis=1)-np.exp(t[2])/np.sqrt(np.maximum(denominator,1e-8))
    for _ in range(30):
        r=res(t)
        J=np.stack([(res(t+e*1e-6)-r)/1e-6 for e in np.eye(5)],1)
        dz=np.linalg.lstsq(J,r,rcond=None)[0]
        t-=dz
        if np.linalg.norm(dz)<1e-7: break
    a,b=np.exp(t[2])/np.sqrt(1+np.array([-1,1])*np.hypot(*t[3:]))
    theta=np.rad2deg(.5*np.arctan2(-t[4],-t[3]))%180
    return np.r_[t[:2],a,b,theta,np.sqrt(np.mean(res(t)**2))]
def geometry(mask):
    y=q[mask]
    sid=los[mask]
    n=len(y)
    w=np.ones((1,n))
    mean=y.mean(0)
    circle=fit(y[:,:2],w)[0]
    sphere=fit(y,w)[0]
    _,sv,Vt=np.linalg.svd(y-mean,full_matrices=False)
    normal=Vt[-1]
    normal*=np.sign(normal[-1])
    planar=(y-mean)@Vt[:2].T
    pc=fit(planar,w)[0]
    pc_center=mean+pc[:2]@Vt[:2]
    d=(y-mean)@normal
    tilt=np.rad2deg(np.arccos(normal[-1]))
    angle=np.sort(np.arctan2(y[:,1]-circle[1],y[:,0]-circle[0]))
    gap=np.rad2deg(np.diff(np.r_[angle,angle[0]+2*np.pi]).max())
    r3=np.linalg.norm(y-sphere[:3],axis=1)
    return dict(n_systems=n,n_sightlines=len(np.unique(sid)),ids=x['id'][mask].astype(int).tolist(),
        centroid_uvw=mean.tolist(),extent_uvw=np.ptp(y,axis=0).tolist(),
        std_uvw=y.std(0).tolist(),circle_uv_R_rms=circle.tolist(),
        ellipse_uv_a_b_angle_deg_rms=ellipse(y[:,:2]).tolist(),
        sphere_uvw_R_rms=sphere.tolist(),sphere_radius_min_max=[r3.min(),r3.max()],
        principal_rms_descending=(sv/np.sqrt(n)).tolist(),
        plane_normal=normal.tolist(),normal_vs_GR_axis_deg=tilt,
        circle_in_PCA_plane_uvw_R_inplaneRMS_totalRMS=np.r_[pc_center,pc[2:],np.hypot(pc[-1],d.std())].tolist(),
        largest_azimuth_gap_deg=gap)
def bootstrap(mask,N=4000):
    y=q[mask]
    sid,inv=np.unique(los[mask],return_inverse=True)
    w=rng.multinomial(len(sid),np.ones(len(sid))/len(sid),size=N)[:,inv]
    ans={}
    for dim,k in [(2,'circle_uv_R_rms'),(3,'sphere_uvw_R_rms')]:
        zfit=np.vstack([fit(y[:,:dim],b) for b in np.array_split(w,20)])
        ans[k]=np.percentile(zfit,[2.5,50,97.5],axis=0).tolist()
    return ans
a,b,c=[x[n] for n in ('SNR_2796','SNR_2803','SNR_QSO_MEDIAN')]
sets={'all_visual_BR':z>0,
      'BR_nominal_slice_only':(z>=.742)&(z<=.862),
      'BR_nominal_slice_and_4_2_4':(z>=.742)&(z<=.862)&(a>=4)&(b>=2)&(c>=4),
      'GR_redshift_only':(z>=.722)&(z<=.862),
      'GR_redshift_and_6_3_lines_only':(z>=.722)&(z<=.862)&(a>=6)&(b>=3)}
results={name:geometry(m) for name,m in sets.items()}
results['all_visual_BR']['sightline_bootstrap_percentiles_2p5_50_97p5']=bootstrap(sets['all_visual_BR'])
w=(los[None,:]!=np.unique(los)[:,None]).astype(float)
for dim,k in [(2,'circle_uv_R_rms'),(3,'sphere_uvw_R_rms')]:
    jack=fit(q[:,:dim],w)
    results['all_visual_BR'][k+'_jackknife_range']=[jack.min(0).tolist(),jack.max(0).tolist()]
text=json.dumps(results,indent=2,allow_nan=False)
(base/'inner_geometry.json').write_text(text+'\n')
for name,v in results.items():
 print(name,v['n_systems'],np.round(v['circle_uv_R_rms'],2),np.round(v['sphere_uvw_R_rms'],2))
for k,v in results['all_visual_BR'].items():
 if k not in ('ids',):print(k,v)
