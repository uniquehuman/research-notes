"""Exploratory conditional geometry checks for the candidate Giant Ring.

Inputs are spectroscopic rows already assigned to the projected GA+NA shell.
Use Python with NumPy. No FITS or images are needed. All lengths are Mpc today.
"""
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent
X=np.genfromtxt(base/'gr_annulus_sdss.csv',delimiter=',',names=True)
B=np.genfromtxt(base.parent/'giantbr'/'inner_matched.csv',delimiter=',',names=True)
N=19999
LO,HI=.722,.862
grid=np.linspace(0,1.0,100001)
inv=299792.458/70/np.sqrt(.27*(1+grid)**3+.73)
chi=np.r_[0,np.cumsum((inv[:-1]+inv[1:])*.000005)]
def distance(z):
    return np.interp(z,grid,chi)
def br_xyz():
    ra0,dec0,roll=np.deg2rad([214.55686,46.09830,5.34558])
    ra,dec=np.deg2rad(B['RA_QSO']),np.deg2rad(B['DEC_QSO'])
    e=np.sin(ra-ra0)*np.cos(dec)
    n=np.cos(dec0)*np.sin(dec)-np.sin(dec0)*np.cos(dec)*np.cos(ra-ra0)
    w=np.sin(dec0)*np.sin(dec)+np.cos(dec0)*np.cos(dec)*np.cos(ra-ra0)
    return B['chi_mpc'][:,None]*np.column_stack([e*np.cos(roll)+n*np.sin(roll),n*np.cos(roll)-e*np.sin(roll),w])
def shuffle_depth(x,N,seed):
    """Uniform random assignments of observed w blocks to equally sized sightlines.
    For singletons, first propose positions independently for depths restricted
    by the radial slice. Reject collisions, then uniformly permute the rest.
    All full permutations have identical proposal probability before final
    rejection on the sightline-dependent redshift caps.
    """
    u,v,w=x['u_mpc'],x['v_mpc'],x['w_mpc']
    n=len(x)
    r2=u*u+v*v
    d2=r2[:,None]+w[None,:]**2
    slice_ok=(d2>=distance(LO)**2)&(d2<=distance(HI)**2)
    ok=slice_ok&(d2<distance(np.minimum(x['Z_QSO'],1))[:,None]**2)
    assert np.all(np.diag(ok))
    groups=[np.flatnonzero(x['PARENT_QSO_ID']==i) for i in np.unique(x['PARENT_QSO_ID'])]
    groups=[g[np.argsort(w[g])] for g in groups]
    singles=np.array([g[0] for g in groups if len(g)==1])
    doubles=np.array([g for g in groups if len(g)==2])
    assert len(singles)+2*len(doubles)==n
    constrained=singles[~slice_ok[np.ix_(singles,singles)].all(axis=0)]
    rest=np.setdiff1d(singles,constrained)
    targets=[singles[slice_ok[singles,i]] for i in constrained]
    rng=np.random.default_rng(seed)
    out=np.empty((N,n))
    made=0
    batch=4096
    while made<N:
        choose=np.array([rng.choice(c,batch) for c in targets]).T
        good=np.ones(batch,bool)
        if len(targets)>1:good=np.all(np.diff(np.sort(choose,axis=1),axis=1)>0,axis=1)
        choose=choose[good]
        m=len(choose)
        if m==0:continue
        pos=np.arange(m)[:,None]
        perm=np.empty((m,n),dtype=int)
        perm[pos,choose]=constrained
        free=np.zeros((m,n),bool)
        free[:,singles]=True
        free[pos,choose]=False
        perm[free]=rest[np.argsort(rng.random((m,len(rest))),axis=1)].ravel()
        if len(doubles):
            order=np.argsort(rng.random((m,len(doubles))),axis=1)
            perm[:,doubles]=doubles[order]
        valid=np.all(ok[np.arange(n),perm],axis=1)
        proposed=perm[valid][:N-made]
        count=len(proposed)
        if count:
            if made==0: assert np.all(np.sort(proposed,axis=1)==np.arange(n))
            out[made:made+count]=w[proposed]
            made+=count
    return out,len(groups)
def plane(U,V,W):
    """Minimum orthogonal RMS perpendicular to a freely oriented plane."""
    y=np.column_stack([U-U.mean(),V-V.mean()])
    m,n=W.shape
    c=np.empty((m,3,3))
    c[:,:2,:2]=y.T@y/n
    z=W-W.mean(1,keepdims=True)
    c[:,2,:2]=c[:,:2,2]=z@y/n
    c[:,2,2]=(z*z).mean(1)
    return np.sqrt(np.linalg.eigvalsh(c)[:,0]),np.linalg.eigh(c[0])[1][:,0]
def spiral(U,V,W):
    """Linear depth versus unwrapped elliptical angle. Test all possible cuts.
    The leave-out gap is only a phase discontinuity. No point is removed.
    """
    s,c=np.sin(.278),np.cos(.278)
    phi=np.arctan2((V*c-U*s)/442,(U*c+V*s)/588)%(2*np.pi)
    order=np.argsort(phi)
    b=phi[order]
    n=len(b)
    two=2*np.pi
    counts=np.arange(n)
    sum_x=b.sum()+two*counts
    sum_xx=(b*b).sum()+2*two*np.r_[0,np.cumsum(b)[:-1]]+two**2*counts
    var=sum_xx-sum_x**2/n
    z=W[:,order]
    z=z-z.mean(1,keepdims=True)
    cov=(z@b)[:,None]+two*np.column_stack([np.zeros(len(z)),np.cumsum(z,axis=1)[:,:-1]])
    gain=cov**2/var
    best=gain[0].argmax()
    rms=np.sqrt(np.maximum(0,(np.sum(z*z,axis=1)-gain.max(1))/n))
    return rms,np.rad2deg(b[best]),two*cov[0,best]/var[best]
def sphere(U,V,W):
    """Spherical shell centred transversely on the GA+NA prediction.
    Depth of centre is scanned in 5 Mpc steps across the slice, mean radius fitted.
    """
    r2=U*U+V*V
    centers=np.arange(np.ceil(distance(LO)/5)*5,distance(HI),5)
    results=[]
    for i in range(0,len(W),512):
        block=W[i:i+512]
        radii=np.sqrt(r2[None,None,:]+(block[:,None,:]-centers[None,:,None])**2)
        scatter=radii.std(axis=2)
        if i==0:
            k=scatter[0].argmin()
            best_center=centers[k]
            best_radius=radii[0,k].mean()
        results.append(scatter.min(1))
    return np.concatenate(results),best_center,best_radius
def summarize(x,seed):
    U=x['u_mpc']-5.12
    V=x['v_mpc']-52.2
    w=x['w_mpc']
    simu,nrays=shuffle_depth(x,N,seed)
    W=np.vstack([w,simu])
    pl,normal=plane(U,V,W)
    sp,cut,pitch=spiral(U,V,W)
    sh,center,radius=sphere(U,V,W)
    metrics=np.stack([pl,sp,sh],1)
    count=np.sum(metrics[1:]<=metrics[0],axis=0)
    p=(count+1)/(N+1)
    raw=np.column_stack([U+5.12,V+52.2,w])
    mean=raw.mean(0)
    centroid=br_xyz().mean(0)
    depth_err=np.interp(x['Z_ABS'],grid,inv)*x['Z_ABS_ERR']*w/np.linalg.norm(raw,axis=1)
    print('Systems',len(x),'sightlines',nrays,'seed',seed,'draws',N)
    print('u v w centroid',mean.round(3),'depth SD',round(w.std(),3))
    print('Median/max formal depth errors',np.round([np.median(depth_err),np.max(depth_err)],4))
    print('Plane unit normal',normal.round(6),'inclination deg',round(np.rad2deg(np.arccos(abs(normal[2]))),3))
    print('Spiral first phase deg and fitted Mpc per turn',np.round([cut,pitch],3))
    print('Sphere center w and radius',np.round([center,radius],3))
    print('Big Ring centroid minus outer sample centroid',np.round(centroid-mean,3))
    print('Big Ring centroid distance to outer fitted plane',round(abs((centroid-mean)@normal),3))
    print('Big Ring centroid distance to sphere center',round(np.linalg.norm(centroid-[5.12,52.2,center]),3))
    for j,k in enumerate(['plane','spiral','sphere']):
        print(k,'observed RMS',round(metrics[0,j],3),'null 2.5/50/97.5%',np.percentile(metrics[1:,j],[2.5,50,97.5]).round(3),
              'count <= observed',int(count[j]),'p',round(p[j],6))
    return p
if __name__=='__main__':
    print('Conditional geometry check, all distances in Mpc at the present epoch.')
    print('Input gr_annulus_sdss.csv. The 90 rows with dual_filter=1 form a subset of the 147.')
    print('Smaller residuals are favorable. Each simulation repeats the spiral cut and sphere depth scans.')
    print('Observed Big Ring centroid in the refined Giant Ring frame',br_xyz().mean(0).round(3))
    p=np.concatenate([summarize(X[X['dual_filter']==1],91732),summarize(X,91733)])
    order=np.argsort(p)
    adj=np.empty_like(p)
    adj[order]=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))
    print('Holm correction for six nominal p values, including the two overlapping samples.')
    print('Order for each sample is plane, spiral, sphere.')
    print('90 rows',adj[:3].round(6))
    print('147 rows',adj[3:].round(6))
    print('Conditioned on projected positions, the depth distribution and redshift limits.')
    print('Swaps retain the number of systems on each sightline and require reconstructed z_abs < z_QSO.')
    print('Actual angular sightlines change when u and v are fixed and w changes. The test assumes')
    print('exchangeable depths within these bounds. It does not reproduce target selection, velocity')
    print('cuts, exposure variations, clustering, the original discovery process or the map filters.')
    print('All p values are exploratory diagnostics of 3D ordering conditional on the projected pattern.')
    print('The two samples overlap. The 90-row sample is selected using maps derived from these spectra.')
    print('Centroid offsets and formal redshift errors are descriptive. No null test for a common origin.')
