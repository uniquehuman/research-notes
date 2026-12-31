"""Linear Gaussian reference for three fixed contrasts under WMAP9 measured TT spectrum.
Run after cmb_wmap.py. No map synthesis or external spherical-harmonic package needed.
"""
from cmb_wmap import *
from math import erfc,sqrt
def radial_windows(bounds,L=600):
    """Mean P_l over each of the consecutive spherical intervals in bounds."""
    c=np.cos(np.deg2rad(bounds)); P=np.ones((L+2,len(c)));P[1]=c
    for l in range(1,L+1):
        P[l+1]=((2*l+1)*c*P[l]-l*P[l-1])/(l+1)
    F=P[1:L+2].copy()
    F[1:]=(P[2:]-P[:-2])/(2*np.arange(1,L+1)[:,None]+1)
    return np.diff(F,axis=1)/np.diff(c)
def ellipse_points(frame):
    v=nested_xyz(512)
    v=v[(v@frame[0])>np.cos(np.deg2rad(radius_info(D)[-1]))]
    u=v@frame[1]*D-X0;w=v@frame[2]*D-Y0
    x2=(u*np.cos(PHI)+w*np.sin(PHI))**2
    y2=(w*np.cos(PHI)-u*np.sin(PHI))**2
    sets=[x2/(A+d)**2+y2/(B+d)**2 < 1 for d in (-60.,-20.,20.,60.)]
    regions=[q&~p for p,q in zip(sets,sets[1:])]
    print('Ellipse counts',[int(m.sum()) for m in regions])
    weights=sum(coef*m/m.sum() for coef,m in zip([-.5,1.,-.5],regions))
    return v[weights!=0],weights[weights!=0]
def pair_hist(x,weights,n):
    """Accumulate x = 1 - cos(gamma) in bins of 0.125/n with linear sharing."""
    scale=n/.125
    h=np.zeros(n+1)
    for i in range(0,len(x),96):
        q=x[i:i+96]
        p=(x[:i+len(q)])
        d=np.clip((1.-q@p.T)*scale,0.,n-1.)
        assert d.max()<n-1
        w=weights[i:i+len(q),None]*weights[:len(p)][None,:]
        w[:,:i]*=2
        k=d.astype(np.int64)
        f=d-k
        h+=np.bincount(k.ravel(),(w*(1-f)).ravel(),minlength=n+1)
        h+=np.bincount((k+1).ravel(),(w*f).ravel(),minlength=n+1)
    return np.linspace(1.,.875,n+1),h
def leg_proj(x,w,L):
    p,q=np.ones_like(x),x
    out=np.empty(L+1);out[0]=w.sum();out[1]=q@w
    for l in range(1,L):
        p,q=q,((2*l+1)*x*q-l*p)/(l+1)
        out[l+1]=q@w
    return out
def windows(L,n=262144):
    frame=ellipse_axes(RA,DEC,ROLL)
    v,w=ellipse_points(frame)
    centre=sky_centre(frame,D)
    A1=leg_proj(v@centre,w,L)
    x,h=pair_hist(v,w,n)
    A2=leg_proj(x,h,L)
    # Downsample the pair histogram by two to estimate the interpolation error.
    hc=h[::2].copy()
    hc[:-1]+=h[1::2]*.5;hc[1:]+=h[1::2]*.5
    A2c=leg_proj(x[::2],hc,L)
    R,Rout,_=radius_info(D)
    B1=radial_windows([R-3,R-1,R+1,R+3],L)@np.array([-.5,1.,-.5])
    C1=radial_windows([0,R,Rout],L)@np.array([1.,-1.])
    q=np.stack([A1,B1,C1],axis=1)
    W=q[:,:,None]*q[:,None,:]
    W[:,0,0]=A2
    print('Minimum A2 - A1^2',np.min(A2-A1*A1))
    print('Monopole response',np.max(np.abs(W[0])))
    return W,A2c
def main():
    start=time.monotonic()
    t=np.loadtxt(BASE/'wmap9_Dell.csv',delimiter=',',skiprows=1)
    l=t[:,0].astype(int)
    assert np.array_equal(l,np.arange(2,601)) and np.min(t[:,1])>0
    beam=np.deg2rad(1.)/np.sqrt(8*np.log(2.))
    power=(2*l+1)*t[:,1]/(2*l*(l+1))*np.exp(-l*(l+1)*beam*beam)
    print('predicted RMS temperature (microkelvin)',np.sqrt(power.sum()))
    W,Wc=windows(l[-1])
    blocks=W[2:]*power[:,None,None]
    cov=blocks.sum(0)
    sigma=np.sqrt(np.diag(cov))
    print('Ellipse SD if histogram resolution halved',np.sqrt(power@Wc[2:]))
    print('SD for Lmax 400',np.sqrt(np.diag(blocks[l<=400].sum(0))))
    print('SD for Lmax 600',sigma)
    print('Corr',cov/sigma[:,None]/sigma[None,:])
    out=BASE/'report_wmap'
    var=np.diagonal(blocks,axis1=1,axis2=2)
    cum=var.cumsum(0)/var.sum(0)
    np.savetxt(out/'variance_by_ell.csv',np.column_stack([l,var,cum]),delimiter=',',
               header='ell,var_ellipse,var_circle,var_disc,cumulative_share_ellipse,cumulative_share_circle,cumulative_share_disc',comments='')
    print('Fraction of variance through ell 18',cum[l==18])
    for i,typ in enumerate(TYPES):
        print('5/50/95 percent variance multipoles',typ,l[np.searchsorted(cum[:,i],[.05,.5,.95])])
    with (out/'geometry.csv').open() as f:
        row=next(csv.DictReader(f));obs=np.array([float(row[k]) for k in TYPES])
    z=obs/sigma
    # Draw the joint marginal of the three filtered values in each Gaussian sky.
    n=1000000
    rng=np.random.default_rng(20261230)
    sims=rng.standard_normal((n,3))@np.linalg.cholesky(cov).T
    maxz=np.max(np.abs(sims/sigma),axis=1)
    with (out/'gaussian.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['statistic','observed_uK','gaussian_sd_uK','z','two_tail_exact','two_tail_sample','max3_tail_sample','n'])
        for i,k in enumerate(TYPES):
            p=erfc(abs(z[i])/sqrt(2.))
            raw=np.mean(np.abs(sims[:,i])>=abs(obs[i]))
            adj=np.mean(maxz>=abs(z[i]))
            writer.writerow([k,obs[i],sigma[i],z[i],p,raw,adj,n])
            print(k,'z',z[i],'two-sided exact',p,'sample',raw,'max3',adj)
    np.savetxt(out/'gaussian_covariance.csv',cov,delimiter=',',header='ellipse,circle,disc',comments='')
    print('runtime',time.monotonic()-start)
if __name__=='__main__':main()
