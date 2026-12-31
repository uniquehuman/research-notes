"""Conditional cycle memory. No sky data. Python 3.10+ and NumPy only."""
from pathlib import Path
import math as m
import argparse
import csv
import numpy as np
from numpy.polynomial import Polynomial as Poly

def series(K2, M2, xmatch, nterms, tip=False, cubic=False):
    """Solve the polynomial ODE by Frobenius series from either endpoint."""
    X = Poly([1,-1] if tip else [0,1])
    F = 1-X**3
    P = X**2*F**2
    Q = (X**2*F*(-3*X**2) - 2*X*F**2)*(-1 if tip else 1)
    T = -X**2*F
    U = -X**5
    def coeff(poly, i):
        return poly.coef[i] if 0 <= i < len(poly.coef) else 0
    z = 1-xmatch if tip else xmatch
    matrices = [(coeff(P,d+2),coeff(Q,d+1),coeff(T,d)*K2+coeff(U,d)*M2)
                for d in range(7)]
    shift = np.sqrt(M2)/3 if tip else 0.
    # G=y^shift sum_j a_j y^j. Omit the overall y^shift at matching.
    a = []
    value, slope = 0., 0.
    for j in range(nterms):
        if j==0 or (not tip and j==3):
            aj = np.ones_like(K2)*int((j==3)==cubic)
        else:
            aj = np.zeros_like(K2)
            for d in range(1,min(6,j)+1):
                p,q,t = matrices[d]
                r = j-d+shift
                aj -= (p*r*(r-1)+q*r+t)*a[j-d]
            aj /= 9*j*(j+2*shift) if tip else j*(j-3)
        a.append(aj)
        value = value+aj*z**j
        slope = slope+aj*(j+shift)*z**(j-1)
    return value, (-slope if tip else slope)

def kernel(K2, index, xm=.5, order=105):
    K2 = np.atleast_1d(np.asarray(K2,float))
    M2 = 2.25*np.atleast_1d(np.asarray(index,float))**2
    K2,M2=np.broadcast_arrays(K2,M2)
    assert np.all(M2<=K2+1e-10)
    r,rp=series(K2,M2,xm,order,tip=True)
    s,sp=series(K2,M2,xm,order)
    t,tp=series(K2,M2,xm,order,cubic=True)
    R = -3*(sp*r-s*rp)/(tp*r-t*rp)
    assert np.all(R>0)
    assert np.all(R>=K2**1.5-.750001)
    assert np.all(R<=K2**1.5+4/m.exp(2)+1e-6)
    return R

def modes(radius,shear=.4):
    # Direct lattice (1,0,0), (0,1,0), (0,shear,1). One representative per pair.
    n=int(np.ceil(radius))
    i,j=np.mgrid[-n:n+1,-n:n+1].reshape(2,-1)
    pairs=[]
    for h in range(-int(2*n),int(2*n)+1):
        ids=(i*i+j*j+(h-shear*j)**2<=radius**2+1e-10)&((i>0)|((i==0)&((j>0)|((j==0)&(h>0)))))
        if ids.any():
            pairs.append(np.column_stack([i[ids],j[ids],h+0.*i[ids]]))
    abc=np.vstack(pairs)
    w=abc.copy()
    w[:,2]-=shear*abc[:,1]
    d=np.linalg.norm(w,axis=1)
    ids=np.argsort(np.round(d,10),kind="stable")
    return w[ids],d[ids],abc[ids]

def variances(d,abc,limit=12.,xm=.5,order=105):
    # Dimensionless power, measured in units of the continuum reference d^{-3}.
    # Above limit, replace both responses by their common scale-free value.
    mask=d<=limit+1e-10
    k2=(1.5*d[mask])**2
    va,vb=d**(-3),d**(-3)
    for i,v in enumerate([va,vb]):
        pairs,undo=np.unique(np.column_stack([np.round(k2,10),np.abs(abc[mask,i])]),axis=0,return_inverse=True)
        rs=kernel(pairs[:,0],pairs[:,1],xm,order)
        v[mask]=3.375/rs[undo.reshape(-1)]
    return va,vb

def kld(ratio,complex_mode):
    x=ratio-1.
    return np.sum(x-np.log1p(x))*(1. if complex_mode else .5)

def accuracy(ratio,complex_mode,step=.075):
    """Equal-prior optimal Gaussian success by Gil-Pelaez inversion in log frequency."""
    r=np.asarray(ratio)
    r=r[np.abs(r-1)>2.e-13]
    if not len(r): return .5
    if complex_mode and len(r)==1:
        q=max(r[0],1./r[0])
        return .5+.5*(q-1)*q**(-q/(q-1))
    if len(r)<=4: step=min(step,.002)
    nu=1. if complex_mode else .5
    t=np.exp(np.arange(-28,22,step))
    phase=-1j*nu*np.log(r).sum()*t
    def inv(coefs):
        p=phase.copy()
        for block in np.array_split(coefs,1+len(coefs)//500):
            p-=nu*np.log1p(-1j*np.outer(t,block)).sum(axis=1)
        return np.exp(p).imag.sum()*step/m.pi
    return .5+.5*(inv(r-1.)-inv(1.-1./r))

def column_integral(z,ell):
    # Spherical Bessel via upward recurrence (z>=ell), power series otherwise.
    j0=np.sin(z)/z
    j1=(j0-np.cos(z))/z
    if ell==0: return j0
    for l in range(1,ell):
        j0,j1=j1,(2*l+1)*j1/z-j0
    small=z<ell
    x=z[small]
    term=x**ell/m.prod(range(1,2*ell+2,2))
    ans=term.copy()
    for k in range(1,40):
        term=term*(-x*x)/(2*k*(2*ell+1+2*k))
        ans+=term
    j1[small]=ans
    return j1

def harmonics(unit,lmax):
    # Real spherical harmonics with the same norm for all columns (sqrt(4 pi)).
    n=len(unit)
    z=unit[:,2]
    base=np.ones(n,dtype=complex)
    xy=unit[:,0]+1j*unit[:,1]
    cols=[[] for ell in range(lmax+1)]
    for h in range(lmax+1):
        if h: base=-(2*h-1)*base*xy
        prev=np.zeros(n,dtype=complex)
        now=base
        for ell in range(h,lmax+1):
            c=m.sqrt((2*ell+1)*(2 if h else 1)*m.factorial(ell-h)/m.factorial(ell+h))
            cols[ell].append(c*now.real)
            if h: cols[ell].append(c*now.imag)
            prev,now=now,((2*ell+1)*z*now-(ell+h)*prev)/(ell-h+1)
    return [np.column_stack(col) for col in cols]

def sky(w,d,va,vb,chi=.48,lmax=8,trunc=32):
    # Scale-free Sachs-Wolfe projection. Common normalization drops out.
    dim=(lmax+1)**2-4
    ca=np.zeros((dim,dim))
    cb=ca.copy()
    n=np.count_nonzero(d<=trunc+1.e-10)
    for start in range(0,n,4000):
        s=slice(start,min(n,start+4000))
        harmon=harmonics(w[s]/d[s,None],lmax)
        pla=[]
        for ell in range(2,lmax+1):
            j=column_integral(2*m.pi*chi*d[s],ell)
            mat=harmon[ell]
            assert np.max(np.abs((mat*mat).sum(axis=1)-(2*ell+1)))<1.e-11
            pla.append((-1)**(ell//2)*j[:,None]*mat)
        y=np.column_stack(pla)
        ca+=y.T@(va[s,None]*y)
        cb+=y.T@(vb[s,None]*y)
    el=np.repeat(np.arange(2,lmax+1),np.arange(5,2*lmax+2,2))
    same=(el[:,None]-el)%2==0
    ca*=same
    cb*=same
    assert np.linalg.eigvalsh(cb).min()>1.e-8 and np.linalg.eigvalsh(ca).min()>1.e-8
    return (ca+ca.T)/2,(cb+cb.T)/2,el

def eigenratio(ca,cb):
    L=np.linalg.cholesky(cb)
    a=np.linalg.solve(L,ca)
    b=np.linalg.solve(L,a.T)
    return np.linalg.eigvalsh((b+b.T)/2)

def score(ca,cb,el):
    ll=np.unique(el)
    ra,rb=ca.diagonal(),cb.diagonal()
    ma=np.array([ra[el==l].mean() for l in ll])
    mb=np.array([rb[el==l].mean() for l in ll])
    ratio=eigenratio(ca,cb)
    spherical_ratio=np.repeat(ma/mb,2*ll+1)
    return [kld(ratio,False),accuracy(ratio,False),kld(spherical_ratio,False),
            accuracy(spherical_ratio,False)], ma,mb

def single_power(ca,cb):
    # Choose A for sum a_2m^2 above midpoint of expected sums if A has more power.
    # This rule is invariant under arbitrary rotations and uses the actual anisotropic law.
    def cdf(vals,threshold):
        # Gamma-mixture expansion: the product of chi-square Laplace transforms.
        v=vals.min()
        r=1-v/vals
        p=[float(np.prod(np.sqrt(v/vals)))]
        a=[0.5*(r**j).sum() for j in range(1,401)]
        for j in range(1,401):
            p.append(np.dot(a[:j],p[::-1])/j)
        assert abs(sum(p)-1)<5.e-12
        z=threshold/(2*v)
        g=m.erf(m.sqrt(z))
        tor=m.sqrt(z)*m.exp(-z)/m.gamma(1.5)
        ans=0.
        for j in range(len(p)+2):
            if j>=2: ans+=p[j-2]*g
            g-=tor
            tor*=z/(j+1.5)
        return ans
    va,vb=[np.linalg.eigvalsh(c[:5,:5]) for c in (ca,cb)]
    level=(va.sum()+vb.sum())/2
    return .5+.5*np.sign(va.sum()-vb.sum())*(cdf(vb,level)-cdf(va,level))

def moment_bounds(va,vb,d):
    # Hellinger affinity squared, finite low modes with an analytic upper bound
    # on loss from |w| beyond the exact kernel cutoff.
    q=va/vb
    h=(q-1)/(q+1)
    product=np.exp(np.log1p(-h*h).sum())
    R=d.max()
    # Disjoint radius-1/2 balls: |w|^-6 <= (1+1/(2R))^6 |x|^-6.
    sum_tail=4*(1+.5/R)**6/(R-.5)**3   # half lattice
    tail=((.75+4/m.exp(2))/(2*(3.375-.75/R**3)))**2*sum_tail
    return .5+.5*m.sqrt(1-product*(1-tail)),tail

def longcycle(c=1.e11):
    # The half sum over w on the chosen torus, bounded by the singular value.
    Z=8.41/(m.sqrt(1.04)-.2)**6
    return .5*.75*m.sqrt(Z/2)/(3.375*c-.75)

def cubic():
    # m values on the first cubic shell.
    k2=2.25*17
    S=k2**1.5/kernel(k2,[0,1,2,3,4])
    a,b=S[[4,1,0]],S[[3,2,2]]
    return a,b,np.sum(a*a)/a.sum()**2,np.sum(b*b)/b.sum()**2

def write_csv(path,columns,data):
    with open(path,'w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(columns.split())
        for row in data:
            writer.writerow([format(x,'.14g') if isinstance(x,(float,np.floating)) else x for x in row])

def run(out,full):
    out.mkdir(exist_ok=True,parents=True)
    records=[]
    def msg(*xs):
        s=' '.join(map(str,xs))
        print(s,flush=True)
        records.append(s)
    r=kernel(2.25,[0,1])
    msg("R0 R1 ratio",*r,r[0]/r[1])
    assert abs(r[0]-3.794127389421417)<1e-12
    assert abs(r[1]-2.7558717404220004)<1e-12
    for mindex in range(1,12):
        R=kernel((1.5*mindex)**2,np.arange(mindex+1))
        assert np.all(np.diff(R)<0)
    tab=[]
    for k in [1.5,3.,4.5,6.,9.,12.,15.,18.]:
        u=kernel(k*k,[0,int(k/1.5)])
        tab.append([k,*u,u[0]/u[1],u[0]-k**3,u[1]-k**3])
    write_csv(out/'kernel.csv','K R0 Rparallel power_parallel_over_perp offset0 offset_parallel',tab)
    msg("maximum probability advantage for L^3>=1e11",longcycle())
    msg("cubic pair first shell",*cubic())
    w,d,abc=modes(40 if full else 16)
    va,vb=variances(d,abc)
    keep=d<=12+1.e-10
    kmax=keep.sum()
    i,j=variances(d[keep],abc[keep],12,.39,150)
    match=max(np.max(abs(i/va[keep]-1)),np.max(abs(j/vb[keep]-1)))
    msg("max relative change of powers at two matching points",match)
    assert match<1.e-10
    write_csv(out/'modes.csv','i j h wx wy wz length P_A P_B ratio_A_B',
        np.column_stack([abc[keep],w[keep],d[keep],va[keep],vb[keep],va[keep]/vb[keep]]))
    field=[]
    for limit in [1.,1.1,1.2,1.5,2.,3.,5.,8.,12.]:
        ids=d<=limit+1.e-10
        q=va[ids]/vb[ids]
        field.append([limit,len(q),kld(q,True),kld(1/q,True),accuracy(q,True)])
    write_csv(out/'field.csv','max_length independent_complex KL_AB KL_BA success',field)
    msg("3D first shell",*field[0])
    msg("3D last shell",*field[-1])
    analytic=.5+.5*(r[0]/r[1]-1)*(r[0]/r[1])**(-r[0]/(r[0]-r[1]))
    assert abs(analytic-field[0][-1])<2e-6
    msg("one-mode formula check, absolute residual",abs(analytic-field[0][-1]))
    msg("3D information fraction through 2",field[4][2]/field[-1][2])
    msg("3D affinity upper incl. tail and loss bound",*moment_bounds(va[keep],vb[keep],d[keep]))
    scan=[]
    settings=[(.48,16,12)]
    if full:
        settings=[(.48,n,12) for n in (12,16,24,32,40)]+[(.48,40,n) for n in (6,9)]+[(x,40,12) for x in (.25,.32,.4,.45,.5)]
    for chi,W,lim in settings:
        v,u=va,vb
        if lim!=12: v,u=variances(d,abc,lim)
        a,b,ell=sky(w,d,v,u,chi=chi,trunc=W)
        sc,ma,mb=score(a,b,ell)
        test=single_power(a,b)
        assert sc[1]<field[-1][-1]+1e-5
        scan.append([chi,W,lim,*sc,test,ma[0]/mb[0]-1])
        if chi==.48 and W==(40 if full else 16) and lim==12:
            ca,cb,el=a,b,ell
            msg("main sky result",*scan[-1])
            write_csv(out/'ell.csv','ell C_A C_B frac_change',zip(np.unique(ell),ma,mb,ma/mb-1))
            for name,matrix in [('A',a),('B',b)]:
                np.savetxt(out/('cov_'+name+'.csv'),matrix,delimiter=',',fmt='%.15g')
            err=abs(accuracy(eigenratio(a,b),False,.03)-sc[1])
            assert err<1.e-8
            msg("inversion grid residual sky",err)
    write_csv(out/'sensitivity.csv','chi W kernel_limit KL_AB success_full KL_iso_proxy success_iso_proxy success_C2_rule C2_ratio_minus_one',scan)
    if full:
        sub=[]
        for cut in range(2,9):
            use=np.flatnonzero(el<=cut)
            ix=np.ix_(use,use)
            sc,_,_=score(ca[ix],cb[ix],el[use])
            sub.append([cut,*sc])
        write_csv(out/'multipoles.csv','ellmax KL_AB success_full KL_iso_proxy success_iso_proxy',sub)
        for sigma in (0.,.5,1.):
            a=ca+sigma**2*(ca+cb)/2
            b=cb+sigma**2*(ca+cb)/2
            msg("common Gaussian noise std / mean model std",sigma,"success",score(a,b,el)[0][1])
        residual=abs(accuracy(va[keep]/vb[keep],True,.04)-field[-1][-1])
        msg("inversion grid residual field",residual)
        assert residual<1.e-8
        # Integral lattice test with shear zero. Swapping axes then maps A to B.
        v,l,ids=modes(10,shear=0.)
        x,y=variances(l,ids)
        a,b,els=sky(v,l,x,y,trunc=10)
        null=np.max(np.abs(np.linalg.eigvalsh(a)-np.linalg.eigvalsh(b)))
        msg("cube: max eigenvalue discrepancy after swapping periods",null)
        assert null<2.e-12
        # Monte Carlo independent test of the log likelihood ratio in its eigenbasis.
        rng=np.random.default_rng(20261230)
        rat=eigenratio(ca,cb)
        scores=np.zeros(2,dtype=int)
        for _ in range(100):
            g=rng.standard_normal((5000,len(rat)))**2
            scores[0]+=np.count_nonzero(g@(rat-1)>np.log(rat).sum())
            scores[1]+=np.count_nonzero(g@(1.-1./rat)<np.log(rat).sum())
        mc=scores.sum()/1.e6
        msg("MC equal priors 500000 shared draws per hypothesis",mc)
        assert abs(mc-accuracy(rat,False))<.003
    (out/'checks.txt').write_text('\n'.join(records)+'\n',encoding='utf-8')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('results'))
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    run(args.out,args.full)

