"""Thresholds for a random three-torus. Python 3.10+ and NumPy.
Usage: python3 torus_memory.py --out results
No network, external data, or fitting. Uses a deterministic Gaussian quadrature.
With --full, higher orders, a radius change and a seeded marked-line simulation
are used as checks. Output directories contain only CSV and TXT files.
"""
from pathlib import Path
import math as m
from itertools import product
import argparse
import numpy as np

pi = m.pi
z3 = 1.2020569031595942854
D = 2*pi/(3*z3)
gamma = 2/m.sqrt(3)
L0 = 4*(2-m.log(27/4))/z3
J0 = 0.0425844166463
C_list = np.array([.000001,.0001,.001,.01,.03,.05,.1,.2,.3,.5,.75,1,1.5,2,3,4,6,8,10])
fac = 4*pi*D

def gauss(n, l, r):
    x, w = np.polynomial.legendre.leggauss(n)
    return (l+r)/2 + (r-l)*x/2, (r-l)*w/2

def make_nodes(typ, n):
    # Rows of B below are the coordinate rows of a column basis.
    x, w = gauss(n,0.,1.)
    if typ == 'split':
        ii,jj,kk = np.indices((n,n,n)).reshape(3,-1)
        q=x[ii]/2
        k=(1-q*q)**(-.5)
        v=1+x[jj]*(k-1)
        a=(2*x[kk]-1)*np.log(v)
        r=np.exp(a/3)
        f=np.sqrt(v/r)
        B=np.zeros((len(a),3,3))
        B[:,0,0]=r
        B[:,1,1]=f
        B[:,1,2]=q*f
        B[:,2,2]=1/np.sqrt(r*v)
        weights=w[ii]*w[jj]*w[kk]*(k-1)*2*np.log(v)*3/pi*4*pi*pi/(3*z3)
    else:
        # Independently reflect u,q using coordinate signs, z is integrated
        # on the full circle. When doing so a change of z to -z is harmless.
        ii,jj,kk,zz=np.indices((n,n,n,2*n)).reshape(4,-1)
        u=x[ii]/2
        q=x[jj]/2
        z=zz/(2*n)-.5
        a0=.5*np.log1p(-q*q)
        a1=-.5*np.log1p(-u*u)
        a=a0+(a1-a0)*x[kk]
        r=np.exp(a/3)
        B=np.zeros((len(a),3,3))
        B[:,0,0]=r
        B[:,0,1]=r*u
        B[:,0,2]=r*z
        B[:,1,1]=1/r**2
        B[:,1,2]=q/r**2
        B[:,2,2]=r
        weights=w[ii]*w[jj]*w[kk]*(a1-a0)/(2*n)*4/z3
    return B, weights

def zeta(s):
    # Euler-Maclaurin past 64. All arguments here are >=1.5.
    N=64
    result=m.fsum(j**(-s) for j in range(1,N))+N**(1-s)/(s-1)+.5*N**(-s)
    for k,b in enumerate((1/6,-1/30,1/42,-1/30,5/66,-691/2730,7/6),1):
        result+=b/m.factorial(2*k)*m.prod(s+j for j in range(2*k-1))*N**(1-s-2*k)
    return result

def half_box(R):
    # Maximal coefficient bounded by R times the dual basis length.
    N=m.ceil(1.7*R)
    triples=[(i,j,k) for i,j,k in product(range(-N,N+1),repeat=3)
             if (i,j,k)>(0,0,0)]
    a=np.asarray(triples)
    return a, np.gcd.reduce(abs(a),axis=1)==1

def lengths(B,I,R):
    inv=np.linalg.inv(B).transpose(0,2,1)
    assert np.max(np.linalg.norm(inv,axis=1))<1.7
    # Further remove triples whose length has a certified larger lower bound.
    sel=(abs(I)<=R*np.linalg.norm(inv,axis=1).max(axis=0)).all(axis=1)
    sel &= (I**2).sum(axis=1) <= R**2 * np.linalg.norm(inv,ord=2,axis=(1,2)).max()**2
    i,j,k=I[sel].T
    # Quadratic form uses the column basis.
    G=B.transpose(0,2,1)@B
    cc=np.array([i*i,j*j,k*k,2*i*j,2*i*k,2*j*k],float)
    sq=G[:,[0,1,2,0,0,1],[0,1,2,1,2,2]]@cc
    row,col=np.nonzero(sq<=R*R)
    return row,np.flatnonzero(sel)[col],sq[row,col]

class Solver:
    def __init__(self,R,nk,nt):
        self.R=R
        self.nk=nk
        self.idx,self.primitive=half_box(R)
        self.p=np.array([.75]+[2.25+1.5*k for k in range(nk)])
        self.norm=np.array([pi**p/(2*m.gamma(p)*zeta(2*p)) for p in self.p])
        # Completed Epstein zeta on a unit-volume lattice, split at t=1.
        t,w=np.concatenate([gauss(nt,a,b) for a,b in
                            [(1.,1.5),(1.5,3.),(3.,6.),(6.,12.),(12.,24.)]],axis=1)
        self.t=-pi*t
        self.P=w*t**(self.p[:,None]-1)
        self.Pd=w*t**(.5-self.p[:,None])
        self.coeff=np.array([(-1.)**k * C_list**(k+1)/m.factorial(k) for k in range(nk)])

    def theta(self,B):
        row,col,sq=lengths(B,self.idx,min(3.9,self.R))
        # Sum over both signs. Exponential cutoff at squared radius 3.9^2.
        assert sq.min()>.90
        values=np.exp(sq[:,None]*self.t)
        starts=np.searchsorted(row,np.arange(len(B)))
        return 2*np.add.reduceat(values,starts,axis=0)

    def evaluate(self,B):
        p=self.p
        dual=np.linalg.inv(B).transpose(0,2,1)
        heat=self.theta(B)
        heatd=self.theta(dual)
        full=(1/(p-1.5)-1/p + heat@self.P.T + heatd@self.Pd.T)*self.norm
        row,col,sq=lengths(B,self.idx,self.R)
        keep=self.primitive[col]
        row,sq=row[keep],sq[keep]
        first=np.searchsorted(row,np.arange(len(B)))
        t=sq**(-1.5)
        base=t**1.5
        # Remove short primitive vectors from the exact Epstein moments.
        tail=np.array([np.add.reduceat(base*t**k,first) for k in range(self.nk)]).T
        tail=full[:,1:]-tail
        # Taylor only in the tail. No cancellation at small lengths.
        Q=tail@self.coeff
        Y=tail@(self.coeff/np.arange(1,self.nk+1)[:,None])
        for k,c in enumerate(C_list):
            Q[:,k]+=c*np.add.reduceat(base*np.exp(-c*t),first)
            Y[:,k]+=np.add.reduceat(np.sqrt(t)*(-np.expm1(-c*t)),first)
        return Q,Y,full[:,0]

def integrate(kind,n,solver):
    B,w=make_nodes(kind,n)
    mass=w.sum()
    ell=J0 if kind=='split' else L0
    assert abs(mass-ell)<1.e-6
    acc=np.zeros((2,len(C_list)))
    mean=0.
    mom=0.
    for j in range(0,len(B),128):
        b,weight=B[j:j+128],w[j:j+128]
        Q,Y,A=solver.evaluate(b)
        for k,v in enumerate([Q,Y]):
            acc[k]+=weight@(v*v)
        mean+=weight@A
        mom+=weight@(A*A)
    return mass,acc,mean/mass,mom/mass

def response(n,solver,out):
    left,l,a0,m0=integrate('flag',n,solver)
    jump,j,a1,m1=integrate('split',n,solver)
    norm=D/4+pi*D**2*C_list
    table=np.c_[C_list,l[0]/norm,j[0]/norm,(l[0]+j[0])/norm,j[0]/l[0],j[1]/l[1]]
    np.savetxt(out/f"threshold_n{n}.csv",table,fmt="%.13g",delimiter=",",
               header="C,Q_left,Q_jump,Q_right,Q_relative_jump,B_relative_jump",comments="")
    b=2*m.sqrt(pi)*D
    info=(f"order {n}, radius {solver.R}, powers {solver.nk}\n"
          f"Haar left {left:.13g} jump {jump:.13g} ratio {jump/left:.13g}\n"
          f"Epstein finite mean left {a0:.13g} split {a1:.13g}\n"
          f"Epstein second moment left {m0:.13g} split {m1:.13g}\n"
          f"B relative asymptotic coefficient {2*(a1-a0)/b:.13g}\n")
    print(info,flush=True)
    (out/f"quadrature_n{n}.txt").write_text(info)
    return table
def large_bounds(C):
    # Explicit, deliberately loose packing/Fourier estimates at rho=1.
    m0=gamma**(-1/3)
    def S(p):
        return m0**(-p)*p*(8/(p-3)+12/(p-2)+6/(p-1))
    coeff=np.array([1.])
    for j in range(3):
        coeff=np.r_[(-3.5-j-3*np.arange(j+1))*coeff,0.]+np.r_[0.,3*coeff]
    L=sum(abs(p)*m.gamma(11/6+j)/3 for j,p in enumerate(coeff))/(4*pi**3)
    I=4*pi*m.sqrt(pi)/3
    T=C**(1/3)
    K=(L*S(4)*(.5+.5/T)+S(4.5)*(1/3.5+1/T)+I*(.5+1/T))/2
    A=(8/3+2*S(4)*m0**2*m.exp(-pi*m0**2)/pi)*pi**.75/(2*m.gamma(.75)*zeta(1.5))
    deltaQ=K*C**(-1/6)/(D*m.sqrt(pi*C))
    deltaB=(A+6*K*C**(-1/6))/(2*D*m.sqrt(pi*C))
    return dict(S4=S(4),S45=S(4.5),L=L,K=K,A=A,deltaQ=deltaQ,deltaB=deltaB,
        Qabs=max((1+deltaQ)**2-1,1-(1-deltaQ)**2/(1+1/(fac*C))),
        Qratio=4*deltaQ/(1-deltaQ)**2,Bratio=4*deltaB/(1-deltaB)**2,
        TV=1/m.sqrt(1+fac*C))

def decision(C):
    a=fac*C
    u=2*C
    lead=3/pi*u**(1/3)*m.gamma(5/3)
    # P(failure) is bracketed using Gamma integrals and a tail bound
    lo=(max(0.,lead-9*u**2/(5*pi))+a*m.erfc(m.sqrt(C))**2)/(1+a)
    hi=(lead+a)/(1+a)
    return 1-hi,1-lo
def sigma_root():
    l,h=1.,4/3
    for _ in range(60):
        x=(l+h)/2
        if x**3-4*x*x+4>0: l=x
        else: h=x
    return (l+h)/2

sigma=sigma_root()
critical=m.sqrt(1+sigma/4)

def exact_cases(out):
    # No reduction routines. Enumerate reciprocal and direct integer triples
    # in a box certified by Cauchy-Schwarz, with at least radius 1.3.
    I=np.array([i for i in product(range(-4,5),repeat=3) if i>(0,0,0)])
    def vectors(B,k):
        assert np.max(np.linalg.norm(np.linalg.inv(B).T,axis=0))*1.3<4
        w=I@B.T
        n=np.linalg.norm(w,axis=1)
        assert np.min(n)<1.3
        return np.min(n),w[n<=k],np.sort(n[n<=k])
    data=[]
    for gap in (1e-2,1e-3,1e-4,1e-5,1e-6,1e-7):
        d=m.sqrt(sigma)-gap
        t0=m.sqrt(1-d**-4)
        delta=(d/2-t0)/5
        K=critical-2*gap
        pair=[]
        for t in (t0-delta,t0+delta):
            B=np.array([[d,d/2,0],[0,d**-2,0],[0,t,d]])
            s,modes,_=vectors(B,K)
            r,_,_=vectors(np.linalg.inv(B).T,K)
            assert abs(np.linalg.det(B)-1)<1.e-13
            assert abs(r*r-(d**-2+d*d*t*t))<1.e-12
            pair.append((r-s,modes))
            s2,visible,_=vectors(B,critical)
            ar=min((np.linalg.norm(np.cross(u,v)) for i,u in enumerate(visible)
                     for v in visible[:i] if np.linalg.norm(np.cross(u,v))>1.e-12),
                     default=np.inf)
            assert (ar<s2)==(r<s)
        assert pair[0][0]<0<pair[1][0]
        assert np.array_equal(pair[0][1],pair[1][1])
        data.append((K,d,t0,delta,pair[0][0],pair[1][0],len(pair[0][1])))
    np.savetxt(out/"sharpness.csv",data,delimiter=",",fmt="%.15g",
               header="K,d,t0,epsilon,first_r_minus_s,second_r_minus_s,visible_unoriented",comments="")
    cases=[]
    for p,h in ((0.,m.sqrt(129/128)),(.125,m.sqrt(127/128))):
        B=np.array([[.8,p,0],[0,h,0],[0,0,1.25/h]])
        s,vec,seq=vectors(B,critical)
        r,_,_=vectors(np.linalg.inv(B).T,critical)
        cases.append((r-s,seq))
        assert abs(.8*h-r)<1.e-12
    assert cases[0][0]>0>cases[1][0]
    assert len(cases[0][1])==2 and np.allclose(cases[0][1],cases[1][1],rtol=0,atol=2.e-15)
    return f"sigma {sigma:.15g}  K {critical:.15g}, six lower bound checks and radial example passed"

def stress_modes(n, rng):
    # A stress ensemble of triangular bases, deliberately NOT Haar.
    # Minkowski: a ball of radius 1.3 has volume > 8, hence includes a
    # nonzero vector of any lattice of volume 1. Use a finite search at 1.3.
    a,b=rng.uniform(-.58,.58,(2,n))
    u,q,z=rng.uniform(-.5,.5,(3,n))
    B=np.zeros((n,3,3))
    B[:,0,0]=np.exp(a)
    B[:,1,1]=np.exp(b)
    B[:,2,2]=np.exp(-a-b)
    B[:,0,1]=u*np.exp(a)
    B[:,0,2]=z*np.exp(a)
    B[:,1,2]=q*np.exp(b)
    dual=np.linalg.inv(B).transpose(0,2,1)
    def search(B,invT,keep):
        best=np.full(n,1.3**2)
        candidates=[]
        norms=1.3*np.linalg.norm(invT,axis=1)
        i,j,k=np.floor(norms.max(axis=0)).astype(int)
        for t in product(range(-i,i+1),range(-j,j+1),range(-k,k+1)):
            if t<=(0,0,0) or m.gcd(*t)!=1: continue
            t=np.array(t)
            ix=np.flatnonzero((norms>=abs(t)).all(axis=1))
            if not len(ix): continue
            vec=B[ix]@t.astype(float)
            sq=(vec*vec).sum(axis=1)
            best[ix]=np.minimum(best[ix],sq)
            if keep and (sq<critical**2).any():
                val=np.zeros((n,3))
                sel=sq<critical**2
                val[ix[sel]]=vec[sel]
                candidates.append(val)
        assert np.all(best<1.3**2)
        return best,candidates
    r2,_=search(B,dual,False)
    s2,modes=search(dual,B,True)
    ar=np.full(n,np.inf)
    for i,w in enumerate(modes):
        for v in modes[:i]:
            chosen=np.flatnonzero((w*w).sum(axis=1)*(v*v).sum(axis=1)>0)
            if not len(chosen): continue
            sq=(np.cross(w[chosen],v[chosen])**2).sum(axis=1)
            ar[chosen]=np.minimum(ar[chosen],sq)
    assert np.min(np.abs(s2-r2))>1.e-12
    ok=(ar<s2)==(r2<s2)
    assert ok.all() and np.allclose(ar[ar<s2],r2[ar<s2],rtol=1.e-11,atol=1.e-13)
    # Sensitivity to replacing gamma by the smaller cutoff 1.
    short=np.full(n,np.inf)
    for i,w in enumerate(modes):
        for v in modes[:i]:
            a=(w*w).sum(axis=1)
            b=(v*v).sum(axis=1)
            chosen=np.flatnonzero((a*b>0)&(a<1)&(b<1))
            if not len(chosen): continue
            sq=(np.cross(w[chosen],v[chosen])**2).sum(axis=1)
            short[chosen]=np.minimum(short[chosen],sq)
    return (n,int((r2<s2).sum()),int((~ok).sum()),int(((short<s2)!=(r2<s2)).sum()))

def mark_check(n,rng,out):
    # The diagonal component only. The off-diagonal part is separately bounded.
    # Sample area-one planar lattice with joint density 3/pi on the modular domain.
    q=rng.uniform(-.5,.5,2*n)
    v=rng.uniform(0.,gamma,2*n)
    v=v[v*v*(1-q*q)<=1][:n]
    X=rng.gamma(2,1,n)
    assert v.size==n
    data=[]
    for C in (1.e-8,1.e-6,1.e-5,1.e-4,1.e-3,.01):
        R=(2*C/X)**(1/3)
        frac=((R<1)&(v<=R)).mean()
        # Independent 1D check, using a series for the small incomplete gamma.
        u=2*C
        b=3/pi*u**(1/3)*(m.gamma(5/3)-sum((-1)**k*u**(5/3+k)/
                                (m.factorial(k)*(5/3+k)) for k in range(12)))
        se=m.sqrt(b*(1-b)/n)
        assert abs(b-frac)<6*se
        data.append((C,b,frac,se,*decision(C)))
    np.savetxt(out/"orientation.csv",data,delimiter=",",fmt="%.13g",
        header="C,diag_event_exact,diag_event_sample,se,success_lower_full,success_upper_full",comments="")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("results"))
    parser.add_argument("--full",action="store_true")
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    rng=np.random.default_rng(20261230)
    assert abs(zeta(3)-z3)<1.e-14
    tables=[]
    tests=[(6,4.,5,13),(9,4.5,6,16),(12,5.,7,20)] if args.full else [(7,4.5,6,16)]
    for n,r,k,t in tests:
        tables.append(response(n,Solver(r,k,t),args.out))
    report=[exact_cases(args.out)]
    if args.full:
        for i in range(len(tables)-1):
            d=np.abs(tables[i][:,1:]-tables[i+1][:,1:])
            report.append(f"max change {tests[i][0]} to {tests[i+1][0]}: {d.max():.6g}")
        assert d.max()<2.e-8
    for k,v in large_bounds(2.e11).items():
        report.append(f"{k} {v:.13g}")
    report.append(f"computed packet overlap at D/C=10: {40/121:.12f}")
    report.append(f"two-class success ceiling at C=2e11: {.5+large_bounds(2.e11)['TV']:.14g}")
    marks=1000000 if args.full else 100000
    mark_check(marks,rng,args.out)
    report.append(f"marked line trials {marks}")
    n,pos,bad,small=stress_modes(20000 if args.full else 2000,rng)
    report.append(f"test bases {n}, r<s {pos}, errors at K* {bad}, errors at cutoff 1 {small}")
    print(*report,sep="\n")
    (args.out/"checks.txt").write_text("\n".join(report)+"\n")

if __name__=="__main__":
    main()

