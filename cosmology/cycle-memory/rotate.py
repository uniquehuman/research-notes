"""Unknown orientation on one sky. Run after relic.py --full.
Deterministic SO(3) quadrature and shared Gaussian samples. Only NumPy required.
"""
import numpy as np
from relic import harmonics,write_csv
from pathlib import Path
import argparse, time

def rotations(n,shift=0):
    # z-y-z Euler angles. Rightmost and leftmost span 2pi.
    v,w=np.polynomial.legendre.leggauss(n)
    alpha,cb,gamma=np.meshgrid(np.pi*(np.arange(2*n)+.125+shift)/n,v,
                               np.pi*(np.arange(2*n)+.375-shift)/n,indexing='ij')
    weights=np.broadcast_to(w[None,:,None],alpha.shape).ravel()/(8*n*n)
    a,c,g=[x.ravel() for x in (alpha,cb,gamma)]
    ca,sa,cg,sg=np.cos(a),np.sin(a),np.cos(g),np.sin(g)
    s=np.sqrt(1-c*c)
    R=np.array([[ca*c*cg-sa*sg,-ca*c*sg-sa*cg,ca*s],
                [sa*c*cg+ca*sg,-sa*c*sg+ca*cg,sa*s],
                [-s*cg,s*sg,c]])
    assert abs(weights.sum()-1)<1e-12
    return R.transpose(2,0,1),weights

def representation(R,lmax):
    # Recover the action on real harmonics by interpolation on a fixed spherical mesh.
    n=2*lmax+8
    phase=np.arange(n)*np.pi*(np.sqrt(5)-1)
    x=1.-(np.arange(n)+.5)*2/n
    r=np.sqrt(1-x*x)
    points=np.column_stack([r*np.cos(phase),r*np.sin(phase),x])
    f0=harmonics(points,lmax)
    f=harmonics((points@R.transpose(0,2,1)).reshape(-1,3),lmax)
    D=np.zeros((len(R),(lmax+1)**2-4,(lmax+1)**2-4))
    for ell in range(2,lmax+1):
        block=np.linalg.pinv(f0[ell])@f[ell].reshape(len(R),n,2*ell+1)
        assert np.max(np.abs(block@block.transpose(0,2,1)-np.eye(2*ell+1)))<1.e-10
        s=slice(ell**2-4,(ell+1)**2-4)
        D[:,s,s]=block.transpose(0,2,1)
    return D

def experiment(A,B,lmax,N,grids):
    rng=np.random.default_rng(20261230)
    d=len(A)
    el=np.repeat(np.arange(2,lmax+1),np.arange(5,2*lmax+2,2))
    z=rng.normal(size=(N,d))
    samples=np.vstack([z@np.linalg.cholesky(C).T for C in [A,B]])
    ii,jj=np.triu_indices(d)
    parity=(el[ii]-el[jj])%2==0
    ii,jj=ii[parity],jj[parity]
    # Reference scalar terms cancel in posterior odds.
    T=np.ascontiguousarray(samples[:,ii]*samples[:,jj]*np.where(ii==jj,-.5,-1.),dtype=np.float32)
    inverses=[np.linalg.inv(C) for C in [A,B]]
    constants=[-np.log(np.diag(np.linalg.cholesky(C))).sum() for C in [A,B]]
    logit=((samples@(inverses[1]-inverses[0]))*samples).sum(axis=1)/2+constants[0]-constants[1]
    direct=.5+.5*abs(np.tanh(logit/2))
    data=[]
    for n,shift in grids:
        start=time.time()
        R,W=rotations(n,shift)
        ell2mean=np.zeros_like(A)
        logZ=np.full((2,2*N),-np.inf)
        for pos in range(0,len(R),512):
            sel=slice(pos,pos+512)
            D=representation(R[sel],lmax)
            DT=D.transpose(0,2,1)
            mean=D@A@DT
            ell2mean+=np.einsum('ijk,i->jk',mean,W[sel])
            for i,Q in enumerate(inverses):
                Qr=D@Q@DT
                coeff=np.ascontiguousarray(Qr[:,ii,jj].T,dtype=np.float32)
                exponent=(T@coeff).astype(float)+constants[i]+np.log(W[sel])[None,:]
                mx=exponent.max(axis=1)
                logZ[i]=np.logaddexp(logZ[i],mx+np.log(np.exp(exponent-mx[:,None]).sum(axis=1)))
        assert np.max(abs(np.diag(ell2mean)[:5]-np.trace(A[:5,:5])/5))<1e-9
        # Invariant integrand under the exact Haar average. Draw at identity orientation.
        scores=.5+.5*abs(np.tanh(.5*(logZ[0]-logZ[1])))
        mean=(scores[:N]+scores[N:])*.5
        row=[lmax,N,n,shift,len(R),mean.mean(),mean.std(ddof=1)/np.sqrt(N),direct.mean()]
        data.append(row)
        print(*row,'seconds',round(time.time()-start,2),flush=True)
    return data

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('results'))
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    ca,cb=[np.loadtxt(args.out/f'cov_{n}.csv',delimiter=',') for n in ('A','B')]
    runs=[]
    for lmax in ([4,8] if args.full else [4]):
        d=(lmax+1)**2-4
        plan=[(8,0),(12,.25),(18,.2),(24,.37)] if args.full else [(4,0),(8,0)]
        runs.extend(experiment(ca[:d,:d],cb[:d,:d],lmax,8192 if args.full else 1024,plan))
    write_csv(args.out/'orientation.csv','lmax sample_pairs n shift rotations success_mc se_paired known_axes_mc',runs)

