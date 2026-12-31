"""Independent finite-sum checks of the shape and scale derivatives in the note."""
import itertools
from pathlib import Path
import math
import argparse
import numpy as np
from relic import write_csv

def labels(N):
    return np.array([v for v in itertools.product(range(-N,N+1),repeat=3)
                     if v>(0,0,0) and math.gcd(*v)==1],float)
def F(r,c):
    b=np.sqrt(c/r**3)
    erfs=np.array([math.erf(x) for x in b])
    return np.sum(.5*np.sqrt(np.pi)*erfs-b*np.exp(-b*b))/c**1.5
def check(N,shear=.4,c=1.):
    basis=np.array([[1.,0.,0.],[0.,1.,0.],[0.,shear,1.]])
    vec=labels(N)@basis
    r=np.linalg.norm(vec,axis=1)
    w=r**(-4.5)*np.exp(-c/r**3)
    # Symmetric traceless shear with (2,3) and (3,2) entries equal to one.
    U=vec/r[:,None]
    g=w.sum()*np.eye(3)-3*(U.T@(w[:,None]*U))
    q=c*w.sum()
    h=1.e-4
    def val(t):
        m,n=math.cosh(t),math.sinh(t)
        J=np.array([[1.,0.,0.],[0.,m,n],[0.,n,m]])
        return F(np.linalg.norm(vec@J,axis=1),c)
    diff=lambda f:(f(-2*h)-8*f(-h)+8*f(h)-f(2*h))/(12*h)
    grad=diff(val)
    qnum=np.sqrt(c)*diff(lambda s:(c+s)**1.5*F(r,c+s))
    assert abs(q-qnum)<1.e-7 and abs(grad-2*g[1,2])<1.e-7
    if shear==0: assert np.max(abs(g))<1.e-10
    return [N,shear,c,q,qnum,2*g[1,2],grad,np.linalg.norm(g)]
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',type=Path,default=Path('results'))
    out=p.parse_args().out
    out.mkdir(exist_ok=True,parents=True)
    data=[check(n,t) for t in (0.,.4) for n in (4,8,12,16,24)]
    write_csv(out/'gradient.csv','box shear C Q direct_scale_difference twice_T23 shape_difference norm_T',data)
    for row in data: print(*row)

