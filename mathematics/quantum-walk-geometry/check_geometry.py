"""Numerical and exact checks for Geometry, channels, and range. Standard Python 3."""
import cmath
from decimal import Decimal as D, getcontext
from fractions import Fraction as Q
import math
getcontext().prec = 86
Z, O = D(0), D(1)
M, SIZE = 32, 80

def moments_from_root(p):
    # Re F on the unit circle. Coefficients of F are twice the moments after m=0.
    mu = [O] + [Z] * SIZE
    if p == 5:
        mu[1] = -O / D(5).sqrt() / 2
    else:
        coeff = O
        for k in range(1, SIZE // 2 + 1):
            coeff *= (2*k-3) / D(2*k*7)
            mu[2*k] = coeff / 2
    return mu

def schur_from_moments(mu):
    # Monic Szego recurrence, real and symmetric data.
    phi, alpha = [O], []
    for n in range(SIZE - 1):
        a = (sum(x * mu[j+1] for j,x in enumerate(phi)) /
             sum(x * mu[n-j] for j,x in enumerate(phi)))
        assert abs(a) < 1
        alpha.append(a)
        phi = [x-a*y for x,y in zip([Z] + phi, phi[::-1]+[Z])]
    return alpha

def polynomial_prefix():
    # Reverse the monic recurrence for Phi_4(w)=(w-4/5)^4.
    phi = [D(math.comb(4,k)) * (-D('0.8'))**(4-k) for k in range(5)]
    backward = []
    for n in range(4,0,-1):
        a = -phi[0]
        assert abs(a) < 1
        backward.append(a)
        phi = [(phi[j]+a*phi[n-j])/(O-a*a) for j in range(1,n+1)]
    return backward[::-1] + [Z]*(SIZE-5)

def ident():
    return [[O if i==j else Z for j in range(SIZE)] for i in range(SIZE)]

def walk(alpha):
    # A finite unitary with a reflecting boundary far beyond every relevant path.
    c = ident()
    for parity in [1,0]:
        for i in range(parity, SIZE-1, 2):
            a = alpha[i]
            b = (O-a*a).sqrt()
            x, y = c[i], c[i+1]
            c[i] = [a*v+b*w for v,w in zip(x,y)]
            c[i+1] = [b*v-a*w for v,w in zip(x,y)]
    return c

def check_unitary(c):
    assert all(abs(i-j)<=2 and abs(i//2-j//2)<=1 for i,row in enumerate(c)
               for j,v in enumerate(row) if v)
    err = max(abs(sum(v*w for v,w in zip(c[i],c[j])) - int(i==j))
              for i in range(SIZE) for j in range(max(0,i-4),i+1))
    assert err < D('1e-80')
    return err

def traces(c):
    # Sparse columns of c^m are accumulated as rows of a dense array.
    rows = [[(j,x) for j,x in enumerate(row) if x] for row in c]
    result = []
    power = ident()
    for m in range(1,M+1):
        new = [[Z]*SIZE for _ in rows]
        for i,row in enumerate(rows):
            for j,x in row:
                for k,v in enumerate(power[j]):
                    if v:
                        new[i][k] += x*v
        power = new
        result.append(sum(power[i][i] for i in range(SIZE)))
    return result

def pair(a,b):
    unitarity = max(check_unitary(a),check_unitary(b))
    print('  Max row orthogonality error = %.3e'%float(unitarity))
    return [2*(x-y) for x,y in zip(traces(a),traces(b))]

def test_cmv():
    print('CMV tests. Decimal precision %d, size %d, powers 1 through %d.'
          %(getcontext().prec,SIZE,M))
    for p in (5,7):
        print('D_%d'%p)
        mu = moments_from_root(p)
        alpha = schur_from_moments(mu)
        b = walk(alpha)
        a = [row[:] for row in b]
        for row in a:
            row[0] = -row[0]
        diff = pair(a,b)
        target = [(2 / D(5).sqrt()**m if p==5 else
                   (Z if m%2 else 2 / D(7)**(m//2))) for m in range(1,M+1)]
        err = max(abs(x-y) for x,y in zip(diff,target))
        print('  First six real coefficients:', ' '.join('%.9f'%float(x) for x in alpha[:6]))
        print('  Max absolute trace error = %.3e'%float(err))
        assert err < D('1e-80')
    print('D_mix=(1-4z/5)^8 (1-z^2/7)')
    extra = pair(walk(polynomial_prefix()), walk([Z]*(SIZE-1)))
    err = max(abs(x+y-z-8*D('0.8')**m)
              for m,(x,y,z) in enumerate(zip(diff,extra,target),1))
    print('  Max absolute trace error = %.3e'%float(err))
    assert err < D('1e-80')

def fft(x):
    if len(x)==1:
        return x
    a,b = fft(x[::2]),fft(x[1::2])
    t=[cmath.exp(-2j*math.pi*k/len(x))*v for k,v in enumerate(b)]
    return [u+v for u,v in zip(a,t)] + [u-v for u,v in zip(a,t)]

def one_channel(p,n):
    t = [2*math.pi*k/n for k in range(n)]
    z = [cmath.exp(1j*x) for x in t]
    psi = [2*cmath.log(1-w/math.sqrt(5)).imag if p==5
           else cmath.log(1-w*w/7).imag for w in z]
    phase = [max(0,x) for x in psi]
    a = sum(phase)/n
    q = fft(phase)
    # Discrete Schwarz integral with the real Nyquist coefficient left intact.
    u = [q[0]] + [2*v for v in q[1:n//2]] + [q[n//2]] + [0]*(n//2-1)
    K = [v.conjugate()/n for v in fft([w.conjugate() for w in u])]
    W = [math.exp(-v.imag)*math.sin(f)/math.sin(a) for v,f in zip(K,phase)]
    mom = [s/n for s in fft(W)]
    lam = cmath.exp(-2j*a)
    g = [1]+[(1-lam)*mom[k] for k in range(1,17)]
    Dn = [sum(g[j]*g[k-j].conjugate() for j in range(k+1)) for k in range(17)]
    exact = ([1,-2/math.sqrt(5),1/5] if p==5 else [1,0,-1/7])+[0]*14
    error = max(abs(x-y) for x,y in zip(Dn,exact))
    return abs(mom[0]-1),error

def finite_data():
    # Coefficients of -z(log D)' with exact rational arithmetic.
    def cm(poly):
        c = [Q(0)]
        for m in range(1,103):
            c.append(-m*poly.get(m,Q(0)) -
                     sum(poly.get(j,Q(0))*c[m-j] for j in range(1,m)))
        return c
    true = cm({2:-Q(1,7)})
    finite = cm({2:-Q(1,7),102:Q(1,7**51)})
    assert true[:102]==finite[:102] and finite[102]==-50*true[102]
    print('Finite data. First mismatch m=102, ratio =',finite[102]/true[102])

if __name__=='__main__':
    test_cmv()
    print('One-channel spectral quadrature. Mass error and max coefficient error, orders 0 to 16.')
    for prime in (5,7):
        for size in (2048,8192,32768):
            a,b = one_channel(prime,size)
            print('  p=%d  n=%5d  %.4e  %.4e'%(prime,size,a,b))
        assert max(a,b)<1e-14
    finite_data()
    print('Checks passed.')
