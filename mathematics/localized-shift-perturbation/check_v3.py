#!/usr/bin/env python3
"""Reproducible matrix and quadrature checks for sharp_localization_v3.pdf.

Requires Python 3 and NumPy. Run python3 check_v3.py. No external files.
Truncated spectral factors are normalized. The free shift is made cyclic far
beyond the active sites. The exact proofs do not rely on finite truncation.
"""
import math
import os

# Small dense products are normally faster with a single BLAS thread.
for key in ("VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ.setdefault(key,"1")
import numpy as np

if not __debug__:
    raise RuntimeError("Run without -O so numerical checks are enabled.")


def check_simple_tail(q):
    """Section 5.1 by independent real integrals, without extracting tiny coefficients.
    Write the binomial coefficients (3.7) in (3.6) as beta integrals, then sum 1/v.
    For real x, compute log v(q*x) from the Poisson integral of (log W)/2.
    """
    def evaluate(count, grid):
        angles = 2*np.pi*(np.arange(grid)+0.5)/grid
        log_mod = 0.5*np.log(np.sqrt(1-q*np.exp(1j*angles)).real)
        def outer(t):
            u = np.asarray(t)[..., None]
            kernel = (1-u*u)/(1-2*u*np.cos(angles)+u*u)
            return np.exp(np.mean(log_mod*kernel,axis=-1))
        # Substitute x=exp(-y^2/n) and integrate over 0<=y<=10.
        y = 10*(np.arange(count)+0.5)/count
        vals = []
        for n in (10,100,1000,10000):
            t = y*y/n
            integrand = (y*np.exp(-y*y+t/2)*np.sqrt(-n*np.expm1(-t))
                         /(np.pi*outer(q*np.exp(-t))))
            vals.append(10*np.mean(integrand))
        vals.append(1/(4*np.sqrt(np.pi)*outer(q)))
        return np.array(vals)
    sample = evaluate(256,256)
    fine = evaluate(512,512)
    assert np.max(np.abs(fine-sample)) < 2e-13
    expected = np.array([0.172549,0.170940,0.170880,0.170876,0.170875])
    assert np.max(np.abs(fine-expected)) < 5e-7
    print('Section 5.1, four scaled terms and limit:', np.round(fine,10))


def factor(g, length, grid=4096, boundary=False):
    """A one-sided vector with |v(e^it)|^2 = Re g(e^-it), up to truncation."""
    t = 2*np.pi*np.arange(grid)/grid
    z = np.exp(-1j*t)
    weight = g(z).real
    if boundary:
        # g(z) = exp(pi*z/2). Remove |1+w^2|^2 before taking the log.
        # The remaining quotient is strictly positive even at w = +/-i.
        y = abs(np.sin(t))
        weight = (np.exp(np.pi*np.cos(t)/2) * np.pi/8
                  * np.sinc((1-y)/2)/(1+y))
    assert min(weight) > 0
    ell = np.fft.fft(np.log(weight))/grid
    c = np.zeros(length, dtype=complex)
    c[0] = np.exp(ell[0]/2)
    for k in range(1, length):
        j = np.arange(1, k+1)
        c[k] = np.dot(j*ell[j], c[k-j])/k
    if boundary:
        c[2:] += c[:-2].copy()
    return c/np.linalg.norm(c)


def omega_on_finite(f, v):
    """Compute Omega f by actual steps A1^m S^-m, without evaluating the formula for the limiting operator.
    f has support in 0..m. The telescoping differences for larger m are zero.
    The extra storage prevents a cyclic shift from contaminating the calculation.
    """
    m = len(f)-1
    n = m+len(v)+2
    source = np.pad(f, (0,n-len(f)))
    vpad = np.pad(v, (0,n-len(v)))
    x = np.roll(source, -m)
    for _ in range(m):
        x = np.roll(x-2*vpad*np.vdot(vpad,x),1)
    assert np.linalg.norm(x[m+len(v):]) < 1e-12
    assert abs(np.linalg.norm(x)-np.linalg.norm(f)) < 1e-12
    return x[:m+len(v)]


def factors_after_stacking(base, v, count):
    """For S times a product of reflections, one step prepends v and maps
    each old direction to Omega times that direction (Lemma 7.3)."""
    factors = list(base)
    for _ in range(count):
        factors = [v] + [omega_on_finite(f, v) for f in factors]
    return factors


def matrix_det(a):
    """Gaussian elimination with partial pivoting for I-zU, |z|<1."""
    m = a.copy()
    sign = 1
    for j in range(len(m)-1):
        pivot = j + int(np.argmax(np.abs(m[j:,j])))
        if pivot != j:
            m[[pivot,j]] = m[[j,pivot]]
            sign = -sign
        assert abs(m[j,j]) > 1e-12
        multipliers = m[j+1:,j]/m[j,j]
        m[j+1:,j+1:] -= np.outer(multipliers,m[j,j+1:])
    value = sign*np.prod(m.diagonal())
    assert np.isfinite(value) and abs(value)>1e-10
    return value


def compare(name, vectors, target_trace, determinant, expected_rank, powers=24, copies=1):
    """Direct traces of powers of S R1 ... Rk and its conjugate, plus determinants."""
    active = max(len(v) for v in vectors)
    n = active + powers + 7
    eye = np.eye(n, dtype=complex)
    step = np.roll(eye,1,axis=0)
    a = step.copy()
    for v in vectors:
        u = np.pad(v, (0,n-len(v)))
        a -= 2*np.outer(a@u, u.conj())
    assert np.linalg.norm(a.conj().T@a-eye,ord=np.inf) < 3e-12
    sv = np.linalg.svd(a-step,compute_uv=False)
    rank = 2*copies*int(np.sum(sv>1e-9))
    assert rank == expected_rank, (name,rank,sv[:6])
    trace_error = 0.0
    ak = eye
    for m in range(1,powers+1):
        ak = ak@a
        # The cyclic free shift has zero trace through these powers.
        error = abs(2*copies*np.trace(ak).real-target_trace(m))
        assert np.isfinite(error)
        trace_error = max(trace_error,error)
    det_error = 0.0
    for z in (.18+.31j,-.27+.25j,.35-.11j):
        da = matrix_det(eye-z*a)
        db = matrix_det(eye-z*step)
        dc = matrix_det(eye-z*a.conj())
        assert abs(db - (1-z**n)) < 1e-11
        error = abs((da*dc/(db*db))**copies-determinant(z))
        assert np.isfinite(error)
        det_error = max(det_error,error)
    print(f'{name:26} d={2*copies:2d}  rank={rank:2d}  size/channel={n:3d}  '
          f'max trace err={trace_error:.3e}  max det err={det_error:.3e}')
    assert max(trace_error,det_error)<2e-10
    return trace_error,det_error


def move_tail(v,a):
    """Multiply by (1-a*w)/(1-a/w) on the unit circle.
    Return coordinates -(length-1)..length, rounded to the finite interval.
    The backwards recurrence is u_n = y_n + a*u_(n+1).
    """
    length = len(v)
    y = np.convolve(v,[1,-a])
    result = np.zeros(2*length,dtype=complex)
    result[length-1:] = y
    for j in range(len(result)-2,-1,-1):
        result[j] += a*result[j+1]
    assert abs(np.linalg.norm(result)-1) < 1e-11
    return result/np.linalg.norm(result)


def inverse_powers(length):
    """Section 9. Use direct sums of identical pairs through 'copies'."""
    data = []
    a = .25
    # In the first row the spatial rate may be any fixed beta below log(4).
    for label,lam,copies,move in [
        ("pole 8, below limit",8,1,False),
        ("pole 8, two-sided",8,2,True),
        ("pole 8, one-sided",8,4,False),
        ("power 9/2, two-sided",4.5,2,True),
        ("power 9/2, one-sided",4.5,3,False)]:
        mu = lam/(2*copies)
        v = factor(lambda z: (1-a*z)**(-mu),length)
        u = move_tail(v,a) if move else v
        # The conjugate channels use the same coordinate system. Translating
        # the entire system to start at zero preserves its determinant.
        data.append(compare(label,[u],lambda k:-lam*a**k,
                            lambda z:(1-a*z)**(-lam),2*copies,copies=copies))

    # Here T > pi even though only one pair of channels is required.
    # An explicit split is F=exp(z), G=(1-.8*z)^(-2)*exp(-z).
    # F is applied to the positive part of the previously two-sided vector.
    a=.8
    width = 3*length
    g = factor(lambda z:(1-a*z)**(-2)*np.exp(-z),width)
    u = move_tail(g,a)
    f = factor(np.exp,length)
    left = width-1
    mapped = np.concatenate((u[:left],omega_on_finite(u[left:],f)))
    assert np.linalg.norm(mapped[:left+1]-u[:left+1]) < 1e-12
    data.append(compare("pole 4, extra phase",[np.pad(f,(left,0)),mapped],
                        lambda k:-4*a**k,lambda z:(1-a*z)**(-4),4))
    return np.max(data,axis=0)



def run(length):
    print(f'Base factor length = {length}, slow a=0.8 factor length = {3*length}')
    # Complex single reflection and its conjugate for the first example in Section 8.3.
    def g(z):
        return (1-0.5j*z)*np.sqrt(1-z/3)*np.exp(z/2)
    def mixed_trace(m):
        return (0.5j)**m+(-0.5j)**m+(1/3)**m-(m==1)
    mixed = factor(g,length)
    mistakes = []
    mistakes.append(compare('mixed polynomial and exp', [mixed], mixed_trace,
                            lambda z:(1+z*z/4)*(1-z/3)*np.exp(z),2))
    # Borderline phase: F = exp(pi*z/2) touches the imaginary axis.
    v = factor(lambda z:np.exp(np.pi*z/2),length,boundary=True)
    mistakes.append(compare('phase boundary exp(pi*z)', [v], lambda m:-np.pi*(m==1),
                            lambda z:np.exp(np.pi*z),2))
    # Two uses of the same wave operator.
    f = factor(np.exp,length)
    vectors = factors_after_stacking([],f,2)
    mistakes.append(compare('two layers exp(4z)', vectors, lambda m:-4*(m==1),
                            lambda z:np.exp(4*z),4))
    # Both critical zeros +2 and -2, orders 3 and 5, followed by three layers.
    # The polynomial P is the sum of the Taylor phase corrections up to degree 3.
    def p(z):
        return -.5*z+.5*z**2-z**3/24
    def h(z):
        return (1-z/2)**1.5*(1+z/2)**2.5*np.exp(p(z))
    def positive(z):
        return np.exp((4*z-2*p(z))/6)
    def high_trace(m):
        return 3*(.5**m)+5*((-.5)**m)-4*(m==1)
    g0 = factor(h,length)
    w = factor(positive,length)
    vectors = factors_after_stacking([g0],w,3)
    mistakes.append(compare('orders 3, 5 + three layers', vectors, high_trace,
                            lambda z:(1-z/2)**3*(1+z/2)**5*np.exp(4*z),8))
    # The same stress case with the two factors from Section 8.3.
    # After doubling, the first direction and one layer give the minimum rank.
    def reduced(z):
        return (1-z/2)**1.5*(1+z/2)**2.5*np.exp(z/2)
    gx = factor(reduced,length)
    fx = factor(lambda z: np.exp(1.5*z),length)
    vectors = factors_after_stacking([gx],fx,1)
    mistakes.append(compare('orders 3, 5 + one layer', vectors, high_trace,
                            lambda z:(1-z/2)**3*(1+z/2)**5*np.exp(4*z),4))
    mistakes.append(inverse_powers(length))
    return np.max(mistakes,axis=0)


def check_figure_3():
    """Compare the explicit Laurent coefficients with samples on the circle."""
    a = 0.25
    c = (1 + math.sqrt(1-2*a*a))/2
    p = (c, -a, 1-c)
    points = 4096
    w = np.exp(2j*np.pi*np.arange(points)/points)
    poly = c - a*w + (1-c)*w*w
    v = poly/(1-a*w)**2
    u = poly/((1-a*w)*(1-a/w))
    weight = ((1-a*w)**(-2)).real
    assert np.max(abs(abs(v)**2-weight)) < 1e-13
    assert np.max(abs(abs(u)**2-weight)) < 1e-13
    cv, cu = np.fft.fft(v)/points, np.fft.fft(u)/points
    differences = []
    for n in range(-6,7):
        vn = sum(t*(n-j+1)*a**(n-j) for j,t in enumerate(p) if j<=n)
        un = sum(t*a**abs(n-j) for j,t in enumerate(p))/(1-a*a)
        differences += [abs(cv[n]-vn),abs(cu[n]-un)]
    assert max(differences) < 1e-13
    print(f'Figure 9.1, 26 coefficients, max absolute error = {max(differences):.3e}')


if __name__ == '__main__':
    check_figure_3()
    errors = np.array([run(n) for n in (48,72)])
    q = 1/math.sqrt(2)
    check_simple_tail(q)
    m = 101
    first = (2*m*math.comb(2*m,m)*q**m)/(4**m*(2*m-1))
    print('Section 10.3, first omitted absolute error:', first)
    print('Relative error:', first/q**m)
    assert abs(first-3.54e-17) < 0.005e-17 and round(100*first/q**m,2) == 5.63
    print('Overall maxima (trace and determinant):',errors.max(axis=0))
    print('All checks passed.')
