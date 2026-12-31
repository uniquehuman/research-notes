"""Leading-order (homogeneous) potential of the twist-N M-theory de Sitter model of
G. B. De Luca, E. Silverstein, G. Torroba, "A Frontier de Sitter model in M theory",
arXiv:2612.30255v1 (18 Dec 2026).

Independent re-implementation written from the formulas of the paper and of the public
notes in github.com/gbdl/ds-frontier (MIT License, Copyright (c) 2026 G. Bruno De Luca),
generalized so that the discrete data (N, c0, n1, n2, g_eff, tilt, wall) are parameters.
The published model is N=4, c0=-8, n1=n2=2/3, g_eff=79966, tilt=5/6, wall=1.

Units: eleven-dimensional Planck length = 1.
Fields x = (log X, log Y, log U, log V, log F, log W, log Z, dx, dy, dw, beta).

    P(x)        = inner energy density  (= Lambda * ell11^2)
    M4^2        = 2 * Vol7 / (2 pi)^8 ,   Vol7 = X Y U V F W Z / 16
    Lambda/M4^2 = V/M4^4 = P / M4^2
"""
import numpy as np
from scipy.special import gamma, gammaincc, expn

PI = np.pi
Q = (2 * PI) ** 3
NU = 5.5
CAS = 256 * ((2 * PI) ** 8 / 2) * gamma(NU) / (2 * PI ** NU)
NFIELD = 11


class Params:
    """Discrete data of the compactification that enter the homogeneous potential."""

    def __init__(self, N=4.0, c0=-8.0, n1=2 / 3, n2=2 / 3, geff=79966.0, tilt=5 / 6, wall=1.0):
        self.N, self.c0, self.n1, self.n2 = N, c0, n1, n2
        self.geff, self.tilt = geff, tilt
        self.wall = wall  # multiplies the E8-wall magnetic energy (1 in the paper)

    def copy(self, **kw):
        p = Params(self.N, self.c0, self.n1, self.n2, self.geff, self.tilt, self.wall)
        for k, v in kw.items():
            setattr(p, k, v)
        return p

    def as_dict(self):
        return dict(N=self.N, c0=self.c0, n1=self.n1, n2=self.n2, geff=self.geff,
                    tilt=self.tilt, wall=self.wall)


# ----------------------------------------------------------------- tree terms
def tree_terms(x, p):
    """The six classical terms. Accepts complex x (complex-step differentiation).

    0 detuning   (a - ell)^2 / 4          curvature + source flux + OM5 tension square
    1 shear      ell^2 (dx^2+dy^2+dw^2)/4
    2 flux n1    (r1 - ell dw dx)^2 / 4
    3 flux n2    (r2 + ell dw dy)^2 / 4
    4 flux g     (r3 - ell dx dy)^2 / 4
    5 wall       E8-wall magnetic energy
    """
    X, Y, U, V, F, W, Z = np.exp(x[:7])
    dx, dy, dw, b = x[7:]
    a = p.N * F / (X * Y)
    ell = -p.c0 * Q / (U * V * F * Z)
    r1 = Q * p.n1 / (X * V * W * Z)
    r2 = Q * p.n2 / (Y * U * W * Z)
    r3 = Q * (p.geff + 16 * b * b) / (X * Y * F * Z)
    return np.array([
        (a - ell) ** 2 / 4,
        ell ** 2 * (dx * dx + dy * dy + dw * dw) / 4,
        (r1 - ell * dw * dx) ** 2 / 4,
        (r2 + ell * dw * dy) ** 2 / 4,
        (r3 - ell * dx * dy) ** 2 / 4,
        p.wall * 2 * Q / Z * (1 / (3 * (X * U) ** 2) + (4 * b / (X * Y)) ** 2),
    ])


def tree_value_grad(x, p):
    val = tree_terms(x, p).real.sum()
    g = np.zeros(NFIELD)
    h = 1e-30
    for i in range(NFIELD):
        z = x.astype(complex)
        z[i] += 1j * h
        g[i] = tree_terms(z, p).sum().imag / h
    return val, g


# ---------------------------------------------------------------- Casimir sum
def lattice_matrix(U, V, F, W, Z, dw, tilt):
    """Winding lattice in the (u, v, f, w, z) directions; columns = winding numbers."""
    A = np.diag([U, V, F, W, Z]).astype(float)
    A[2, 3] = -tilt * F + dw * W
    return A


def lattice_points(M, r2max, shift):
    """All integer vectors n (+shift) with |M (n+shift)|^2 < r2max."""
    Minv = np.linalg.inv(M)
    lim = np.ceil(np.linalg.norm(Minv, axis=1) * np.sqrt(r2max) + 1).astype(int)
    grids = np.mgrid[tuple(slice(-i, i + 1) for i in lim)].reshape(5, -1) + shift
    y = M @ grids
    keep = np.sum(y * y, axis=0) < r2max
    return grids[:, keep]


class Casimir:
    """Ewald (Mellin split + Poisson resummation) evaluation of

        D = CAS * sum_{n in (Z+1/2)^5} |A n|^(-11)

    and of its gradient with respect to (logU, logV, logF, logW, logZ, dw).
    `cut` is the exponent kept in both sums, `margin` enlarges the point sets so that
    moderate shape changes stay covered, `split_factor` rescales the split point
    (the result must not depend on it; used as a numerical cross-check)."""

    def __init__(self, x, p, cut=42.0, margin=1.6, split_factor=1.0):
        U, V, F, W, Z = np.exp(x[2:7])
        A = lattice_matrix(U, V, F, W, Z, x[9], p.tilt)
        self.scale = abs(np.linalg.det(A)) ** 0.2
        self.split = split_factor * PI / self.scale ** 2
        self.tilt = p.tilt
        self.x_ref = np.array(x[2:7], dtype=float)
        self.direct = lattice_points(A, margin * cut / self.split, 0.5)
        self.dual = lattice_points(np.linalg.inv(A).T, margin * cut * self.split / PI ** 2, 0.0)
        self.phase = 1.0 - 2.0 * (np.abs(self.dual.sum(axis=0)) % 2)

    def stale(self, x, tol=0.12):
        return np.max(np.abs(np.array(x[2:7]) - self.x_ref)) > tol

    def __call__(self, x):
        U, V, F, W, Z = np.exp(x[2:7])
        d = x[9]
        A = lattice_matrix(U, V, F, W, Z, d, self.tilt)
        s = self.split
        # direct (short windings)
        u, v, f, w_, z = A @ self.direct
        r = u * u + v * v + f * f + w_ * w_ + z * z
        hv = np.sum(gamma(NU) * gammaincc(NU, s * r) / r ** NU)
        hd = -gamma(NU + 1) * gammaincc(NU + 1, s * r) / r ** (NU + 1)
        quad = np.array([u * u, v * v, f * (f - d * w_), w_ * w_ + d * w_ * f, z * z, f * w_])
        hg = 2 * quad @ hd
        # dual (Poisson-resummed long windings)
        B = np.linalg.inv(A).T
        u, v, f, w_, z = B @ self.dual
        r = u * u + v * v + f * f + w_ * w_ + z * z
        ww = PI ** 2 / s
        fac = self.phase * PI ** 2.5 * s ** 3 / abs(np.linalg.det(A))
        lv = np.sum(fac * expn(4, ww * r))
        ld = -fac * ww * expn(3, ww * r)
        quad = np.array([-u * u, -v * v, -f * f + d * f * w_, -w_ * (w_ + d * f), -z * z, -f * w_])
        lg = 2 * quad @ ld
        lg[:5] -= lv
        norm = CAS / gamma(NU)
        g = np.zeros(NFIELD)
        g[[2, 3, 4, 5, 6, 9]] = norm * (hg + lg)
        return norm * (hv + lv), g


def casimir_bruteforce(x, p, rmax):
    """Plain truncated winding sum, for cross-checking the Ewald evaluation."""
    U, V, F, W, Z = np.exp(x[2:7])
    A = lattice_matrix(U, V, F, W, Z, x[9], p.tilt)
    pts = lattice_points(A, rmax ** 2, 0.5)
    y = A @ pts
    return CAS * np.sum(np.sum(y * y, axis=0) ** -NU)


# ------------------------------------------------------------- full potential
def vol7(x):
    return np.exp(np.sum(x[:7])) / 16


def m4sq(x):
    """Four-dimensional reduced Planck mass squared, in units ell11 = 1."""
    return 2 * vol7(x) / (2 * PI) ** 8


class Model:
    def __init__(self, p, cas_kwargs=None):
        self.p = p
        self.cas_kwargs = cas_kwargs or {}
        self.cas = None
        self.norm = None  # (D0, sum log L0): fixed units for the Einstein-frame energy

    def _prep(self, x):
        if self.cas is None or self.cas.stale(x):
            self.cas = Casimir(x, self.p, **self.cas_kwargs)
        if self.norm is None:
            self.norm = (self.cas(x)[0], float(np.sum(x[:7])))

    def P(self, x):
        """Inner energy P = tree - Casimir, its gradient, and the Casimir magnitude D."""
        self._prep(x)
        t, tg = tree_value_grad(x, self.p)
        d, dg = self.cas(x)
        return t - d, tg - dg, d

    def E(self, x):
        """Einstein-frame energy in fixed units, E = P * (Vol0/Vol) / D0, and its gradient."""
        Pv, Pg, _ = self.P(x)
        D0, s0 = self.norm
        wgt = np.exp(-(np.sum(x[:7]) - s0)) / D0
        g = Pg.copy()
        g[:7] -= Pv
        return Pv * wgt, g * wgt

    def hessian(self, x, h=2e-5):
        cols = []
        for i in range(NFIELD):
            e = np.zeros(NFIELD)
            e[i] = h
            gp, gm = self.E(x + e)[1], self.E(x - e)[1]
            gpp, gmm = self.E(x + 2 * e)[1], self.E(x - 2 * e)[1]
            cols.append((gmm - 8 * gm + 8 * gp - gpp) / (12 * h))
        H = np.column_stack(cols)
        return (H + H.T) / 2

    def solve(self, x0, tol=1e-11, maxit=60):
        """Damped Newton on grad E = 0 at fixed fluxes. Returns (x, info)."""
        x = np.array(x0, dtype=float)
        self.norm = None
        self._prep(x)
        for _ in range(maxit):
            self._prep(x)
            _, g = self.E(x)
            H = self.hessian(x)
            try:
                step = -np.linalg.solve(H, g)
            except np.linalg.LinAlgError:
                return x, dict(ok=False, why="singular")
            smax = np.max(np.abs(step))
            if smax < tol:
                break
            lam = min(1.0, 0.3 / smax)
            g0 = np.linalg.norm(np.linalg.solve(H, g))
            for _ in range(30):
                xn = x + lam * step
                try:
                    self._prep(xn)
                    gn = self.E(xn)[1]
                    if np.all(np.isfinite(gn)) and \
                            np.linalg.norm(np.linalg.solve(H, gn)) < g0 * (1 - 0.3 * lam) + 1e-300:
                        break
                except Exception:
                    pass
                lam *= 0.5
            else:
                return x, dict(ok=False, why="linesearch")
            x = xn
        else:
            return x, dict(ok=False, why="maxit")
        return x, self.report(x)

    def report(self, x):
        """Energy, Casimir scale and Hessian spectrum at x, normalized at x itself:
        eigenvalues are those of d^2 (V_E / D) / d(field)^2 with D the local Casimir magnitude."""
        self.norm = None
        self._prep(x)
        Pv, _, D = self.P(x)
        ev = np.linalg.eigvalsh(self.hessian(x))
        return dict(ok=True, P=float(Pv), D=float(D), lam=float(Pv / m4sq(x)), frac=float(Pv / D),
                    hess_min=float(ev[0]), eig=[float(v) for v in ev],
                    grad=float(np.max(np.abs(self.E(x)[1]))), M4=float(np.sqrt(m4sq(x))))


# Published homogeneous minimum (start point for all continuations)
X_REF = np.r_[np.log([1682355.2936756865, 8276.3738941395914, 185.30660754905648,
                      122.61728548233967, 1243.521754460982, 93.236835855715768,
                      196.4917727180146]),
              [8.8304700404312707e-08, 9.9463087211663163e-06, -0.00060395278105513359, 0.0]]
