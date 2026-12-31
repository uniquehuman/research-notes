"""Zero-energy ("critical") vacua and continuation along families of discrete data.

critical(p, x0, g0) solves the 12 equations  grad E(x; g) = 0,  E(x; g) = 0  for the 11 fields
and the real flux g_eff: the Minkowski point that separates AdS (below) from dS (above).
Just above it Lambda grows linearly with g_eff, so the allowed flux values nearest to g*
give the smallest positive vacuum energies of that family."""
import numpy as np
from dsmodel import Model, Q, m4sq


def dP_dg(x, p):
    """Envelope-theorem slope dP_min/dg_eff (fields fixed)."""
    X, Y, U, V, F, W, Z = np.exp(x[:7])
    k = Q / (X * Y * F * Z)
    r3 = k * (p.geff + 16 * x[10] ** 2) - (-p.c0 * Q / (U * V * F * Z)) * x[7] * x[8]
    return r3 * k / 2


def step8(x, p):
    """Change of Lambda/M4^2 when g_eff increases by 8, near the critical point."""
    return 8 * dP_dg(x, p) / m4sq(x)


def critical(p, x0, g0, tol=1e-11, maxit=40):
    """Damped Newton for (x, g). Returns (x, g, hessian_eigenvalues) or None."""
    x = np.array(x0, float)
    g = float(g0)
    m = Model(p.copy(geff=g))
    m._prep(x)

    def resid(x, g):
        m.p = p.copy(geff=g)
        m._prep(x)
        E, gE = m.E(x)
        return np.r_[gE, E]

    for _ in range(maxit):
        r = resid(x, g)
        H = m.hessian(x)
        dg = max(abs(g) * 1e-6, 1e-3)
        rg = (resid(x, g + dg) - resid(x, g - dg)) / (2 * dg)
        m.p = p.copy(geff=g)
        J = np.zeros((12, 12))
        J[:11, :11] = H
        J[:11, 11] = rg[:11]
        J[11, :11] = r[:11]
        J[11, 11] = rg[11]
        sc = np.ones(12)
        sc[11] = abs(g)
        Js = J * sc[None, :]
        try:
            step = -np.linalg.solve(Js, r) * sc
        except np.linalg.LinAlgError:
            return None
        smax = max(np.max(np.abs(step[:11])), abs(step[11]) / abs(g))
        if smax < tol:
            break
        lam = min(1.0, 0.25 / smax)
        n0 = np.linalg.norm(np.linalg.solve(Js, r))
        ok = False
        for _ in range(40):
            xn, gn = x + lam * step[:11], g + lam * step[11]
            try:
                rn = resid(xn, gn)
                if np.all(np.isfinite(rn)) and np.linalg.norm(np.linalg.solve(Js, rn)) < n0 * (1 - 0.2 * lam):
                    ok = True
                    break
            except Exception:
                pass
            lam *= 0.5
        if not ok:
            return None
        x, g = xn, gn
    else:
        return None
    mm = Model(p.copy(geff=g))
    info = mm.report(x)
    return x, g, np.array(info["eig"])


def rescale(x, g, s=1.0, t=1.0, w=1.0):
    """Leading-order prediction of a critical point when N -> s N (with c0 -> c0/s),
    n2 -> t n2 and the wall coefficient -> w * wall.  With kappa = t sqrt(w) / s^2:
    small lengths ~ kappa^(-2/3), X ~ w^(1/4) s lam^(13/4) / sqrt(t), Y ~ s lam^(7/4) sqrt(t) / w^(1/4),
    shears ~ s^2 / lam^3, g* ~ s^4 / (t sqrt(w))."""
    lam = (t * np.sqrt(w) / (s * s)) ** (-2 / 3)
    x = np.array(x, float).copy()
    x[2:7] += np.log(lam)
    x[0] += np.log(w ** 0.25 * s * lam ** 3.25 / np.sqrt(t))
    x[1] += np.log(s * lam ** 1.75 * np.sqrt(t) / w ** 0.25)
    x[7:10] *= s * s / lam ** 3
    return x, g * s ** 4 / (t * np.sqrt(w))


def track(make, t0, t1, x, g, depth=0, max_depth=10):
    """Carry a critical point from make(t0) to make(t1); halves the step on failure.
    `make(t)` returns the Params at family parameter t."""
    res = critical(make(t1), x, g)
    if res is not None and res[2][0] > 0:
        return res
    if depth >= max_depth:
        raise RuntimeError("continuation failed between t=%r and t=%r" % (t0, t1))
    tm = 0.5 * (t0 + t1)
    xm, gm, _ = track(make, t0, tm, x, g, depth + 1, max_depth)
    return track(make, tm, t1, xm, gm, depth + 1, max_depth)


def ds_point(p, xc, g):
    """Minimum at the flux value g, starting from a nearby critical point xc."""
    m = Model(p.copy(geff=g))
    return m.solve(xc)
