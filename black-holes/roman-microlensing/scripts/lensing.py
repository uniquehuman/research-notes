#!/usr/bin/env python3
"""Point-lens microlensing pieces for the Roman GBTDS forecast (written 11 Dec 2026).

* A_ps(u)            point-source point-lens magnification
* A_fs(u, rho)       uniform-disk (finite) source, by the 1D integral over circles centred on the lens:
                     A_fs = (1 / (pi rho^2)) int_0^inf A_ps(r) L(r) dr, with L(r) the length of the circle of radius r
                     inside the source disk (2 pi r if the circle lies inside it).  A_ps(r) ~ 1/r at small r, so
                     A_ps(r) L(r) is finite at r -> 0; the integral is done on a graded grid per (u, rho).
* FSTable            bilinear table of log(A_fs - 1) on (log rho, log u) for fast vectorised use.
* u_threshold        u at which A_fs(u, rho) - 1 falls to a given excess (A_fs is monotonic in u for a uniform disk).
* wave_factor(w)     maximal magnification of a point source in wave optics at y = 0: pi w / (1 - exp(-pi w))
                     (Nakamura & Deguchi 1999), w = 4 G M omega / c^3 = 2 pi R_S' / lambda with R_S' = 4 G M / c^2.

Checks (run this file): A_fs(0, rho) = sqrt(1 + 4/rho^2); A_fs -> A_ps for rho -> 0; A_fs - 1 -> 2/rho^2 for u < rho,
rho >> 1 (Gould 1994 / Witt & Mao 1994 limits).
"""
import numpy as np

def A_ps(u):
    u = np.asarray(u, dtype=float)
    return (u * u + 2.0) / (u * np.sqrt(u * u + 4.0))

def _arc_inside(r, u, rho):
    """length of the circle |x| = r inside the disk |x - u| <= rho"""
    r = np.asarray(r, dtype=float)
    out = np.zeros_like(r)
    full = r <= rho - u                                    # circle entirely inside the disk (needs u < rho)
    out[full] = 2 * np.pi * r[full]
    part = (r > abs(u - rho)) & (r < u + rho)
    if u > 0:
        c = (r[part] ** 2 + u * u - rho * rho) / (2 * r[part] * u)
        out[part] = 2 * r[part] * np.arccos(np.clip(c, -1.0, 1.0))
    return out

def A_fs(u, rho, n=4000):
    """uniform-disk magnification; scalar u, rho"""
    u = float(u); rho = float(rho)
    if rho <= 0:
        return float(A_ps(max(u, 1e-12)))
    lo = abs(u - rho); hi = u + rho                     # partial circles only; full ones below
    # graded grid: dense near the kinks at |u - rho| and u + rho and near r = 0
    s = np.linspace(0, 1, n)
    r = lo + (hi - lo) * (0.5 - 0.5 * np.cos(np.pi * s))
    if u < rho:                                           # inner full circles 0 < r < rho - u: integrand A_ps(r) 2 pi r
        r0 = (rho - u) * (0.5 - 0.5 * np.cos(np.pi * np.linspace(0, 1, n)))
        r0 = r0[1:]
        inner = np.trapezoid(A_ps(r0) * 2 * np.pi * r0, r0) + 2 * np.pi * r0[0] * 1.0   # A_ps r -> 1 as r -> 0
    else:
        inner = 0.0
    rr = r[(r > 0)]
    f = A_ps(rr) * _arc_inside(rr, u, rho)
    return (inner + np.trapezoid(f, rr)) / (np.pi * rho * rho)

class FSTable:
    """log(A_fs - 1) on a (log10 rho, log10 u) grid; point-source limit used for rho < RHO_MIN"""
    RHO_MIN, RHO_MAX = 1e-3, 3e3
    def __init__(self, nrho=121, nu=241, path=None):
        import os
        if path and os.path.exists(path):
            z = np.load(path); self.lr, self.lu, self.T = z["lr"], z["lu"], z["T"]; return
        self.lr = np.linspace(np.log10(self.RHO_MIN), np.log10(self.RHO_MAX), nrho)
        self.lu = np.linspace(-4.0, 4.0, nu)
        T = np.empty((nrho, nu))
        for i, l in enumerate(self.lr):
            rho = 10 ** l
            for j, m in enumerate(self.lu):
                u = 10 ** m
                if u > rho + 60 and u > 30 * max(rho, 1.0):          # far outside: point source to 1e-4 relative
                    T[i, j] = np.log(A_ps(u) - 1.0)
                else:
                    T[i, j] = np.log(max(A_fs(u, rho) - 1.0, 1e-300))
        self.T = T
        if path:
            np.savez(path, lr=self.lr, lu=self.lu, T=T)

    def excess(self, u, rho):
        """A - 1 for arrays u, rho (broadcast)"""
        u, rho = np.broadcast_arrays(np.asarray(u, float), np.asarray(rho, float))
        lu = np.log10(np.clip(u, 1e-4, 1e4)); lr = np.log10(np.clip(rho, self.RHO_MIN, self.RHO_MAX))
        fi = (lr - self.lr[0]) / (self.lr[1] - self.lr[0]); fj = (lu - self.lu[0]) / (self.lu[1] - self.lu[0])
        i = np.clip(fi.astype(int), 0, self.lr.size - 2); j = np.clip(fj.astype(int), 0, self.lu.size - 2)
        a = fi - i; b = fj - j
        z = ((1 - a) * (1 - b) * self.T[i, j] + a * (1 - b) * self.T[i + 1, j] + (1 - a) * b * self.T[i, j + 1] + a * b * self.T[i + 1, j + 1])
        out = np.exp(z)
        small = rho < self.RHO_MIN                                    # point source
        if np.any(small):
            out = np.where(small, A_ps(np.maximum(u, 1e-12)) - 1.0, out)
        return out

def wave_factor(w):
    """maximal point-source magnification in wave optics (y = 0): pi w / (1 - exp(-pi w)); -> 1 for w -> 0"""
    w = np.asarray(w, float)
    x = np.pi * np.maximum(w, 1e-12)
    return x / (-np.expm1(-x))

if __name__ == "__main__":
    for rho in (0.01, 0.1, 1.0, 10.0, 100.0):
        a0 = A_fs(0.0, rho); ex = np.sqrt(1 + 4 / rho ** 2)
        print(f"rho = {rho:g}: A_fs(0) = {a0:.6f}, exact {ex:.6f}, rel err {a0 / ex - 1:.1e}")
    for u in (0.1, 0.5, 1.0, 3.0):
        print(f"u = {u}: A_fs(u, 1e-3) = {A_fs(u, 1e-3):.6f}, A_ps = {A_ps(u):.6f}")
    print("rho = 30, u = 10: A-1 =", A_fs(10, 30) - 1, " 2/rho^2 =", 2 / 900)
    print("u = rho = 1 (limb crossing): A =", A_fs(1.0, 1.0), "(Witt-Mao: 1.7258? check)")
