"""Spherical Einstein--massless-scalar collapse on outgoing null cones.

Real general relativity, but with matter and in spherical symmetry: this is the
Christodoulou formulation in Bondi coordinates, integrated with the algorithm
of Garfinkle (Phys. Rev. D 51, 5558 (1995)).  It is used here to calibrate the
zero-point width of the Choptuik threshold from data on a null cone.  It is NOT
a test of the vacuum null-cone quantization (Birkhoff: no gravitons at l = 0).

Units G = c = 1.  Metric and field (R_ab = 8 pi d_a phi d_b phi):

    ds^2 = - g gbar du^2 - 2 g du dr + r^2 dOmega^2,
    h    = d(r phi)/dr,           phi = hbar := (1/r) int_0^r h dr,
    g    = exp( 4 pi int_0^r (h - hbar)^2 / r dr ),
    gbar = (1/r) int_0^r g dr,    2m/r = 1 - gbar/g,
    along ingoing rays  dr/du = -gbar/2 :   dh/du = (g - gbar)(h - hbar)/(2 r).

u is proper time at the regular centre.  The free data on a cone u = const are
the single function h(r); its null symplectic form is 4 pi int dr d(dchi/dr) ^
d(chi), chi = r phi.  Grid points are ingoing rays; a point is dropped when it
reaches the centre.  Garfinkle re-interpolates onto a uniform grid whenever
half of the points are gone, which resolves the shrinking self-similar region
only if the outermost ray is tuned to the past light cone of the accumulation
point.  Here the re-interpolation is onto r_j = r_c sinh(s j/n) with r_c tied to
the current size of the strong-field core through a smooth functional of the
state (core_scale: a ratio of integrals of (2m/r)^2), so the core keeps a fixed
number of points for any outer margin, the threshold of a perturbed family can
be found with the same grid rule, and diagnostics are smooth in the initial data.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import CubicSpline

FOURPI = 4.0 * np.pi


def cone_fields(r, h):
    """Solve the hypersurface equations on one cone.

    Returns (hbar, g, gbar, h0, h1) with h ~ h0 + h1 r the expansion at the centre.
    """
    dr = np.diff(r)
    h1 = (h[1] - h[0]) / dr[0]
    h0 = h[0] - h1 * r[0]
    q = np.empty_like(r)
    q[0] = r[0] * (h0 + 0.5 * h1 * r[0])
    q[1:] = q[0] + np.cumsum(0.5 * (h[1:] + h[:-1]) * dr)
    hb = q / r
    d = h - hb
    w = d * d / r
    a = np.empty_like(r)
    a[0] = 0.125 * h1 * h1 * r[0] ** 2
    a[1:] = a[0] + np.cumsum(0.5 * (w[1:] + w[:-1]) * dr)
    with np.errstate(over="ignore"):
        g = np.exp(FOURPI * a)
    gi = np.empty_like(r)
    gi[0] = r[0] * (1.0 + (np.pi / 6.0) * h1 * h1 * r[0] ** 2)
    with np.errstate(over="ignore", invalid="ignore"):
        gi[1:] = gi[0] + np.cumsum(0.5 * (g[1:] + g[:-1]) * dr)
    gb = gi / r
    return hb, g, gb, h0, h1


@dataclass
class RunResult:
    outcome: int                 # +1 black hole, -1 dispersal
    reason: str
    u_end: float
    steps: int
    regrids: int
    max_2m_r: float              # maximum of 2m/r over the whole run
    mass: float                  # m at the point of largest 2m/r when the run stopped (+1 only)
    w_int: float                 # int h1^2 du  (smooth diagnostic, ~ 1/L_*)
    max_h1: float                # max |h1|     (~ 1/L_*)
    u_max_h1: float
    history: dict = field(default_factory=dict)


def sinh_grid(r_out, r_c, n):
    """n nodes r_j = r_c sinh(s j/n), j = 1..n, ending at r_out; uniform for r << r_c."""
    s = np.arcsinh(r_out / r_c)
    return r_c * np.sinh(s * np.arange(1, n + 1) / n)


def core_scale(r, tm):
    """Radius of the innermost strong-field region as a smooth functional of the state:

        r_w = int tm^2 r^-2 dr / int tm^2 r^-3 dr,     tm = 2m/r.

    For a self-similar profile (tm ~ r^2 inside the core of size L, of order one outside) r_w is
    about 1.3 L whatever the outer radius.  Being a ratio of integrals it varies continuously with
    the data, unlike a level-crossing radius; this keeps the regridding, and with it every
    diagnostic, a smooth function of the initial data (needed for finite differences).
    """
    w2 = tm * tm / (r * r)
    w3 = w2 / r
    dr = np.diff(r)
    num = w2[0] * r[0] / 3.0 + np.sum(0.5 * (w2[1:] + w2[:-1]) * dr)      # centre: tm ~ r^2
    den = w3[0] * r[0] / 2.0 + np.sum(0.5 * (w3[1:] + w3[:-1]) * dr)
    return float(num / den) if den > 0.0 else float(r[-1])


def central_slope(r, h):
    """dh/dr at r = 0 from the parabola through the first three grid points (second order)."""
    r0, r1, r2 = r[0], r[1], r[2]
    d01 = (h[1] - h[0]) / (r1 - r0)
    d12 = (h[2] - h[1]) / (r2 - r1)
    c2 = (d12 - d01) / (r2 - r0)
    return float(d01 - c2 * (r0 + r1))


def core_radius(r, tm, mu_core):
    """Smallest radius where 2m/r reaches mu_core (linear interpolation); None if it never does."""
    idx = np.nonzero(tm >= mu_core)[0]
    if idx.size == 0:
        return None
    i = int(idx[0])
    if i == 0:
        return float(r[0] * np.sqrt(mu_core / max(tm[0], 1e-300)))   # 2m/r ~ r^2 at the centre
    f = (mu_core - tm[i - 1]) / (tm[i] - tm[i - 1])
    return float(r[i - 1] + f * (r[i] - r[i - 1]))


def evolve(r, h, *, mu_bh=0.9, mu_weak=0.02, mu_late=0.3, r_stop=1e-6, r_floor=1e-11,
           n_freeze=1500, max_steps=3_000_000, labels=None, record=False, record_every=1,
           grid="sinh", regrid_every=40, core_factor=0.35, probe=None):
    """Evolve null data h(r) given on the cone u = 0.

    Parameters
    ----------
    r, h      initial grid (increasing, r[0] > 0) and data
    mu_bh     2m/r above which the run is declared a black hole
    r_stop    once the outermost ray is inside this radius the run is declared a
              dispersal, but only if the field left on the grid is weak
              (max 2m/r < mu_weak); near a forming horizon the rays plunge to
              small radii in almost no central proper time, so radius alone is
              not a safe criterion
    r_floor   absolute lower limit for the outermost ray; the run is then sorted
              by the current max 2m/r (above mu_late: black hole)
    n_freeze  consecutive steps without losing a point that count as a frozen
              (horizon-forming) evolution
    labels    optional array advected with the rays (e.g. their initial radius);
              the label and time of every ray reaching the centre is recorded
    grid      "sinh": re-interpolate every regrid_every steps (or when 30% of the
              points are gone) onto a sinh grid with r_c = core_factor * core_scale
              (capped at 3 r_out, where the grid is practically uniform);
              "uniform": Garfinkle's rule (uniform grid when half are gone)
    probe     optional callable probe(u, r, h, g, gbar) invoked on every cone (analysis only)
    """
    r = np.array(r, dtype=float)
    h = np.array(h, dtype=float)
    n_full = r.size
    lab = None if labels is None else np.array(labels, dtype=float)
    u = 0.0
    steps = regrids = stuck = since_regrid = 0
    w_int = max_h1 = max_tm = u_max_h1 = 0.0
    hist = {"u": [], "phi_c": [], "h1": [], "max_2m_r": [], "r_out": [], "hit_label": [], "hit_u": []}

    def finish(outcome, reason, mass=0.0):
        if record:
            hist["final_r"], hist["final_h"] = r.copy(), h.copy()
        return RunResult(outcome, reason, u, steps, regrids, max_tm, mass, w_int, max_h1, u_max_h1,
                         {k: np.asarray(v) for k, v in hist.items()} if (record or lab is not None) else {})

    while steps < max_steps:
        hb, g, gb, h0, h1 = cone_fields(r, h)
        if not (np.all(np.isfinite(g)) and np.all(np.isfinite(gb))):
            return finish(+1, "overflow", 0.5 * r[-1])
        tm = 1.0 - gb / g
        if probe is not None:
            probe(u, r, h, g, gb)
        im = int(np.argmax(tm))
        max_tm = max(max_tm, float(tm[im]))
        if tm[im] > mu_bh:
            return finish(+1, "2m/r", 0.5 * r[im] * tm[im])
        if r[-1] < r_stop and tm[im] < mu_weak:
            return finish(-1, "dispersed")
        if r[-1] < r_floor or r.size < 4:
            if tm[im] > mu_late:
                return finish(+1, "late strong field", 0.5 * r[im] * tm[im])
            return finish(-1, "exhausted")
        h1 = central_slope(r, h)          # diagnostic slope (second order); the quadrature keeps its own
        if abs(h1) > max_h1:
            max_h1, u_max_h1 = abs(h1), u
        if record and steps % record_every == 0:
            hist["u"].append(u)
            hist["phi_c"].append(h0)
            hist["h1"].append(h1)
            hist["max_2m_r"].append(float(tm[im]))
            hist["r_out"].append(r[-1])

        # step size: innermost ray reaches the centre; rays keep their order; h changes slowly
        du_c = 2.0 * r[0] / gb[0]
        dgb = np.diff(gb)
        du_o = 0.5 * float(np.min(2.0 * np.diff(r) / np.maximum(dgb, 1e-300)))
        nu = float(np.max((g - gb) / (2.0 * r)))
        du_h = 0.1 / nu if nu > 0.0 else np.inf
        du = min(du_c, du_o, du_h)
        drop = du >= du_c * (1.0 - 1e-12)

        mass_now = 0.5 * r[im] * tm[im]      # mass at the strongest point of this cone (before any drop)

        # second-order Runge-Kutta (midpoint) along the rays
        rm = r - 0.25 * du * gb
        hm = h + 0.25 * du * (g - gb) * (h - hb) / r
        hb2, g2, gb2, _, _ = cone_fields(rm, hm)
        if not (np.all(np.isfinite(g2)) and np.all(np.isfinite(gb2))):
            return finish(+1, "overflow", 0.5 * r[-1])
        h1m = central_slope(rm, hm)
        r = r - 0.5 * du * gb2
        h = h + 0.5 * du * (g2 - gb2) * (hm - hb2) / rm
        w_int += h1m * h1m * du
        u += du
        steps += 1

        if drop:
            stuck = 0
            if lab is not None:
                hist["hit_label"].append(lab[0])
                hist["hit_u"].append(u)
                lab = lab[1:]
            r, h = r[1:], h[1:]
        else:
            stuck += 1
            if stuck > n_freeze:
                return finish(+1, "frozen", mass_now)
        if r.size < 4:
            continue
        if r[0] <= 0.0 or np.any(np.diff(r) <= 0.0):
            return finish(+1, "ray crossing", mass_now)

        since_regrid += 1
        if grid == "uniform":
            do_regrid = r.size <= n_full // 2
        else:
            do_regrid = since_regrid >= regrid_every or r.size <= int(0.7 * n_full)
        if do_regrid:
            # centre value from the linear expansion, then a cubic spline onto the new grid
            h1c = (h[1] - h[0]) / (r[1] - r[0])
            h0c = h[0] - h1c * r[0]
            rr = np.concatenate(([0.0], r))
            if grid == "uniform":
                new_r = r[-1] * np.arange(1, n_full + 1) / n_full
            else:
                _, g_, gb_, _, _ = cone_fields(r, h)
                r_c = min(3.0 * r[-1], max(core_factor * core_scale(r, 1.0 - gb_ / g_), 1e-9 * r[-1]))
                new_r = sinh_grid(r[-1], r_c, n_full)
            h = CubicSpline(rr, np.concatenate(([h0c], h)))(new_r)
            if lab is not None:
                lab0 = lab[0] - (lab[1] - lab[0]) / (r[1] - r[0]) * r[0]
                lab = CubicSpline(rr, np.concatenate(([lab0], lab)))(new_r)
            r = new_r
            regrids += 1
            since_regrid = 0
    return finish(+1, "max_steps", 0.0)


# ----------------------------------------------------------------------------
# initial data families and perturbations
# ----------------------------------------------------------------------------
@dataclass(frozen=True)
class GaussianShell:
    """phi(u=0, r) = p exp(-((r - r0)/sigma)^2);  h = d(r phi)/dr."""
    r0: float = 5.0
    sigma: float = 1.0

    def h_unit(self, r):
        x = (r - self.r0) / self.sigma
        return np.exp(-x * x) * (1.0 - 2.0 * r * x / self.sigma)

    def phi_unit(self, r):
        return np.exp(-((r - self.r0) / self.sigma) ** 2)


def bspline3(x):
    """Cubic B-spline of unit knot spacing centred at 0 (support |x| < 2, integral 1)."""
    ax = np.abs(x)
    return np.where(ax < 1.0, 2.0 / 3.0 - ax ** 2 + 0.5 * ax ** 3,
                    np.where(ax < 2.0, (2.0 - ax) ** 3 / 6.0, 0.0))


@dataclass(frozen=True)
class Bump:
    """Localised perturbation of the null data: delta h = eps * B3((r - centre)/width)."""
    centre: float
    width: float
    eps: float = 0.0

    def __call__(self, r):
        return self.eps * bspline3((r - self.centre) / self.width)


def initial_grid(r_max, n):
    return r_max * np.arange(1, n + 1) / n


def run(family, p, *, r_max, n=1600, bump=None, margin=None, track_labels=False, **kw):
    """One evolution of family data of amplitude p (plus an optional bump)."""
    r = initial_grid(r_max, n)
    h = p * family.h_unit(r)
    if bump is not None:
        h = h + bump(r)
    if margin is not None:
        kw.setdefault("r_stop", 0.05 * margin)
    return evolve(r, h, labels=(r.copy() if track_labels else None), **kw)


def bisect_threshold(classify, lo, hi, rel_tol=1e-10, max_iter=200, check=True):
    """Bisection for the amplitude separating dispersal (lo) from collapse (hi)."""
    if check:
        if classify(lo) > 0 or classify(hi) < 0:
            raise ValueError("bracket does not straddle the threshold")
    it = 0
    while (hi - lo) > rel_tol * 0.5 * (hi + lo) and it < max_iter:
        mid = 0.5 * (lo + hi)
        if classify(mid) > 0:
            hi = mid
        else:
            lo = mid
        it += 1
    return lo, hi


def find_threshold(family, *, r_max, n, margin, bump=None, guess=None, rel_width=1e-3,
                   rel_tol=1e-10, lo=0.0, hi=1.0, **kw):
    """Threshold amplitude p_* for a family (optionally perturbed by a bump).

    If a guess is given the bracket is grown geometrically around it, which saves
    most of the bisection steps in a perturbation scan.
    """
    def classify(p):
        return run(family, p, r_max=r_max, n=n, bump=bump, margin=margin, **kw).outcome

    if guess is not None:
        w = rel_width * guess
        a, b = guess - w, guess + w
        for _ in range(40):
            ca, cb = classify(a), classify(b)
            if ca < 0 and cb > 0:
                break
            if ca > 0:
                a -= 4 * w
            if cb < 0:
                b += 4 * w
            w *= 4
        else:
            raise RuntimeError("could not bracket the threshold")
        return bisect_threshold(classify, a, b, rel_tol, check=False)
    return bisect_threshold(classify, lo, hi, rel_tol)
