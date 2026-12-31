"""Symbolic checks (sympy) of formulas quoted in derivations.tex."""
import sympy as sp


def test_mean_mass_at_threshold_closed_form():
    c, sig, gam = sp.symbols("c sigma gamma", positive=True)
    integrand = c ** gam * sp.exp(-c ** 2 / (2 * sig ** 2)) / (sig * sp.sqrt(2 * sp.pi))
    val = sp.integrate(integrand, (c, 0, sp.oo))
    closed = sig ** gam * 2 ** (gam / 2) * sp.gamma((gam + 1) / 2) / (2 * sp.sqrt(sp.pi))
    assert sp.simplify(val - closed) == 0


def test_first_moment_of_smeared_step_minus_step():
    # int y [Phi(y) - theta(y)] dy = -1/2  (Section 10: abundance integrals)
    y = sp.symbols("y", real=True)
    phi = (1 + sp.erf(y / sp.sqrt(2))) / 2
    val = sp.integrate(y * phi, (y, -sp.oo, 0)) + sp.integrate(y * (phi - 1), (y, 0, sp.oo))
    assert sp.simplify(val + sp.Rational(1, 2)) == 0


def test_squeezing_floor():
    r, s0, b = sp.symbols("r sigma0 b", positive=True)
    var = s0 ** 2 * sp.exp(-2 * r) + b ** 2 * s0 ** 4 * sp.exp(4 * r) / 2
    r_opt = -sp.log(b * s0) / 3
    assert sp.simplify(sp.diff(var, r).subs(r, r_opt)) == 0
    vmin = sp.simplify(var.subs(r, r_opt))
    target = sp.Rational(3, 2) * b ** sp.Rational(2, 3) * s0 ** sp.Rational(8, 3)
    assert sp.simplify(vmin - target) == 0


def test_mean_field_mode_solution():
    # dC/dtau = kappa C + eps^2 s exp(2 tau)  (Section 7)
    tau, kappa, eps, s, c0 = sp.symbols("tau kappa epsilon s C0", real=True)
    C = (c0 + eps ** 2 * s / (kappa - 2)) * sp.exp(kappa * tau) - eps ** 2 * s / (kappa - 2) * sp.exp(2 * tau)
    assert sp.simplify(sp.diff(C, tau) - kappa * C - eps ** 2 * s * sp.exp(2 * tau)) == 0
    assert sp.simplify(C.subs(tau, 0) - c0) == 0


def test_median_shift_is_schur_complement_trace():
    # two variables: G = g + (1/2)(b11 g^2 + 2 b12 g q + b22 q^2); Sigma_perp = Sigma - Sigma v v^T Sigma / (v Sigma v)
    s11, s12, s22, b11, b12, b22 = sp.symbols("s11 s12 s22 b11 b12 b22", real=True)
    sigma = sp.Matrix([[s11, s12], [s12, s22]])
    v = sp.Matrix([1, 0])
    b = sp.Matrix([[b11, b12], [b12, b22]])
    sv = sigma * v
    perp = sigma - sv * sv.T / (v.T * sv)[0]
    assert sp.simplify((b * perp).trace() - b22 * (s22 - s12 ** 2 / s11)) == 0


def test_null_bracket_normalisation():
    # mode sum for chi on the cone: A_k^2 k = hbar/(16 pi^2) reproduces [chi, chi'] = i hbar delta/(8 pi):
    # int_0^inf 2 A_k^2 k cos(k x) dk = 2 pi A^2 delta(x)  =>  2 pi * hbar/(16 pi^2) = hbar/(8 pi)
    hbar = sp.symbols("hbar", positive=True)
    assert sp.simplify(2 * sp.pi * hbar / (16 * sp.pi ** 2) - hbar / (8 * sp.pi)) == 0
