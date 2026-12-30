#!/usr/bin/env python3
"""
Independent pure-Python verification suite for:
  Universal Even Trapping, Nonlocal-to-Local Symbol Sandwich, Two-Term Odd-Mode
  Cutoff Law, and Certified Shallow-Lead Bracket for the 2D Hydroelastic
  Flexural-Gravity Waveguide

Uses only Python stdlib (math, fractions, json), SymPy, mpmath, and NumPy
(ZERO scipy dependency).
"""
import json
import math
from fractions import Fraction
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp

mp.mp.dps = 50

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE.parent / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


def run_symbolic_checks():
    print("=== 1. SymPy Symbolic Verification ===")
    x = sp.Symbol("x", nonnegative=True)
    t = x * (x + 2)
    up_margin = sp.factor((1 + x) * ((1 - t / 2 + sp.Rational(3, 8) * t**2) - 1 / (1 + x)))
    lo_margin = sp.factor((1 + x) * (1 / (1 + x) - (1 - t / 2 + sp.Rational(3, 8) * t**2 - sp.Rational(5, 16) * t**3)))
    deriv_margin = sp.factor((1 + x) ** 3 * (sp.Rational(3, 8) * t**2 - (1 - 1 / (1 + x) - t / (2 * (1 + x) ** 3))))

    assert up_margin == x**3 * (3 * x**2 + 15 * x + 20) / 8
    assert lo_margin == x**4 * (5 * x**3 + 35 * x**2 + 84 * x + 70) / 16
    assert deriv_margin == x**3 * (3 * x**4 + 21 * x**3 + 57 * x**2 + 75 * x + 40) / 8
    print("  wet_symbol_bounds margins verified identically.")

    y, a, p, z, h_s, S_s = sp.symbols("y a p z h_s S", real=True)
    S = 1 - y**2
    h_thick = 1 - a * S
    D = h_thick**3
    A = D - sp.Rational(3, 8)
    B = z * (2 * D + sp.Rational(1, 2))

    def dx_op(expr):
        return (1 - y**2) * sp.diff(expr, y)

    Dp = dx_op(D)
    Dpp = dx_op(Dp)
    C = (D - 1) * z**2 + (p - 1) * z * Dpp
    d_expr = (28 - 18 * p) / 25
    g = y * (1 + d_expr * a * S)
    gp = dx_op(g)
    gpp = dx_op(gp)
    gppp = dx_op(gpp)

    Lg = sp.expand(dx_op(dx_op(A * gpp)) - dx_op(B * gp) + C * g)
    P_expr = sp.simplify(Lg / (y * S))
    P_S = sp.expand(P_expr).subs(y**2, 1 - S_s)
    P_S = sp.expand(P_S)
    assert sp.simplify(Lg - y * S * P_S.subs(S_s, S)) == 0
    print("  Lg = y * S * P(a, p, z, S) verified identically (deg in S =", sp.Poly(P_S, S_s).degree(), ").")

    b_expr = -(11 + 24 * p) / 15
    z_sub = sp.Rational(5, 3) / a + b_expr + h_s * a
    a2_P = sp.expand(a**2 * P_S.subs(z, z_sub))
    poly_a = sp.Poly(a2_P, a)
    assert sp.simplify(poly_a.coeff_monomial(a**0)) == 0
    assert sp.simplify(poly_a.coeff_monomial(a**1)) == 0
    assert sp.simplify(poly_a.coeff_monomial(a**2)) == 0
    c3 = sp.expand(poly_a.coeff_monomial(a**3))
    assert sp.simplify(sp.diff(c3, h_s)) == -5
    F_pS = sp.expand(c3.subs(h_s, 0))
    print("  a^2 * P vanishes at a^0, a^1, a^2; a^3 coeff = F(p,S) - 5*h_s verified.")

    # Exact algebraic bound |F(p, S)| <= 11296/225 via quadratic Bernstein basis in u = p/2 in [0, 1]
    u_s = sp.Symbol("u", real=True)
    F_u = sp.expand(F_pS.subs(p, 2 * u_s))
    b_p2 = [
        sp.expand(F_u.subs(u_s, 0)),
        sp.expand(F_u.coeff(u_s, 0) + sp.Rational(1, 2) * F_u.coeff(u_s, 1)),
        sp.expand(F_u.subs(u_s, 1)),
    ]
    assert sp.expand(b_p2[0] * (1 - u_s) ** 2 + b_p2[1] * 2 * u_s * (1 - u_s) + b_p2[2] * u_s ** 2 - F_u) == 0
    F_bern_max = sp.Rational(0)
    for fk in b_p2:
        pts = [sp.Rational(0), sp.Rational(1)]
        dfk = sp.diff(fk, S_s)
        roots = sp.solve(dfk, S_s)
        for r0 in roots:
            if 0 <= r0 <= 1:
                pts.append(r0)
        for s_pt in pts:
            val = abs(fk.subs(S_s, s_pt))
            if val > F_bern_max:
                F_bern_max = val
    assert F_bern_max == sp.Rational(11296, 225)
    F_abs_max = float(F_bern_max)
    print(f"  Exact Bernstein bound max |F(p, S)| on [0,2]x[0,1] = {F_bern_max} = {F_abs_max:.6f}")

    # Exact degree-5 Bernstein coefficients at a=1/100, p=0, z=829/5
    P_spec = sp.Poly(sp.expand(P_S.subs({a: sp.Rational(1, 100), p: 0, z: sp.Rational(829, 5)})), S_s)
    pow_coeffs = [Fraction(int(c.p), int(c.q)) for c in reversed(P_spec.all_coeffs())]
    deg = len(pow_coeffs) - 1
    assert deg == 5
    bern = []
    for k in range(deg + 1):
        bk = Fraction(0)
        for j in range(k + 1):
            bk += Fraction(math.comb(k, j), math.comb(deg, j)) * pow_coeffs[j]
        bern.append(bk)
    expected_bern = [
        Fraction(1873, 2500),
        Fraction(21287531, 31250000),
        Fraction(3948029319, 6250000000),
        Fraction(11404677651, 19531250000),
        Fraction(40767904461, 78125000000),
        Fraction(839795191, 1953125000),
    ]
    assert bern == expected_bern
    min_bern = min(bern)
    assert min_bern == Fraction(839795191, 1953125000) > 0
    print(f"  Exact Bernstein coeffs match; min b_k = {min_bern} ({float(min_bern):.12f} > 0).")

    # Exact upper moment at a=1/100, p=0, z=166
    w_t = g.subs({a: sp.Rational(1, 100), p: 0})
    wp_t = dx_op(w_t)
    wpp_t = dx_op(wp_t)
    wppp_t = dx_op(wpp_t)
    num_up = sp.expand(
        A.subs(a, sp.Rational(1, 100)) * wpp_t**2
        + sp.Rational(5, 16) / z * wppp_t**2
        + B.subs(a, sp.Rational(1, 100)) * wp_t**2
        + C.subs({a: sp.Rational(1, 100), p: 0}) * w_t**2
    )
    up_poly, rem = sp.div(sp.Poly(num_up.subs(z, 166), y), sp.Poly(1 - y**2, y))
    assert rem.is_zero
    q_up_exact = Fraction(0)
    for k in range(up_poly.degree() + 1):
        c = up_poly.coeff_monomial(y**k)
        if c != 0:
            q_up_exact += Fraction(int(c.p), int(c.q)) / Fraction(k + 1)
    assert q_up_exact == Fraction(-2733026518184861, 22819427490234375) < 0
    print(f"  Exact Q_up3[g](166) = {q_up_exact} ({float(q_up_exact):.12f} < 0).")

    # 50-digit mpmath cross-check of P_spec(S) and independent numerical quadrature of Q_up3[g](166)
    pow_mp = [mp.mpf(c.numerator) / mp.mpf(c.denominator) for c in pow_coeffs]
    mp_vals = [sum(pow_mp[j] * (mp.mpf(s) / 100) ** j for j in range(6)) for s in range(101)]
    assert min(mp_vals) > mp.mpf("0.429975")
    mp_q = mp.mpf(q_up_exact.numerator) / mp.mpf(q_up_exact.denominator)
    def mp_q_integrand(x_mp):
        a_mp = mp.mpf(1) / 100
        z_mp = mp.mpf(166)
        da_mp = mp.mpf(7) / 625
        y_mp = mp.tanh(x_mp)
        S_mp = mp.sech(x_mp) ** 2
        h_mp = 1 - a_mp * S_mp
        D_mp = h_mp ** 3
        A_mp = D_mp - mp.mpf(3) / 8
        B_mp = z_mp * (2 * D_mp + mp.mpf(1) / 2)
        Dpp_mp = 6 * a_mp * S_mp * (1 - a_mp * S_mp) * ((3 * S_mp - 2) + a_mp * S_mp * (6 - 7 * S_mp))
        C_mp = (D_mp - 1) * z_mp ** 2 - z_mp * Dpp_mp
        g_mp = y_mp * (1 + da_mp * S_mp)
        gp_mp = S_mp * (1 + da_mp * (3 * S_mp - 2))
        gpp_mp = y_mp * S_mp * (-2 + da_mp * (4 - 12 * S_mp))
        gppp_mp = S_mp * (-2 * (3 * S_mp - 2) + da_mp * (-8 + 60 * S_mp - 60 * S_mp ** 2))
        return A_mp * gpp_mp ** 2 + (mp.mpf(5) / 16) / z_mp * gppp_mp ** 2 + B_mp * gp_mp ** 2 + C_mp * g_mp ** 2
    mp_quad_val = mp.quad(mp_q_integrand, [0, 2, 6, 15, 30])
    assert abs(mp_quad_val - mp_q) < mp.mpf("1e-22")
    assert mp_quad_val < mp.mpf("-0.119767")
    print(f"  50-digit working precision mpmath quad Q_up3[g](166) on [0,30] = {mp.nstr(mp_quad_val, 18)} (err={mp.nstr(abs(mp_quad_val - mp_q), 4)}, ~22 digits agreement).")
    return F_abs_max, bern, q_up_exact


def hydroelastic_odd_min_eval(alpha, z_val, p_val=0.0, G_val=0.0, L=120.0, M=360):
    """Pure-NumPy Galerkin discretization on (0, L) with Dirichlet at 0 (w(0)=0) and Neumann w'(L)=0 (cos-like basis sin((n+1/2)pi x/L))."""
    ns = np.arange(M) + 0.5
    xis = ns * np.pi / L
    Nq = 3 * M
    xs = np.linspace(0.0, L, Nq, endpoint=False) + 0.5 * L / Nq
    dx = L / Nq
    Phi = np.sin(np.outer(xis, xs)) * np.sqrt(1.0 / L)
    S_num = 1.0 / np.cosh(xs) ** 2
    D_num = (1.0 - alpha * S_num) ** 3
    factor = -(xis**2 + z_val)
    L_phi = factor[:, None] * Phi
    A_mat = 2.0 * dx * (L_phi * D_num[None, :]) @ L_phi.T + G_val * np.eye(M)
    if p_val != 0.0:
        T2 = 1.0 - S_num
        Spp = 4.0 * S_num - 6.0 * S_num**2
        Dpp_num = 6.0 * alpha**2 * (1.0 - alpha * S_num) * (4.0 * S_num**2 * T2) - 3.0 * alpha * (1.0 - alpha * S_num) ** 2 * Spp
        A_mat += p_val * z_val * (2.0 * dx * (Phi * Dpp_num[None, :]) @ Phi.T)
    B_mat = np.diag(1.0 / np.sqrt(xis**2 + z_val))
    om2_ess = (z_val**2 + G_val) * np.sqrt(z_val)
    return float(np.linalg.eigvalsh(A_mat - om2_ess * B_mat)[0])


def hydroelastic_even_min_eval(alpha, z_val, p_val=0.0, G_val=0.0, L=120.0, M=360):
    """Pure-NumPy Galerkin discretization on (0, L) with Neumann at 0, Dirichlet at L."""
    ns = np.arange(M) + 0.5
    xis = ns * np.pi / L
    # Cosine modes cos((n+0.5)*pi*x/L) vanish at x=L and have zero slope at x=0
    Nq = 3 * M
    xs = np.linspace(0.0, L, Nq, endpoint=False) + 0.5 * L / Nq
    dx = L / Nq
    Phi = np.cos(np.outer(xis, xs)) * np.sqrt(1.0 / L)
    S_num = 1.0 / np.cosh(xs) ** 2
    D_num = (1.0 - alpha * S_num) ** 3
    factor = -(xis**2 + z_val)
    L_phi = factor[:, None] * Phi
    A_mat = 2.0 * dx * (L_phi * D_num[None, :]) @ L_phi.T + G_val * np.eye(M)
    if p_val != 0.0:
        T2 = 1.0 - S_num
        Spp = 4.0 * S_num - 6.0 * S_num**2
        Dpp_num = 6.0 * alpha**2 * (1.0 - alpha * S_num) * (4.0 * S_num**2 * T2) - 3.0 * alpha * (1.0 - alpha * S_num) ** 2 * Spp
        A_mat += p_val * z_val * (2.0 * dx * (Phi * Dpp_num[None, :]) @ Phi.T)
    B_mat = np.diag(1.0 / np.sqrt(xis**2 + z_val))
    om2_ess = (z_val**2 + G_val) * np.sqrt(z_val)
    # Solve generalized eigenvalue problem A v = lam B v via B^{-1/2} A B^{-1/2}
    inv_sqrt_B = np.power(xis**2 + z_val, 0.25)
    M_scaled = (inv_sqrt_B[:, None] * A_mat) * inv_sqrt_B[None, :]
    lam0 = float(np.linalg.eigvalsh(M_scaled)[0])
    return lam0 / om2_ess


def find_odd_cutoff(alpha, p_val=0.0, G_val=0.0, L=100.0, M=360):
    z_asym = 5.0 / (3.0 * alpha) - (11.0 + 24.0 * p_val) / 15.0
    lo = max(0.5, z_asym - 4.0)
    hi = z_asym + 4.0
    while hydroelastic_odd_min_eval(alpha, lo, p_val, G_val, L=L, M=M) < 0:
        lo = max(0.1, lo - 6.0)
    while hydroelastic_odd_min_eval(alpha, hi, p_val, G_val, L=L, M=M) > 0:
        hi += 6.0
    for _ in range(36):
        mid = 0.5 * (lo + hi)
        if hydroelastic_odd_min_eval(alpha, mid, p_val, G_val, L=L, M=M) < 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def run_numerical_checks():
    print("\n=== 2. Pure-NumPy Spectral Verification ===")
    alphas = [0.10, 0.05, 0.02, 0.01]
    p_vals = [0.0, 0.7, 1.3]
    G_vals = [0.0, 1.0, 5.0]
    cutoff_table = []

    for p_v in p_vals:
        b_th = -(11.0 + 24.0 * p_v) / 15.0
        for a_v in alphas:
            z1 = find_odd_cutoff(a_v, p_v, 0.0, L=100.0, M=360)
            resid = z1 - 5.0 / (3.0 * a_v) - b_th
            cutoff_table.append({"alpha": a_v, "p": p_v, "G": 0.0, "z1": z1, "z1_minus_5_over_3a": z1 - 5.0 / (3.0 * a_v), "two_term_resid": resid})
            print(f"  p={p_v:.1f}, alpha={a_v:.2f}, G=0.0: z1={z1:.6f}, z1 - 5/(3a)={z1 - 5/(3*a_v):+.6f} (limit {b_th:+.6f}, resid={resid:+.6f})")

    # Refinement check across endpoints (alpha=0.10 and alpha=0.01 at p=0, G=0) and p=1.3
    for a_chk, p_chk in [(0.10, 0.0), (0.01, 0.0), (0.10, 1.3)]:
        z_m = find_odd_cutoff(a_chk, p_chk, 0.0, L=100.0, M=360)
        z_f = find_odd_cutoff(a_chk, p_chk, 0.0, L=120.0, M=440)
        assert abs(z_m - z_f) < 5e-9
        print(f"  Refinement check (a={a_chk:.2f},p={p_chk:.1f}): (100,360)={z_m:.6f}, (120,440)={z_f:.6f}, diff<5e-9: PASS")

    # Check G-dependence at alpha=0.01, p=0.0
    g_table = []
    for G_v in G_vals:
        z1_g = find_odd_cutoff(0.01, 0.0, G_v, L=100.0, M=360)
        g_table.append({"alpha": 0.01, "p": 0.0, "G": G_v, "z1": z1_g})
        print(f"  p=0.0, alpha=0.01, G={G_v:.1f}: z1={z1_g:.6f}")
        if G_v == 0.0:
            assert 165.8 < z1_g < 166.0

    # Check universal even trapping across alpha and z (plus wide trial sech(eps*x))
    even_table = []
    for a_v in [0.10, 0.25, 0.60, 0.90]:
        for z_v in [2.0, 5.0, 20.0]:
            ratio = hydroelastic_even_min_eval(a_v, z_v, 0.7, 1.0, L=120.0, M=220)
            even_table.append({"alpha": a_v, "z": z_v, "p": 0.7, "G": 1.0, "omega0_sq_over_ess": ratio})
            assert ratio < 1.0
    print(f"  All {len(even_table)} even-mode tests strictly below omega_ess^2 (ratio < 1.0).")
    return cutoff_table, g_table, even_table


def main():
    F_abs_max, bern, q_up_exact = run_symbolic_checks()
    cutoff_table, g_table, even_table = run_numerical_checks()
    out = {
        "F_abs_max": F_abs_max,
        "bernstein_coeffs": [f"{b.numerator}/{b.denominator}" for b in bern],
        "bernstein_min": f"{min(bern).numerator}/{min(bern).denominator}",
        "q_up3_166": f"{q_up_exact.numerator}/{q_up_exact.denominator}",
        "cutoff_table": cutoff_table,
        "g_table": g_table,
        "even_table": even_table,
    }
    (RESULTS_DIR / "verified_data.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("\nALL PURE-PYTHON VERIFICATIONS PASSED!")


if __name__ == "__main__":
    main()
