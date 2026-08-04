#!/usr/bin/env python3
"""Symbolic certificates for the local branch lemmas.

This script derives the residual forms and Taylor identities used in the proof.
"""
from __future__ import annotations

import json
from pathlib import Path

import sympy as sp

from system_algebra import a, r, D, generic_core

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
ART.mkdir(parents=True, exist_ok=True)


def initial_in(expr: sp.Expr, variable: sp.Symbol) -> tuple[int, sp.Expr]:
    expr = sp.cancel(expr)
    num, den = sp.together(expr).as_numer_denom()
    pn = sp.Poly(sp.expand(num), variable)
    pd = sp.Poly(sp.expand(den), variable)
    en = min(m[0] for m, _ in pn.terms())
    ed = min(m[0] for m, _ in pd.terms())
    cn = sum(c for m, c in pn.terms() if m[0] == en)
    cd = sum(c for m, c in pd.terms() if m[0] == ed)
    return en - ed, sp.factor(cn / cd)


def partner_residuals() -> dict[str, object]:
    x, y, k = sp.symbols("x y k")
    dside_rows = []
    dplus_rows = []

    for n in range(5, 15):
        Dtrial = k * x ** (n - 3)
        m = Dtrial * (Dtrial + 1)
        P = lambda var: (2 * m - 6) * var + (-3 * m + 6) * var**2 + m * var ** (n - 1) - m * var**n
        residual = sp.factor(sp.limit(x**3 * (P(y / x) - P(1 / x)), x, 0).subs(k, 12))
        expected = sp.factor(12 * (1 - y**n))
        assert sp.factor(residual - expected) == 0
        dside_rows.append({"d": n, "residual": str(residual)})

    for n in range(4, 15):
        eta = k * x ** (n - 2)
        Dtrial = -1 + eta
        m = Dtrial * (Dtrial + 1)
        P = lambda var: (2 * m - 6) * var + (-3 * m + 6) * var**2 + m * var ** (n - 1) - m * var**n
        residual = sp.factor(sp.limit(x**2 * (P(y / x) - P(1 / x)), x, 0).subs(k, 12))
        expected = sp.factor(6 * (2 * y**n + y**2 - 3))
        assert sp.factor(residual - expected) == 0
        dplus_rows.append({"d": n, "residual": str(residual)})

    # Extreme ell|d: D=delta*eps, a=u/eps, b=y/eps.  The term of valuation
    # -(d-1)q is -delta*(y^d-u^d), with nonzero constant and leading term.
    return {
        "d_side_medium_formula": "x^3*(P(y/x)-P(1/x)) -> 12*(1-y^d)",
        "d_side_medium_rows": dside_rows,
        "d_plus_medium_formula": "x^2*(P(y/x)-P(1/x)) -> 6*(2*y^d+y^2-3)",
        "d_plus_medium_rows": dplus_rows,
        "d_side_extreme_formula": "epsilon^(d-1)*(P(y/epsilon)-P(u/epsilon)) -> -delta*(y^d-u^d)",
    }


def core_root_selection() -> dict[str, object]:
    core = generic_core()
    K = core["K"]
    A, B, C = [sp.factor(x) for x in sp.Poly(K, r).all_coeffs()]
    x, eps, delta, u = sp.symbols("x eps delta u")

    # Medium ell|d: D=delta*x^h, a=1/x.  The exact valuation table follows
    # from the displayed factorizations of A,B,C.  We record an initial-form
    # check for K itself.
    n = sp.symbols("n", integer=True, positive=True)
    # Use sample exponents to verify the initial residual r=-2.
    dside_medium = []
    for N in range(6, 14):
        h = N - 3
        exponent, coeff = initial_in(K.subs({D: delta * eps**h, a: u / eps}), eps)
        assert exponent == -1
        assert sp.factor(coeff - 6 * u * (r + 2)) == 0
        dside_medium.append({"d": N, "epsilon_exponent": exponent, "initial_form": str(coeff)})

    # Medium ell|d+1: D=-1 at first order and a=1/x.  Scaling by x^3 gives
    # the residual -3*r*(r+2), so the roots are r=0 and r=-2.
    K_dplus_scaled = sp.factor(sp.together(K.subs({D: -1, a: 1 / x}) * x**3))
    dplus_limit = sp.factor(sp.limit(K_dplus_scaled, x, 0))
    assert sp.factor(dplus_limit + 3 * r * (r + 2)) == 0

    # Extreme ell|d: D=delta*eps, a=u/eps.  Substitute the flex residual
    # u=-1/delta into the initial bracket and obtain -6.
    exponent, extreme = initial_in(K.subs({D: delta * eps, a: u / eps}), eps)
    bracket = sp.factor(extreme / (-2 * u))
    assert sp.factor(bracket.subs(u, -1 / delta) + 6) == 0

    return {
        "A_K": str(A),
        "B_K": str(B),
        "C_K": str(C),
        "d_side_medium_valuation_table": {
            "v(A_K)": "q-2s=(d-5)s",
            "v(B_K)": "-s",
            "v(C_K)": "-s",
            "root_valuations": "0 and -(d-4)s",
        },
        "d_side_medium_initial_rows": dside_medium,
        "d_plus_medium_scaled_limit": str(dplus_limit),
        "d_plus_medium_root_valuations": "s and 0; the unit root has r congruent to -2",
        "d_side_extreme_epsilon_exponent": exponent,
        "d_side_extreme_initial_bracket": str(bracket),
        "d_side_extreme_bracket_after_flex_residual": "-6",
    }


def integral_flex() -> dict[str, object]:
    core = generic_core()
    A, B, C = [sp.factor(x) for x in sp.Poly(core["K"], r).all_coeffs()]
    c = sp.symbols("c")

    A_series = sp.factor(sp.series(A.subs(a, sp.Rational(1, 2) + c * D), D, 0, 2).removeO())
    B_series = sp.factor(sp.series(B.subs(a, sp.Rational(1, 2) + c * D), D, 0, 1).removeO())
    C_series = sp.factor(sp.series(C.subs(a, sp.Rational(1, 2) + c * D), D, 0, 3).removeO())

    # The linear coefficient of C_K can vanish for allowed integer pairs; record
    # examples so the proof uses only C_K=O(D), not exact order D.
    vanishing_examples = []
    for d in range(4, 500):
        for ell, e in sp.factorint(d).items():
            if ell > 3 and pow(2, d - 2, ell) == ell - 1:
                vanishing_examples.append({"d": d, "ell": int(ell), "v_ell_d": int(e)})
                break
        if len(vanishing_examples) >= 10:
            break

    # ell|d+1 integral residual.
    x = sp.symbols("x")
    A_at_minus_one = sp.factor(A.subs({D: -1, a: sp.Rational(1, 2)}))
    B_at_minus_one = sp.factor(B.subs({D: -1, a: sp.Rational(1, 2)}))
    C_at_minus_one = sp.factor(C.subs({D: -1, a: sp.Rational(1, 2)}))
    assert A_at_minus_one == sp.Rational(9, 8)
    assert B_at_minus_one == 0
    assert C_at_minus_one == 0

    return {
        "ell_divides_d": {
            "A_K_at_actual_integral_flex_series": str(A_series),
            "B_K_at_actual_integral_flex_unit_term": str(B_series),
            "C_K_at_actual_integral_flex_series": str(C_series),
            "safe_statement": "v(A_K)=q, v(B_K)=0, and v(C_K)>0 or C_K=0",
            "linear_C_K_vanishing_examples": vanishing_examples,
        },
        "ell_divides_d_plus_one": {
            "A_K_at_D_minus_one_a_half": str(A_at_minus_one),
            "B_K_at_D_minus_one_a_half": str(B_at_minus_one),
            "C_K_at_D_minus_one_a_half": str(C_at_minus_one),
            "safe_statement": "A_K is a unit, so K is monic with integral coefficients after division by A_K",
        },
    }


def local_lifts() -> dict[str, object]:
    core = generic_core()
    K = core["K"]
    Z = core["Z"]
    x = sp.symbols("x")

    # ell|d side.
    K0 = sp.factor(K.subs(D, 0))
    Z0minus1 = sp.factor(Z.subs(D, 0) - 1)
    ZD = sp.diff(Z, D).subs(D, 0)
    Zr = sp.diff(Z.subs(D, 0), r)
    assert sp.factor(K0 - 6 * (a * r + 2 * a - 1)) == 0
    assert sp.limit(ZD.subs({a: 1 / x, r: -2}), x, 0) == sp.Rational(3, 2)
    assert sp.limit(Zr.subs({a: 1 / x, r: -2}) / x, x, 0) == -sp.Rational(9, 4)

    # ell|d+1 side.
    W = sp.cancel(r * Z)
    identity_num = sp.factor(sp.together(W - 1).as_numer_denom()[0].subs(D, -1))
    quotient = sp.factor(identity_num / K.subs(D, -1))
    assert sp.factor(identity_num - quotient * K.subs(D, -1)) == 0
    Kx = K.subs({D: -1, a: 1 / x})
    roots = sp.solve(Kx, r)
    selected = [root for root in roots if sp.limit(root, x, 0) == -2][0]
    rD = sp.cancel(-sp.diff(K, D) / sp.diff(K, r))
    rD_at = sp.cancel(rD.subs({D: -1, a: 1 / x, r: selected}))
    WtotalD = sp.cancel(sp.diff(W, D) + sp.diff(W, r) * rD)
    Wtotal_at = sp.cancel(WtotalD.subs({D: -1, a: 1 / x, r: selected}))
    assert sp.limit(rD_at / x, x, 0) == -sp.Rational(5, 3)
    assert sp.limit(Wtotal_at, x, 0) == -3

    return {
        "d_side": {
            "K_at_D_0": str(K0),
            "Z_at_D_0_minus_1": str(Z0minus1),
            "limit_Z_D": "3/2",
            "limit_Z_r_over_x": "-9/4",
            "consequence": "on the unit core branch, r=-2+x+2D/x+O(x^h), Z=1-3D+O(x^(h+1))",
        },
        "d_plus_side": {
            "W_minus_1_numerator_over_K_at_D_minus_1": str(quotient),
            "selected_root_series": str(sp.series(selected, x, 0, 6)),
            "limit_r_D_over_x": "-5/3",
            "limit_total_D_derivative_of_W": "-3",
            "consequence": "on the unit core branch, W=rZ=1-3*eta+O(eta*x,eta^2)",
        },
    }


def main() -> None:
    output = {
        "partner_residuals": partner_residuals(),
        "core_root_selection": core_root_selection(),
        "integral_flex": integral_flex(),
        "local_lifts": local_lifts(),
    }
    target = ART / "local_certificates.json"
    target.write_text(json.dumps(output, indent=2))
    print("partner residual forms: PASS")
    print("core root selection forms: PASS")
    print("integral flex forms: PASS")
    print("local lift identities: PASS")
    print("wrote", target)


if __name__ == "__main__":
    main()
