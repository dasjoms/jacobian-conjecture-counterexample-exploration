#!/usr/bin/env python3
"""Algebra for the direct T2 incidence problem.

This module reconstructs the polynomial system from the definitions of p_d and
Phi_d recorded here.
"""
from __future__ import annotations

import sympy as sp

# Global symbols used by the certificate scripts.
a, b, r, t, z, D = sp.symbols("a b r t z D")


def coefficients(d: int | sp.Expr) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
    """Return (m,E,A) for p_d(t)=E*t+A*t^2+t^(d-1)-t^d."""
    m = d * (d + 1)
    E = 2 - sp.Rational(6, 1) / m
    A = -3 + sp.Rational(6, 1) / m
    return m, E, A


def p_expr(d: int, var: sp.Expr = t) -> sp.Expr:
    """The seed polynomial p_d(var)."""
    _, E, A = coefficients(d)
    return sp.expand(E * var + A * var**2 + var ** (d - 1) - var**d)


def scaled_p_expr(d: int | sp.Expr, var: sp.Expr = t) -> sp.Expr:
    """P_d=d(d+1)p_d, useful for ell-adic branch analysis."""
    m = d * (d + 1)
    return sp.expand((2 * m - 6) * var + (-3 * m + 6) * var**2 + m * var ** (d - 1) - m * var**d)


def H(j: int) -> sp.Expr:
    return sum(r**i for i in range(j + 1))


def T(k: int) -> sp.Expr:
    numerator = r ** (k + 1) - (k + 1) * r + k
    divisor = (k + 1) * (r - 1) ** 2
    return sp.div(sp.Poly(numerator, r), sp.Poly(divisor, r))[0].as_expr()


def finite_direct_system(d: int) -> dict[str, sp.Expr]:
    """Return C,Q1,Q2 and the source divided-difference equations.

    T2 with b=a*r, a!=0, r!=1 implies C=Q1=Q2=0.
    """
    _, E, A = coefficients(d)
    L = (d - 1) - d * a
    C = sp.expand(E + 2 * A * a + a ** (d - 2) * L)
    S = H(d - 2) - a * H(d - 1)
    Q1 = sp.expand(E * L + A * a * (r + 1) * L - (E + 2 * A * a) * S)
    Q2 = sp.expand(
        L * (E / 2 + A * a * T(2))
        - (E + 2 * A * a) * (T(d - 1) - a * T(d))
    )

    p = p_expr(d, t)
    Phi = sp.integrate(p, t)
    bb = a * r
    slope = sp.cancel((p.subs(t, bb) - p.subs(t, a)) / (bb - a))
    tangent = sp.cancel(
        (Phi.subs(t, bb) - Phi.subs(t, a) - (bb - a) * p.subs(t, a))
        / (bb - a) ** 2
    )
    assert sp.expand(Q1 - (L * slope - C * S)) == 0
    assert sp.expand(Q2 - (L * tangent - C * (T(d - 1) - a * T(d)))) == 0
    return {"C": C, "Q1": Q1, "Q2": Q2, "slope": slope, "tangent": tangent, "p": p, "Phi": Phi}


def generic_core() -> dict[str, sp.Expr]:
    """Return the z-elimination core K and the rational function Z.

    The parameter D is a coefficient parameter.  The exponent is fixed before
    this construction is specialized in finite checks or local expansions.
    """
    _, E, A = coefficients(D)
    L = D - 1 - D * a

    # In Q1,Q2 replace r^D by z in the finite geometric sums.
    H_d_minus_2 = (z - r) / (r * (r - 1))
    H_d_minus_1 = (z - 1) / (r - 1)
    T_d_minus_1 = (z - D * r + D - 1) / (D * (r - 1) ** 2)
    T_d = (r * z - (D + 1) * r + D) / ((D + 1) * (r - 1) ** 2)

    Q1 = sp.together(
        E * L + A * a * (r + 1) * L - (E + 2 * A * a) * (H_d_minus_2 - a * H_d_minus_1)
    )
    Q2 = sp.together(
        L * (E / 2 + A * a * (r + 2) / 3)
        - (E + 2 * A * a) * (T_d_minus_1 - a * T_d)
    )
    Q1n = Q1.as_numer_denom()[0]
    Q2n = Q2.as_numer_denom()[0]

    Z = sp.cancel(sp.solve(Q1n, z)[0])
    resultant = sp.factor(sp.resultant(Q1n, Q2n, z))
    Bfac = 3 * D**2 * a - D**2 + 3 * D * a - D - 6 * a + 3
    K = sp.factor(resultant / (-2 * (D - 1) * (r - 1) ** 2 * Bfac))

    coeffs = sp.Poly(K, r).all_coeffs()
    return {"Q1": Q1, "Q2": Q2, "Z": Z, "resultant": resultant, "B": Bfac, "K": K,
            "A_K": coeffs[0], "B_K": coeffs[1], "C_K": coeffs[2]}


if __name__ == "__main__":
    core = generic_core()
    print("B =", sp.factor(core["B"]))
    print("K =", sp.factor(core["K"]))
    print("A_K =", sp.factor(core["A_K"]))
    print("B_K =", sp.factor(core["B_K"]))
    print("C_K =", sp.factor(core["C_K"]))
