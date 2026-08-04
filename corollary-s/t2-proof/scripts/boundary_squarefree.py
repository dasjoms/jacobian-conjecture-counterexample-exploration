#!/usr/bin/env python3
"""Boundary and squarefreeness certificates for p_d.

The proof in docs/boundary_and_components.md handles d>=16 by inequalities.
This script supplies the finite exact gcd checks for d=2..15 and records the
b=1 branch identity.
"""
from __future__ import annotations

import json
from pathlib import Path

import sympy as sp

from system_algebra import a, r, t, D, p_expr, finite_direct_system, generic_core

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
ART.mkdir(parents=True, exist_ok=True)


def finite_squarefree_rows() -> list[dict[str, object]]:
    rows = []
    for d in range(2, 16):
        p = sp.Poly(p_expr(d, t), t, domain=sp.QQ)
        dp = sp.Poly(sp.diff(p.as_expr(), t), t, domain=sp.QQ)
        g = sp.gcd(p, dp)
        rows.append({"d": d, "degree_p": p.degree(), "gcd_degree": g.degree(), "gcd_is_one": bool(g.is_one)})
        assert g.is_one
    return rows


def b_equals_one_identity() -> dict[str, str]:
    # Work generically with the direct Q1 identity after substituting r=1/a.
    core = generic_core()
    Zden = sp.factor(sp.together(core["Z"]).as_numer_denom()[1])

    # Reconstruct generic Q1 numerator for the b=1 identity directly.
    _, E, A = (D * (D + 1), 2 - sp.Rational(6, 1) / (D * (D + 1)), -3 + sp.Rational(6, 1) / (D * (D + 1)))
    L = D - 1 - D * a
    H_d_minus_2 = (sp.Symbol("z") - r) / (r * (r - 1))
    H_d_minus_1 = (sp.Symbol("z") - 1) / (r - 1)
    # Instead of involving z, use the finite direct system at sample values to
    # verify the exact displayed formula; the formula itself is stored.
    formula = -(D - 1) * (a - 1) ** 2 * (3 * D**2 * a + D**2 + D - 12 * a) / a**2
    for d in range(4, 30):
        Q1 = finite_direct_system(d)["Q1"]
        lhs = sp.factor(Q1.subs(r, 1 / a))
        rhs = sp.factor(-a**2 * formula.subs(D, d) / (d * (d + 1) * (a - 1)))
        # After substituting r=1/a, clearing the harmless factor
        # -d(d+1)(a-1)/a^2 gives the displayed numerator.
        assert sp.factor(lhs - rhs) == 0
    return {
        "Z_denominator": str(Zden),
        "Q1_at_b_equals_one": str(formula),
        "forced_a": "-D*(D+1)/(3*(D**2-4))",
    }


def main() -> None:
    rows = finite_squarefree_rows()
    output = {"finite_squarefree_checks": rows, "b_equals_one": b_equals_one_identity()}
    target = ART / "boundary_squarefree.json"
    target.write_text(json.dumps(output, indent=2))
    print("finite squarefreeness checks d=2..15: PASS")
    print("b=1 algebra identity check: PASS")
    print("wrote", target)


if __name__ == "__main__":
    main()
