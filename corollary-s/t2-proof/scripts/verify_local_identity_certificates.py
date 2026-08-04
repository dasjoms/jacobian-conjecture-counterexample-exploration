#!/usr/bin/env python3
"""Standalone exact checks for the external local-lift certificates.

Usage:
  python3 verify_local_certificates.py --proof-root /path/to/t2-proof

This never writes into the proof package.
"""
from __future__ import annotations
import argparse
import sys
from pathlib import Path
import sympy as sp


def main() -> None:
    parser = argparse.ArgumentParser()
    default = Path(__file__).resolve().parents[1]
    parser.add_argument("--proof-root", type=Path, default=default)
    args = parser.parse_args()
    sys.path.insert(0, str(args.proof_root / "scripts"))
    from system_algebra import generic_core, D, a, r

    x, R, eps, delta, u = sp.symbols("x R eps delta u")
    core = generic_core()
    K, Z = core["K"], core["Z"]

    # D10: Z_r/x at a=1/x,r=-2+xR has denom x times units;
    # numerator belongs to ideal (x,D).
    F = sp.cancel(sp.diff(Z, r).subs({a: 1/x, r: -2+x*R}) / x)
    num, den = sp.together(F).as_numer_denom()
    expected_den = 2*x*(R*x-x-2)**2*(D**2*x-3*D**2+D*x-3*D-3*x+6)
    assert sp.factor(den-expected_den) == 0
    p = sp.Poly(sp.expand(num), D, x, R)
    assert all(i > 0 or j > 0 for (i, j, _), coeff in p.terms()), "numerator not in (D,x)"

    # d+1 W identity and exact first-total-derivative factor x certificate.
    W = sp.cancel(r*Z)
    identity_num = sp.factor(sp.together(W-1).as_numer_denom()[0].subs(D, -1))
    assert sp.factor(identity_num - (-2*(r-1)**2/a)*K.subs(D, -1)) == 0
    total = sp.cancel(sp.diff(W, D) - sp.diff(W, r)*sp.diff(K, D)/sp.diff(K, r))
    T = sp.cancel(total.subs({D: -1, a: 1/x}))
    n, q = sp.together(T+3).as_numer_denom()
    # (H.42): the denominator is a unit at (x, r) = (0, -2): its value there is
    # -192 = -2^6*3, a unit for every prime ell > 3.  This licenses T = -3 + xU
    # in the integral algebra of the branch, i.e. (H.43).
    assert sp.simplify(q.subs({x: 0, r: -2})) == -192
    G0 = sp.together(x**3*K.subs({D: -1, a: 1/x})).as_numer_denom()[0]
    rem = sp.rem(sp.Poly(sp.expand(n), r), sp.Poly(sp.expand(G0), r)).as_expr()
    # (H.40): rem contains the factor x up to the displayed unit denominator
    # (2x - 1), i.e. (2x - 1)*rem/x is a polynomial
    assert sp.fraction(sp.cancel((2*x - 1)*rem / x))[1] == 1, "reduced numerator lacks the displayed x factor"
    assert sp.factor(rem.subs(x, 0)) == 0

    # extreme initial bracket.
    E = sp.cancel(K.subs({D: delta*eps, a: u/eps}))
    initial = sp.factor(sp.limit(eps*E, eps, 0))
    bracket = sp.factor(initial/(-2*u))
    assert sp.factor(bracket.subs(u, -1/delta)+6) == 0

    print("LOCAL_CERTIFICATE_VERIFY_PASS")

if __name__ == "__main__":
    main()
