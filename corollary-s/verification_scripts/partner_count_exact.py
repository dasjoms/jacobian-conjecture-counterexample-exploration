#!/usr/bin/env python3
"""Exact partner-uniqueness certificate for T1 at low degrees
(Corollary S, one-pager sect. 4, bullet 4).

Claim certified: over the residue field K = Q[t2]/Cof_d(t2), the tangency system
    A12(t1,t2) = (p(t1)-p(t2))/(t1-t2)               = 0,
    B12(t1,t2) = (R(t2)-R(t1)-p(t1)(t2-t1))/(t2-t1)^2 = 0   [second divided difference]
has EXACTLY ONE solution t1 for every root t2 of Cof_d, i.e. the Euclidean gcd of
A12 and B12, computed as polynomials in t1 over K (expression-level Euclid with
inversions modulo Cof_d), has degree 1.  Fully exact: no floating point, no
finite fields.

Self-tests asserted en route: the eliminant factorization
    Res_{t1}(A12,B12) = p_d'(t2) * Cof_d(t2)
holds with exact division, and deg Cof_d = (d-1)(d-2).  The preconditions of the
lemma (Cof_d squarefree, gcd(Cof_d, p_d') = 1) are certified in check_t1_exact.py
(exact section) and are not re-proved here; partner_count.py is the complementary
modular witness of the same degree-1 conclusion at rational roots over fresh
primes, and the certificate for general d is the d-uniform resultant-order
argument documented in the one-pager.

Usage: python3 partner_count_exact.py [d ...]      (default: 5 7)
Runtime on the release machine (Python 3.13, sympy 1.14.0): d = 5 ~ 1 s,
d = 7 ~ 31 s.  d = 9, 11 are hours-class in this expression-level implementation
and are not part of any verification tier (their certification route is the one
described above, not this script).
Prints PARTNER_COUNT_EXACT_PASS on success; exits nonzero otherwise.
"""
import sys
import time

import sympy as sp

w, t1, t2 = sp.symbols("w t1 t2")


def p_compact(d: int) -> sp.Poly:
    """The package seed p_d(t) = E t + A t^2 + t^(d-1) - t^d (same instance as
    check_t1_exact.py / partner_count.py)."""
    m = d * (d + 1)
    E = 2 - sp.Rational(6) / m
    A = -3 + sp.Rational(6) / m
    return sp.Poly(E * w + A * w**2 + w ** (d - 1) - w**d, w)


def tangency_system(d: int) -> tuple[sp.Expr, sp.Expr]:
    """A12, B12: the two divided differences defining the partner relation."""
    p = p_compact(d).as_expr()
    R = sp.integrate(p, w)
    P1, P2 = p.subs(w, t1), p.subs(w, t2)
    R1, R2 = R.subs(w, t1), R.subs(w, t2)
    A12 = sp.cancel((P1 - P2) / (t1 - t2))
    B12 = sp.cancel((R2 - R1 - P1 * (t2 - t1)) / (t2 - t1) ** 2)
    return A12, B12


def cofactor_exact(d: int, A12: sp.Expr, B12: sp.Expr) -> sp.Expr:
    """Cof_d as the exact cofactor of p_d' in the eliminant Res_{t1}(A12,B12)."""
    E_res = sp.resultant(A12, B12, t1)
    pder = sp.diff(p_compact(d).as_expr(), w).subs(w, t2)
    quo, rem = sp.div(E_res, pder, t2)
    assert sp.expand(rem) == 0, (d, "eliminant not exactly divisible by p_d'")
    Cof = sp.expand(quo)
    assert sp.degree(Cof, t2) == (d - 1) * (d - 2), (d, sp.degree(Cof, t2))
    return Cof


def partner_gcd_degree(d: int) -> int:
    """deg_{t1} gcd(A12,B12) over K = Q[t2]/Cof_d, by exact Euclid in K[t1]."""
    started = time.time()
    A12, B12 = tangency_system(d)
    Cof = cofactor_exact(d, A12, B12)
    print(
        f"d={d}: eliminant factorization p_d' * Cof_d exact; "
        f"deg Cof_d = {(d - 1) * (d - 2)}  [{time.time() - started:.1f}s]",
        flush=True,
    )

    def red(e):
        e = sp.expand(e)
        return sp.Integer(0) if e == 0 else sp.rem(e, Cof, t2)

    def deg1(e):
        e = sp.expand(e)
        return sp.degree(e, t1) if e != 0 else -1

    def lc1(e):
        return sp.LC(sp.Poly(sp.expand(e), t1))

    def inv(e):
        e = red(e)
        assert sp.expand(e) != 0, (d, "zero divisor encountered in K")
        return sp.invert(e, Cof, t2)

    def prem(f, g):
        """Pseudo-remainder of f by g in t1 with exact division in K."""
        while deg1(f) >= deg1(g):
            c = inv(lc1(g))
            f = red(sp.expand(f - sp.expand(lc1(f) * c) * t1 ** (deg1(f) - deg1(g)) * g))
            if sp.expand(f) == 0:
                return sp.Integer(0)
        return f

    f, g = red(A12), red(B12)
    if deg1(f) < deg1(g):
        f, g = g, f
    t0 = time.time()
    while True:
        r = prem(f, g)
        if sp.expand(r) == 0:
            break
        f, g = g, r
        if deg1(g) == 0:
            break
    assert deg1(g) >= 0, (d, "degenerate Euclidean descent")
    print(
        f"d={d}: Euclid over Q[t2]/Cof_d finished  [{time.time() - t0:.1f}s]; "
        f"deg_t1 gcd(A12,B12) = {deg1(g)}",
        flush=True,
    )
    return deg1(g)


def main() -> None:
    degrees = [int(s) for s in sys.argv[1:]] if len(sys.argv) > 1 else [5, 7]
    for d in degrees:
        got = partner_gcd_degree(d)
        assert got == 1, (d, f"expected exactly one partner per Cof-root, got degree {got}")
        print(f"d={d}: exactly one partner over every Cof_d-root  [asserted]", flush=True)
    print("PARTNER_COUNT_EXACT_PASS")


if __name__ == "__main__":
    main()
