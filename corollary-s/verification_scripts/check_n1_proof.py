#!/usr/bin/env python3
"""Corridor N1 certificate: p_d' is squarefree for EVERY d >= 2 (Theorem N1).

Companion machine check for docs/N1_SQFREE_ALL_D.md.  Write M = d(d+1) and

    P_d(w) := M * p_d'(w) = c0 + c1*w + c2*w^(d-2) + c3*w^(d-1),
    c0 = 2(M-3),  c1 = -6(M-2),  c2 = (d-1)M,  c3 = -dM

(the bundle's appendix-D display (D.2)).  Theorem N1 states that P_d has no
repeated root for any d >= 2, i.e. gcd(p_d', p_d'') = 1 for all d >= 2.

The proof (human-readable, ~2 pages, in the doc):
  Lemma 1:  an explicit combination of P_d and P_d' kills both top-degree
            terms, leaving 2M(d-1) * Q_d with Q_d a QUADRATIC whose
            coefficients are cubics in d.  Hence every repeated root of P_d
            is a root of Q_d and satisfies relation (i).
  Prop A/B: for any prime l >= 5 dividing d (case A) or d+1 (case B),
            reducing mod l pins the roots of Q_d and contradicts (i)
            (1/4 != 1/3 and d=4 vs d>=l>=5 in case A; 1/9 != 0 in case B).
  Lemma 3:  d(d+1) has no prime factor >= 5 only for d in {1,2,3,8}
            (Levi ben Gerson, 1343); d = 2, 3, 8 have explicit certificates.

What this script checks:
  (A) Lemma 1 SYMBOLICALLY in d for all d >= 4 at once -- placeholders
      U = w^(d-2), V = w^(d-1), T = w^(d-3) with the relations wU = V and
      wT = U; both intermediate combinations are recomputed from the
      definition, the V-terms must cancel identically, and the residual
      lhs - 2M(d-1)Q_d must be exactly zero as a polynomial in (d, w).
      Additionally the identity is re-expanded exactly for d = 4..399.
  (B) the Proposition A / Proposition B tables (every valuation and every
      residue) and both contradictions, re-derived from the raw coefficient
      formulas for EVERY pair (d, l) with 4 <= d <= dmax and l >= 5 prime
      dividing d(d+1): 15 145 pairs at dmax = 5000 (case A: 7 572,
      case B: 7 573; 868 of them with v_l >= 2), zero failures.
  (C) Lemma 3 by direct sweep: d(d+1) is 3-smooth exactly for
      d in {1,2,3,8} (all d <= 100 000), and |3^b - 2^a| = 1 has exactly
      the solutions (a,b) = (1,0),(1,1),(2,1),(3,2) for a < 70, b < 45.
  (D) the exceptions d = 2, 3, 8 recomputed from the seed: gcd(P_d, P_d')
      has degree 0 over Q; the mod-5 certificates of the doc's exceptions
      table reproduce (gcd mod 5 = 1, leading coefficient mod 5 = 4, so the
      reduction is good).
  (E) an independent cross-check of the theorem itself: gcd(p_d', p_d'') = 1
      over Q for d = 2..120 (p_d derived straight from the seed), and
      resultant(Q_d, P_d) != 0 over Q for d = 4..79, 100, 150, 200.

Self-tests (AssertionError on any violation):
  * the symbolic-in-d identity holds identically (V-terms cancel, residual
    zero) and every per-d expansion agrees;
  * every table entry of cases A and B matches the raw coefficient formulas
    and both contradictions are arithmetically forced -- zero failures;
  * at the default dmax = 5000 the pair counts equal the constants 7 572
    (A), 7 573 (B) and the v_l >= 2 count equals 868;
  * the 3-smooth exceptional set is exactly {1, 2, 3, 8};
  * the two seed normalizations (displayed seed polynomial vs the E/A
    closed form used by check_sqfree_holes.py) agree, and M*p_d' matches
    the (D.2) coefficient display at every d tested;
  * the doc's exceptions table values: P_2 = 12 - 36w exactly,
    P_3 = -36*w^2 - 36*w + 18 with discriminant -= 3 mod 5,
    P_8 = -576*w^7 + 504*w^6 - 420*w + 138;
  * all direct gcd/resultant cross-checks in (E) return trivial.

Prints N1_PROOF_CHECKS_PASS on success.  Runtime: ~4 s.
Usage: python3 check_n1_proof.py [dmax]    (default dmax = 5000)
"""
import sys

import sympy as sp
from sympy import Poly, Rational, expand, factorint, gcd, resultant, simplify, symbols

d, w = symbols("d w")


def seed_p(dd):
    """p_d from the displayed seed (review packet normalization note)."""
    M = dd * (dd + 1)
    return expand(2 * w - 3 * w**2 + w * (1 - w) * (w ** (dd - 2) - Rational(6, M)))


def seed_p_closed(dd):
    """p_d from the E/A closed form used by check_sqfree_holes.py."""
    M = dd * (dd + 1)
    E = 2 - Rational(6, M)
    A = -3 + Rational(6, M)
    return expand(E * w + A * w**2 + w ** (dd - 1) - w**dd)


def P_from_seed(dd):
    """P_d = M * p_d', as a Poly in w over Q."""
    M = dd * (dd + 1)
    return Poly(expand(M * sp.diff(seed_p(dd), w)), w)


def Q_coeffs(dd):
    """Coefficients (A_d, B_d, C_d) of the elimination quadratic Q_d."""
    return (
        3 * dd * (dd - 2) * (dd + 2),
        -(4 * dd**3 - 5 * dd**2 - 18 * dd + 18),
        dd**3 - dd**2 - 5 * dd + 6,
    )


def c_coeffs(dd):
    """Coefficients (c_0, c_1, c_2, c_3) of P_d (the (D.2) display)."""
    M = dd * (dd + 1)
    return (2 * (M - 3), -6 * (M - 2), (dd - 1) * M, -dd * M)


def vl(n, l):
    n = int(n)
    v = 0
    while n % l == 0:
        n //= l
        v += 1
    return v


def step_a_symbolic_lemma1():
    """Lemma 1 identically in Z[d][w] (all d >= 4 at once)."""
    M = d * (d + 1)
    c0 = 2 * (M - 3)
    c1 = -6 * (M - 2)
    c2 = (d - 1) * M
    c3 = -d * M
    U, V, T = symbols("U V T")  # U = w^(d-2), V = w^(d-1), T = w^(d-3)
    P = c0 + c1 * w + c2 * U + c3 * V
    wPp = c1 * w + c2 * (d - 2) * U + c3 * (d - 1) * V  # w * P_d'  (wT = U, wU = V)

    combo1 = expand((d - 1) * P - wPp)  # claim: (d-1)c0 + (d-2)c1 w + c2 U
    assert simplify(combo1 - ((d - 1) * c0 + (d - 2) * c1 * w + c2 * U)) == 0
    combo2 = expand((d - 2) * P - wPp)  # claim: (d-2)c0 + (d-3)c1 w - c3 V
    assert simplify(combo2 - ((d - 2) * c0 + (d - 3) * c1 * w - c3 * V)) == 0

    lhs = expand(expand(c3 * w * combo1 + c2 * combo2).subs(w * U, V))
    assert not lhs.has(V), "top-degree cancellation failed: V survives"
    Aq, Bq, Cq = Q_coeffs(d)
    Q = Aq * w**2 + Bq * w + Cq
    assert expand(lhs - 2 * M * (d - 1) * Q) == 0, "Lemma 1 residual nonzero"
    print("A. Lemma 1 verified SYMBOLICALLY in d for ALL d>=4  [OK]")


def step_a_per_d():
    for dd in range(4, 400):
        Md = dd * (dd + 1)
        c0, c1, c2, c3 = c_coeffs(dd)
        Pd = Poly(c0 + c1 * w + c2 * w ** (dd - 2) + c3 * w ** (dd - 1), w)
        L1 = (dd - 1) * c3 * w + (dd - 2) * c2
        L2 = c3 * w**2 + c2 * w
        Aq, Bq, Cq = Q_coeffs(dd)
        resid = expand(L1 * Pd.as_expr() - L2 * Pd.diff(w).as_expr()
                       - 2 * Md * (dd - 1) * (Aq * w**2 + Bq * w + Cq))
        assert resid == 0, f"Lemma 1 per-d fails at d={dd}"
    print("A'. per-d identity d=4..399: OK")


def step_b_case_tables(dmax):
    """Re-derive every table entry and both contradictions from raw formulas."""
    def inv(a, l):
        return pow(int(a) % l, -1, l)

    nA = nB = hiq = nfail = 0
    for dd in range(4, dmax + 1):
        primes_d = [q for q in factorint(dd) if q >= 5]
        primes_d1 = [q for q in factorint(dd + 1) if q >= 5]
        Md = dd * (dd + 1)
        c0, c1, c2, c3 = c_coeffs(dd)
        Aq, Bq, Cq = Q_coeffs(dd)
        for l in primes_d:  # case A: l | d
            nA += 1
            a = vl(dd, l)
            hiq += a >= 2
            checks = [
                dd >= l >= 5,               # premises (the d=4 escape clause)
                dd != 4,
                c0 % l != 0, (c0 - (-6)) % l == 0,      # c_0  -= -6, unit
                c1 % l != 0, (c1 - 12) % l == 0,        # c_1  -= 12, unit
                vl(c2, l) == a,                          # v(c_2) = a
                vl(Aq, l) == a,                          # v(A_d) = a
                Bq % l != 0, (Bq - (-18)) % l == 0,      # B_d -= -18, unit
                Cq % l != 0, (Cq - 6) % l == 0,          # C_d -= 6, unit
                # case v(alpha)=0: (i) mod l forces alpha_bar = 1/4 ...
                (6 * inv(24, l)) % l == inv(4, l),
                # ... while Q_d mod l (leading term dies) forces 1/3:
                (-Cq * inv(Bq, l)) % l == inv(3, l),
                inv(3, l) != inv(4, l),                  # the contradiction
                # case v(alpha)=-a: v(lhs(i)) = -a(d-3) vs v(rhs(i)) = -a,
                # so d = 4 -- excluded by dd >= l >= 5 (checked above).
            ]
            if not all(checks):
                nfail += 1
                print("  FAIL (case A)", dd, l, [i for i, c in enumerate(checks) if not c])
        for l in primes_d1:  # case B: l | d+1
            nB += 1
            b = vl(dd + 1, l)
            hiq += b >= 2
            checks = [
                l >= 5,
                c0 % l != 0, (c0 - (-6)) % l == 0,      # c_0  -= -6
                c1 % l != 0, (c1 - 12) % l == 0,        # c_1  -= 12
                vl(c2, l) == b >= 1,                     # v(c_2) = b >= 1
                Aq % l != 0, (Aq - 9) % l == 0,          # A_d -= 9
                Bq % l != 0, (Bq - (-27)) % l == 0,      # B_d -= -27
                Cq % l != 0, (Cq - 9) % l == 0,          # C_d -= 9
                # (i) mod l forces alpha_bar = 1/3 ...
                (12 * inv(36, l)) % l == inv(3, l),
                # ... but Q_d/9 -= X^2 - 3X + 1 evaluates there to 1/9 != 0:
                (inv(3, l) ** 2 - 3 * inv(3, l) + 1) % l == inv(9, l),
                inv(9, l) != 0,                          # the contradiction
            ]
            if not all(checks):
                nfail += 1
                print("  FAIL (case B)", dd, l, [i for i, c in enumerate(checks) if not c])
    print(f"B. (d,l) pairs checked: {nA + nB} (A:{nA}, B:{nB}), v_l>=2 cases: {hiq}, failures: {nfail}")
    assert nfail == 0
    if dmax == 5000:
        assert (nA, nB, hiq) == (7572, 7573, 868), (nA, nB, hiq)


def step_c_lemma3():
    def smooth23(n):
        for p in (2, 3):
            while n % p == 0:
                n //= p
        return n == 1

    exc = [dd for dd in range(1, 100001) if smooth23(dd * (dd + 1))]
    assert exc == [1, 2, 3, 8], exc
    sols = [(a, b) for a in range(70) for b in range(45) if abs(3**b - 2**a) == 1]
    assert sols == [(1, 0), (1, 1), (2, 1), (3, 2)], sols
    print("C. Lemma 3: d(d+1) 3-smooth exactly for d in {1,2,3,8} (d<=100000);")
    print("   |3^b-2^a|=1 solutions (a<70,b<45): [(1,0),(1,1),(2,1),(3,2)]  [OK]")


def step_d_exceptions():
    # seed-agreement self-test (displayed seed vs E/A closed form)
    for dd in (2, 3, 8, 12, 25):
        assert expand(seed_p(dd) - seed_p_closed(dd)) == 0, f"seed mismatch at d={dd}"
    for dd in (2, 3, 8):
        Pd = P_from_seed(dd)
        c0, c1, c2, c3 = c_coeffs(dd)
        assert Pd == Poly(c0 + c1 * w + c2 * w ** (dd - 2) + c3 * w ** (dd - 1), w), \
            f"(D.2) coefficient display mismatch at d={dd}"
        g = gcd(Pd, Pd.diff(w))
        assert Poly(g, w).degree() == 0, f"gcd over Q nontrivial at d={dd}"
        coeffs = [int(c) % 5 for c in Pd.all_coeffs()]
        P5 = Poly(sum(c * w**k for k, c in enumerate(reversed(coeffs))), w, modulus=5)
        g5 = gcd(P5, P5.diff(w))
        assert Poly(g5, w).degree() == 0, f"mod-5 gcd nontrivial at d={dd}"
        assert coeffs[0] % 5 == 4, f"bad reduction at 5 for d={dd}"
    # tie out the doc's exceptions table exactly
    assert P_from_seed(2).as_expr() == 12 - 36 * w
    assert P_from_seed(3).as_expr() == -36 * w**2 - 36 * w + 18
    b_, a_, c_ = -36, -36, 18
    assert (b_**2 - 4 * a_ * c_) % 5 == 3, "d=3 discriminant mod 5"
    assert P_from_seed(8).as_expr() == -576 * w**7 + 504 * w**6 - 420 * w + 138
    print("D. exceptions d=2,3,8: gcd over Q degree 0; mod-5 certificates OK (lead -= 4 mod 5);")
    print("   P_2 = 12-36w, P_3 = -36w^2-36w+18 (disc -= 3 mod 5), P_8 = -576w^7+504w^6-420w+138  [OK]")


def step_e_crosscheck():
    for dd in range(2, 121):
        Pd = P_from_seed(dd)
        c0, c1, c2, c3 = c_coeffs(dd)
        assert Pd == Poly(c0 + c1 * w + c2 * w ** (dd - 2) + c3 * w ** (dd - 1), w), \
            f"(D.2) coefficient display mismatch at d={dd}"
        assert Poly(gcd(Pd, Pd.diff(w)), w).degree() == 0, f"gcd nontrivial at d={dd}"
    print("E1. gcd(p_d',p_d'')=1 over Q for d=2..120 (seed-derived; (D.2) display tied out)  [OK]")
    for dd in list(range(4, 80)) + [100, 150, 200]:
        Aq, Bq, Cq = Q_coeffs(dd)
        r = resultant(Aq * w**2 + Bq * w + Cq, P_from_seed(dd).as_expr(), w)
        assert r != 0, f"resultant vanishes at d={dd}"
    print("E2. resultant(Q_d,P_d) != 0 over Q for d=4..79,100,150,200  [OK]")


def main():
    dmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
    assert dmax >= 4
    step_a_symbolic_lemma1()
    step_a_per_d()
    step_b_case_tables(dmax)
    step_c_lemma3()
    step_d_exceptions()
    step_e_crosscheck()
    print("\nN1_PROOF_CHECKS_PASS")


if __name__ == "__main__":
    main()
