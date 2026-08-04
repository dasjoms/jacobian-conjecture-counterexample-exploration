#!/usr/bin/env python3
"""Why n = 5: the dimension count (exploratory note; NOT proof-critical).

For degree n = d + 1 the fiber polynomial f_T(w) = R(w) - P*w + Q moves through
an affine 2-plane of polynomials (only the coefficients of w^0, w^1 move) as
(P, Q) varies.  A missed target is a point of this plane lying in the powerful
locus (all roots multiple).  For each n = 3..7 and each partition of n into
parts >= 2 this script eliminates the root variables (with a saturation
enforcing distinct roots) and computes the actual locus in the (P, Q)-plane,
then compares it with the naive expected intersection dimension 2 + k - n,
where k = number of parts (= dimension of the stratum).

Table produced (cf. docs/WHY_N5.md and the one-pager's "Why n = 5" section):
  n = 3: stratum (3)   -> expected dim 0; actual locus = point (1/3, 1/27).
  n = 4: stratum (2,2) -> expected dim 0; actual locus = point (-1, -1).
  n = 5, 6, 7: every stratum empty; max expected dim < 0.

Self-tests:
  * the n = 3, 4 loci are single points and coincide with the bundle's
    certified hole points; the corresponding fiber polynomials equal the
    certified factorizations  -(w - 1/3)^3  and  -(w^2 + w - 2)^2 / 4
    (the same ones recomputed by check_sqfree_holes.py);
  * at n = 5, 6, 7 every stratum computes empty;
  * at every n the sign prediction (max expected dim >= 0) matches the
    computed answer (some stratum nonempty), else AssertionError.

Prints DIMENSION_COUNT_NOTE_PASS on success.  Runtime: seconds.
This script is explanatory; the certificates in the quick and standalone
tiers are the proof.
"""
import sympy as sp

w = sp.Symbol("w")
P, Q = sp.symbols("P Q")


def antiderivative_seed(d):
    """R(w) = integral of p_d, as a Poly in w (exact over Q)."""
    M = d * (d + 1)
    p = 2 * w - 3 * w**2 + w * (1 - w) * (w ** (d - 2) - sp.Rational(6, M))
    return sp.Poly(sp.integrate(sp.expand(p), w), w)


def partitions_min_part(n, lo=2):
    """Partitions of n with all parts >= lo, weakly decreasing."""
    found = []

    def rec(rem, hi, acc):
        if rem == 0:
            found.append(tuple(acc))
            return
        for first in range(min(rem, hi), lo - 1, -1):
            rec(rem - first, first, acc + [first])

    rec(n, n, [])
    return found


def stratum_equations(d, part):
    """Coefficient equations for f_T = lead * prod (w - b_i)^e_i.

    Returns (unknowns, equations, saturation polynomial).  The n top-degree
    coefficients already match by construction (both sides carry the leading
    coefficient of R), so j = 0..n-1 gives n equations in k roots + P, Q.
    """
    n = d + 1
    k = len(part)
    R = antiderivative_seed(d)
    lead = R.nth(n)
    bs = sp.symbols("b1:%d" % (k + 1))
    s = sp.Symbol("s")

    fT = R.as_expr() - P * w + Q
    g = sp.expand(lead * sp.prod((w - b) ** e for e, b in zip(part, bs)))
    diff = sp.Poly(g - fT, w)
    eqs = [sp.expand(diff.nth(j)) for j in range(n)]

    disc = sp.Integer(1)
    for i in range(k):
        for j in range(i + 1, k):
            disc *= bs[i] - bs[j]
    sat = sp.expand(s * disc - 1)  # s * disc - 1 = 0  <=>  roots pairwise distinct
    return list(bs) + [s], eqs, sat


def locus_in_PQ(d, part):
    """Groebner basis of the stratum's projection to the (P, Q)-plane.

    Returns the list of basis elements lying in Q[P, Q]; a singleton [1]
    means the stratum misses the fiber plane entirely.
    """
    elims, eqs, sat = stratum_equations(d, part)
    G = sp.groebner(eqs + [sat], *(elims + [P, Q]), order="lex")
    return [e for e in G.exprs if set(e.free_symbols) <= {P, Q}], G


def main():
    holes = {}
    for n in range(3, 8):
        d = n - 1
        found = []
        for part in partitions_min_part(n):
            elim, G = locus_in_PQ(d, part)
            k = len(part)
            expected = 2 + k - n
            status = "EMPTY" if list(G.exprs) == [sp.Integer(1)] else repr(
                [sp.factor(e) for e in elim])
            if expected >= 0 or status != "EMPTY":
                print(f"n={n} stratum {str(part):<9} k={k} expected dim {expected:+d} "
                      f"actual: {status}", flush=True)
            if status != "EMPTY":
                found.append((part, elim))
        holes[n] = found

    # --- self-tests against the certified holes ---------------------------
    assert [t[0] for t in holes[3]] == [(3,)], "n=3: expected exactly the (3) stratum"
    assert [t[0] for t in holes[4]] == [(2, 2)], "n=4: expected exactly the (2,2) stratum"

    sol3 = sp.solve(holes[3][0][1], [P, Q], dict=True)
    sol4 = sp.solve(holes[4][0][1], [P, Q], dict=True)
    assert sol3 == [{P: sp.Rational(1, 3), Q: sp.Rational(1, 27)}], sol3
    assert sol4 == [{P: -1, Q: -1}], sol4

    R3 = antiderivative_seed(2).as_expr()
    f3 = sp.expand(R3 - sp.Rational(1, 3) * w + sp.Rational(1, 27))
    assert sp.expand(f3 + (w - sp.Rational(1, 3)) ** 3) == 0, "n=3 factorization mismatch"
    R4 = antiderivative_seed(3).as_expr()
    f4 = sp.expand(R4 + w - 1)
    assert sp.expand(f4 + (w**2 + w - 2) ** 2 / 4) == 0, "n=4 factorization mismatch"

    for n in (5, 6, 7):
        assert holes[n] == [], f"n={n}: strata must all be empty, got {holes[n]}"
        maxk = max(len(p) for p in partitions_min_part(n))
        assert 2 + maxk - n < 0

    for n in range(3, 8):
        maxk = max(len(p) for p in partitions_min_part(n))
        predicted_hole = 2 + maxk - n >= 0
        assert predicted_hole == bool(holes[n]), f"n={n}: prediction/actual mismatch"

    print("n=3: (3)   -> point (1/3, 1/27)   [certified hole]")
    print("n=4: (2,2) -> point (-1, -1)      [certified hole]")
    print("n=5,6,7: all strata empty; predicted-vs-found MATCH at every n")
    print("DIMENSION_COUNT_NOTE_PASS")


if __name__ == "__main__":
    main()
