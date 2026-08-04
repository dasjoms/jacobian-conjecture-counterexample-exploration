#!/usr/bin/env python3
"""pp_poly -- zero-dependency polynomial kit for the third-party verifier.

Pure stdlib (ints, Fractions, dicts, tuples).  No sympy, nothing third-party.

Contents
  * GF(p) univariate polynomials (tuples of ints, ascending), with Euclid.
  * Exact n-variate sparse polynomials over Q (dict monomial-tuple -> Fraction).
  * Rational functions as (num, den) pairs.
  * Integer 3-variate polynomials with bit-packed monomial keys (fast path for
    the det JF_d computation).
  * Sylvester resultant over GF(p)[t2][t1] via fraction-free Bareiss.
  * Deterministic grid test: an n-variate rational identity of per-variable
    degree <= B_i holds iff it vanishes on a grid of size (B_i+1) per variable
    (exact, over any field of characteristic not dividing the denominators).

Run `python3 pp_poly.py --selftest` first -- the verifier is verified before
it verifies anything.
"""
from __future__ import annotations

import sys
from fractions import Fraction

# ============================================================ GF(p) univariate

def g_trim(a):
    i = len(a)
    while i > 0 and a[i - 1] == 0:
        i -= 1
    return a[:i]

def g_add(a, b, p):
    n = max(len(a), len(b))
    return g_trim(tuple(((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
                        for i in range(n)))

def g_sub(a, b, p):
    n = max(len(a), len(b))
    return g_trim(tuple(((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
                        for i in range(n)))

def g_mul(a, b, p):
    if not a or not b:
        return ()
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return g_trim(tuple(out))

def g_divmod(a, b, p):
    if not b:
        raise ZeroDivisionError("GF(p) division by zero polynomial")
    a = list(a)
    inv_lc = pow(b[-1], -1, p)
    q = [0] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        k = len(a) - len(b)
        c = a[-1] * inv_lc % p
        q[k] = c
        cb = c
        for j in range(len(b)):
            a[k + j] = (a[k + j] - cb * b[j]) % p
        while a and a[-1] == 0:
            a.pop()
    return g_trim(tuple(q)), g_trim(tuple(a))

def g_gcd(a, b, p):
    while b:
        _, r = g_divmod(a, b, p)
        a, b = b, r
    if not a:
        return ()
    inv = pow(a[-1], -1, p)
    return g_trim(tuple(c * inv % p for c in a))

def g_deriv(a, p):
    return g_trim(tuple((i * a[i]) % p for i in range(1, len(a))))

def g_eval(a, x0, p):
    acc = 0
    for c in reversed(a):
        acc = (acc * x0 + c) % p
    return acc

def g_deg(a):
    return len(a) - 1

# =============================== exact n-variate sparse polynomials over Q
# poly: dict {monomial tuple: Fraction}; zero poly == {}

def n_add(P, Q):
    R = dict(P)
    for m, c in Q.items():
        v = R.get(m)
        if v is None:
            R[m] = c
        else:
            nv = v + c
            if nv:
                R[m] = nv
            else:
                del R[m]
    return R

def n_neg(P):
    return {m: -c for m, c in P.items()}

def n_sub(P, Q):
    return n_add(P, n_neg(Q))

def n_scale(P, s: Fraction):
    if not s:
        return {}
    return {m: c * s for m, c in P.items()}

def n_mul(P, Q):
    if not P or not Q:
        return {}
    R: dict = {}
    for m1, c1 in P.items():
        for m2, c2 in Q.items():
            m = tuple(a + b for a, b in zip(m1, m2))
            R[m] = R.get(m, Fraction(0)) + c1 * c2
    return {m: c for m, c in R.items() if c}

def n_pow(P, k):
    R = {tuple([0] * n_nvars(P)): Fraction(1)} if P else {}
    if not P:
        return R
    base = P
    for _ in range(k):
        R = n_mul(R, base)
    return R

def n_nvars(P):
    return len(next(iter(P))) if P else 0

def n_const(c: Fraction, nvars: int):
    return {tuple([0] * nvars): Fraction(c)} if c else {}

def n_monomial(exps, c=Fraction(1)):
    return {tuple(exps): Fraction(c)} if c else {}

def n_var(i, nvars, c=Fraction(1)):
    e = [0] * nvars
    e[i] = 1
    return n_monomial(e, c)

def n_degrees(P):
    """per-variable degree bounds (exact degrees of the support)"""
    if not P:
        return tuple([-1])
    n = n_nvars(P)
    return tuple(max(m[i] for m in P) for i in range(n))

def n_eval(P, point, p=None):
    """evaluate at a tuple of ints; if p given, evaluate mod p (coeffs must
    have p-integral denominators); else exact over Q."""
    if p is None:
        acc = Fraction(0)
        for m, c in P.items():
            term = c
            for e, x0 in zip(m, point):
                if e:
                    term *= x0 ** e
            acc += term
        return acc
    acc = 0
    for m, c in P.items():
        term = c.numerator % p * pow(c.denominator % p, -1, p) % p
        for e, x0 in zip(m, point):
            if e:
                term = term * pow(x0 % p, e, p) % p
        acc = (acc + term) % p
    return acc

# rational function = (num, den), den != {}; no automatic gcd reduction
def r_add(F, G):
    N1, D1 = F
    N2, D2 = G
    return (n_add(n_mul(N1, D2), n_mul(N2, D1)), n_mul(D1, D2))

def r_sub(F, G):
    N2, D2 = G
    return r_add(F, (n_neg(N2), D2))

def r_mul(F, G):
    return (n_mul(F[0], G[0]), n_mul(F[1], G[1]))

def r_div(F, G):
    if not G[0]:
        raise ZeroDivisionError("rational division by zero")
    return (n_mul(F[0], G[1]), n_mul(F[1], G[0]))

def r_is_zero(F):
    return not F[0]

# ============================ integer 3-variate fast ring (bit-packed keys)
# monomial (X,Y,Z) with 0 <= X,Y,Z < 2^21 packed as (X<<42)|(Y<<21)|Z
def i_key(x, y, z):
    return (x << 42) | (y << 21) | z

I_X = i_key(1, 0, 0)
I_Y = i_key(0, 1, 0)
I_Z = i_key(0, 0, 1)

def i_add(P, Q):
    R = dict(P)
    for m, c in Q.items():
        nv = R.get(m, 0) + c
        if nv:
            R[m] = nv
        else:
            R.pop(m, None)
    return R

def i_scale(P, s):
    if not s:
        return {}
    return {m: c * s for m, c in P.items()}

def i_neg(P):
    return {m: -c for m, c in P.items()}

def i_sub(P, Q):
    return i_add(P, i_neg(Q))

def i_mul(P, Q):
    if not P or not Q:
        return {}
    R: dict = {}
    for m1, c1 in P.items():
        for m2, c2 in Q.items():
            k = m1 + m2
            R[k] = R.get(k, 0) + c1 * c2
    return {m: c for m, c in R.items() if c}

def i_div_x(P):
    """exact division by x: every monomial must have X >= 1 (asserted)."""
    R: dict = {}
    for m, c in P.items():
        x = m >> 42
        assert x >= 1, "division by x requested on a non-divisible polynomial"
        R[m - I_X] = c
    return R

def i_deriv(P, var):
    """partial derivative; var in {0,1,2} (x,y,z)."""
    shift = (42, 21, 0)[var]
    key = (I_X, I_Y, I_Z)[var]
    R: dict = {}
    for m, c in P.items():
        e = (m >> shift) & ((1 << 21) - 1)
        if e:
            nk = m - key
            R[nk] = R.get(nk, 0) + c * e
    return R

def i_eq(P, Q):
    return P == Q

# ============================ Sylvester/Bareiss resultant over GF(p)[t2][t1]
def sylvester_resultant_t1(A, B, p):
    """A, B: dicts {exp_t1: tuple-of-coeffs-in-t2 (GF(p) polys)}.
    Returns resultant w.r.t. t1 as GF(p) poly in t2 (fraction-free Bareiss)."""
    da = max(A) if A else -1
    db = max(B) if B else -1
    n = da + db
    if n == 0:
        return (1,)
    one = (1,)
    zero = ()
    M = [[zero] * n for _ in range(n)]
    # rows 0..db-1: shifted A; rows db..n-1: shifted B
    for i in range(db):
        for e, c in A.items():
            M[i][i + e] = c
    for i in range(da):
        for e, c in B.items():
            M[db + i][i + e] = c
    # Bareiss
    sign = 1
    prev = one
    for k in range(n - 1):
        if not M[k][k]:
            sw = -1
            for r in range(k + 1, n):
                if M[r][k]:
                    sw = r
                    break
            if sw < 0:
                return zero
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        pivot = M[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = g_sub(g_mul(M[i][j], pivot, p), g_mul(M[i][k], M[k][j], p), p)
                q, r = g_divmod(num, prev, p) if prev != one else (num, zero)
                assert not r, "Bareiss exactness violated"
                M[i][j] = q
        prev = pivot
        for i in range(k + 1, n):
            M[i][k] = zero
    det = M[n - 1][n - 1]
    if sign < 0:
        det = g_trim(tuple((-c) % p for c in det))
    return det

# ================================================================ grid prover
def grid_test_identity(F, bounds, p, offsets=None):
    """F: (num, den) over Z/p-compatible rationals.  Checks num == 0 as a
    polynomial of per-variable degree <= bounds by evaluating num on the grid
    prod_i (bounds[i]+1) of small distinct integers mod p.
    Exact theorem: a poly with per-var degree <= B_i vanishing on B_i+1
    distinct values in each variable is the zero polynomial (over any field),
    and char p does not divide any coefficient denominator."""
    import itertools
    nvars = len(bounds)
    grids = []
    for i, b in enumerate(bounds):
        base = offsets[i] if offsets else (2 + 3 * i)
        grids.append([base + j for j in range(b + 1)])
    num = F[0]
    for point in itertools.product(*grids):
        if n_eval(num, point, p) != 0:
            return False, point
    return True, None

# ================================================================== selftests
def selftest():
    # --- GF(p) engine
    p = 1009
    for (a, b) in [((1, 2, 3, 4, 5), (1, 1)), ((5, 0, 0, 3), (9, 7, 0, 2)), ((1,), (1, 2, 3, 4))]:
        q, r = g_divmod(a, b, p)
        assert g_add(g_mul(q, b, p), r, p) == g_trim(a)
        assert r == () or g_deg(r) < g_deg(b)
    f = g_trim((1, 2, 0, 3))
    g1 = g_mul(f, (1, 1, 1), p)
    g2 = g_mul(f, (2, 0, 1), p)
    monic_f = g_trim(tuple(c * pow(f[-1], -1, p) % p for c in f))
    assert g_gcd(g1, g2, p) == monic_f
    u, v = (1, 3, 3, 1), (2, 0, 5)
    assert g_deriv(g_mul(u, v, p), p) == g_add(g_mul(g_deriv(u, p), v, p), g_mul(u, g_deriv(v, p), p), p)
    xp = (0,) * p + (1,)
    assert g_deriv(xp, p) == ()
    f2 = g_mul(f, f, p)
    assert g_deg(g_gcd(f2, g_deriv(f2, p), p)) == g_deg(f)
    x0 = 17
    assert g_eval((1, 2, 3), x0, p) == (1 + 2 * x0 + 3 * x0 * x0) % p

    # --- n-variate exact ring
    X = n_var(0, 2)
    Y = n_var(1, 2)
    one2 = n_const(Fraction(1), 2)
    P = n_mul(n_add(X, one2), n_sub(X, one2))           # x^2 - 1
    Q = n_sub(n_mul(X, X), one2)
    assert P == Q
    R = n_mul(n_add(X, Y), n_add(X, Y))                  # (x+y)^2
    S = n_add(n_add(n_mul(X, X), n_mul(Y, Y)), n_scale(n_mul(X, Y), Fraction(2)))
    assert R == S
    assert n_degrees(n_pow(n_add(X, Y), 5)) == (5, 5)
    # binomial theorem spot: (x+y)^6 coefficient x^2 y^4 == 15
    P6 = n_pow(n_add(X, Y), 6)
    assert P6[(2, 4)] == 15
    # rational functions: (x^2-1)/(x-1) == x+1 checked by cross-multiplication
    F = (n_sub(n_mul(X, X), one2), n_sub(X, one2))
    G = (n_add(X, one2), one2)
    assert r_is_zero(r_sub(F, G))

    # --- integer 3-variate ring + bit packing
    A = {i_key(1, 0, 0): 2, i_key(0, 1, 0): -3}
    B = {i_key(0, 0, 1): 5}
    C = i_mul(A, B)
    assert C == {i_key(1, 0, 1): 10, i_key(0, 1, 1): -15}
    assert i_deriv(C, 0) == {i_key(0, 0, 1): 10}
    assert i_deriv(C, 1) == {i_key(0, 0, 1): -15}
    assert i_deriv(C, 2) == {i_key(1, 0, 0): 10, i_key(0, 1, 0): -15}
    assert i_div_x({i_key(2, 1, 0): 7}) == {i_key(1, 1, 0): 7}
    # chain: (x+y)^2 via integer ring with substituted keys
    vx = i_key(1, 1, 0)
    sq = i_mul({vx: 1, i_key(2, 0, 1): 1}, {vx: 1, i_key(2, 0, 1): 1})
    assert sq[i_key(2, 2, 0)] == 1 and sq[i_key(3, 1, 1)] == 2 and sq[i_key(4, 0, 2)] == 1

    # --- Sylvester/Bareiss resultant vs direct computation
    # Res_x(x^2 - 2, x - 3) = f(3)-ish: for monic linear B: Res = A(3) * sign...
    Ap = {0: g_trim(((p - 2) % p,)), 2: (1,)}          # x^2 - 2
    Bp = {0: ((p - 3) % p,), 1: (1,)}                  # x - 3
    res = sylvester_resultant_t1(Ap, Bp, p)
    # resultant(x^2-2, x-3) = product over roots: (3^2-2) = 7 (up to sign convention)
    assert res in ((7,), ((p - 7),)), res
    # bivariate: Res_x(y*x - 1, x + 2y) over GF(p)[y] = y*(-2y) - 1 ... verify vs direct
    A2 = {0: ((p - 1) % p,), 1: (0, 1)}                # y*x - 1
    B2 = {0: (0, 2), 1: (1,)}                          # 2y + x
    res2 = sylvester_resultant_t1(A2, B2, p)
    # Res = lc_B^1 * A(-2y) = y*(-2y) - 1 = -2y^2 - 1   (deg A in x is 1)
    expect = g_trim(((p - 1) % p, 0, (p - 2) % p))
    assert res2 == expect or res2 == g_trim(tuple((-c) % p for c in expect)), (res2, expect)

    # --- grid prover catches exactly the degree bound phenomenon
    # f(x) = x*(x-2)...(x-2B) has degree B+1 and vanishes on grid {2,...,B+2} but is nonzero
    Bdeg = 3
    base = 2
    Fpoly = {(): Fraction(1)}
    XX = n_var(0, 1)
    for j in range(Bdeg + 1):
        Fpoly = n_mul(Fpoly, n_sub(XX, n_const(Fraction(base + j), 1)))
    ok, bad = grid_test_identity((Fpoly, n_const(Fraction(1), 1)), (Bdeg,), 1009, offsets=(base,))
    assert not ok and bad is not None  # grid too small: must catch non-zeroness
    ok2, _ = grid_test_identity((Fpoly, n_const(Fraction(1), 1)), (Bdeg + 1,), 1009, offsets=(base,))
    # vanishes identically nowhere... Fpoly nonzero: with full grid B+2 points it still has roots only at B+1 of them
    assert not ok2
    zeroF = ({}, n_const(Fraction(1), 1))
    ok3, _ = grid_test_identity(zeroF, (2, 2), 1009)
    assert ok3
    print("PP_POLY_SELFTEST_PASS")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
    else:
        print(__doc__)
