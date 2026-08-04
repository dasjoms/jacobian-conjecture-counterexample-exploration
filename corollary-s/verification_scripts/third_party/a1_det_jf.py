#!/usr/bin/env python3
"""A1: det JF_d = 1 for d = 2..12, exact, zero-dependency.

Reconstructs the Keller map F_d = (F1,F2,F3) from the bundled definitions
(verification_scripts/check_keller2.py build_F):

    p(w) = E w + A w^2 + w^(d-1) - w^d,   m = d(d+1), E = 2-6/m, A = -3+6/m
    q(w) = integral of w p'(w)
    kappa = p'(1),  a_d = -(1+kappa)/(2+kappa)
    v = x y, t = x^2 z, u = 1+v, gamma = 1 + a_d v + t, w = u gamma
    beta = 1 + p(w)/gamma,  alpha = u + q(w)/gamma^2
    F1 = num(alpha)/x^2/den(alpha),  F2 = num(beta)/x/den(beta),  F3 = x gamma

All arithmetic is exact INTEGER polynomial arithmetic on sparse 3-variate
polynomials (bit-packed monomial keys).  Rational coefficients are cleared by
the observation that every coefficient of p and q has denominator dividing m,
while g0 = 3m-6 clears a_d; with S = m*g0 and GAM = S*gamma, W = u*GAM:

    P_d  := S^d p(W/S)     has integer coefficients  (asserted)
    Q_d  := S^(d+2) q(W/S) has integer coefficients  (asserted; the extra S
           factor clears the -d/(d+1) coefficient of w^(d+1) since d+1 | m)
    N1 = u S^d GAM^2 + Q_d            [F1 = N1 / (x^2 S^d     GAM^2)]
    N2 = S^(d-1) GAM + P_d            [F2 = N2 / (x   S^(d-1) GAM  )]
    N3 = x GAM                        [F3 = N3 / S]

The Jacobian det is then det = NUM / (S^(2d) x^6 GAM^6) with integer
numerator NUM assembled from the quotient rule; the identity det JF_d == 1 is
the *exact polynomial identity* NUM == S^(2d) * x^6 * GAM^6.
"""
from __future__ import annotations

import sys
import time
from fractions import Fraction

from pp_poly import i_key, i_add, i_sub, i_scale, i_mul, i_deriv, i_eq

X = {i_key(1, 0, 0): 1}
V_TERM = i_key(1, 1, 0)          # v = x y
T_TERM = i_key(2, 0, 1)          # t = x^2 z


def components(d: int):
    """integer-scaled component data (N1,N2,N3, GAM, S) as derived in the docstring."""
    m = d * (d + 1)
    g0 = 3 * m - 6
    S = m * g0
    u = {0: 1, V_TERM: 1}
    GAM = {0: m * g0, V_TERM: m * (6 - 4 * m), T_TERM: m * g0}   # = S * gamma, integer (asserted by construction)
    W = i_mul(u, GAM)

    def W_pow(k):
        R = {0: 1}
        for _ in range(k):
            R = i_mul(R, W)
        return R

    cp: dict = {}
    for k, c in [(1, Fraction(2) - Fraction(6, m)), (2, Fraction(-3) + Fraction(6, m)),
                 (d - 1, Fraction(1)), (d, Fraction(-1))]:
        cp[k] = cp.get(k, Fraction(0)) + c   # k-collisions at d=2 add, matching expand()
    cq: dict = {}
    for k, c in [(2, Fraction(m - 3, m)), (3, Fraction(2 * (2 - m), m)),
                 (d, Fraction(d - 1, d)), (d + 1, Fraction(-d, d + 1))]:
        cq[k] = cq.get(k, Fraction(0)) + c

    P = {}
    for k, c in cp.items():
        cf = c * S ** (d - k)
        assert cf.denominator == 1, f"integrality failed for P_d at d={d}, k={k}"
        P = i_add(P, i_scale(W_pow(k), cf.numerator))
    Q = {}   # Q_int = S^(d+2) * q(W/S)  (one extra S factor: the w^(d+1) coefficient -d/(d+1) needs d+1 | m)
    for k, c in cq.items():
        cf = c * S ** (d + 2 - k)
        assert cf.denominator == 1, f"integrality failed for Q_d at d={d}, k={k}"
        Q = i_add(Q, i_scale(W_pow(k), cf.numerator))

    GAM2 = i_mul(GAM, GAM)
    # alpha = u + q(w)/gamma^2 = [u S^d GAM^2 + Q_int] / (S^d GAM^2);  F1 = N1/(x^2 S^d GAM^2)
    N1 = i_add(i_scale(i_mul(u, GAM2), S ** d), Q)
    # beta = 1 + p(w)/gamma = [S^(d-1) GAM + P_int]/(S^(d-1) GAM);    F2 = N2/(x S^(d-1) GAM)
    N2 = i_add(i_scale(GAM, S ** (d - 1)), P)
    N3 = i_mul(X, GAM)
    return N1, N2, N3, GAM, S


def jac_entry_num(N, denom_parts, var):
    """F = N / (s * x^a * G^b) with denom_parts=(a,b) and GAM=G.
    Quotient rule numerator of d/dvar F, as integer poly:
       num = N' * x^a G^b - N * d/dvar(x^a G^b).
    (the scalar s is constant and cancels between the two products)"""
    a, b = denom_parts
    raise NotImplementedError  # replaced by explicit code below for clarity


def det_jf_num(d: int):
    N1, N2, N3, GAM, S = components(d)
    GAM2 = i_mul(GAM, GAM)
    xA = {i_key(2, 0, 0): 1}                       # x^2
    xB = {i_key(1, 0, 0): 1}                       # x
    # denominators: F1: x^2 G^2 ; F2: x G ; F3: scalar S
    # quotient-rule numerators per variable
    def row(N, xa_poly, a_pow, var):
        # F = N/(x^a_pow * G^g); G^g is xa_poly/x^a_pow factor: we pass full x^a G^g poly
        # num = N' * (x^a G^g) - N * d(x^a G^g)/dvar
        pass

    entries1 = []
    for var in range(3):
        Nv = i_deriv(N1, var)
        # D = x^2 G^2 ; dD/dvar = [2x G^2 if var==x] + x^2 * 2G * dG/dvar
        Dpoly = i_mul(xA, GAM2)
        Gv = i_deriv(GAM, var)
        Dp = i_scale(i_mul(i_mul(xA, GAM), Gv), 2)
        if var == 0:
            Dp = i_add(Dp, i_scale(i_mul(xB, GAM2), 2))
        entries1.append(i_sub(i_mul(Nv, Dpoly), i_mul(N1, Dp)))
    entries2 = []
    for var in range(3):
        Nv = i_deriv(N2, var)
        Dpoly = i_mul(xB, GAM)                     # x G
        Gv = i_deriv(GAM, var)
        Dp = i_mul(xB, Gv)                         # d(xG)/dvar = [G if var==x] + x dG/dvar
        if var == 0:
            Dp = i_add(Dp, GAM)
        entries2.append(i_sub(i_mul(Nv, Dpoly), i_mul(N2, Dp)))
    entries3 = [i_deriv(N3, var) for var in range(3)]

    # row-wise denominators: F1-row: S^d x^4 G^4 ; F2-row: S^(d-1) x^2 G^2 ; F3-row: S
    rows = [entries1, entries2, entries3]
    import itertools
    NUM = {}
    for perm in itertools.permutations(range(3)):
        sign = 1 if perm in [(0, 1, 2), (1, 2, 0), (2, 0, 1)] else -1
        pr = i_mul(i_mul(rows[0][perm[0]], rows[1][perm[1]]), rows[2][perm[2]])
        NUM = i_add(NUM, pr) if sign > 0 else i_sub(NUM, pr)
    return NUM, GAM, S


def check_det(d: int):
    t0 = time.time()
    NUM, GAM, S = det_jf_num(d)
    # expected: S^(2d) * x^6 * GAM^6   (common scalar/x/G powers from the row denominators)
    GAM2 = i_mul(GAM, GAM)
    GAM4 = i_mul(GAM2, GAM2)
    GAM6 = i_mul(GAM4, GAM2)
    expected = i_scale(i_mul({i_key(6, 0, 0): 1}, GAM6), S ** (2 * d))
    ok = i_eq(NUM, expected)
    dt = time.time() - t0
    print(f"A1 d={d}: det JF_d == 1 exact integer identity: {ok}   "
          f"(|NUM|={len(NUM)} terms, {dt:.1f}s)", flush=True)
    return ok


def main():
    ds = [int(x) for x in sys.argv[1:]] or list(range(2, 13))
    results = {d: check_det(d) for d in ds}
    bad = [d for d, ok in results.items() if not ok]
    print(f"A1: det JF_d = 1 for d in {ds}: {'ALL PASS' if not bad else f'FAILURES {bad}'}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
