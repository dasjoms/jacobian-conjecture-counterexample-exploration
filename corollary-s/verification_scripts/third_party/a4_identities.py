#!/usr/bin/env python3
"""A4: the displayed appendix identities, re-verified from scratch (stdlib).

Identities (exact polynomial/rational arithmetic on sparse polys over Q):
  (A.16)  Res_z(Q1n,Q2n) = -2(D-1)(r-1)^2 * B_D(a) * K_D(a,r),
          with Q1n, Q2n rebuilt from the Appendix A definitions:
            L = (D-1) - D a,  m = D(D+1),
            Q1 = E L + A a(r+1)L - (E+2Aa)((z-r)/(r(r-1)) - a(z-1)/(r-1)),
            Q2 = L(E/2 + Aa(r+2)/3) - (E+2Aa)((z-Dr+D-1)/(D(r-1)^2)
                                               - a(rz-(D+1)r+D)/((D+1)(r-1)^2)),
          where E = 2-6/m, A = -3+6/m, and Q1n/Q2n are the respective
          numerators (the construction below multiplies by the exact package
          denominators D(D+1)r(r-1) and D^2(D+1)^2(r-1)^2).
  (A.22)-(A.25)  Q1n(D,a,r, Z_D(a,r)) = 0 for Z = N_Z/D_Z as displayed.
  (H.8)/(H.9)   x^4 * G(D,x,r_0) + D*H(D,x) = 0,  G = x*K_D(x^-1,r),
          r_0 = -2 + x + 2D/x.
  (H.15)/(H.16) Z_D(x^-1,r_0) - (1-3D) = -D*J(D,x)/(4x^2(x-D)(D^2 x-3D^2+Dx-3D-3x+6)).
  (B.11)   Q1(a, 1/a) = (d-1)(a-1)(3d^2 a + d^2 + d - 12a)/(d(d+1))
          for sampled d in {4,5,6,13,61} (Q1 = the finite-d divided-difference
          equation, rebuilt from p_d).

The sympy-side reference for the same identities is
t2-proof/scripts/verify_appendix_supplements.py (items S1-S3) and
system_algebra.py's internal asserts; agreement of these two disjoint
implementations is the point of the third-party pass.
"""
from __future__ import annotations

import sys
from fractions import Fraction

from pp_poly import (n_add, n_sub, n_mul, n_scale, n_neg, n_pow, n_const,
                     n_var, n_monomial, r_add, r_sub, r_mul, r_is_zero)

# variable index map: 0 = D, 1 = a, 2 = r, 3 = z   (x used in 2-var section: 0 = D, 1 = x)
ZERO4: dict = {}
D4 = n_var(0, 4)
A4 = n_var(1, 4)
R4 = n_var(2, 4)
Z4 = n_var(3, 4)
ONE4 = n_const(Fraction(1), 4)


def const4(c):
    return n_const(Fraction(c), 4)


def build_Q_hats():
    """(Q1n_hat, Q2n_hat): integer polys equal to the package's Q1n, Q2n."""
    m = n_mul(D4, n_add(D4, ONE4))                       # D(D+1)
    L = n_sub(n_sub(D4, ONE4), n_mul(D4, A4))            # (D-1) - D a
    two_m_6 = n_sub(n_scale(m, Fraction(2)), const4(6))  # 2m-6
    six_3m = n_sub(const4(6), n_scale(m, Fraction(3)))   # 6-3m
    EApoly = n_add(two_m_6, n_scale(n_mul(six_3m, A4), Fraction(2)))
    r_m_1 = n_sub(R4, ONE4)
    r_p_1 = n_add(R4, ONE4)
    # ---- Q1n_hat = r(r-1)(2m-6)L + r(r-1)(6-3m) a (r+1) L - EApoly[(z-r) - a r (z-1)]
    t1 = n_mul(n_mul(n_mul(R4, r_m_1), two_m_6), L)
    t2 = n_mul(n_mul(n_mul(n_mul(R4, r_m_1), six_3m), A4), n_mul(r_p_1, L))
    t3 = n_mul(EApoly, n_sub(n_sub(Z4, R4), n_mul(n_mul(A4, R4), n_sub(Z4, ONE4))))
    Q1n = n_sub(n_add(t1, t2), t3)
    # ---- Q2n_hat = D(D+1)(r-1)^2 [(m-3)L + (2-m) a (r+2) L]
    #                - (D+1) EApoly (z - D r + D - 1)
    #                + D EApoly a (r z - (D+1) r + D)
    m_3 = n_sub(m, const4(3))
    two_m = n_sub(const4(2), m)
    r_p_2 = n_add(R4, const4(2))
    base = n_mul(n_mul(n_mul(D4, n_add(D4, ONE4)), n_mul(r_m_1, r_m_1)),
                 n_add(n_mul(m_3, L), n_mul(n_mul(two_m, A4), n_mul(r_p_2, L))))
    u3 = n_mul(n_add(D4, ONE4), n_mul(EApoly, n_add(n_sub(Z4, n_mul(D4, R4)), n_sub(D4, ONE4))))
    u4 = n_mul(n_mul(D4, EApoly), n_mul(A4, n_add(n_sub(n_mul(R4, Z4), n_mul(n_add(D4, ONE4), R4)), D4)))
    Q2n = n_add(n_sub(base, u3), u4)
    return Q1n, Q2n


def build_B_K():
    """B_D(a) and K = A_K r^2 + B_K r + C_K from (A.18)-(A.20)."""
    Bfac = n_add(n_sub(n_scale(n_mul(n_mul(D4, D4), A4), Fraction(3)), n_mul(D4, D4)),
                 n_add(n_sub(n_scale(n_mul(D4, A4), Fraction(3)), D4),
                       n_sub(const4(3), n_scale(A4, Fraction(6)))))
    AK = n_mul(n_mul(n_mul(n_mul(D4, n_mul(A4, A4)), n_sub(D4, const4(2))),
                     n_add(D4, const4(2))),
               n_add(n_sub(n_mul(D4, A4), D4), ONE4))
    inner = n_add(n_sub(n_scale(n_mul(n_pow(D4, 3), A4), Fraction(2)), n_scale(n_pow(D4, 3), Fraction(2))),
                  n_add(n_neg(n_mul(D4, D4)),
                        n_add(n_scale(n_mul(D4, A4), Fraction(-8)),
                              n_add(n_scale(D4, Fraction(10)), const4(6)))))
    BK = n_mul(n_mul(A4, n_add(n_sub(n_mul(D4, A4), D4), ONE4)), inner)
    CK = {(4, 2, 0, 0): Fraction(-2), (4, 1, 0, 0): Fraction(3), (4, 0, 0, 0): Fraction(-1),
          (3, 1, 0, 0): Fraction(-1), (2, 2, 0, 0): Fraction(8), (2, 1, 0, 0): Fraction(-17),
          (2, 0, 0, 0): Fraction(6), (1, 1, 0, 0): Fraction(2), (1, 0, 0, 0): Fraction(-1),
          (0, 1, 0, 0): Fraction(12), (0, 0, 0, 0): Fraction(-6)}
    K = n_add(n_add(n_mul(AK, n_mul(R4, R4)), n_mul(BK, R4)), CK)
    return Bfac, K


def build_NZ():
    """mathcal N_Z from (A.25) as 3-var poly (vars D,a,r -> keys (i,j,k,0)),"""
    def mkey(d_, a_, r_, c):
        return { (d_, a_, r_, 0): Fraction(c) }
    terms = [
        (3, 2, 2, 3), (3, 2, 0, -3), (3, 1, 2, -3), (3, 1, 1, -2), (3, 1, 0, 5), (3, 0, 1, 2), (3, 0, 0, -2),
        (2, 2, 2, 3), (2, 2, 0, 3), (2, 1, 1, -2), (2, 1, 0, -6), (2, 0, 0, 2),
        (1, 2, 2, -6), (1, 2, 0, 12), (1, 1, 2, 9), (1, 1, 1, 6), (1, 1, 0, -23), (1, 0, 1, -8), (1, 0, 0, 10),
        (0, 2, 0, -12), (0, 1, 2, -6), (0, 1, 0, 24), (0, 0, 1, 6), (0, 0, 0, -12),
    ]
    P: dict = {}
    for d_, a_, r_, c in terms:
        P = n_add(P, mkey(d_, a_, r_, c))
    return P


def check_a16(Q1n, Q2n):
    """(A.16).  Linear-in-z resultant of the two hats vs the claimed product."""
    def lin_coeffs(P):
        q1: dict = {}
        q0: dict = {}
        for mk, c in P.items():
            (q1 if mk[3] == 1 else q0)[mk[:3] + (0,)] = c
        return q1, q0
    q1, q0 = lin_coeffs(Q1n)
    g1, g0 = lin_coeffs(Q2n)
    # Sylvester resultant of two linears = det [[q1, q0], [g1, g0]] = q1 g0 - q0 g1
    Res = n_sub(n_mul(q1, g0), n_mul(q0, g1))
    Bfac, K = build_B_K()
    D3l = {mk[:3] + (0,): c for mk, c in D4.items()}
    r_m_1 = n_sub({(0, 0, 1, 0): Fraction(1)}, const4(1))
    claimed = n_scale(n_mul(n_mul(n_mul(const4(-2), n_sub(D3l, const4(1))),
                                  n_mul(r_m_1, r_m_1)), n_mul(Bfac, K)), Fraction(1))
    diff = n_sub(Res, claimed)
    ok = not diff
    print(f"A4 (A.16): Res_z(Q1n,Q2n) == -2(D-1)(r-1)^2 B K : {ok} "
          f"(|Res|={len(Res)} terms)")
    return ok


def check_a22_25(Q1n):
    """Q1n(Z) = 0 polynomially: Q1n linear in z, check q1*NZ + q0*DZ == 0."""
    q1: dict = {}
    q0: dict = {}
    for mk, c in Q1n.items():
        (q1 if mk[3] == 1 else q0)[mk[:3] + (0,)] = c
    Bfac, _ = build_B_K()
    NZ = n_mul({(0, 0, 1, 0): Fraction(1)}, build_NZ())      # r * calN_Z
    DZ = n_scale(n_mul(n_sub(n_mul({(0, 1, 0, 0): Fraction(1)},
                                   {(0, 0, 1, 0): Fraction(1)}),
                             const4(1)), Bfac), Fraction(2))  # 2(ar-1)B
    ident = n_add(n_mul(q1, NZ), n_mul(q0, DZ))
    ok = not ident
    print(f"A4 (A.22)-(A.25): Q1n(D,a,r, N_Z/D_Z) == 0 : {ok}   (solution Z of the linear Q1 equation)")
    return ok


# ------------------------- 2-var (D,x) identities: (H.8)/(H.9), (H.15)/(H.16)
def two_var_kit():
    return n_var(0, 2), n_var(1, 2), n_const(Fraction(1), 2)


def check_h8_h9():
    Dv, Xv, ONE2 = two_var_kit()

    def c2(c):
        return n_const(Fraction(c), 2)

    # K_D(a, r) pieces with a = x^-1 handled symbolically by clearing powers of x:
    # AK(D,a) = D a^2 (D-2)(D+2)(D a - D + 1)
    # G = x * K_D(x^-1, r); identity: expand(G(D,x,r0)) * x^4 + D * H = 0
    # We build the polynomial x^4 G(D,x,r0) directly (see doc boundary notes).
    Dm2 = n_sub(Dv, c2(2))
    Dp2 = n_add(Dv, c2(2))
    # symAK := x^3 * AK(D, 1/x) = D (D-2)(D+2) (D - (D-1) x)
    symAK = n_mul(n_mul(n_mul(Dv, Dm2), Dp2),
                  n_sub(Dv, n_mul(n_sub(Dv, ONE2), Xv)))
    # symBK := x^3 * BK(D, 1/x) = (D - (D-1)x)(2D^3 - 2D^3 x - D^2 x - 8D + 10D x + 6x)
    innerB = n_add(n_sub(n_scale(n_pow(Dv, 3), Fraction(2)),
                         n_scale(n_mul(n_pow(Dv, 3), Xv), Fraction(2))),
                   n_add(n_neg(n_mul(n_mul(Dv, Dv), Xv)),
                         n_add(n_scale(Dv, Fraction(-8)),
                               n_add(n_scale(n_mul(Dv, Xv), Fraction(10)),
                                     n_scale(Xv, Fraction(6))))))
    symBK = n_mul(n_sub(Dv, n_mul(n_sub(Dv, ONE2), Xv)), innerB)
    # symCK := x^2 * CK(D, 1/x)
    # build symCK from CK(D,a) = sum c_ij D^i a^j with substitution a -> 1/x, times x^2:
    CK = {(4, 2): -2, (4, 1): 3, (4, 0): -1, (3, 1): -1, (2, 2): 8, (2, 1): -17,
          (2, 0): 6, (1, 1): 2, (1, 0): -1, (0, 1): 12, (0, 0): -6}
    symCK: dict = {}
    for (i, j), c in CK.items():
        # D^i a^j -> D^i x^{-j}, times x^2: D^i x^{2-j}  (j <= 2 here, OK polynomial)
        mk = (i, 2 - j)
        symCK[mk] = symCK.get(mk, Fraction(0)) + Fraction(c)
    symCK = {k: v for k, v in symCK.items() if v}

    # r0 = -2 + x + 2D/x;  R0 := x * r0 = x^2 - 2x + 2D  (poly); r0 = R0/x
    R0 = n_add(n_add(n_mul(Xv, Xv), n_scale(Xv, Fraction(-2))), n_scale(Dv, Fraction(2)))
    # x^4 G(D, x, r0) = x^5 [ AK(1/x) r0^2 + BK(1/x) r0 + CK(1/x) ]
    #                 = x^5 [ symAK/x^3 * R0^2/x^2 + symBK/x^3 * R0/x + symCK/x^2 ]
    #                 = symAK R0^2 + x symBK R0 + x^3 symCK
    x4G = n_add(n_mul(symAK, n_mul(R0, R0)),
                n_add(n_mul(Xv, n_mul(symBK, R0)),
                      n_mul(n_pow(Xv, 3), symCK)))
    # H(D,x) as displayed (H.9)
    Hterms = [
        ((5, 1), 4), ((5, 0), -4), ((4, 2), -4), ((3, 3), -2), ((3, 2), 6),
        ((3, 1), -16), ((3, 0), 16), ((2, 4), 2), ((2, 3), 4), ((2, 2), 12),
        ((1, 5), 1), ((1, 4), -3), ((1, 3), 12), ((1, 2), -28),
        ((0, 5), 1), ((0, 4), -8),
    ]
    Hp: dict = {}
    for (i, j), c in Hterms:
        Hp = n_add(Hp, {(i, j): Fraction(c)})
    Hp = n_mul(Hp, ONE2)
    ident = n_add(x4G, n_mul(Dv, Hp))
    ok = not ident
    print(f"A4 (H.8)/(H.9): x^4 G(D,x,r0) + D H(D,x) == 0 : {ok}   (G = x K_D(x^-1,r))")
    return ok


def check_h15_h16():
    Dv, Xv, ONE2 = two_var_kit()

    def c2(c):
        return n_const(Fraction(c), 2)

    # Z_D(a,r) = NZ/(2(ar-1) B),  NZ = r * calNZ, B = B_D(a)
    # compute Za := Z_D(1/x, r0) as rational (num, den) in (D,x):
    # r0 = R0/x ; calNZ(1/x, r0): polynomial expression after clearing x's:
    R0 = n_add(n_add(n_mul(Xv, Xv), n_scale(Xv, Fraction(-2))), n_scale(Dv, Fraction(2)))
    # calNZ(D, a, r) from (A.25); substitute a = 1/x, r = R0/x tracking the
    # x^-power explicitly per monomial.
    NZ3 = build_NZ()

    def as_rat(P):
        """returns (num, s) meaning P(D, 1/x, R0/x) = num / x^s."""
        terms = []
        smax = 0
        for (i, j, k, _), c in P.items():
            rk = n_pow(R0, k) if k else dict(ONE2)
            s = j + k
            smax = max(smax, s)
            terms.append((n_scale(rk, c), s, i))
        num: dict = {}
        for rkpoly, s, i in terms:
            shift_poly = {(i, smax - s): Fraction(1)}
            num = n_add(num, n_mul(rkpoly, shift_poly))
        return num, smax

    # B_D(a) at a = 1/x: B = 3D^2 a - D^2 + 3D a - D - 6a + 3
    # x * B(1/x) is polynomial: use (num,s): B(1/x) = (3D^2 - D^2 x + 3D - D x - 6 + 3x)/x
    Bnum = n_add(n_sub(n_scale(n_mul(Dv, Dv), Fraction(3)), n_mul(n_mul(Dv, Dv), Xv)),
                 n_add(n_sub(n_scale(Dv, Fraction(3)), n_mul(Dv, Xv)),
                       n_add(c2(-6), n_scale(Xv, Fraction(3)))))
    # Za = NZ/DZ: NZ = r calNZ => r0 * calNZ(1/x, r0)
    calNZ_num, calNZ_s = as_rat(NZ3)
    NZnum = n_mul(R0, calNZ_num)          # r0 * calNZ = (R0/x) * num/x^s
    NZ_s = calNZ_s + 1
    # ar - 1 = (R0/x)(1/x) - 1 = (R0 - x^2)/x^2
    # DZ = 2 (ar-1) B = 2 (R0 - x^2)/x^2 * Bnum/x = 2 (R0-x^2) Bnum / x^3
    DZnum = n_scale(n_mul(n_sub(R0, n_mul(Xv, Xv)), Bnum), Fraction(2))
    DZ_s = 3
    # Za = NZ/DZ = (NZnum x^{DZ_s}) / (DZnum x^{NZ_s})
    # 1 - 3D
    lhs1_num = n_mul(NZnum, n_pow(Xv, DZ_s))            # Za numerator over common
    lhs1_den = n_mul(DZnum, n_pow(Xv, NZ_s))
    # rhs = -D J / (4 x^2 (x-D) (D^2 x - 3D^2 + D x - 3D - 3x + 6))
    Jterms = [
        ((5, 1), 24), ((5, 0), -24), ((4, 3), 28), ((4, 2), -100), ((4, 1), 72), ((4, 0), -24),
        ((3, 5), 10), ((3, 4), -62), ((3, 3), 130), ((3, 2), -130), ((3, 0), 48),
        ((2, 7), 1), ((2, 6), -9), ((2, 5), 29), ((2, 4), -65), ((2, 3), 54), ((2, 2), 162), ((2, 1), -96),
        ((1, 6), -3), ((1, 5), -2), ((1, 4), 93), ((1, 3), -204), ((1, 2), 60),
        ((0, 7), -1), ((0, 6), 12), ((0, 5), -33), ((0, 4), 30),
    ]
    Jp: dict = {}
    for (i, j), c in Jterms:
        Jp = n_add(Jp, {(i, j): Fraction(c)})
    big_denom = n_scale(n_mul(n_mul(n_pow(Xv, 2), n_sub(Xv, Dv)),
                              n_add(n_sub(n_mul(n_mul(Dv, Dv), Xv), n_scale(n_mul(Dv, Dv), Fraction(3))),
                                    n_add(n_sub(n_mul(Dv, Xv), n_scale(Dv, Fraction(3))),
                                          n_add(n_scale(Xv, Fraction(-3)), c2(6))))), Fraction(4))
    # identity: Za - (1-3D) + D J / big_denom == 0
    # combine as (num/den): Za = lhs1_num/lhs1_den
    lhs = r_sub((lhs1_num, lhs1_den), (n_sub(ONE2, n_scale(Dv, Fraction(3))), ONE2))
    lhs = r_add(lhs, (n_mul(Dv, Jp), big_denom))
    ok = r_is_zero(lhs)
    print(f"A4 (H.15)/(H.16): Z_D(x^-1,r0) - (1-3D) == -D J/(4x^2(x-D)(...)) : {ok}")
    return ok


def check_b11():
    """(B.11): Q1(a, 1/a) vs claimed closed form, sampled d, 1-var Fraction polys."""
    ok_all = True
    for d in [4, 5, 6, 13, 61]:
        m = d * (d + 1)
        E = Fraction(2) - Fraction(6, m)
        A = Fraction(-3) + Fraction(6, m)
        # 1-var polies in 'a' as {exp: Fraction}: a -> key exponent (poly in a, possibly Laurent-free forms)
        # H(j) at r = 1/a: sum_{i=0..j} a^{-i}: H_j(a) = a^{-j} * (a^j + ... + 1):
        # S = H(d-2) - a H(d-1):
        #   a^{d-2} S = (a^{d-2}+...+a^0) - a*(a^{d-3}+...+a^{-1}) -> work with cleared:
        # clear by a^{d-1}:  S * a^{d-1} = a * sum_{i=0}^{d-2} a^i - sum_{i=0}^{d-1} a^i
        def H_cleared(j):
            # a^j H(j)(1/a) = sum_{i=0}^{j} a^{j-i} = geometric
            return {j - i: Fraction(1) for i in range(j + 1)}
        L = {0: Fraction(d - 1), 1: Fraction(-d)}
        def mul(P, Q):
            Rr: dict = {}
            for e1, c1 in P.items():
                for e2, c2 in Q.items():
                    Rr[e1 + e2] = Rr.get(e1 + e2, Fraction(0)) + c1 * c2
            return {e: c for e, c in Rr.items() if c}
        def add(P, Q):
            Rr = dict(P)
            for e, c in Q.items():
                nv = Rr.get(e, Fraction(0)) + c
                if nv:
                    Rr[e] = nv
                else:
                    Rr.pop(e, None)
            return Rr
        def scale(P, s):
            return {e: c * s for e, c in P.items()} if s else {}
        # Q1 = E L + A a (r+1) L - (E + 2Aa)(H_{d-2} - a H_{d-1}); at r = 1/a:
        # a(r+1) = a + 1 -> poly;  E + 2Aa -> scalar in a.
        # H_{d-2}(1/a) = sum_{i=0}^{d-2} a^{-i}; multiply by a^{d-1}: sum_{j=1}^{d-1} a^j
        Hdm2c = {j: Fraction(1) for j in range(1, d)}
        # a H_{d-1}(1/a): multiply by a^{d-1}: a^{d-1} * a * sum_{i=0}^{d-1} a^{-i} = a^d + ... + a = sum_{j=1}^{d} a^j
        aHdm1c = {j: Fraction(1) for j in range(1, d + 1)}
        S_c = add(Hdm2c, scale(aHdm1c, Fraction(-1)))      # = a^{d-1} S(a,1/a)
        # (E + 2 A a) factor: scalar-in-a poly {0: E, 1: 2A}
        EA = {0: E, 1: 2 * A}
        T1c = scale(L, E)                                   # E L
        T2c = scale(mul({0: Fraction(1), 1: Fraction(1)}, L), A)   # A (a+1) L
        T3c = mul(EA, S_c)                                  # (E+2Aa) * a^{d-1} S
        # the whole identity Q1(a,1/a) == claimed is multiplied by a^{d-1}:
        Q1_c = add(add({e + (d - 1): c for e, c in T1c.items()},
                       {e + (d - 1): c for e, c in T2c.items()}),
                   scale(T3c, Fraction(-1)))
        claimed = mul(mul(scale({0: Fraction(d - 1)}, Fraction(1)),
                          {0: Fraction(-1), 1: Fraction(1)}),
                      scale({0: Fraction(d * d + d), 1: Fraction(3 * d * d - 12)},
                            Fraction(1, d * (d + 1))))
        claimed_c = scale(claimed, Fraction(1))            # to be multiplied by a^{d-1}
        claimed_c = {e + (d - 1): c for e, c in claimed_c.items()}
        diff = add(Q1_c, scale(claimed_c, Fraction(-1)))
        ok = not diff
        ok_all &= ok
        print(f"A4 (B.11) d={d}: Q1(a,1/a) == claimed closed form : {ok}")
    return ok_all


def main():
    Q1n, Q2n = build_Q_hats()
    results = {
        "A.16": check_a16(Q1n, Q2n),
        "A.22-25": check_a22_25(Q1n),
        "H.8/H.9": check_h8_h9(),
        "H.15/H.16": check_h15_h16(),
        "B.11": check_b11(),
    }
    bad = [k for k, v in results.items() if not v]
    print(f"A4: {'ALL IDENTITIES PASS' if not bad else f'FAILURES: {bad}'}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
