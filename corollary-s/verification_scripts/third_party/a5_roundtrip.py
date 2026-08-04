#!/usr/bin/env python3
"""A5: attainment roundtrips through the fiber-bijection formulas, stdlib.

Mirrors verification_scripts/attain_roundtrip.py at d in {4, 6} with exact
Fraction arithmetic: for a deterministic rational point pt = (x,y,z),

    A,B,C = F_d(pt)                      (map evaluated via the integer-scaled
                                          components of a1_det_jf)
    P,Q   = B*C, C^2*A
    fT(w) = R_d(w) - P*w + Q             (R_d = integral of the seed p_d)
    w*    = (1+xy)(1+a_d xy + x^2 z)     is a SIMPLE root of fT
    x',y',z' = C/g, (w*/g - 1)/(C/g), (g - 1 - a_d(w*/g - 1))/(C/g)^2 , g = -fT'(w*)
    (x',y',z') == (x,y,z)                (bijection roundtrip)

A simple root of fT exhibits an attained preimage of the target of type (P,Q);
the roundtrip additionally certifies the inverse formulas written in the docs.
"""
from __future__ import annotations

import sys
from fractions import Fraction

from a1_det_jf import components

VPT = [
    (Fraction(2), Fraction(1, 2), Fraction(1)),
    (Fraction(1), Fraction(-3, 2), Fraction(2)),
    (Fraction(3, 2), Fraction(2, 3), Fraction(-1, 2)),
    (Fraction(1, 2), Fraction(2), Fraction(3)),
]


def i_eval(P, x, y, z):
    """evaluate integer 3-var poly (packed keys) at a Fraction point."""
    acc = Fraction(0)
    for m, c in P.items():
        ex = (m >> 42) & ((1 << 21) - 1)
        ey = (m >> 21) & ((1 << 21) - 1)
        ez = m & ((1 << 21) - 1)
        acc += c * (x ** ex) * (y ** ey) * (z ** ez)
    return acc


def seed_R(d: int):
    """(p coefficients dict k->Fraction, R univariate as list k->Fraction incl 0)."""
    m = d * (d + 1)
    cp: dict = {}
    for k, c in [(1, Fraction(2) - Fraction(6, m)), (2, Fraction(-3) + Fraction(6, m)),
                 (d - 1, Fraction(1)), (d, Fraction(-1))]:
        cp[k] = cp.get(k, Fraction(0)) + c
    R = {k + 1: c / (k + 1) for k, c in cp.items()}
    return cp, R


def a_d_coeff(d: int) -> Fraction:
    m = d * (d + 1)
    kappa = Fraction(-5) + Fraction(6, m)          # p'(1)
    return -(1 + kappa) / (2 + kappa)


def roundtrip(d: int, pts) -> int:
    N1, N2, N3, GAM, S = components(d)
    cp, R = seed_R(d)
    ad = a_d_coeff(d)
    ok_count = 0
    for (x0, y0, z0) in pts:
        g = i_eval(GAM, x0, y0, z0)
        A = i_eval(N1, x0, y0, z0) / (x0 ** 2 * S ** d * g ** 2)
        B = i_eval(N2, x0, y0, z0) / (x0 * S ** (d - 1) * g)
        C = i_eval(N3, x0, y0, z0) / S
        if A == 0 or C == 0:
            continue
        P, Q = B * C, C ** 2 * A
        fT = dict(R)
        fT[1] = fT.get(1, Fraction(0)) - P
        fT[0] = fT.get(0, Fraction(0)) + Q
        assert max(fT) == d + 1
        wstar = (1 + x0 * y0) * (1 + ad * x0 * y0 + x0 ** 2 * z0)
        val = sum(c * wstar ** k for k, c in fT.items())
        assert val == 0, f"prescribed point not a root at d={d}, pt={(x0,y0,z0)}"
        gam = -sum(k * c * wstar ** (k - 1) for k, c in fT.items() if k >= 1)
        assert gam != 0, f"root not simple at d={d}"
        xx = C / gam
        uu = wstar / gam
        yy = (uu - 1) / xx
        zz = (gam - 1 - ad * (uu - 1)) / xx ** 2
        assert (xx, yy, zz) == (x0, y0, z0), f"roundtrip mismatch at d={d}: {(xx,yy,zz)} != {(x0,y0,z0)}"
        ok_count += 1
        print(f"  A5 d={d} pt={(str(x0),str(y0),str(z0))}: root exists, simple, roundtrip exact")
    return ok_count


def main():
    total = 0
    for d in [4, 6]:
        n = roundtrip(d, VPT)
        print(f"A5 d={d}: {n}/{len(VPT)} exact roundtrips through the fiber-bijection formulas")
        total += n
    print(f"A5: {'PASS' if total == 2 * len(VPT) else 'FAIL'} ({total} roundtrips)")
    return 0 if total == 2 * len(VPT) else 1


if __name__ == "__main__":
    sys.exit(main())
