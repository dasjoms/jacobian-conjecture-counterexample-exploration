#!/usr/bin/env python3
"""Consistency spot check beyond the certified finite range (OPT-IN, not tier-wired).

The packaged modular certificates prove gcd(C_d, H_d) = 1 exactly for d = 4..60,
and the large-degree stage (ell-adic analysis, Appendices D-I) together with the
necessity direction of Appendix C implies the same for every larger d.  This
script recomputes gcd(C_d, H_d) exactly, using the packaged certificate pipeline
(certificate_one), for a requested range beyond d = 60 and asserts the expected
outcome at each degree.

Scope: a consistency spot check at the boundary between the finite certificates
and the large-degree argument - NOT a certificate, and deliberately NOT part of
any verification tier: certificate construction costs roughly 31 s per degree at
d = 61..66 on the release machine (Python 3.13, sympy 1.14.0).

Usage: python3 check_gcd_beyond_range.py [LO HI]      (default: 61 66)
Prints GCD_BEYOND_RANGE_PASS on success; exits nonzero otherwise.
"""
import os
import sys
import time

import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from system_algebra import generic_core
from finite_base import certificate_one


def main() -> None:
    lo = int(sys.argv[1]) if len(sys.argv) > 1 else 61
    hi = int(sys.argv[2]) if len(sys.argv) > 2 else 66
    core = generic_core()
    Znum, Zden = sp.together(core["Z"]).as_numer_denom()
    for d in range(lo, hi + 1):
        started = time.time()
        row = certificate_one(d, core["K"], Znum, Zden, return_poly_objects=True)
        Cpoly, Hpoly = row.pop("_Cpoly"), row.pop("_Hpoly")
        g = sp.gcd(Cpoly, Hpoly)
        assert g.is_one, (d, f"gcd(C_{d}, H_{d}) has degree {g.degree()}")
        print(
            f"d={d}: gcd(C_d, H_d) = 1 exact "
            f"(deg C = {Cpoly.degree()}, deg H = {Hpoly.degree()}, "
            f"{time.time() - started:.1f}s)",
            flush=True,
        )
    print("GCD_BEYOND_RANGE_PASS")


if __name__ == "__main__":
    main()
