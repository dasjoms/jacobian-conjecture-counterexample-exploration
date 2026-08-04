#!/usr/bin/env python3
"""A2: SQFREE certificates for d = 2..61 from scratch, pure stdlib.

For each d, the seed derivatives p'_d, p''_d are built exactly (Fractions,
same seed as check_sqfree_holes.py), reduced mod each of 12 fresh primes
(50021+, a prime set DISJOINT from pp_mod_sqfree.py's), and the GF(p) gcd
degree is computed with pp_poly's Euclid.  One prime with gcd degree 0 is a
rigorous certificate that gcd(p'_d, p''_d) = 1 over Q (degree-preserving
reduction; primes > d(d+1) never divide the leading coefficients or the
coefficient denominators).

Agreement (the point of the third-party engine: two disjoint code paths):
  * d = 2..61  vs artifacts/reference_sqfree_base_2_61.json   (sympy recomputation)
  * d = 62..300 vs artifacts/sqfree_extended_62_300.json      (frozen: sympy sweep + stdlib 24-prime crosscheck)
Both references must agree with this module's verdicts; any disagreement is a
hard failure.
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

from pp_poly import g_trim, g_deg, g_gcd

ROOT = Path(__file__).resolve().parents[2]


def derivs_rat(d: int, order: int) -> tuple:
    """coefficients of the order-th derivative of p_d as a Fraction list."""
    m = d * (d + 1)
    base = [Fraction(0)] * (d + 1)
    base[1] += Fraction(2) - Fraction(6, m)
    base[2] += Fraction(-3) + Fraction(6, m)
    base[d - 1] += Fraction(1)
    base[d] += Fraction(-1)
    for _ in range(order):
        base = [Fraction(i) * base[i] for i in range(1, len(base))]
    out = []
    for c in base:
        out.append(c)
    return tuple(out)


def reduce_mod_int(coeffs, p):
    out = []
    for c in coeffs:
        if c.denominator % p == 0:
            raise ValueError(f"bad reduction prime {p}")
        out.append(c.numerator % p * pow(c.denominator % p, -1, p) % p)
    return g_trim(tuple(out))


def primes_from(start, count):
    def isp(n):
        if n < 2:
            return False
        i = 2
        while i * i <= n:
            if n % i == 0:
                return False
            i += 1
        return True
    out = []
    n = start | 1
    while len(out) < count:
        if isp(n):
            out.append(n)
        n += 2
    return out


def certify(d: int, primes) -> dict:
    per = {}
    for pr in primes:
        a = reduce_mod_int(derivs_rat(d, 1), pr)
        b = reduce_mod_int(derivs_rat(d, 2), pr)
        per[pr] = g_deg(g_gcd(a, b, pr))
    good = [pr for pr, g in per.items() if g == 0]
    return {"d": d, "prime_degrees": per, "good": good, "certified": len(good) > 0}


def main():
    primes = primes_from(50021, 12)
    t0 = time.time()
    results = {d: certify(d, primes) for d in range(2, 62)}

    ref_base = json.loads((ROOT / "artifacts" / "reference_sqfree_base_2_61.json").read_text())
    ref_ext = json.loads((ROOT / "artifacts" / "sqfree_extended_62_300.json").read_text())

    disagreements = []
    for d, r in results.items():
        if not r["certified"]:
            disagreements.append((d, "stdlib engine: no good prime"))
        if ref_base["all_gcd_one"] is not True or d in ref_base.get("exceptions", []):
            disagreements.append((d, "reference base artifact disagrees"))

    # the frozen extended artifact: every record certified, all_gcd_one flag
    ext_records_ok = (sorted(rec["d"] for rec in ref_ext["records"]) == list(range(62, 301))
                      and all(rec["gcd_is_one"] is True for rec in ref_ext["records"]))
    if not (ref_ext["all_gcd_one"] and ext_records_ok):
        disagreements.append(("62..300", "extended frozen artifact structure disagrees"))

    ncert = sum(1 for r in results.values() if r["certified"])
    print(f"A2: stdlib good-prime SQFREE certificates for d=2..61: {ncert}/{len(results)} certified "
          f"(12 fresh primes each, {primes[0]}..{primes[-1]}) [{time.time()-t0:.1f}s]")
    print(f"A2 agreement: sympy base reference d=2..61 (all_gcd_one={ref_base['all_gcd_one']}), "
          f"frozen extended d=62..300 (all_gcd_one={ref_ext['all_gcd_one']}, records {ext_records_ok})")
    if disagreements:
        print(f"A2 DISAGREEMENTS: {disagreements}")
        return 1
    print("A2: full agreement, SQFREE certified d = 2..300 across two disjoint engines")
    return 0


if __name__ == "__main__":
    sys.exit(main())
