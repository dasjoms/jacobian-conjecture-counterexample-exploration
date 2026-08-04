#!/usr/bin/env python3
"""A0: finite modular gcd certificates, re-verified from artifacts, stdlib only.

Input: t2-proof/artifacts/finite_modular_certificates_4_60.json
(the T2 finite range: gcd(C_d, H_d) = 1 over Q for 4 <= d <= 60).

For every d-row and every stored prime p with stored Bezout coefficients:
  * S_p*C_d + T_p*H_d = 1 as polynomials over GF(p)  (pure big-int arithmetic)
  * p is actually prime                        (deterministic Miller-Rabin)
  * the stored prime product matches the recomputed product, and
    product^2 > (Mignotte bound)^2             (exact big-integer comparison)
  * C_d, H_d are primitive over Z (coefficient gcd == 1) and monicity/shape
    fields match the artifact's own bookkeeping
The packaged implication (many good primes + bound => gcd = 1 over Q) is
Lemma/Appendix C.1's argument; this module re-verifies every arithmetic input
to that argument without any computer-algebra system.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for s in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == s:
            return True
        if n % s == 0:
            return False
    d_ = n - 1
    r = 0
    while d_ % 2 == 0:
        d_ //= 2
        r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d_, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def trim(a):
    i = len(a)
    while i > 0 and a[i - 1] == 0:
        i -= 1
    return a[:i]

def mulmod(A, B, p):
    if not A or not B:
        return []
    out = [0] * (len(A) + len(B) - 1)
    for i, ai in enumerate(A):
        if ai:
            ai %= p
            for j, bj in enumerate(B):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return trim(out)

def addmod(A, B, p):
    n = max(len(A), len(B))
    return trim([(A[i] % p if i < len(A) else 0) + (B[i] % p if i < len(B) else 0)
                 for i in range(n)])

def gcd_list(vals):
    from math import gcd
    g = 0
    for v in vals:
        g = gcd(g, abs(v))
    return g

def verify(path: Path):
    sys.set_int_max_str_digits(0)   # artifact stores 4000+-digit integers
    data = json.loads(path.read_text())
    rows = data["rows"]
    n_rows = 0
    n_primes = 0
    ds = []
    for row in rows:
        d = int(row["d"])
        ds.append(d)
        C = [int(c) for c in row["C_primitive_coefficients_low_to_high"]]
        H = [int(c) for c in row["H_primitive_coefficients_low_to_high"]]
        assert gcd_list(C) == 1, f"C_{d} not primitive"
        assert gcd_list(H) == 1, f"H_{d} not primitive"
        assert trim(C) == C and trim(H) == H, f"non-normalized storage at d={d}"
        assert int(row["C_primitive_degree"]) == len(C) - 1, f"C degree mismatch at d={d}"
        assert int(row["H_primitive_degree"]) == len(H) - 1, f"H degree mismatch at d={d}"
        norm_sq = sum(c * c for c in C)
        assert int(row["mignotte"]["norm_square"]) == norm_sq, f"norm_square mismatch at d={d}"
        bound_sq = (4 ** (len(C) - 1)) * norm_sq
        assert int(row["mignotte"]["bound_square"]) == bound_sq, f"bound_square mismatch at d={d}"
        assert int(row["mignotte"]["degree"]) == len(C) - 1
        prod = 1
        for pc in row["prime_certificates"]:
            p = int(pc["p"])
            assert is_prime(p), f"{p} not prime (d={d})"
            S = [int(c) for c in pc["S_coefficients_low_to_high"]]
            T = [int(c) for c in pc["T_coefficients_low_to_high"]]
            ident = addmod(mulmod(S, [c % p for c in C], p),
                           mulmod(T, [c % p for c in H], p), p)
            ident = trim([x % p for x in ident])
            assert ident == [1], f"Bezout identity fails at d={d}, p={p}: got {ident[:8]}"
            prod *= p
            n_primes += 1
        assert len(row["prime_certificates"]) == int(row["number_of_primes"])
        assert str(prod) == str(row["prime_product"]), f"prime product mismatch at d={d}"
        assert prod * prod > bound_sq, f"Mignotte margin fails at d={d}"
        s = row["summary"]
        assert int(s["gcd_degree"]) == 0 and s["gcd_is_one"] is True and int(s["d"]) == d
        assert int(s["flex_degree"]) == len(C) - 1 and int(s["H_degree_mod_C"]) == len(H) - 1
        n_rows += 1
    assert ds == list(range(4, 61)), f"row range mismatch: {ds}"
    print(f"A0: {n_rows} finite-certificate rows (d=4..60), {n_primes} Bezout identities "
          f"re-verified over GF(p), all products beat the Mignotte bound, all primes prime")
    return 0


if __name__ == "__main__":
    target = ROOT / "t2-proof" / "artifacts" / "finite_modular_certificates_4_60.json"
    sys.exit(verify(target))
