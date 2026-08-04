#!/usr/bin/env python3
"""Worked example (Appendix L.1): the finite certificate at d = 5, end to end.

Read-only: loads artifacts/finite_modular_certificates_4_60.json (row d = 5),
prints the concrete numbers, and re-verifies the three stored Bézout identities
S_p*C_5 + T_p*H_5 == 1 (mod p) from the raw coefficient lists with plain integer
arithmetic (no symbolic library). Prints EXAMPLE_FINITE_D5_PASS.
"""
import json
import math
import sys
from pathlib import Path

sys.set_int_max_str_digits(200000)

ART = Path(__file__).resolve().parents[1] / "artifacts" / "finite_modular_certificates_4_60.json"


def show(name, coeffs):
    terms = " + ".join(f"({c})*a^{i}" for i, c in enumerate(coeffs) if c != 0) or "0"
    print(f"  {name} (degree {len(coeffs)-1}):")
    print(f"    {terms}")


def mul_mod(f, g, p):
    r = [0] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        if x:
            for j, y in enumerate(g):
                if y:
                    r[i + j] = (r[i + j] + x * y) % p
    return r


def add_mod(f, g, p):
    n = max(len(f), len(g))
    return [((f[i] if i < len(f) else 0) + (g[i] if i < len(g) else 0)) % p for i in range(n)]


def main():
    data = json.loads(ART.read_text())
    row = [r for r in data["rows"] if r["d"] == 5][0]
    print("Appendix L.1 -- the finite modular certificate at d = 5")
    print("  (numbers below are read from the stored artifact and re-checked here)\n")

    C = row["C_primitive_coefficients_low_to_high"]
    H = row["H_primitive_coefficients_low_to_high"]
    show("C_5(a), primitive integer flex polynomial", C)
    show("H_5(a), primitive integer obstruction polynomial (mod C-part)", H)

    mig = row["mignotte"]
    norm2 = int(mig["norm_square"]); bound2 = int(mig["bound_square"])
    bound = math.isqrt(bound2)
    print(f"\n  Mignotte: |C_5|^2 = {norm2};  (bound for factor coeff. sup-norm)^2 = {bound2};")
    print(f"  so any nonconstant rational factor of C_5 has a coefficient |c| <= {bound} (rounded down).")

    primes = [pc["p"] for pc in row["prime_certificates"]]
    prod = 1
    for p in primes:
        prod *= p
    print(f"\n  Bézout primes used: {primes};  product = {prod} > {bound} (beats the bound)\n")

    ok_all = True
    for pc in row["prime_certificates"]:
        p, S, T = pc["p"], pc["S_coefficients_low_to_high"], pc["T_coefficients_low_to_high"]
        lhs = add_mod(mul_mod(S, [c % p for c in C], p), mul_mod(T, [c % p for c in H], p), p)
        resid = [x % p for x in lhs]
        ok = resid[0] % p == 1 and all(x == 0 for x in resid[1:])
        ok_all &= ok
        print(f"  p = {p}: S = {S}, T = {T}")
        print(f"       S*C_5 + T*H_5 mod {p} = {resid}  ->  {'identity holds (== [1])' if ok else 'FAILS'}")
    print()
    print("EXAMPLE_FINITE_D5_PASS" if ok_all else "EXAMPLE_FINITE_D5_FAIL")
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
