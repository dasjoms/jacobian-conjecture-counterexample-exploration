#!/usr/bin/env python3
"""Generate modular Bezout certificates for the finite base.

For each d, let C_d and H_d be the two rational polynomials whose gcd is to be
proved equal to 1 over Q.  The certificate consists of several primes p and
polynomials S_p,T_p over F_p such that

    S_p*C_d + T_p*H_d = 1 mod p.

One prime alone is not a proof over Q, because a nonconstant integer factor can
reduce to a constant modulo a prime.  Therefore the certificate includes enough
primes that their product exceeds Mignotte's coefficient bound for any factor of
C_d.  If a primitive common factor existed over Q, each modular Bezout identity
would force all of its nonconstant coefficients to be divisible by p; divisibility
by the product, together with the height bound, forces those coefficients to be
zero, contradiction.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

from system_algebra import D, a, generic_core
from finite_base import certificate_one

sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
ART.mkdir(parents=True, exist_ok=True)


def primitive_integer(poly: sp.Poly) -> sp.Poly:
    return poly.clear_denoms(convert=True)[1].primitive()[1]


def poly_mod(poly: sp.Poly, p: int) -> sp.Poly:
    coeffs = [int(c) % p for c in poly.all_coeffs()]
    return sp.Poly.from_list(coeffs, gens=poly.gens[0], modulus=p)


def coeffs_low_to_high(poly: sp.Poly, p: int | None = None) -> list[int]:
    coeffs = list(reversed(poly.all_coeffs()))
    if p is None:
        return [int(c) for c in coeffs]
    return [int(c) % p for c in coeffs]


def poly_from_low(coeffs: list[int], p: int) -> sp.Poly:
    return sp.Poly.from_list(list(reversed([c % p for c in coeffs])), gens=a, modulus=p)


def mignotte_data(Cint: sp.Poly) -> dict[str, int]:
    coeffs = [int(c) for c in Cint.all_coeffs()]
    norm_square = sum(c * c for c in coeffs)
    degree = Cint.degree()
    # Bound B = 2^degree * sqrt(norm_square).  We compare product^2 against
    # bound_square = 4^degree * norm_square to avoid floating point.
    bound_square = (4 ** degree) * norm_square
    return {"degree": degree, "norm_square": norm_square, "bound_square": bound_square}


def primes_stream():
    p = 5
    while True:
        if sp.isprime(p):
            yield int(p)
        p += 1


def certify_one(d: int, K: sp.Expr, Znum: sp.Expr, Zden: sp.Expr) -> dict[str, object]:
    row = certificate_one(d, K, Znum, Zden, return_poly_objects=True)
    Cpoly = row.pop("_Cpoly")
    Hpoly = row.pop("_Hpoly")
    assert isinstance(Cpoly, sp.Poly) and isinstance(Hpoly, sp.Poly)
    assert row["gcd_is_one"]

    Cint = primitive_integer(Cpoly)
    Hint = primitive_integer(Hpoly)
    data = mignotte_data(Cint)
    product = 1
    prime_certs = []

    for p in primes_stream():
        Cmod = poly_mod(Cint, p)
        Hmod = poly_mod(Hint, p)
        if Cmod.is_zero or Hmod.is_zero:
            continue
        if not sp.gcd(Cmod, Hmod).is_one:
            continue
        S, T, G = sp.gcdex(Cmod, Hmod)
        identity = S * Cmod + T * Hmod
        assert (identity - sp.Poly(1, a, modulus=p)).is_zero
        prime_certs.append({
            "p": p,
            "S_coefficients_low_to_high": coeffs_low_to_high(sp.Poly(S, a, modulus=p), p),
            "T_coefficients_low_to_high": coeffs_low_to_high(sp.Poly(T, a, modulus=p), p),
        })
        product *= p
        if product * product > data["bound_square"]:
            break

    assert product * product > data["bound_square"]
    return {
        "d": d,
        "summary": row,
        "C_primitive_degree": Cint.degree(),
        "C_primitive_coefficients_low_to_high": coeffs_low_to_high(Cint),
        "H_primitive_degree": Hint.degree(),
        "H_primitive_coefficients_low_to_high": coeffs_low_to_high(Hint),
        "H_primitive_sha256": row["H_sha256"],
        "mignotte": {k: str(v) for k, v in data.items()},
        "prime_product": str(product),
        "number_of_primes": len(prime_certs),
        "prime_certificates": prime_certs,
    }


def verify_certificate_row(cert: dict[str, object], K: sp.Expr, Znum: sp.Expr, Zden: sp.Expr) -> None:
    d = int(cert["d"])
    row = certificate_one(d, K, Znum, Zden, return_poly_objects=True)
    Cint = primitive_integer(row.pop("_Cpoly"))
    Hint = primitive_integer(row.pop("_Hpoly"))
    assert coeffs_low_to_high(Cint) == cert["C_primitive_coefficients_low_to_high"]
    data = mignotte_data(Cint)
    product = 1
    for pc in cert["prime_certificates"]:
        p = int(pc["p"])
        product *= p
        Cmod = poly_mod(Cint, p)
        Hmod = poly_mod(Hint, p)
        S = poly_from_low(pc["S_coefficients_low_to_high"], p)
        T = poly_from_low(pc["T_coefficients_low_to_high"], p)
        identity = S * Cmod + T * Hmod
        assert (identity - sp.Poly(1, a, modulus=p)).is_zero, (d, p)
    assert product * product > data["bound_square"]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=4)
    parser.add_argument("--max", type=int, default=60)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()

    core = generic_core()
    Znum, Zden = sp.together(core["Z"]).as_numer_denom()
    rows = []
    for d in range(args.min, args.max + 1):
        cert = certify_one(d, core["K"], Znum, Zden)
        rows.append(cert)
        print(
            f"d={d}: primes={cert['number_of_primes']} product={cert['prime_product']} Hdeg={cert['H_primitive_degree']}",
            flush=True,
        )
        if args.verify:
            verify_certificate_row(cert, core["K"], Znum, Zden)

    output = {
        "range": [args.min, args.max],
        "certificate_type": "modular Bezout plus Mignotte bound",
        "proof_principle": (
            "For each listed p, S_p*C_d+T_p*H_d=1 mod p.  If a primitive "
            "nonconstant common factor over Q existed, all nonconstant coefficients "
            "of that factor would be divisible by every listed p.  The product of "
            "listed primes exceeds Mignotte's bound for factors of C_d, so this is impossible."
        ),
        "rows": rows,
    }
    target = ART / f"finite_modular_certificates_{args.min}_{args.max}.json"
    target.write_text(json.dumps(output, indent=2))
    print("wrote", target)


if __name__ == "__main__":
    main()
