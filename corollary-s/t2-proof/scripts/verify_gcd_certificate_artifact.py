#!/usr/bin/env python3
"""Verify the finite-base gcd certificate using only the JSON artifact.

This does not reconstruct the T2 equations.  It checks the algebraic claim that
for every row in the artifact the stored primitive integer polynomials C and H
are coprime over Q, using the stored modular Bezout identities and the stored
Mignotte-bound margin.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

sys.set_int_max_str_digits(0)
x = sp.symbols("x")
ROOT = Path(__file__).resolve().parents[1]


def poly_from_low_integer(coeffs: list[int]) -> sp.Poly:
    return sp.Poly.from_list(list(reversed([int(c) for c in coeffs])), gens=x, domain=sp.ZZ)


def poly_from_low_mod(coeffs: list[int], p: int) -> sp.Poly:
    return sp.Poly.from_list(list(reversed([int(c) % p for c in coeffs])), gens=x, modulus=p)


def mignotte_bound_square(poly: sp.Poly) -> int:
    coeffs = [int(c) for c in poly.all_coeffs()]
    return (4 ** poly.degree()) * sum(c * c for c in coeffs)


def verify(path: Path) -> None:
    data = json.loads(path.read_text())
    for row in data["rows"]:
        d = int(row["d"])
        C = poly_from_low_integer(row["C_primitive_coefficients_low_to_high"])
        H = poly_from_low_integer(row["H_primitive_coefficients_low_to_high"])
        assert C.degree() == int(row["C_primitive_degree"]), d
        assert H.degree() == int(row["H_primitive_degree"]), d
        bound_square = mignotte_bound_square(C)
        assert str(bound_square) == row["mignotte"]["bound_square"], d
        product = 1
        for pc in row["prime_certificates"]:
            p = int(pc["p"])
            product *= p
            Cmod = poly_from_low_mod(row["C_primitive_coefficients_low_to_high"], p)
            Hmod = poly_from_low_mod(row["H_primitive_coefficients_low_to_high"], p)
            S = poly_from_low_mod(pc["S_coefficients_low_to_high"], p)
            T = poly_from_low_mod(pc["T_coefficients_low_to_high"], p)
            identity = S * Cmod + T * Hmod
            assert (identity - sp.Poly(1, x, modulus=p)).is_zero, (d, p)
        assert str(product) == row["prime_product"], d
        assert product * product > bound_square, d
        print(f"d={d}: artifact-only gcd certificate verified", flush=True)
    print("FINITE_GCD_CERTIFICATE_ARTIFACT_VERIFY_PASS")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("path", nargs="?", default=str(ROOT / "artifacts" / "finite_modular_certificates_4_60.json"))
    args = parser.parse_args()
    verify(Path(args.path))


if __name__ == "__main__":
    main()
