#!/usr/bin/env python3
"""Verify a finite modular certificate artifact."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

from system_algebra import D, a, generic_core
from finite_base import certificate_one
from finite_modular_certificates import primitive_integer, poly_mod, poly_from_low, coeffs_low_to_high, mignotte_data

sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parents[1]


def verify(path: Path) -> None:
    data = json.loads(path.read_text())
    core = generic_core()
    Znum, Zden = sp.together(core["Z"]).as_numer_denom()
    for cert in data["rows"]:
        d = int(cert["d"])
        row = certificate_one(d, core["K"], Znum, Zden, return_poly_objects=True)
        Cint = primitive_integer(row.pop("_Cpoly"))
        Hint = primitive_integer(row.pop("_Hpoly"))
        assert coeffs_low_to_high(Cint) == cert["C_primitive_coefficients_low_to_high"], d
        # Pin H_d against the artifact as well: exact primitive coefficients, stored
        # degree, and the digest of the rational H polynomial.
        assert Hint.degree() == int(cert["H_primitive_degree"]), d
        assert coeffs_low_to_high(Hint) == cert["H_primitive_coefficients_low_to_high"], d
        assert row["H_sha256"] == cert["H_primitive_sha256"], d
        mdata = mignotte_data(Cint)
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
        assert product * product > mdata["bound_square"], d
        print(f"d={d}: certificate verified ({len(cert['prime_certificates'])} primes)", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("path", nargs="?", default=str(ROOT / "artifacts" / "finite_modular_certificates_4_60.json"))
    args = parser.parse_args()
    verify(Path(args.path))
    print("FINITE_MODULAR_CERTIFICATES_VERIFY_PASS")


if __name__ == "__main__":
    main()
