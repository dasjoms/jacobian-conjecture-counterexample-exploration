#!/usr/bin/env python3
"""Exact finite certificates for the direct T2 system.

For fixed d this computes the one-root condition in Q[a]/(C_d):

    Res_r(K_d, D_Z*r^d-N_Z)=0.

If the resulting polynomial H_d(a) is coprime to the flex polynomial C_d(a),
then no finite non-diagonal T2 point remains after the component ledger.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import sympy as sp

from system_algebra import a, r, D, finite_direct_system, generic_core

sys.set_int_max_str_digits(0)
ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
ART.mkdir(parents=True, exist_ok=True)


def digest(poly: sp.Poly) -> str:
    primitive = poly.clear_denoms(convert=True)[1].primitive()[1]
    payload = ",".join(str(int(c)) for c in primitive.all_coeffs())
    return hashlib.sha256(payload.encode()).hexdigest()


def certificate_one(d: int, Kgeneric: sp.Expr, Znum_generic: sp.Expr, Zden_generic: sp.Expr,
                    include_polys: bool = False,
                    return_poly_objects: bool = False) -> dict[str, object]:
    started = time.time()
    Cpoly = sp.Poly(finite_direct_system(d)["C"], a, domain=sp.QQ)
    inverted = []

    def reduce_mod_C(expr: sp.Expr) -> sp.Expr:
        expr = sp.cancel(expr)
        num, den = expr.as_numer_denom()
        pn = sp.rem(sp.Poly(num, a, domain=sp.QQ), Cpoly)
        pd = sp.rem(sp.Poly(den, a, domain=sp.QQ), Cpoly)
        g = sp.gcd(pd, Cpoly)
        if not g.is_one:
            raise ZeroDivisionError(f"denominator shares factor with C_d: {g.as_expr()}")
        inverted.append(digest(pd))
        return sp.rem(pn * sp.invert(pd, Cpoly), Cpoly).as_expr()

    Kpoly = sp.Poly(Kgeneric.subs(D, d), r)
    A, B, C0 = [reduce_mod_C(coef) for coef in Kpoly.all_coeffs()]
    invA = reduce_mod_C(1 / A)
    rel_u = reduce_mod_C(-B * invA)  # r^2 = rel_u*r+rel_v
    rel_v = reduce_mod_C(-C0 * invA)

    U, V = sp.Integer(0), sp.Integer(1)
    for _ in range(d):
        U, V = reduce_mod_C(U * rel_u + V), reduce_mod_C(U * rel_v)

    def reduce_r_poly(expr: sp.Expr) -> tuple[sp.Expr, sp.Expr]:
        lin, const = sp.Integer(0), sp.Integer(0)
        for coef in sp.Poly(expr, r).all_coeffs():
            lin, const = reduce_mod_C(lin * rel_u + const), reduce_mod_C(lin * rel_v + coef)
        return lin, const

    Znum = Znum_generic.subs(D, d)
    Zden = Zden_generic.subs(D, d)
    Nu, Nv = reduce_r_poly(Znum)
    Du, Dv = reduce_r_poly(Zden)

    prod_lin = reduce_mod_C(Du * U * rel_u + Du * V + Dv * U)
    prod_const = reduce_mod_C(Du * U * rel_v + Dv * V)
    L = reduce_mod_C(prod_lin - Nu)
    M = reduce_mod_C(prod_const - Nv)

    H = reduce_mod_C(A * M**2 - B * L * M + C0 * L**2)
    Hpoly = sp.Poly(H, a, domain=sp.QQ)
    g = sp.gcd(Cpoly, Hpoly)

    row: dict[str, object] = {
        "d": d,
        "flex_degree": Cpoly.degree(),
        "H_degree_mod_C": Hpoly.degree(),
        "gcd_degree": g.degree(),
        "gcd_is_one": bool(g.is_one),
        "H_sha256": digest(Hpoly),
        "distinct_inverted_denominator_hashes": len(set(inverted)),
        "seconds": round(time.time() - started, 4),
    }
    if include_polys:
        row["C_coefficients_high_to_low"] = [str(c) for c in Cpoly.all_coeffs()]
        row["H_coefficients_high_to_low"] = [str(c) for c in Hpoly.all_coeffs()]
    if return_poly_objects:
        row["_Cpoly"] = Cpoly
        row["_Hpoly"] = Hpoly
    return row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--min", type=int, default=4)
    parser.add_argument("--max", type=int, default=20)
    parser.add_argument("--include-polys", action="store_true")
    args = parser.parse_args()

    core = generic_core()
    Znum, Zden = sp.together(core["Z"]).as_numer_denom()
    rows = []
    for d in range(args.min, args.max + 1):
        row = certificate_one(d, core["K"], Znum, Zden, include_polys=args.include_polys)
        rows.append(row)
        print(f"d={d}: gcd_degree={row['gcd_degree']} seconds={row['seconds']}", flush=True)

    all_pass = all(row["gcd_is_one"] for row in rows)
    output = {"range": [args.min, args.max], "all_gcds_are_one": all_pass, "rows": rows}
    target = ART / f"finite_base_{args.min}_{args.max}.json"
    target.write_text(json.dumps(output, indent=2))
    print("finite base range pass:", all_pass)
    print("wrote", target)


if __name__ == "__main__":
    main()
