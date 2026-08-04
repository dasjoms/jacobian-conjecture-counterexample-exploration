#!/usr/bin/env python3
"""Direct exact certificate for the T2 gcd form: gcd(Cof_d, p_d') = 1.

For each d in the requested range, build the bitangent eliminant E_d over Q
exactly as in the T1 certificates (resultant of the first and second divided
differences of p_d and its primitive), then assert:

  1. exact division  E_d = p_d' * Cof_d      (eliminant convention, README Notes)
  2. deg E_d = (d-1)^2  and  deg Cof_d = (d-1)(d-2)   (structural self-test)
  3. gcd(Cof_d, p_d') = 1 over Q              (the T2 gcd form at this d)

A common root of Cof_d and p_d' would be a flex value coinciding with a
bitangent node value (a T2 point in eliminant coordinates); the certified
trivial gcd rules it out directly at each computed d, independent of the
incidence-side proof in t2-proof/.  This is the per-d computational
corroboration referenced from review_packet.md (bridge lemma open; the
incidence form of T2 is proved for all d >= 4 there).

Runtime grows fast with d (exact Q-arithmetic resultants of degree ~(d-1)^2);
the certified range printed at PASS is exactly the range that ran.
"""
from __future__ import annotations

import argparse
import time

import sympy as sp

w, t1, t2 = sp.symbols("w t1 t2")


def p_compact(d: int) -> sp.Poly:
    m = d * (d + 1)
    E = 2 - sp.Rational(6) / m
    A = -3 + sp.Rational(6) / m
    return sp.Poly(E * w + A * w**2 + w ** (d - 1) - w**d, w)


def divided(a, b, f):
    return sp.div(sp.Poly(f.subs(w, a) - f.subs(w, b), a, b), sp.Poly(a - b, a, b))[0].as_expr()


def second_dd(a, b, R, p):
    num = R.subs(w, b) - R.subs(w, a) - p.subs(w, a) * (b - a)
    return sp.div(sp.Poly(num, a, b), sp.Poly((b - a) ** 2, a, b))[0].as_expr()


def certify(d: int) -> None:
    p = p_compact(d).as_expr()
    R = sp.integrate(p, w)
    P = sp.Poly(p, w)
    A12 = divided(t1, t2, p)
    B12 = second_dd(t1, t2, R, P)
    t0 = time.time()
    Ep = sp.Poly(sp.resultant(A12, B12, t1), t2, domain=sp.QQ)
    dp1 = sp.Poly(sp.diff(p, w).subs(w, t2), t2, domain=sp.QQ)
    cof, rem = sp.div(Ep, dp1)
    assert rem.is_zero, f"d={d}: E_d is not exactly p_d' * Cof_d"
    assert Ep.degree() == (d - 1) ** 2, f"d={d}: deg E_d != (d-1)^2"
    assert cof.degree() == (d - 1) * (d - 2), f"d={d}: deg Cof_d != (d-1)(d-2)"
    g = sp.gcd(cof, dp1)
    gdeg = sp.Poly(g.as_expr(), t2).degree()
    el = time.time() - t0
    print(f"  d={d}: deg E={Ep.degree()}, deg Cof={cof.degree()}, "
          f"gcd(Cof_d, p_d') degree = {gdeg}  [{el:.1f}s]", flush=True)
    assert gdeg == 0, f"d={d}: gcd(Cof_d, p_d') is nontrivial"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--from", dest="lo", type=int, default=4)
    ap.add_argument("--to", dest="hi", type=int, default=25,
                    help="upper end of the certified range (default 25; ~5 min total)")
    args = ap.parse_args()
    t0 = time.time()
    for d in range(args.lo, args.hi + 1):
        certify(d)
    print(f"certified range: d = {args.lo}..{args.hi} "
          f"(total {time.time() - t0:.1f}s)")
    print("GCD_COF_PPRIME_VERIFY_PASS")


if __name__ == "__main__":
    main()
