#!/usr/bin/env python3
"""A3: T1 predicates from scratch, pure stdlib, for d in {5,7,9,11}.

Recomputes the eliminant E_d(t2) = Res_{t1}(A12, B12) modulo fresh primes,
exactly as verification_scripts/t1_mod.py does with sympy-over-GF(p):
K = d(d+1)*lcm(1..d+2) clears denominators; pI = K*p_d, RI = K*integral(p_d);

    A12(t1,t2) = (pI(t1)-pI(t2))/(t1-t2)
    B12(t1,t2) = (RI(t2)-RI(t1)-pI(t1)(t2-t1))/(t2-t1)^2

The divided-difference kernels are written in closed exact form:
    DD_k  = sum_{i=0}^{k-1} t1^i t2^(k-1-i)
    SDD_j = sum_{i=0}^{j-2} (min(i, j-2)+1) * t1^i * t2^(j-2-i)
(both verified against the definitions inside the module's kernel self-test).

Checks per (d, prime), mirroring the T1 certificate semantics:
    deg E == (d-1)^2 ; pI' | E (mod p) ; deg Cof == (d-1)(d-2) ;
    gcd(Cof, Cof') == 1 ; gcd(Cof, pI') has degree 0
One success prime per d is already a rigorous certificate (degree-preserving
reduction); three fresh primes are recorded.  d in {13..25} is cross-tabbed
against the frozen extended artifact (sympy-produced, disjoint engine).
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

from pp_poly import (g_trim, g_deg, g_gcd, g_deriv, g_divmod,
                     sylvester_resultant_t1)

ROOT = Path(__file__).resolve().parents[2]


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


def seed_int_coeffs(d: int):
    """integer coefficients of pI = K*p_d and RI = K*integral(p_d)."""
    m = d * (d + 1)
    K = m * math.lcm(*range(1, d + 3))
    cp = {1: K * (2 * m - 6) // m, 2: K * (6 - 3 * m) // m, d - 1: K, d: -K}
    # K*E = K(2m-6)/m (exact), K*A = K(6-3m)/m (exact)
    cr = {}
    for k, c in cp.items():
        j = k + 1
        val = Fraction(c, j)   # exact: j | K by construction
        assert val.denominator == 1
        cr[j] = cr.get(j, 0) + val.numerator
    cpp = {}
    for k, c in cp.items():
        cpp[k] = cpp.get(k, 0) + c
    return K, cpp, cr


def bivar_DD(k: int, p: int):
    """DD_k(t1,t2) mod p as {i: tuple GF(p) coeffs in t2}."""
    out = {}
    for i in range(k):
        poly = [0] * (k - i)  # t2^(k-1-i)
        poly[k - 1 - i] = 1 % p
        out[i] = g_trim(tuple(poly))
    return out


def bivar_SDD(j: int, p: int):
    """SDD_j(t1,t2) = sum_{i=0}^{j-2} (min(i, j-2)+1) t1^i t2^(j-2-i), mod p,
    as {i: tuple GF(p) coeffs in t2}."""
    out: dict = {}
    for i in range(j - 1):
        c = j - 2 - i
        coeff = (min(i, j - 2) + 1) % p
        poly = [0] * (c + 1)
        poly[c] = coeff
        out[i] = g_trim(tuple(poly))
    return out


def bivar_add(A, B, p):
    out = dict(A)
    for i, poly in B.items():
        cur = out.get(i, ())
        n = max(len(cur), len(poly))
        merged = tuple(((cur[k] if k < len(cur) else 0) + (poly[k] if k < len(poly) else 0)) % p
                       for k in range(n))
        out[i] = g_trim(merged)
    return {i: v for i, v in out.items() if v}


def bivar_scale(A, s, p):
    s %= p
    if not s:
        return {}
    return {i: g_trim(tuple(c * s % p for c in v)) for i, v in A.items() if any(v)}


def check_t1_mod(d: int, pr: int):
    K, cp, cr = seed_int_coeffs(d)
    A12: dict = {}
    for k, c in cp.items():
        A12 = bivar_add(A12, bivar_scale(bivar_DD(k, pr), c, pr), pr)
    B12: dict = {}
    for j, c in cr.items():
        B12 = bivar_add(B12, bivar_scale(bivar_SDD(j, pr), c, pr), pr)
    E = sylvester_resultant_t1(A12, B12, pr)
    assert E, f"eliminant zero mod {pr} at d={d}"
    # pI' as GF(p) poly in t2
    dp = [0] * d
    for k, c in cp.items():
        dp[k - 1] = (dp[k - 1] + k * c) % pr
    dp = g_trim(tuple(dp))
    deg_E_ok = (g_deg(E) == (d - 1) ** 2)
    cof, rem = g_divmod(E, dp, pr)
    divides = (rem == ())
    if not divides:
        return {"status": "pp_not_divide", "deg_E": g_deg(E)}
    deg_cof_ok = (g_deg(cof) == (d - 1) * (d - 2))
    sqf = (g_deg(g_gcd(cof, g_deriv(cof, pr), pr)) <= 0)
    g = g_deg(g_gcd(cof, dp, pr))
    success = deg_E_ok and deg_cof_ok and sqf and g == 0
    return {"status": "success" if success else "predicate_fail",
            "deg_E": g_deg(E), "deg_Cof": g_deg(cof),
            "cof_squarefree": sqf, "gcd_cof_pp_deg": g,
            "deg_E_ok": deg_E_ok, "deg_Cof_ok": deg_cof_ok}


def kernel_selftest():
    """DD_k and SDD_j closed forms against their definitions, exact integers."""
    import itertools
    for k in range(1, 9):
        # DD_k = (t1^k - t2^k)/(t1 - t2): check (t1-t2)*DD_k == t1^k - t2^k on a grid
        for t1, t2 in itertools.product(range(5), range(5)):
            if t1 == t2:
                continue
            lhs = (t1 - t2) * sum(t1 ** i * t2 ** (k - 1 - i) for i in range(k))
            assert lhs == t1 ** k - t2 ** k
    for j in range(2, 10):
        for t1, t2 in itertools.product(range(6), range(6)):
            if t1 == t2:
                continue
            sdd = sum((min(i, j - 2) + 1) * t1 ** i * t2 ** (j - 2 - i)
                      for i in range(j - 1))
            num = t2 ** j - t1 ** j - j * t1 ** (j - 1) * (t2 - t1)
            assert num == sdd * (t2 - t1) ** 2, (j, t1, t2)
    print("A3 kernel selftest PASS (DD_k, SDD_j == definitions, exact)")


def main():
    kernel_selftest()
    ds = [5, 7, 9, 11]
    primes = primes_from(60001, 3)
    t0 = time.time()
    all_ok = True
    for d in ds:
        rows = []
        for pr in primes:
            t1 = time.time()
            r = check_t1_mod(d, pr)
            rows.append((pr, r))
            print(f"A3 d={d} p={pr}: {r['status']} degE={r.get('deg_E')} degCof={r.get('deg_Cof')} "
                  f"sqfree={r.get('cof_squarefree')} gcd(Cof,p')={r.get('gcd_cof_pp_deg')} [{time.time()-t1:.1f}s]", flush=True)
        ok = sum(1 for _, r in rows if r["status"] == "success")
        if ok == 0:
            all_ok = False
        print(f"A3 d={d}: {ok}/{len(primes)} success primes (>=1 required; 3 recorded for redundancy)", flush=True)

    # cross-tab d = 13..25 against the frozen extended artifact
    art = json.loads((ROOT / "artifacts" / "t1_extended_odd.json").read_text())
    per_d = art["per_d"]
    xtab_ok = all(len(per_d[str(d)]["success_primes"]) >= 3 for d in range(13, 26, 2))
    print(f"A3 cross-tab: frozen extended artifact T1 success at all odd d=13..25: {xtab_ok}")
    print(f"A3 total [{time.time()-t0:.1f}s]: {'PASS' if all_ok and xtab_ok else 'FAIL'}")
    return 0 if (all_ok and xtab_ok) else 1


if __name__ == "__main__":
    sys.exit(main())
