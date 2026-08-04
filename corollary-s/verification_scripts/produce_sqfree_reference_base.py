#!/usr/bin/env python3
"""Produce artifacts/reference_sqfree_base_2_61.json (sympy reference).

Exact rational recomputation, identical mathematics to
verification_scripts/check_sqfree_holes.py (gcd(p'_d, p''_d) over QQ on the
seed p_d), on the base range d = 2..61 (one beyond the script's printed range,
closing the gap to the extended sweep d = 62..300).

The third-party verifier (verification_scripts/third_party/a2_sqfree_q.py)
reads this artifact as the sympy-side agreement reference for d = 2..61;
it cannot run the sympy engine itself (zero-dependency design).
"""
import json
import sys
from pathlib import Path

import sympy as sp

w = sp.symbols("w")
ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    bad = []
    for d in range(2, 62):
        m = d * (d + 1)
        E = 2 - sp.Rational(6) / m
        A = -3 + sp.Rational(6) / m
        p = sp.Poly(E * w + A * w**2 + w ** (d - 1) - w**d, w, domain=sp.QQ)
        g = sp.gcd(p.diff(), p.diff().diff())
        if not g.is_one:
            bad.append(d)
            print(f"FOUND gcd != 1 at d={d} -- genuine finding, STOP", file=sys.stderr)
    ref = {
        "certificate": "gcd(p_prime_d, p_prime2_d) = 1 over Q for all d = 2..61",
        "source": "sympy recomputation identical to verification_scripts/check_sqfree_holes.py (extended by d=61)",
        "range": [2, 61],
        "all_gcd_one": not bad,
        "exceptions": bad,
        "captured": "2026-07-31",
    }
    out = ROOT / "artifacts" / "reference_sqfree_base_2_61.json"
    out.write_text(json.dumps(ref, indent=1, sort_keys=True) + "\n")
    print(f"wrote {out} exceptions={bad}")
    print("SQFREE_REFERENCE_BASE_PASS" if not bad else "SQFREE_REFERENCE_BASE_FAIL")
    sys.exit(0 if not bad else 1)


if __name__ == "__main__":
    main()
