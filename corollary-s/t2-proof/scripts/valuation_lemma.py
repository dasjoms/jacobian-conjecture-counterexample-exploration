#!/usr/bin/env python3
"""Checks for the formal-group valuation lemma applications."""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
ART.mkdir(parents=True, exist_ok=True)


def v_p(n: int, p: int) -> int:
    c = 0
    while n % p == 0 and n:
        c += 1
        n //= p
    return c


def vertex_values(ell: int, q: int, w: Fraction) -> list[Fraction]:
    return [Fraction(q - i, 1) + Fraction(ell**i, 1) * w for i in range(q + 1)]


def is_critical(ell: int, q: int, w: Fraction) -> bool:
    return any(w == Fraction(1, ell ** (i - 1) * (ell - 1)) for i in range(1, q + 1))


def scan(limit: int = 100000) -> dict[str, object]:
    bad = []
    checked = 0
    examples = []
    for d in range(61, limit + 1):
        fac_d = sp.factorint(d)
        fac_dp = sp.factorint(d + 1)
        for ell, q in fac_d.items():
            if ell <= 3:
                continue
            w = Fraction(q, d - 3)
            vals = vertex_values(ell, q, w)
            minval = min(vals)
            checked += 1
            if is_critical(ell, q, w) or minval == q:
                bad.append({"side": "d", "d": d, "ell": int(ell), "q": int(q), "w": str(w), "values": [str(v) for v in vals]})
            if len(examples) < 5:
                examples.append({"side": "d", "d": d, "ell": int(ell), "q": int(q), "w": str(w), "minimum": str(minval)})
        for ell, q in fac_dp.items():
            if ell <= 3:
                continue
            w = Fraction(2 * q, d - 2)
            vals = vertex_values(ell, q, w)
            minval = min(vals)
            checked += 1
            if is_critical(ell, q, w) or minval == q:
                bad.append({"side": "d+1", "d": d, "ell": int(ell), "q": int(q), "w": str(w), "values": [str(v) for v in vals]})
            if len(examples) < 10:
                examples.append({"side": "d+1", "d": d, "ell": int(ell), "q": int(q), "w": str(w), "minimum": str(minval)})
    return {"limit": limit, "records_checked": checked, "bad_records": bad, "examples": examples}


def binomial_minimum_example() -> dict[str, object]:
    d = 20
    ell = 5
    q = v_p(d, ell)
    w = Fraction(q, d - 3)
    vals = []
    for k in range(1, ell**q + 1):
        if k < ell**q:
            vk = v_p(k, ell)
            val = Fraction(q - vk, 1) + k * w
        else:
            val = k * w
        vals.append((k, val))
    kmin, vmin = min(vals, key=lambda kv: kv[1])
    return {"d": d, "ell": ell, "q": q, "w": str(w), "min_k": kmin, "min_value": str(vmin)}


def main() -> None:
    output = {
        "formal_group_formula": "v((1+u)^N-1)=min_{0<=i<=q}(q-i+ell^i*v(u)) away from critical slopes",
        "applications_scan": scan(100000),
        "binomial_minimum_example": binomial_minimum_example(),
    }
    assert not output["applications_scan"]["bad_records"]
    target = ART / "valuation_lemma.json"
    target.write_text(json.dumps(output, indent=2))
    print("formal-group application scan: PASS")
    print("records checked:", output["applications_scan"]["records_checked"])
    print("example:", output["binomial_minimum_example"])
    print("wrote", target)


if __name__ == "__main__":
    main()
