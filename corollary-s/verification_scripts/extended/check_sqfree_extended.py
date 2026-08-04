#!/usr/bin/env python3
"""Extended SQFREE certificate: gcd(p'_d, p''_d) = 1 over Q for d = 62..300.

This mirrors the exact computation of verification_scripts/check_sqfree_holes.py
(which certifies d = 2..60) on the extended range, writing one JSONL record per d
so chunked runs are resumable: re-running with the same --out skips already
present d values.

Seed (identical to check_sqfree_holes.py):
    p_d(w) = E w + A w^2 + w^(d-1) - w^d,   m = d(d+1),
    E = 2 - 6/m,  A = -3 + 6/m,   arithmetic over QQ.

Exit code 0 iff every requested d has gcd(p'_d, p''_d) = 1.
Any d with gcd != 1 is printed to stderr and must be treated as a genuine
mathematical finding (it would change the chamber table).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import sympy as sp

w = sp.symbols("w")
ROOT = Path(__file__).resolve().parents[2]


def seed_poly(d: int) -> sp.Poly:
    m = d * (d + 1)
    E = 2 - sp.Rational(6) / m
    A = -3 + sp.Rational(6) / m
    return sp.Poly(E * w + A * w**2 + w ** (d - 1) - w**d, w, domain=sp.QQ)


def one_entry(d: int) -> dict:
    p = seed_poly(d)
    dp = p.diff()
    ddp = dp.diff()
    t0 = time.time()
    g = sp.gcd(dp, ddp)
    wall_ms = int(round((time.time() - t0) * 1000))
    return {
        "d": d,
        "deg_pprime2": ddp.degree(),
        "gcd_degree": 0 if g.is_one else g.degree(),
        "gcd_is_one": bool(g.is_one),
        "wall_ms": wall_ms,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--from", dest="lo", type=int, default=62)
    parser.add_argument("--to", dest="hi", type=int, default=300)
    parser.add_argument("--out", default=str(ROOT / "artifacts" / "sqfree_extended_62_300.jsonl"))
    args = parser.parse_args()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out.exists():
        for line in out.read_text().splitlines():
            line = line.strip()
            if line:
                done.add(json.loads(line)["d"])

    bad = []
    t_start = time.time()
    with out.open("a") as fh:
        for d in range(args.lo, args.hi + 1):
            if d in done:
                continue
            entry = one_entry(d)
            fh.write(json.dumps(entry) + "\n")
            fh.flush()
            if not entry["gcd_is_one"]:
                bad.append(d)
                print(f"FOUND gcd != 1 at d={d} (degree {entry['gcd_degree']}) -- genuine finding, STOP", file=sys.stderr)
            print(f"d={d}: deg p''={entry['deg_pprime2']} gcd_is_one={entry['gcd_is_one']} ({entry['wall_ms']} ms)", flush=True)

    # re-read the full range verdict from the merged log
    entries = {}
    for line in out.read_text().splitlines():
        if line.strip():
            r = json.loads(line)
            entries[r["d"]] = r
    missing = [d for d in range(args.lo, args.hi + 1) if d not in entries]
    all_bad = sorted(d for d in range(args.lo, args.hi + 1) if d in entries and not entries[d]["gcd_is_one"])
    n = sum(1 for d in range(args.lo, args.hi + 1) if d in entries)
    print(f"range d={args.lo}..{args.hi}: {n} entries, missing: {missing}, gcd!=1 at: {all_bad} [total {time.time()-t_start:.1f}s]")
    ok = (not missing) and (not all_bad)
    print("SQFREE_EXTENDED_PASS" if ok else "SQFREE_EXTENDED_FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
