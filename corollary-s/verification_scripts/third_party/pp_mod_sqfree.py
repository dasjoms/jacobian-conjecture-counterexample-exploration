#!/usr/bin/env python3
"""Pure-stdlib independent cross-check of the SQFREE certificate.

No sympy, no third-party imports: sparse polynomial arithmetic over GF(p)
with Euclid's algorithm, implemented from scratch.  For each d in the
requested range and each sampled prime p (p >= 10007, hence p never divides
d(d+1) for d <= 300, so the rational coefficients of p'_d, p''_d reduce):

    deg gcd(p'_d, p''_d) over GF(p) == 0  for at least one good prime
        ==>  Res != 0  ==>  gcd(p'_d, p''_d) = 1 over Q.

One good prime is already a rigorous certificate (a positive-degree rational
gcd would force the resultant to vanish, hence to vanish mod every prime
not dividing the leading coefficients -d, -d(d-1)).  We sample 24 primes per
d for redundancy: the 12 low primes 1009..1069 (reproducing the earlier
survey, including its two observed resultant primes) plus 12 fresh primes
>= 10007 on a disjoint set.  Primes where the mod-p gcd has positive degree
are *resultant primes* (bad reduction) and are recorded, not treated as
failures, as long as at least one prime certifies.

Agreement with the sympy-exact sweep (artifacts/sqfree_extended_62_300.jsonl)
is required: this script exits nonzero on any disagreement -- that is the
point of having two disjoint code paths.

Run `--selftest` for the engine's property tests (planted-factor gcds,
division identity, product rule) -- the verifier is verified first.

The output JSONL is append-only and resumable: d's already recorded are
skipped, so with a complete log the run is a no-op.  The shipped artifact is
hash-pinned (SHA256SUMS.txt); deleting and regenerating changes the wall_ms
fields and therefore requires re-pinning.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# ---------------------------------------------------------------- GF(p) polys
# polynomials are tuples of ints (coefficients mod p, ascending), normalized
# (no trailing zeros, zero polynomial == ())


def trim(a):
    i = len(a)
    while i > 0 and a[i - 1] == 0:
        i -= 1
    return a[:i]


def padd(a, b, p):
    n = max(len(a), len(b))
    return trim(tuple(((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)))


def psub(a, b, p):
    n = max(len(a), len(b))
    return trim(tuple(((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)))


def pmul(a, b, p):
    if not a or not b:
        return ()
    out = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    out[i + j] = (out[i + j] + ai * bj) % p
    return trim(tuple(out))


def pdivmod(a, b, p):
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    a = list(a)
    inv_lc = pow(b[-1], -1, p)
    q = [0] * max(1, (len(a) - len(b) + 1))
    while len(a) >= len(b) and a:
        k = len(a) - len(b)
        c = a[-1] * inv_lc % p
        q[k] = c
        for j in range(len(b)):
            a[k + j] = (a[k + j] - c * b[j]) % p
        while a and a[-1] == 0:
            a.pop()
    return trim(tuple(q)), trim(tuple(a))


def pgcd(a, b, p):
    while b:
        _, r = pdivmod(a, b, p)
        a, b = b, r
    if not a:
        return ()
    inv = pow(a[-1], -1, p)
    return trim(tuple(c * inv % p for c in a))  # monic


def pderiv(a, p):
    return trim(tuple((i * a[i]) % p for i in range(1, len(a))))


def deg(a):
    return len(a) - 1


# ------------------------------------------------------------- seed geometry

def seed_coeffs_rat(d: int, deriv_order: int) -> list[Fraction]:
    """Exact rational coefficients of the deriv_order-th derivative of
    p_d(w) = E w + A w^2 + w^(d-1) - w^d, m = d(d+1), E = 2-6/m, A = -3+6/m.
    (Same seed as verification_scripts/check_sqfree_holes.py.)"""
    m = d * (d + 1)
    base = [Fraction(0)] * (d + 1)
    base[1] = Fraction(2) - Fraction(6, m)
    base[2] = Fraction(-3) + Fraction(6, m)
    base[d - 1] = Fraction(1)
    base[d] = Fraction(-1)
    for _ in range(deriv_order):
        base = [Fraction(i) * base[i] for i in range(1, len(base))]
    return base


def reduce_mod(coeffs: list[Fraction], p: int) -> tuple:
    out = []
    for c in coeffs:
        if c.denominator % p == 0:
            raise ValueError(f"bad reduction: prime {p} divides a denominator")
        out.append(c.numerator % p * pow(c.denominator % p, -1, p) % p)
    return trim(tuple(out))


# ------------------------------------------------------------------- primes

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    if n in small:
        return True
    if any(n % s == 0 for s in small):
        return False
    # deterministic Miller-Rabin for n < 3e9 (bases 2,3,5,7,11 suffice here)
    d_ = n - 1
    r = 0
    while d_ % 2 == 0:
        d_ //= 2
        r += 1
    for a in (2, 3, 5, 7, 11):
        x = pow(a, d_, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_from(start: int, count: int) -> list[int]:
    out = []
    n = start | 1
    while len(out) < count:
        if is_prime(n):
            out.append(n)
        n += 2
    return out


# ------------------------------------------------------------------ selftest

def selftest() -> None:
    p = 1009
    one = (1,)
    # 1) division identity: a == q*b + r for random-ish constructed polys
    for (a, b) in [((1, 2, 3, 4, 5), (1, 1)), ((5, 0, 0, 3), (9, 7, 0, 2)), ((1,), (1, 2, 3, 4))]:
        q, r = pdivmod(a, b, p)
        assert padd(pmul(q, b, p), r, p) == trim(a), (a, b)
        assert deg(r) < deg(b) or r == ()
    # 2) planted factor: gcd recovers exactly the planted common factor
    f = trim((1, 2, 0, 3))          # deg 3
    g1 = pmul(f, (1, 1, 1), p)      # f * (deg 2)
    g2 = pmul(f, (2, 0, 1), p)
    assert pgcd(g1, g2, p) == trim(tuple(c * pow(f[-1], -1, p) % p for c in f)), "planted gcd not recovered"
    # 3) coprime case agrees with resultant-style expectation
    assert deg(pgcd((1, 2, 3), (4, 5), p)) == 0
    # 4) derivative: product rule, and derivative of x^p is zero mod p
    u, v = (1, 3, 3, 1), (2, 0, 5)
    lhs = pderiv(pmul(u, v, p), p)
    rhs = padd(pmul(pderiv(u, p), v, p), pmul(u, pderiv(v, p), p), p)
    assert lhs == rhs
    xp = (0,) * p + (1,)
    assert len(pderiv(xp, p)) == 0
    # 5) gcd of f and f' sees multiplicities: (x-1)^3 (x-2) has gcd degree 2
    f2 = pmul(pmul((1, p - 1), (1, p - 1), p), pmul((1, p - 1), (1, p - 2), p), p)
    assert deg(pgcd(f2, pderiv(f2, p), p)) == 2
    # 6) pgcd result is monic
    assert pgcd(g1, g2, p)[-1] == 1
    print("PP_ENGINE_SELFTEST_PASS")


# ------------------------------------------------------------------- driver

def certify_range(lo: int, hi: int, nprimes: int, out_path: Path, sympy_log: Path | None) -> int:
    # 12 low primes reproduce the earlier survey (incl. its resultant primes);
    # 12 fresh primes >= 10007 extend it on a disjoint prime set.
    low_primes = [1009, 1013, 1019, 1021, 1031, 1033, 1039, 1049, 1051, 1061, 1063, 1069]
    fresh_primes = primes_from(10007, nprimes)
    primes = low_primes + fresh_primes
    sympy_verdict = {}
    if sympy_log and sympy_log.exists():
        for line in sympy_log.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                sympy_verdict[r["d"]] = bool(r["gcd_is_one"])
        print(f"sympy-agreement rows compared: {len(sympy_verdict)}")
    else:
        print("sympy-agreement check skipped (no log found)")

    done = set()
    if out_path.exists():
        for line in out_path.read_text().splitlines():
            line = line.strip()
            if line:
                done.add(json.loads(line)["d"])

    disagreements = []
    records = []
    for d in range(lo, hi + 1):
        if d in done:
            continue
        t0 = time.time()
        per_prime = []
        for pr in primes:
            a = reduce_mod(seed_coeffs_rat(d, 1), pr)
            b = reduce_mod(seed_coeffs_rat(d, 2), pr)
            per_prime.append((pr, deg(pgcd(a, b, pr))))
        wall_ms = int(round((time.time() - t0) * 1000))
        good = [pr for pr, g in per_prime if g == 0]
        badpr = [pr for pr, g in per_prime if g > 0]
        rec = {
            "d": d,
            "primes": primes,
            "gcd_degrees": {str(pr): g for pr, g in per_prime},
            "good_witnesses": len(good),
            "bad_reduction_primes": badpr,
            "certified": len(good) > 0,
            "wall_ms": wall_ms,
        }
        records.append(rec)
        if d in sympy_verdict and sympy_verdict[d] != rec["certified"]:
            disagreements.append(d)
            print(f"DISAGREEMENT at d={d}: sympy={sympy_verdict[d]} stdlib={rec['certified']}", file=sys.stderr)
        if d % 25 == 0 or d == hi or badpr:
            print(f"d={d}: {len(primes)} primes, good_witnesses={len(good)}, bad_reduction={badpr} ({wall_ms} ms)", flush=True)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("a") as fh:
        for rec in records:
            fh.write(json.dumps(rec) + "\n")

    n_ok = sum(1 for r in records if r["certified"])
    all_bad = {r["d"]: r["bad_reduction_primes"] for r in records if r["bad_reduction_primes"]}
    skipped = sum(1 for d in range(lo, hi + 1) if d in done)
    print(f"range d={lo}..{hi}: {n_ok}/{len(records)} newly computed records certified over Q by stdlib GF(p) engine; "
          f"skipped {skipped} already-recorded d's, appended {len(records)} new; "
          f"disagreements with sympy log: {disagreements}")
    print(f"bad-reduction primes observed (isolated, expected; Q-verdict unaffected): {all_bad}")
    ok = n_ok == len(records) and not disagreements
    print("PP_MOD_SQFREE_CROSSCHECK_PASS" if ok else "PP_MOD_SQFREE_CROSSCHECK_FAIL")
    return 0 if ok else 1


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--from", dest="lo", type=int, default=62)
    parser.add_argument("--to", dest="hi", type=int, default=300)
    parser.add_argument("--primes", type=int, default=12, help="fresh primes >= 10007 per d (the 12 low reproduction primes are always included)")
    parser.add_argument("--out", default=str(ROOT / "artifacts" / "sqfree_extended_mod_crosscheck.jsonl"))
    parser.add_argument("--sympy-log", default=str(ROOT / "artifacts" / "sqfree_extended_62_300.jsonl"))
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    sys.exit(certify_range(args.lo, args.hi, args.primes, Path(args.out), Path(args.sympy_log)))


if __name__ == "__main__":
    main()
