#!/usr/bin/env python3
"""Worked example (Appendix L.2): the ell-adic prime selection of Lemma D.2 at d = 61.

Plain-integer computation (stdlib only): factor d(d+1), pick ell > 3, print the
valuations driving the branch classification, and check whether the generic q >= 2
inequalities apply or a q = 1 subcase is needed. Contrast instance d = 245.
Prints EXAMPLE_LADIC_D61_PASS.
"""


def factorint(n):
    f, p, out = n, 2, {}
    while p * p <= f:
        while f % p == 0:
            out[p] = out.get(p, 0) + 1
            f //= p
        p += 1 if p == 2 else 2
    if f > 1:
        out[f] = out.get(f, 0) + 1
    return out


def v_p(n, p):
    n, k = abs(n), 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def fstr(fac):
    return " * ".join(f"{p}^{e}" if e > 1 else f"{p}" for p, e in sorted(fac.items()))


def report(d):
    m = d * (d + 1)
    fm = factorint(m)
    cands = sorted(p for p in fm if p > 3)
    print(f"  d = {d}:  d(d+1) = {m} = {fstr(fm)}")
    print(f"    primes > 3 dividing d(d+1): {cands}  (Lemma D.2 guarantees a nonempty list for d >= 61)")
    ell = cands[0] if d == 61 else 7  # d=61: smallest candidate (61 would give the parallel d-side analysis); contrast row uses ell=7
    q = v_p(m, ell)
    side = "d" if v_p(d, ell) else "d+1"
    print(f"    take ell = {ell} (any candidate prime works):  v_{ell}(M) = {q} = q;  it divides the {side} side "
          f"(v_{ell}(d) = {v_p(d, ell)}, v_{ell}(d+1) = {v_p(d+1, ell)})")
    # coefficient valuation table of P_d'(t) = (2M-6) + 2(-3M+6) t + M(d-1) t^(d-2) - M d t^(d-1)
    rows = [(0, 2 * m - 6), (1, 2 * (-3 * m + 6)), (d - 2, m * (d - 1)), (d - 1, m * d)]
    print(f"    Newton data of P_d'(t) at ell = {ell}:")
    for deg, coeff in rows:
        print(f"      t^{deg}: coefficient {coeff}, v_{ell} = {v_p(coeff, ell)}")
    lhs = ell ** q
    rhs = q * (ell - 1) + 3
    print(f"    generic q >= 2 inequality: ell^q = {lhs}  vs  q(ell-1)+3 = {rhs}  ->  "
          f"{'holds; generic arguments apply' if lhs > rhs else 'FAILS: the q = 1 subcases of Appendix I are needed'}")
    return q


def main():
    print("Appendix L.2 -- Lemma D.2 made concrete\n" + "-" * 40)
    q61 = report(61)
    print()
    q245 = report(245)
    print()
    ok = (q61 == 1 and q245 == 2)
    print("EXAMPLE_LADIC_D61_PASS" if ok else "EXAMPLE_LADIC_D61_FAIL")
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
