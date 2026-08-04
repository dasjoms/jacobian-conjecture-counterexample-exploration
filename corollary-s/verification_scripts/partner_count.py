"""Direct partner-uniqueness witness for T1 (Corollary S, one-pager sect. 4, bullet 4).

Claim witnessed: along Cof_d(tau)=0, the tangency system
    A12(t1,tau) = (p(t1)-p(tau))/(t1-tau) = 0,
    B12(t1,tau) = (R(tau)-R(t1)-p(t1)(tau-t1))/(tau-t1)^2 = 0   [second divided difference]
has EXACTLY ONE solution t1 (the partner), i.e. deg_{t1} gcd(A12,B12) = 1.
This is the mechanism by which Cof_d squarefree + gcd(Cof_d,p')=1 excludes tritangents
(no contact can sit on one tangent line with two distinct partners).

Method (modular spot witness, no algebraic number fields):
for fresh primes p, compute the eliminant E = Res_{t1}(A12,B12) = p' * Cof (mod p),
verify Cof squarefree and gcd(Cof,p')=1 mod p, and at every rational root tau of Cof
mod p recompute the partner gcd in t1 directly. Primes are scanned until >= MINROOTS
roots per d have been witnessed (rational roots occur at a positive density of primes:
~63% for a generic irreducible factor; d=5 yields roots at 4 of the first 5 primes).

Usage: python3 partner_count.py [d ...]     (default: 5 7 9 11)
Prints PARTNER_COUNT_PASS on success; exits nonzero otherwise.

Scope note: this is a direct WITNESS at the d where rational Cof-roots at small primes are
plentiful (low-degree Cof). The certificate for every d (incl. odd d = 13..25, where
rational Cof-roots at small primes can be rare and root-hunting is slow) is the
resultant-order argument (vanishing order of the eliminant = total partner count), which
is uniform in d; the exact/modular squarefree+coprimality certificates
(check_t1_exact.py, t1_mod.py, extended/t1_extended_mod.py) are the load-bearing evidence.
"""
import sys
import sympy as sp

w, t1, t2 = sp.symbols("w t1 t2")
MINROOTS = 4          # witnessed roots required per d
MAXPRIMES = 200       # scan cap
PRIME_LO = 1009       # primes fresh w.r.t. the packaged certificates


def p_seed(d):
    m = d * (d + 1)
    E = 2 - sp.Rational(6) / m
    A = -3 + sp.Rational(6) / m
    return E * w + A * w**2 + w ** (d - 1) - w**d


def witness_d(d):
    K = d * (d + 1) * sp.ilcm(*range(1, d + 3))   # clears p and R denominators; primes used are > all factors
    pI = sp.expand(K * p_seed(d))
    RI = sp.expand(K * sp.integrate(p_seed(d), w))
    pId = sp.diff(pI, w)
    seen = 0
    all_ok = True
    used = 0
    for MOD in sp.primerange(PRIME_LO, PRIME_LO + 10 * MAXPRIMES):
        if MOD % K == 0 or (K % MOD) == 0:
            continue
        used += 1
        if used > MAXPRIMES:
            break
        A12 = sp.div(sp.Poly(sp.expand(pI.subs(w, t1) - pI.subs(w, t2)), t1, t2, modulus=MOD),
                     sp.Poly(t1 - t2, t1, t2, modulus=MOD))[0]
        num = sp.expand(RI.subs(w, t2) - RI.subs(w, t1) - pI.subs(w, t1) * (t2 - t1))
        B12 = sp.div(sp.Poly(num, t1, t2, modulus=MOD),
                     sp.Poly((t2 - t1) ** 2, t1, t2, modulus=MOD))[0]
        Ep = sp.Poly(sp.expand(A12.resultant(B12).as_expr()), t2, modulus=MOD)
        dp = sp.Poly(pId.subs(w, t2), t2, modulus=MOD)
        cof, rem = sp.div(Ep, dp)
        if not rem == 0:
            print(f"  d={d} p={MOD}: p' does not divide E mod p — UNEXPECTED, stop")
            return False, seen
        if sp.gcd(cof, cof.diff(t2)) != 1 or sp.gcd(cof, dp).degree() > 0:
            continue  # bad-reduction prime for this d; skip (does not count as witness)
        roots = sorted(sp.Poly(cof.as_expr(), t2, modulus=MOD).ground_roots().keys())
        for tau in roots:
            A_t = sp.Poly(A12.as_expr().subs(t2, tau), t1, modulus=MOD)
            B_t = sp.Poly(B12.as_expr().subs(t2, tau), t1, modulus=MOD)
            g = sp.gcd(A_t, B_t)
            seen += 1
            if g.degree() != 1:
                print(f"  d={d} p={MOD} tau={tau}: partner-gcd degree {g.degree()} != 1 — UNEXPECTED, stop")
                all_ok = False
        if seen >= MINROOTS and not all_ok:
            break
        if seen >= MINROOTS:
            break
    print(f"  d={d}: partner-gcd degree 1 at {seen} Cof-roots (primes scanned: {used})")
    return all_ok and seen >= MINROOTS, seen


def main():
    ds = [int(v) for v in sys.argv[1:]] or [5, 7, 9, 11]
    ok = True
    for d in ds:
        good, _ = witness_d(d)
        ok = ok and good
    print("PARTNER_COUNT_PASS" if ok else "PARTNER_COUNT_FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
