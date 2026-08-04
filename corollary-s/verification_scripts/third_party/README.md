# Third-party zero-dependency verifier

Everything in this directory is **pure Python standard library** — no sympy,
no pip installs, nothing.  It re-verifies the computable pillars of the proof
package with an implementation written independently of the packaged
(sympy-based) scripts.

**Why:** agreement between this pass and the packaged certificates means the
statements hold under two disjoint code paths.  A single-engine bug — in
sympy's resultant/gcd machinery or in the package's own scripts — cannot
simultaneously produce agreement here.  This is the "second engine" the one-
pager's falsifiability table refers to.

## Run

```bash
python3 verification_scripts/third_party/run_all.py
# prints section PASS lines, writes third_party_log.json,
# final marker: THIRD_PARTY_VERIFY_PASS       (~11 s on a desktop)
```

## What is verified from scratch

| file | content |
|---|---|
| `pp_poly.py` | the arithmetic kit (GF(p) Euclid, exact sparse polys over ℚ, integer 3-var ring, Sylvester–Bareiss resultant over GF(p)[t2][t1], exact grid prover). `--selftest` runs its property tests first. |
| `a0_finite_certs.py` | finite modular gcd certificates d=4..60: all 554 Bézout identities `S_p·C_d + T_p·H_d ≡ 1 (mod p)` re-checked with big-integer arithmetic, plus primality (Miller–Rabin), primitivity, and Mignotte margins, straight from the artifact JSON |
| `a1_det_jf.py` | `det JF_d = 1` for d = 2..12 as an exact integer polynomial identity (the Keller property, no resultant library) |
| `a2_sqfree_q.py` | SQFREE good-prime certificates for `gcd(p'_d, p''_d) = 1` at d = 2..61 over 12 fresh primes, plus agreement with the frozen extended artifact (d = 62..300) and the sympy base reference |
| `a3_t1_modp.py` | T1 predicates rebuilt from scratch (divided differences → Sylvester resultant → Cof factorization) at d ∈ {5,7,9,11} × 3 fresh primes; cross-tab with the frozen extended T1 artifact for odd d = 13..25 |
| `a4_identities.py` | the displayed identities (A.16)–(A.25), (H.8)/(H.9), (H.15)/(H.16), (B.11) re-derived from the appendix definitions and checked as exact polynomial/rational identities |
| `a5_roundtrip.py` | attainment fiber-bijection roundtrips at d ∈ {4,6} on rational points: prescribed root exists, is simple, and the inverse formulas recover the point exactly |

`pp_mod_sqfree.py` is the older sibling of A2 used by the extended artifact
(24 primes/d, d = 62..300); both share the same engine design and cross-check
each other's verdicts.

## Agreement references (read-only, produced by the packaged sympy layer)

* `artifacts/reference_sqfree_base_2_61.json` — exact gcd reference, d = 2..61
* `artifacts/sqfree_extended_62_300.json` — frozen extended SQFREE certificate
* `artifacts/t1_extended_odd.json` — frozen extended T1 certificate
* `t2-proof/artifacts/finite_modular_certificates_4_60.json` — the T2 finite range

Scope note: ℓ-adic valuation branches (d ≥ 61 tail, Appendices D–I) are
analytic number theory, not polynomial computation, and are not re-proved
here; everything *polynomial* those branches feed on (the core algebra in A4)
is re-verified above.
