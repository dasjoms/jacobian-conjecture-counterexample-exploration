# RUNBOOK — script inventory, measured runtimes, expected outputs

*Environment measured: Python 3.13, SymPy 1.14.0 (declared floor: Python ≥ 3.12, SymPy ≥ 1.14).
All timings from a quiet sandbox on 2026-07-31; expect ±50% elsewhere.*
*Path discipline: every script roots itself via `__file__` — no absolute paths anywhere;
a full-tree copy to a different absolute location passes all spot checks (smoke test 2026-07-31).*

## Quick tier (< 1 min each)

| command (run from the directory shown) | verifies | expected tail marker | measured |
|---|---|---|---|
| `t2-proof/scripts/verify_appendix_supplements.py` | S1 (H.8)/(H.9); S2 (H.15)/(H.16); S3 (B.11), uniform in d (+ `--deep` re-check d=4..60, ~20 s); S4 κ₂-unit d=4..200; S5 Hensel unit-step displays (H.11)/(H.30)/(H.32)/(H.33) | `SUPPLEMENTS_VERIFY_PASS` | 4 s |
| `t2-proof/scripts/check_t2_flex_locus.py` | raw T2 system: lex Gröbner of {C,Q1,Q2} = {C_d(a), r−1} up to scalars — variety = diagonal flex locus only, d = 4..20 (independent route; `--lo/--hi` for more) | `T2_FLEX_LOCUS_PASS` | 8 s |
| `t2-proof/scripts/boundary_squarefree.py` | B.1: p_d squarefree d=2..15 (gcds) + b=1 identity (B.11) | two PASS lines; rewrites `artifacts/boundary_squarefree.json` | 7 s |
| `t2-proof/scripts/local_certificates.py` | integral flex forms; local lift identities | two PASS lines; rewrites `artifacts/local_certificates.json` | 27 s |
| `t2-proof/scripts/valuation_lemma.py` | 366,043 valuation records (App. I table) | `records checked: 366043`; rewrites `artifacts/valuation_lemma.json` | 5 s |
| `t2-proof/scripts/verify_gcd_certificate_artifact.py` | artifact-level finite gcd certificates (definition-level re-verify) | `FINITE_GCD_CERTIFICATE_ARTIFACT_VERIFY_PASS` | 3 s |
| `t2-proof/scripts/verify_local_identity_certificates.py` | Appendix H identity/denominator certificates | `LOCAL_CERTIFICATE_VERIFY_PASS` | 4 s |
| `t2-proof/scripts/experimental_branch_sanity_check.py` | extreme-branch core obstruction (App. F), experimental depth | `EXPERIMENTAL_AUDIT_PASS` | 36 s |
| `verification_scripts/generic_I1.py` | I1 for ALL d: det = (γ+q′−wp′)/γ; polynomiality = seed identities | `I1 closed for every d >= 2.` | 2 s |
| `verification_scripts/check_keller2.py` | det JF_d = 1 exact, d = 2,3,4 | three `det JF_d = 1` lines | 2 s |
| `verification_scripts/check_maps.py` | polynomiality of β/x, α/x², d = 2..8 | `done` | 2 s |
| `verification_scripts/check_n1_proof.py` | **Theorem N1 machine check (corridor N1, closed 3 Aug 2026)**: Lemma 1 symbolic in d for all d ≥ 4 + per-d 4..399; Prop A/B tables + contradictions, 15 145 (d,ℓ) pairs (d ≤ 5000), 0 failures; Lemma 3 sweep {1,2,3,8}; exceptions d = 2,3,8; direct gcd over ℚ d = 2..120; resultants. Companion to `docs/N1_SQFREE_ALL_D.md` | `N1_PROOF_CHECKS_PASS` | 4 s |
| `verification_scripts/check_sqfree_holes.py` | I5 gcd(p′_d,p″_d)=1, d = 2..60 (0.2 s) + n=3,4 hole fibers (independent corroboration of Theorem N1 at d ≤ 60) | `gcd(p'_d, p''_d)=1 for all d in 2..60: True` | 1 s |
| `verification_scripts/check_holes_exact.py` | n=3 missed targets, Gröbner ⟨1⟩ | `groebner = [Poly(1, …)]` | 3 s |
| `verification_scripts/check_sheet_and_attainment.py` | C=0 sheet d=2..5; attainment bijection d=4 | `ATTAINMENT BIJECTION VERIFIED` | 7 s |
| `verification_scripts/attain_roundtrip.py` | exact fiber roundtrips, d = 6, 12 (6 each) | `6 successful exact roundtrips` | 4 s |
| `verification_scripts/t1_mod.py 9 11` | T1 at d = 9,11 mod 1009 (E=p′·Cof degrees, sqfree, gcd=1) | two lines ending `gcd(Cof,pI')deg=0` | 1 s |
| `verification_scripts/partner_count.py` | T1 mechanism, direct: partner-gcd degree = 1 at every witnessed Cof-root, d = 5,7,9,11 (fresh primes) | `PARTNER_COUNT_PASS` | 6 s |
| `verification_scripts/partner_count_exact.py` | T1 mechanism exact: partner-gcd degree = 1 by Euclid over Q[t2]/Cof_d, d = 5,7 (+ eliminant = p′·Cof exact division) | `PARTNER_COUNT_EXACT_PASS` | 33 s |
| `verification_scripts/extended/check_sqfree_extended.py` | extended SQFREE exact cert, d = 62..300 (resumable; no-op if JSONL complete — delete `artifacts/sqfree_extended_62_300.jsonl` to regenerate) | `SQFREE_EXTENDED_PASS` | 1 s |
| `verification_scripts/third_party/pp_mod_sqfree.py` | stdlib-only modular cross-check of the extended SQFREE cert (24 primes/d: 12 low primes reproducing the earlier survey + 12 fresh ≥ 10007; rigorous via 1-good-prime lemma); sympy-agreement check active by default against `artifacts/sqfree_extended_62_300.jsonl`; resumable: no-op while the JSONL is complete (it is hash-pinned — deleting and regenerating changes `wall_ms` fields and requires re-pinning `SHA256SUMS.txt`) | `PP_MOD_SQFREE_CROSSCHECK_PASS` | 7 s (0 s when complete) |
| `verification_scripts/third_party/run_all.py` | **zero-dependency second engine**: engine selftests + 554 Bézout identities (A0) + det JF d=2..12 exact (A1) + SQFREE d=2..61 + agreement to d=300 (A2) + T1 from scratch d=5..11 (A3) + displayed identities (A4) + roundtrips (A5); writes `third_party_log.json` | `THIRD_PARTY_VERIFY_PASS` | 11 s |
| `verification_scripts/produce_sqfree_reference_base.py` | produces the sympy reference artifact `artifacts/reference_sqfree_base_2_61.json` consumed by the third-party A2 agreement check | `SQFREE_REFERENCE_BASE_PASS` | 1 s |
| `verification_scripts/extended/verify_sqfree_extended.py` | freeze + consistency of the extended SQFREE bundle; rewrites `artifacts/sqfree_extended_62_300.json` | `SQFREE_EXTENDED_VERIFY_PASS` | 1 s |
| `verification_scripts/extended/t1_extended_mod.py 13` (repeat per d ∈ {13,…,25}) | extended T1 modular cert at each odd d (6 fresh primes; resumable — skips recorded pairs, delete `artifacts/t1_extended_odd.jsonl` to regenerate) | `T1_EXTENDED_d13_PASS` (per d) | 4–41 s/d |
| `verification_scripts/extended/verify_t1_extended.py` | freeze + consistency of the extended T1 bundle; rewrites `artifacts/t1_extended_odd.json` | `T1_EXTENDED_VERIFY_PASS` | 1 s |
| `verification_scripts/check_t1_exact.py exact` | T1 exact over ℚ, d = 5,7 | `gcd(Cof,p')deg=0` for both | 1 s |
| `verification_scripts/check_t1_exact.py exactbig` | T1 exact over ℚ, d = 9,11 (E=p′·Cof; Cof irreducible, degrees 56, 90) | `gcd(Cof,p')deg=0` for both | 2 s |
| `verification_scripts/check_t2_conventions.py` | independent cross-check of the supplement certificates | two `True` lines | 3 s |
| `t2-proof/scripts/example_finite_d5.py` | Appendix L.1 worked numbers; re-verifies the 3 stored Bézout identities mod 13, 17, 23 from raw artifact data | `EXAMPLE_FINITE_D5_PASS` | 1 s |
| `t2-proof/scripts/example_ladic_d61.py` | Appendix L.2 prime-selection numbers (d = 61, ℓ = 31; d = 245, ℓ = 7 contrast) | `EXAMPLE_LADIC_D61_PASS` | 1 s |

## Mid tier (1–10 min)

| command | verifies | expected tail | measured |
|---|---|---|---|
| `verification_scripts/check_keller3.py` | det JF_d = 1 exact d = 5,6,7; mod 101,103 for d = 8,10,12 | `d=12: det-1 == 0 (mod …): True` | 2.6 min |
| `t2-proof/scripts/verify_finite_modular_certificates.py` | full finite modular certificate artifact (d = 4..60, all primes, Bézout + Mignotte) | `FINITE_MODULAR_CERTIFICATES_VERIFY_PASS` | 9.4 min |

## Slow tier (integration level)

| command | purpose | measured / expected |
|---|---|---|
| `t2-proof/scripts/verify_standalone_proof.sh` | the wrapper: local identities → η²-integrality (S6) → gcd artifact → definition-level modular → supplements S1–S5 → flex-locus | ~10 min (`...` → `ETA2_INTEGRALITY_VERIFY_PASS` → `SUPPLEMENTS_VERIFY_PASS` → `T2_FLEX_LOCUS_PASS` → `STANDALONE_PROOF_CERTIFICATE_CHECKS_PASS`) |
| `t2-proof/scripts/verify_eta2_integrality.py` | S6: (H.44) η²-tail integrality — exact Hensel branch to total degree 6, `W_{-1}=1` through x⁶, `U`/`S` coefficients through x⁴ have {2,3}-denominators (integral for every prime ℓ > 3); `U(0)=27/4` anchor (in the standalone wrapper) | `ETA2_INTEGRALITY_VERIFY_PASS` | 48 s |
| `t2-proof/scripts/verify_regeneration.sh` | regeneration tier: recomputes `boundary_squarefree.json` (B.1, d≤15) and `valuation_lemma.json` (Appendix I scan, d≤100000) — the two writers no other tier touches — and gates on byte-identity against the `SHA256SUMS.txt` pins (in `verify_quick.sh` and the nightly CI job) | `REGENERATION_VERIFY_PASS` | 11 s |
| `verification_scripts/check_gcd_cof_pprime.py` | direct exact certificate of the T2 gcd form `gcd(Cof_d, p_d')=1` over ℚ (plus exact `E_d = p_d'·Cof_d` division and degree self-tests), d = 4..25 — on-demand tier; covers all T1-certified odd d | `GCD_COF_PPRIME_VERIFY_PASS` | ~5 min |

## Generator scripts (produce artifacts; also verify-forward)

- `finite_base.py` (args: range; used to build `artifacts/finite_base_*.json`),
  `finite_modular_certificates.py` (builds the 6 MB modular artifact),
  `boundary_squarefree.py`, `local_certificates.py`, `valuation_lemma.py` (last three:
  embedded asserts during generation; **byte-reproducible across runs** — verified
  2026-07-31 by double-run + SHA-256 compare).
- `system_algebra.py` — module only (no main); construction of the T2 systems used
  by the other scripts.
- Extended-range artifacts (SQFREE d = 62..300 — now independent corroboration of
  Theorem N1; corridor N1 closed 3 Aug 2026): `artifacts/sqfree_extended_62_300.jsonl`
  and `artifacts/sqfree_extended_mod_crosscheck.jsonl` (inputs; per-d records), frozen
  into `artifacts/sqfree_extended_62_300.json` (citation artifact, input hashes embedded)
  by `verify_sqfree_extended.py`.
- Extended-range artifacts (corridor N2): `artifacts/t1_extended_odd.jsonl`
  (per-(d, prime) records), frozen into `artifacts/t1_extended_odd.json`
  by `verify_t1_extended.py`. Bad-reduction primes observed and documented:
  d=15 @ 1013, d=19 @ 1031 (isolated; Q-verdict unaffected).
- Third-party pass: `verification_scripts/third_party/run_all.py` re-verifies the
  certificate pillars with a pure-stdlib independent implementation and writes
  `verification_scripts/third_party/third_party_log.json`. Its sympy-side agreement
  reference for d = 2..61 is `artifacts/reference_sqfree_base_2_61.json`
  (producer: `verification_scripts/produce_sqfree_reference_base.py`; byte-reproducible).
- `deep_experiments.py` — **exploratory** numeric series cross-checks (n = 4…100);
  not proof-critical, writes no artifacts; bounded test exceeded 5 min —
  not part of the certificate path. `--nmax N` caps the case list for a quicker smoke.
- `verification_scripts/dimension_count_note.py` — **exploratory** exact
  elimination behind the "Why n = 5" dimension-count table (one-pager §5,
  `docs/WHY_N5.md`): actual powerful-stratum loci in the (P,Q)-plane at
  n = 3..7 with a distinct-roots saturation; self-tests assert the n = 3, 4
  loci equal the certified holes and that n = 5..7 are all empty →
  `DIMENSION_COUNT_NOTE_PASS` (~1 s). Explanatory, not proof-critical; part of
  no tier.
- `t2-proof/scripts/check_gcd_beyond_range.py` — **opt-in** consistency spot check
  beyond the certified finite range: recomputes gcd(C_d,H_d) = 1 exactly at
  d = 61..66 → `GCD_BEYOND_RANGE_PASS` (~31 s/degree). A spot check at the
  certificate boundary, not a certificate; deliberately not part of any tier.

## Running everything

**Tested environment (pinned):** CPython 3.13, sympy 1.14.0 (single dependency;
`pip install "sympy==1.14.0"`). The third-party pass needs **no packages at all**
(pure standard library). Measured runtimes above are from this environment.

Fresh environment: `python3 -m venv .venv && . .venv/bin/activate && pip install "sympy>=1.14"`.
Copy the tree anywhere (paths are relative). Suggested full pass:
quick tier → mid tier →
`t2-proof/scripts/verify_standalone_proof.sh` last.
The ~85 s confidence pass `bash verify_quick.sh` covers the load-bearing tiers end to end
(marker `QUICK_VERIFY_ALL_PASS`); `.github/workflows/verify.yml` runs exactly it in CI,
and `.github/workflows/standalone-nightly.yml` runs the ~10-minute standalone suite plus the regeneration tier nightly (and on demand).
