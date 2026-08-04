# Alpöge's map is not surjective — and surjectivity turns on at n = 5

*Explicit surjective non-injective Keller maps on ℂ³ — for every odd fiber degree n ≥ 5, an infinite family, and 11 small even degrees — machine-verified release bundle.*

*Status: machine-verified (two independent engines); human expert review has
not yet occurred — all claims are pending that review, which is explicitly
invited.*

**Headline facts.**

- **Alpöge's map is not surjective.** The Keller map announced by L. Alpöge on
  19 July 2026 ([1], [2]) misses the rational curve of targets
  $\{(1/(27C^2),\, 2/(3C),\, 2C)\}$. Up to the exact diagonal conjugation
  $\operatorname{diag}(1,2,2)\circ\cdot\circ\operatorname{diag}(1,1,-\tfrac12)$,
  it is the $d=2$ member $F_2$ of the tower verified in this bundle (component
  polynomial degrees 7, 6, 4; the conjugation accounts for its determinant
  normalization $-2$). Its non-surjectivity is recomputed exactly here and was
  independently stated in [4] (Thm 5.1 there).
- **Surjectivity turns on at $n = 5$.** In the same tower
  $F_d:\mathbb C^3\to\mathbb C^3$ (Keller, generic fiber exactly $n=d+1$ points,
  hence non-injective), surjectivity holds **for every odd $n\ge5$ — an
  infinite family — and for every even $6\le n\le26$**, closed by two all-$d$
  theorems (T2, `t2-proof/`; and SQFREE for all $d\ge2$ = Theorem N1,
  `docs/N1_SQFREE_ALL_D.md`, corridor N1 closed 3 Aug 2026) plus finite exact
  certificates. The two exceptions below the threshold are $n=3$ (Alpöge's
  chamber) and $n=4$, and the naive dimension count flips sign exactly there
  (`docs/WHY_N5.md`). Exactly one open corridor remains (T1 for all $d$ —
  N2): it bounds the even side at $n\le26$ and marks the current reach of the
  T1 certificates, not a feature of the theorem.

(Numbered sources [1]–[20]: `REFERENCES.md`.)

Companion to the public workspace
`github.com/dasjoms/jacobian-conjecture-counterexample-exploration`.

Frozen 4 August 2026. Everything here is exact symbolic computation over ℚ
(modular certificates marked as such) and is independently rerunnable.

## Start here

1. `docs/review_packet.md` — the review packet: statement, proof skeleton,
   ingredient/certificate tables, reproduction manifest, open questions.
2. `docs/corollary_surjective_keller_onepage.md` — the one-page statement
   (Corollary S) under review.
3. `docs/N1_SQFREE_ALL_D.md` — Theorem N1: SQFREE for all $d\ge2$ (corridor
   N1, closed 3 Aug 2026): a two-page elementary proof, machine-verified by
   `verification_scripts/check_n1_proof.py` (`N1_PROOF_CHECKS_PASS`, ~4 s).
4. `HOW_TO_BREAK_THIS.md` — the five shortest attacks, each named with the
   claim it kills and the script to attack with. **Where expert attention pays
   most:** the local-lift estimates of `t2-proof/` Appendix H
   (`docs/appendices/H_LOCAL_LIFTS.md`), the q = 1 subcases
   (`t2-proof/docs/PROOF.md` §11.5) — the least externally replicated part of
   the package — and a second read of the new N1 proof.
5. In a hurry? `bash verify_quick.sh` re-runs the load-bearing certificates
   end-to-end in ~85 s (pip install sympy==1.14.0 first; the
   `verification_scripts/third_party/` pass needs no packages at all).

## Contents

- `t2-proof/` — the all-`d` T2 proof package.
  One command re-verifies every proof-critical certificate:
  `cd t2-proof && bash scripts/verify_standalone_proof.sh`
  (expected tails: `SUPPLEMENTS_VERIFY_PASS`, then `STANDALONE_PROOF_CERTIFICATE_CHECKS_PASS`).
- `verification_scripts/` — exact certificates for the surjectivity corollary.
  Environment: Python ≥ 3.12, SymPy ≥ 1.14. Run from inside this directory. Suggested order:

  ```
  python3 generic_I1.py           # I1 closed for ALL d: det=(γ+Q'−wP')/γ; polynomiality = seed identities
  python3 check_keller2.py        # det JF_d = 1, d = 2,3,4 (exact witness)
  python3 check_keller3.py        # d = 5..7 exact; d = 8,10,12 mod primes
  python3 check_maps.py           # polynomiality of β/x, α/x², d = 2..8
  python3 check_sqfree_holes.py   # gcd(p_d', p_d'') = 1 for d = 2..60
  python3 check_holes_exact.py   # n = 3,4 holes: missed targets, Gröbner = <1>
  python3 check_sheet_and_attainment.py  # C=0 sheet; fiber bijection (d = 4)
  python3 attain_roundtrip.py     # exact attainment roundtrips (d = 6, 12)
  python3 check_t1_exact.py exact     # T1: E = p_d'·Cof_d, d = 5,7 (exact, ~1 s)
  python3 check_t1_exact.py exactbig  # d = 9,11 (exact, ~2 s)
  python3 t1_mod.py 9 11          # independent mod-1009 T1 certificates
  python3 partner_count.py        # unique-partner witness for T1, d = 5,7,9,11 (~6 s)
  ```

- `repo_context/` — snapshot of every repository citation in the claim
  (deck Theorem A, B3/stage-2 locks, budget-law dictionary), with `CONTEXT.md`
  mapping each citation to its dependency status.
- `verification_scripts/check_n1_proof.py` — machine check of Theorem N1
  (`docs/N1_SQFREE_ALL_D.md`): SQFREE for **all** $d\ge2$
  (`N1_PROOF_CHECKS_PASS`, ~4 s). Corridor N1 closed 3 Aug 2026.
- `verification_scripts/extended/` — corridor extensions: SQFREE exact for
  `d = 62..300` — now independent corroboration of Theorem N1 — and T1
  modular at odd `d = 13..25`, with frozen artifacts in `artifacts/` and
  their verifiers.
- `verification_scripts/third_party/` — the second engine: a zero-dependency
  (pure stdlib) re-verification of the certificate pillars
  (`run_all.py` → `THIRD_PARTY_VERIFY_PASS`, ~11 s). See its README.
- `docs/WHY_N5.md` — the explainer page: the two facts of the headline, the
  exact Alpöge identification, and why the threshold is at n = 5 (the
  dimension-count picture, with its caveat).
- `RUNBOOK.md` — every script, what it verifies, expected PASS marker, measured
  runtime, tier. `certificate_map.json` — ingredient → script → artifact → doc
  navigation. `REFERENCES.md` — external sources with [rely on]/[context] tags.
  `CONTRIBUTING.md` — how to report issues (math vs code vs docs routing).
  `verify_quick.sh` — the ~85 s whole-bundle confidence pass;
  `.github/workflows/verify.yml` runs it in CI.

## Notes

- *Provenance.* The results in this bundle were developed in a heavily AI-assisted
  research program directed by a human; no AI output is load-bearing without
  machine verification — every proof-critical claim reduces to exact,
  independently rerunnable certificates (see `RUNBOOK.md`), additionally
  re-checked by a zero-dependency pure-standard-library engine
  (`verification_scripts/third_party/`). Human expert review has not yet
  occurred and is explicitly invited.
- *"Unconditional"* is used in the standard mathematical sense: the chamber
  statements assume no unproved statement. In this package the only open
  ingredient is the delimited corridor N2 (T1 for all d; certified odd
  d ≤ 25), which concerns the even-side extension beyond n = 26; corridor N1
  (SQFREE for all d) was closed on 3 August 2026 by Theorem N1
  (`docs/N1_SQFREE_ALL_D.md`, machine check `verification_scripts/check_n1_proof.py`),
  with the exact d ≤ 300 certificates kept as independent corroboration. That
  is why every odd n ≥ 5 and every even 6 ≤ n ≤ 26 are unconditional in this
  sense, while "proved for all n" still awaits N2. The odd side inherits the
  T2 dependency (proved for all d ≥ 4; Appendix H and the q = 1 subcases are
  the recommended focus for expert attention — Start-here item 4). Nor does
  "unconditional" mean "human-surveyable": the 11 even chambers rest in part
  on exact finite computations (T1 certificates, odd d ≤ 25), independently
  rerunnable in seconds, as does the d ≤ 300 machine corroboration of
  Theorem N1.
- *Dimension 2.* Nothing in this bundle bears on the planar Jacobian
  Conjecture; it remains fully open. All maps here are ℂ³.
- *Formalization status.* All proof-critical certificates are exact and
  independently rerunnable (two independent engines). The ℓ-adic proof text
  (`t2-proof/docs/PROOF.md`, Appendices D–I) is machine-corroborated but not
  proof-assistant-formalized; a Lean or Coq formalization of Appendix I is an
  invited project — open an issue or Discussion to coordinate.
- All scripts use the seed `p_d(w) = 2w − 3w² + w(1−w)(w^{d−2} − 6/(d(d+1)))`,
  identical to `t2-proof/scripts/system_algebra.p_expr`.
- Eliminant convention: `E = p_d' · Cof_d` (second-divided-difference
  normalization). The repository's `E_d = (p_d')² · Cof_d` differs only in the
  `p_d'`-power; the T1 predicate (`Cof_d` squarefree) is the same.
- Nothing in this bundle requires network access or nonstandard packages.
