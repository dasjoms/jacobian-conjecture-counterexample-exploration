# Repo context snapshot — what it is, and what the claim actually depends on

Source: github.com/dasjoms/jacobian-conjecture-counterexample-exploration,
commit `0e0d9ab932a2952d6a9119f09e8f8ecdfaa54ec3`, snapshot taken 31 July 2026.

The one-page statement under review (`docs/corollary_surjective_keller_onepage.md`)
cites this repository at four points. This directory vendors the cited artifacts so the
bundle is fully self-contained, and this note maps each citation to its dependency status.

## Citation map

| One-pager citation | Artifact here | Status for the logic of the claim |
|---|---|---|
| §6 "Deck Theorem A, repo `jacobian_threshold_deck.md`" | `jacobian_threshold_deck.md` (deck = lab Note 22; Theorem A at line 65: "Suppose SQFREE ∧ T1 ∧ T2. Then no fiber of F_p is powerful") | **Provenance only.** The one-pager itself flags the argument as self-contained; the packet (`docs/review_packet.md` §2) reproduces the four killer lines and the partition analysis in full. |
| §7 I6 "T1: [C] d≤12 (repo lock B3, `budgetlaw_stage2.json`)" | `budgetlaw_stage2.json` (locks B0–B9); B3/B4 status table in `jacobian_budget_law.md` (pp. "B3/B4 … d = 4..12 ✓") | **Superseded inside the bundle.** T1 is only ever needed for d ∈ {5,7,9,11} (even chambers n ≤ 12), and each is certified exactly (d = 5,7) and independently modulo 1009 (d = 9,11) by `verification_scripts/check_t1_exact.py` / `t1_mod.py` — no reliance on lock B3. The lock is included for cross-checking and provenance. |
| §1 "recovering exactly the deck's node for the first counterexample chamber" | deck (n = 4 wall-node discussion) | Cross-reference color; the n = 3,4 hole theorem is proved in-bundle (`check_sqfree_holes.py`, `check_holes_exact.py`; Gröbner ⟨1⟩). |
| closing remark "deck Note 22; cf. Migus arXiv:2607.21572" (real side) | deck = Note 22 per its title page | Context remark. Corollary S is a statement over ℂ; the bundle supports only the real failures at n = 3, 4 from its own scripts; the full real-side claim is external. |

## Files

- `repo_README.md` — repository README (project overview, reading order, certificate conventions).
- `jacobian_threshold_deck.md` — lab Note 22 ("the threshold deck"): fiber-wall/bookkeeping, Theorem A.
- `jacobian_budget_law.md` — the budget law and the T1/T2/T3 dictionary
  (T1 ⟺ Cof_d squarefree; T2 ⟺ gcd(Cof_d, p′_d) = 1; E_d = (p′_d)²·Cof_d with cusp toll 2),
  certified-range tables, and the transversality conjecture that remains open (the packet's corridor N2; corridor N1 closed 3 Aug 2026 — `docs/N1_SQFREE_ALL_D.md`).
- `budgetlaw_stage2.json` — machine locks B0–B9 (incl. B3 = T1 for d = 4..12, B4).

## Definitions used by the bundle, stated self-containedly

Nothing in the claim's verification requires reading these files:
- Eliminated contact resolvent and cofactor: for the seed p_d with primitive R = ∫p_d,
  A₁₂ = (p(t₁)−p(t₂))/(t₁−t₂), B₁₂ = (R(t₂)−R(t₁)−p(t₁)(t₂−t₁))/(t₂−t₁)²,
  E = Res_{t₁}(A₁₂, B₁₂) = p′·Cof (second-divided-difference normalization; the repo's
  E_d = (p′)²·Cof differs only in the p′-power — same T1 predicate).
- T2 (all d ≥ 4) is proved in `t2-proof/`; T1 and SQFREE are certified in
  `verification_scripts/`. The κ-dictionary framing above is provided for readers who
  want the geometric story (cusp/flex/node/toll) behind the algebra.

External sources (the map family's origin, discussion threads, background) are
indexed with full links and [rely on]/[context] tags in `../REFERENCES.md`.
