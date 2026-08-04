# How to break this package (please try)

This bundle asks for adversarial review. Below are the five shortest paths to
a fatal blow, each named with the claim it would kill. Every target can be
attacked with one explicit counter-example or one failed certificate. If you find one, open an issue with the
target number, the claim it kills, and the minimal witness.

## 1. A missed target point at chamber n = 5

**Kills:** the headline chamber claim at its smallest instance (and with it
the shape of Corollary S).

A point `T = (P, Q, u)` is missed by `F_4` iff `f_T(w) = R(w) − P·w + Q` is
*powerful* (every root multiple). Exhibit one such `T` at `d = 4` and the
chamber falls. Conversely, the canonical template for *proving* non-attainment
is `verification_scripts/check_holes_exact.py`, which shows the genuine holes
at n = 3, 4 via a Gröbner basis equal to `⟨1⟩`: feed it your candidate. The
opposite side is witnessed by `verification_scripts/attain_roundtrip.py`
(exact preimages computed and re-substituted, d = 6, 12).

## 2. A point on the claimed-missed curves at n = 3 or 4

**Kills:** the exact hole theorem.

The bundle claims `F_2` and `F_3` each miss an explicit rational curve of
targets. One preimage, verified by direct substitution into the map
(`verification_scripts/check_keller2.py` style), refutes the hole. This is a
single-point attack on a theorem with a machine-proved `⟨1⟩` certificate.

## 3. A non-squarefree `p_d'` at any d ≥ 2 — or a gap in the N1 proof

**Kills:** Theorem N1 (SQFREE for all d), hence the entire odd side's
ingredient list.

One line of computation: find `d ≥ 2` with `gcd(p_d', p_d'') ≠ 1`
(`p_d(w) = 2w − 3w² + w(1−w)(w^{d−2} − 6/(d(d+1)))`). Theorem N1
(`docs/N1_SQFREE_ALL_D.md`, two elementary pages) asserts none exists; it is
independently checked exactly for d = 2..60 in
`verification_scripts/check_sqfree_holes.py` and for d = 62..300 in
`verification_scripts/extended/check_sqfree_extended.py`
(frozen artifact, cross-checked by the zero-dependency engine), and its proof
is machine-verified by `verification_scripts/check_n1_proof.py`. The other
attack surface is the proof itself: Lemma 1's cancellation, the mod-ℓ
valuation tables, the 15-minute hand-check list in the doc.

## 4. A T2 point at a certified d, or a failed gcd certificate

**Kills:** the base of the all-d transversality theorem.

Exhibit coprime-to-diagonal `(a, b)` with `C = Q_1 = Q_2 = 0` at some
`4 ≤ d ≤ 20`: the raw Gröbner certificate
`t2-proof/scripts/check_t2_flex_locus.py` says the variety is exactly the
diagonal there. Alternatively, refute the gcd form directly: exhibit
`4 ≤ d ≤ 25` with `gcd(Cof_d, p_d') ≠ 1`
(`verification_scripts/check_gcd_cof_pprime.py`, exact over ℚ), or one prime
where a modular gcd certificate in the frozen artifacts fails. For `d ≥ 61`
the theorem rests on the ℓ-adic argument — see target 5.

## 5. A gap in the ℓ-adic argument

**Kills:** T2 for `d ≥ 61`, i.e. the all-d theorem above the certificate range.

The authors' own map of where
the proof can fail, and what checks each spot, is `t2-proof/docs/PROOF.md`
§11 ("Where this proof can fail, and what checks it"). Start there; Appendices
D–I carry the valuation machinery, and the `q = 1` subcases (§11.5) are the
documented knife-edge. The η²-integrality step behind (H.44) is certified to
finite order by supplement S6 (`t2-proof/scripts/verify_eta2_integrality.py`).

---

**Second-engine disagreements are the highest-priority reports.**
`python3 verification_scripts/third_party/run_all.py` re-derives the
certificate pillars with a pure-standard-library implementation (no sympy).
If it disagrees with any sympy-side script on your machine, name the differing
sections in the issue.
