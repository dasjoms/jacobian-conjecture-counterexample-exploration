# Surjectivity of the Gallagher Keller-map family over ℂ: every odd $n \ge 5$ plus 11 even chambers, an all-$d$ transversality theorem, and exact hole analysis

**Prepared for expert review — 4 August 2026**

*Status: machine-verified (two independent engines); expert review has not yet occurred — all claims are pending that review, which is explicitly invited.*

This packet presents, for verification by a specialist, a body of results and machine certificates concerning the family of Keller maps on $\mathbb C^3$ introduced by Alexis Gallagher (20 July 2026) in the wake of the Alpöge–Fable counterexample to the Jacobian Conjecture (19–20 July 2026). The central claims are:

1. **Surjectivity theorem (every odd $n \ge 5$, plus 11 even chambers).** For every odd $n \ge 5$ and every even $6 \le n \le 26$, Gallagher's map $F_{n-1} : \mathbb C^3 \to \mathbb C^3$ is surjective, Keller ($\det JF \equiv 1$), and non-injective with generic fiber of exactly $n$ points.
2. **All-$d$ transversality theorem T2** ("no inflectional bitangent of the seed polynomial $p_d$"; incidence form: the system $C = Q_1 = Q_2 = 0$ has no solution away from the degenerate boundary), proved for **all** $d \ge 4$ by an $\ell$-adic argument (package `t2-proof`). The associated gcd form $\gcd(\mathrm{Cof}_d, p_d') = 1$ — the form the eliminant bookkeeping in the one-pager's killers section (§6 there) consumes — is **certified directly for $d = 4..25$** (`check_gcd_cof_pprime.py`, exact over ℚ), and the general incidence ⟺ gcd identification is asserted, tracked as open item 5 in §7. That bridge is needed **only for corridor N2**, not for any chamber of item 1: odd chambers consume only the incidence form of T2, and the 11 even chambers consume the gcd form certified directly over ℚ. Every proof-critical certificate re-verifies with one command from the package's artifacts (§6).
3. **Exact hole theorem at $n = 3, 4$.** The maps $F_2, F_3$ are Keller and non-injective but **not** surjective: each misses an explicit rational curve, with machine-proved missed targets (Gröbner basis $\langle 1\rangle$).
4. **One delimited open corridor.** Extending surjectivity to *all* $n \ge 5$ now requires exactly one further statement: T1 for all $d$ (corridor N2; certified for odd $d \le 25$). The other corridor, N1 (SQFREE for all $d$), is **closed** — Theorem N1, elementary proof in `docs/N1_SQFREE_ALL_D.md`, machine-verified by `verification_scripts/check_n1_proof.py`; the exact certificates at $d \le 300$ remain as independent corroboration. No other ingredient is missing. (Here "unconditional" is used in the standard sense: the chambers of item 1 assume no unproved statement; the corridor concerns the even-side extension beyond $n = 26$.)

All computational claims below are backed by exact symbolic computation over $\mathbb Q$ (plus independent modular certificates) and are independently rerunnable; §6 lists the scripts and expected outputs.

---

## 1 Background and credits

- **Jacobian Conjecture disproved** ($n \ge 3$; $n = 2$ open): Levent Alpöge, with counterexample construction credited to the Fable 5 model, 19–20 July 2026 (explicit cubic Keller map $\mathbb C^3 \to \mathbb C^3$, $\det = -2$, three-point collision).
- **The map family**: Alexis Gallagher, 20 July 2026, *An infinite family of counterexamples* [2] (HTML: `jacobianfun.org/jacobian-explained`; DOI `10.5281/zenodo.21479195`; code: `github.com/algal/jacobianfun`): for every fiber degree $n \ge 3$, a Keller map $\mathbb C^3 \to \mathbb C^3$ whose generic fiber has $n$ points (his Theorem 1, Proposition 1, Corollary 1). **The maps are Gallagher's; the new content here is their surjectivity.**
- The present results were produced in the public workspace `github.com/dasjoms/jacobian-conjecture-counterexample-exploration` (23 lab notes; a certified-through-13 version of the surjectivity claim was announced publicly on 22 July 2026). This release adds the certified surjectivity chambers — every odd $n \ge 5$ and every even $6 \le n \le 26$ — and the all-$d$ T2 package to that public workspace.

**Normalization note.** The one-page proof skeleton `corollary_surjective_keller_onepage.md` uses Gallagher's normalization with $b = c = 1$. All certificates were computed against the seed *as displayed there*, $p_d(w) = 2w - 3w^2 + w(1-w)\bigl(w^{d-2} - \tfrac{6}{d(d+1)}\bigr)$, which expands to $E w + A w^2 + w^{d-1} - w^d$ with $E = 2 - \tfrac{6}{d(d+1)}$, $A = -3 + \tfrac{6}{d(d+1)}$. This closed form is identical to the instance used throughout the T2 package (`system_algebra.p_expr`), verified symbolically for all $d$ tested. **Terminology.** The vendored repo deck (see `repo_context/`) uses the name "T2" for the fixed-$d$ gcd form $\gcd(\mathrm{Cof}_d, p_d') = 1$; in this bundle "T2" names the geometric theorem (no inflectional bitangent). The gcd form is certified directly for $d = 4..25$ (`check_gcd_cof_pprime.py`); its equivalence to the geometric theorem for general $d$ is asserted and listed as open item 5 in §7 (relevant only to corridor N2; not load-bearing for any chamber of item 1).

---

## 2 The argument (proof skeleton)

**Setup.** $R(w) = \int_0^w p_d$ (degree $n = d+1$), $\kappa_d = p_d'(1) = -5 + \tfrac{6}{d(d+1)} \in (-5,-4]$, $a_d = -\tfrac{1+\kappa_d}{2+\kappa_d}$, $q' = w p_d'$ with $q(0) = 0$. In $v = xy$, $t = x^2 z$, $u = 1+v$, $\gamma = 1 + a_d v + t$, $w = u\gamma$:
$$F_d(x,y,z) = \Bigl(\tfrac{\alpha}{x^2},\, \tfrac{\beta}{x},\, x\gamma\Bigr), \qquad \beta = 1 + \tfrac{p_d(w)}{\gamma}, \quad \alpha = u + \tfrac{q(w)}{\gamma^2}.$$
$F_d$ is polynomial (denominators cancel with constant integer denominators; certified for all chambers in range) and $\det JF_d \equiv 1$ (verified exactly for $d \le 7$, modulo independent primes for $d \in \{8,10,12\}$; the all-$d$ statement is Gallagher's Theorem 1, whose engine identity $\partial(P,Q)/\partial(w,\gamma) = -\gamma$ from $q' = w p_d'$ has been re-derived).

**Generic construction certificate (I1, all $d \ge 2$ at once).** Treating $P, Q$ as arbitrary univariate functions and holding $a$ symbolic, the $3\times3$ Jacobian of $(F_1, F_2, F_3)$ simplifies to the single closed form
$$\det JF \;=\; \frac{\gamma + Q'(w) - w\,P'(w)}{\gamma},$$
an identity of rational functions (the values $P(w), Q(w)$ cancel entirely). Hence $\det JF \equiv 1$ follows from the single relation $q' = w p_d'$, for **every** $d$ and **every** $a$. Similarly the polynomiality conditions are structural: $x \mid \gamma + p_d(w) \iff p_d(1) = -1$ (and $\gamma \mid \gamma + p_d(w) \iff p_d(0) = 0$); $x^2\gamma^2 \mid u\gamma^2 + q(w) \iff q(1) = -1,\ q(0) = q'(0) = 0,\ a(\kappa_d + 2) = -(1+\kappa_d)$ — the last being exactly the definition of $a_d$, which thereby **drops out as forced**, recovering Gallagher's normalization. All side conditions are seed identities verified *symbolically in $d$* ($p_d(1) = -1$, $p_d(0) = 0$, $\int_0^1 p_d = 0$, $\kappa_d = -5 + 6/(d(d+1))$; script `generic_I1.py`). This closes I1 in full for all $d \ge 2$, with the per-$d$ $\det = 1$ computations kept as numerical witnesses.

**Attainment.** For target $T = (A,B,C)$ with $C \neq 0$, put $P = BC$, $Q = C^2 A$, $f_T(w) = R(w) - Pw + Q$. There is an explicit bijection
$$\{\text{preimages of } T\} \longleftrightarrow \{\text{roots } w^* \text{ of } f_T \text{ with } f_T'(w^*) \ne 0\}, \qquad \gamma = -f_T'(w^*),\; x = C/\gamma,\; u = w^*/\gamma,\; \dots$$
The identity making the forward map a tautology is integration by parts, $q(w) = w\,p_d(w) - R(w)$, which collapses the verification to $\gamma(\gamma u - w) = 0$. Hence
$$T \text{ missed} \iff f_T \text{ has no simple root} \iff f_T \text{ is powerful (all roots multiple).}$$
The $C = 0$ sheet is hit directly: $F_d(0,y,z) = \bigl(A_d\, y^2 + (\kappa_d+2)\, z,\; -y/(2+\kappa_d),\; 0\bigr)$ with $A_d \in \mathbb Q$ (computed exactly) and both coefficients nonzero since $\kappa_d \in (-5,-4]$.

**The killers.** Suppose $f_T = c_0 \prod (w-\beta_i)^{e_i}$ powerful, $\sum e_i = n$. At every part, $p_d(\beta_i) = P$ (one line) and $R(\beta_j) - R(\beta_i) = (\beta_j-\beta_i) P$ (area). Then:

- **part $e_i \ge 4$** forces $p_d'(\beta_i) = p_d''(\beta_i) = 0$ — excluded by **SQFREE** ($\gcd(p_d', p_d'') = 1$).
- **part $e_i = 3$ with a companion** yields $p_d'(\beta_i) = 0$, $p_d(\beta_i) = p_d(\beta_j)$, area — an inflectional bitangent, excluded by **T2**.
- **single part $(n)$, $n \ge 4$** forces $p_d'$ to have a root of multiplicity $n - 2 \ge 2$ — excluded by SQFREE. ($n = 3$ is *not* excluded, and indeed occurs; §4.)
- **all parts $2$, with $k = n/2 \ge 3$ parts** forces a tritangent-plus configuration: a root of the cofactor $\mathrm{Cof}_d$ of the bitangent eliminant with at least two distinct partners, hence multiplicity $\ge 2$ — excluded by **T1** ($\mathrm{Cof}_d$ squarefree, with $\gcd(\mathrm{Cof}_d, p_d') = 1$ ensuring partners are distinct; verified mechanism: along $\mathrm{Cof}_d(\tau) = 0$, exactly one distinct partner exists).

**Degenerate strata $A = 0$ ($Q = 0$, $C \neq 0$) — no separate argument needed.** Every killer derivation above uses only two classes of relations at the roots $\beta_i$ of $f_T$: $f_T'(\beta_i) = 0 \Rightarrow p_d(\beta_i) = P$ (for $e_i \ge 2$), and $f_T(\beta_i) = 0$ for *all* roots, giving the pairwise area relation $R(\beta_j) - R(\beta_i) = P(\beta_j - \beta_i)$ with $Q$ cancelling identically. Both hold verbatim when $Q = 0$, so the four killers dispose of the $A = 0$, $C \neq 0$ line by the *same* certificates — including the formerly separate point $P = p_d(0)$. (Direct machine witnesses for $d = 4, 6$, including $BC = p_d(0)$: all such targets attained; scripts `check_sheet_and_attainment.py`, `attain_roundtrip.py`.)

**Chamber arithmetic.** Odd $n \ge 5$: every all-$\ge 2$ partition of $n$ has a part $\ge 3$ with a companion or is $(n)$; SQFREE ∧ T2 suffice (no T1 needed — this is why $n = 13$ is unconditional). Even $n \ge 6$: the equipartition $(2,\dots,2)$ additionally requires T1. Unconditional ranges follow: **every odd $n \ge 5$** (SQFREE proved for all $d \ge 2$ — Theorem N1, `docs/N1_SQFREE_ALL_D.md`; T2 all $d$); every even $6 \le n \le 26$ (T1 certified odd $d \le 25$). The odd side is an infinite family; the even side is $11$ chambers.

---

## 3 Ingredient status (all independently re-verified)

| # | Ingredient | Statement | Certified range | Method |
|---|---|---|---|---|
| I1 | $F_d$ polynomial, $\det JF_d = 1$, generic fiber degree $n$ | as stated ([2] Gallagher) | **all $d \ge 2$** (generic symbolic certificate); numerical witnesses exact $d \le 7$, modular $d \in \{8,10,12\}$ | closed-form identity $\det JF = (\gamma + q'(w) - w p'(w))/\gamma$ + structural divisibility (`generic_I1.py`) |
| I2 | attainment / missed ⟺ powerful | §2 | $d$-uniform identity proved; exact roundtrips $d \in \{4,6,12\}$ | algebraic identity + exact examples |
| I3 | $C = 0$ sheet surjective onto $\{C=0\}$ | §2 | all $d$ (rational $A_d$ computed $d = 2..5$) | series extraction |
| I4 | **T2**: no inflectional bitangent of $p_d$ ($\gcd(\mathrm{Cof}_d, p_d') = 1$) | §4 | **all $d \ge 4$ (proved; pending expert review)** | $\ell$-adic package (incidence form), certificate suite summarized in §5; gcd form certified directly for $d = 4..25$ (`check_gcd_cof_pprime.py`, exact over ℚ) |
| I5 | **SQFREE**: $p_d'$ squarefree | §4 | **proved for all $d \ge 2$** — Theorem N1 (`docs/N1_SQFREE_ALL_D.md`, 3 Aug 2026; machine check `check_n1_proof.py`, `N1_PROOF_CHECKS_PASS`); exact corroboration **$d = 2..300$** | exact $\mathbb Q$-gcd, $\gcd(p_d', p_d'') = 1$, no exceptions; frozen extended artifact ($d = 62..300$) + pure-stdlib cross-check, bad-reduction primes recorded (§6) |
| I6 | **T1**: $\mathrm{Cof}_d$ squarefree | §4 | exact, $d \in \{5,7,9,11\}$; modular, odd $d = 13..25$ | eliminant $E = p_d' \cdot \mathrm{Cof}_d$: $d=5,7$ exact ($\mathrm{Cof}$ irreducible of degrees 12, 30); $d=9,11$ exact + independent mod-1009 certificates (degrees 56, 90); odd $d=13..25$ modular, $\ge 3$ fresh primes each (frozen artifact, second-engine recomputation at $d = 5..11$); one-distinct-partner argument (resultant vanishing order counts partners), directly witnessed by `partner_count.py` |

Nothing else enters the proof. Corridors: **N1** = SQFREE for all $d$ — **closed** (Theorem N1, `docs/N1_SQFREE_ALL_D.md`; the odd chambers cover every odd $n \ge 5$); **N2** = T1 for all $d$ — open (would extend even chambers beyond $n = 26$, i.e. to even $n \ge 28$).

*Convention note.* The repository writes the bitangent eliminant as $E_d = (p_d')^2\,\mathrm{Cof}_d$ ("cusp toll 2"); the second-divided-difference normalization used in the certificates gives $E = p_d'\,\mathrm{Cof}_d$ (diagonal counted once). Only the $p_d'$-power differs; the squarefree part beyond $p_d'$ — hence T1 — is identical.

*Why the modular T1 certificates are ℚ-verdicts.* Each modular T1 certificate at odd $d$ uses only primes $p$ of **good reduction**: $p$ does not divide the leading coefficient of $E_d$ (verified per prime in the frozen artifacts; the second engine aborts on any illegal inversion rather than proceeding silently). For such primes, reduction mod $p$ preserves degrees, and gcd degrees can only *grow* under reduction: $\deg \gcd_{\mathbb Q}(f, f') \le \deg \gcd_{\mathbb F_p}(f \bmod p, f' \bmod p)$. The certificates compute the right-hand side to be $0$; hence the left-hand side is $0$, i.e. $\mathrm{Cof}_d$ is squarefree over $\mathbb Q$. The same argument lifts the partner-multiplicity gcd computations. The modular computations are therefore not heuristics: they are complete proofs of the corresponding ℚ-statements at the certified $d$. What remains genuinely open is corridor N2 itself — T1 at odd $d \ge 27$, where no computation of either kind exists.

---

## 4 The holes $n = 3, 4$ (exact)

- $d = 2$ ($n = 3$): at $(P,Q) = (1/3, 1/27)$, $f_T = -\tfrac{1}{27}(3w-1)^3$ *identically*. The rational curve $\{(1/(27C^2),\, 1/(3C),\, C)\}$ is missed; at $C = 1$, $\langle F_2 - (1/27, 1/3, 1) \rangle$ has Gröbner basis $\langle 1 \rangle$.
- $d = 3$ ($n = 4$): at $(P,Q) = (-1,-1)$, $f_T = -\tfrac14 (w^2 + w - 2)^2 = -\tfrac14 (w-1)^2 (w+2)^2$ *identically* (the $(2,2)$ equipartition with $k = 2$, unreachable by any killer). The curve $\{(-1/C^2,\, -1/C,\, C)\}$ is missed; same Gröbner certification at $C = 1$.

These are consistent with the structure of the claim — $F_2, F_3$ satisfy Keller but are not surjective — and they sharply delimit what any strengthening could say.

---

## 5 The all-$d$ T2 theorem

The package `t2-proof` proves: for all $d \ge 4$, the direct incidence system $C = Q_1 = Q_2 = 0$ of the seed family's contact geometry has no solution away from the degenerate boundary. The corresponding gcd form $\gcd(\mathrm{Cof}_d, p_d') = 1$ — no overlap of node values with the cusp value ("no inflectional bitangent") — is certified directly for $d = 4..25$ (`check_gcd_cof_pprime.py`, exact over ℚ); the incidence ⟺ gcd identification for general $d$ is asserted, tracked as open item 5 in §7 (needed only for corridor N2). Method: $\ell$-adic/valuation analysis of the finite direct system derived from the divided-difference equations (`slope`, `tangent`), supported by modular and local certificates (scripts `finite_modular_certificates.py`, `local_certificates.py`, `valuation_lemma.py`, all rerunnable via `scripts/verify_standalone_proof.sh`).

Every algebraic identity used in the appendices is machine-certified, as listed in the package manifest (`docs/appendices/J_CERTIFICATE_MANIFEST.md`). The certificate suite includes exact verifiers for the residual identities (H.8)/(H.9) and (H.15)/(H.16) (definitions from (A.17)–(A.25), (H.5), (H.6)) and for the Hensel unit-step displays (H.11)/(H.30)/(H.32)/(H.33); the specialization (B.11), $Q_1(a,1/a) = (d-1)(a-1)(3d^2a+d^2+d-12a)/(d(d+1))$, verified uniformly in the degree parameter, plus a coherence cross-check against the package's own direct system at $d = 4, 5, 6, 13, 61$; and the $\kappa_2$-unit lemma in $\mathcal A_d = \mathbb Q[a]/(C_d^{raw})$, proved uniformly for **all $d \ge 4$** — the only candidate common root $a = (d-1)/d$ gives $C_d^{raw} = -2(2d^3-d^2-6d+6)/(d^2(d+1)) \neq 0$ for all $d \ge 2$ — with an exact machine check for $d = 4..200$ (`scripts/verify_appendix_supplements.py`, items S1–S5).

Beyond the certificate-by-certificate reruns of §6, the theorem can be probed independently of the certificate pipeline: the raw T2 system (before the resultant reduction) has no off-diagonal zeros in the certified range — the lex Gröbner basis of $\{C, Q_1, Q_2\}$ over $\mathbb Q[a,r]$ is generated by $\{C_d(a), r-1\}$, i.e. exactly the diagonal flex locus, machine-verified at $d = 4..20$ in `t2-proof/scripts/check_t2_flex_locus.py`, and the modular gcd-$1$ obstruction is re-derivable from the documented definitions of $C_d$ and $H_d$ for large $d$. Every algebraic object used is defined in the text of `t2-proof/docs/` — the package is logically self-contained, with no dependency on external files.

We would specifically welcome expert scrutiny of this package, as the all-$d$ nature of T2 is a pillar of the chambers' unconditionality.

---

## 6 Reproduction manifest

Environment: Python 3.13, SymPy 1.14. All computations exact over $\mathbb Q$ unless labeled modular. Expected runtimes on commodity hardware.

| Script | Verifies | Expected output |
|---|---|---|
| `generic_I1.py` | I1, all $d$ | generic identity $\det JF = (\gamma + q'(w) - wp'(w))/\gamma$ = 1; polynomiality side conditions = seed identities (symbolic in $d$) |
| `check_keller2.py`, `check_keller3.py` | I1 witnesses | $\det JF_d = 1$ for $d = 2..4$ (exact), $d = 5..7$ (exact), $d = 8,10,12$ (mod 101, 103) |
| `check_maps.py` | I1 polynomiality | $\beta/x$, $\alpha/x^2$ polynomial, constant integer denominators, $d = 2..8$ |
| `check_sheet_and_attainment.py` | I2, I3 | $A_d$ values; fiber bijection roundtrips for $d = 4$ |
| `attain_roundtrip.py` | I2 | exact roundtrips for $d = 6, 12$ |
| `check_sqfree_holes.py`, `check_holes_exact.py` | I5 + §4 | $\gcd(p_d', p_d'') = 1$ for $d = 2..60$; hole factorizations; Gröbner $\langle 1 \rangle$ |
| `check_t1_exact.py` | I6 | $E = p_d'\,\mathrm{Cof}_d$; $\mathrm{Cof}_d$ squarefree/irreducible; $\gcd(\mathrm{Cof}_d, p_d') = 1$ for $d = 5, 7$ (exact), $d = 9, 11$ (exact) |
| `t1_mod.py` | I6 (independent) | same, mod 1009, for $d = 9, 11$ |
| `partner_count.py` | I6 mechanism (direct witness) | partner-gcd $\deg_{t_1}\gcd(A_{12},B_{12}) = 1$ at every witnessed $\mathrm{Cof}_d$-root, $d = 5,7,9,11$, fresh primes (`PARTNER_COUNT_PASS`) |
| `partner_count_exact.py` | I6 mechanism (exact) | eliminant $= p_d'\,\mathrm{Cof}_d$ exact division; $\deg_{t_1}\gcd(A_{12},B_{12}) = 1$ computed exactly over $\mathbb Q[t_2]/\mathrm{Cof}_d$ at $d = 5, 7$ (`PARTNER_COUNT_EXACT_PASS`) |
| `t2-proof/scripts/check_t2_flex_locus.py` | §5 independent route | lex Gröbner of $\{C,Q_1,Q_2\}$ = $\{C_d(a), r-1\}$ up to scalars; variety = diagonal flex locus only, $d = 4..20$ (`T2_FLEX_LOCUS_PASS`) |
| `t2-proof/scripts/check_gcd_beyond_range.py` (opt-in, not tier-wired) | boundary spot check | $\gcd(C_d,H_d) = 1$ recomputed exactly at $d = 61..66$, beyond the certificate range (`GCD_BEYOND_RANGE_PASS`; ~31 s per degree) |
| `t2-proof/scripts/verify_standalone_proof.sh` | I4 | all package certificates pass |
| `check_t2_conventions.py` | independent cross-check of the §5 supplement certificates | (H.8)/(H.9), (H.15)/(H.16) = True; (B.11) = literal specialization of $Q_1$; $\gcd(\kappa_2, C_d^{raw}) = 1$ for $d = 4..200$ |
| `extended/check_sqfree_extended.py` + `third_party/pp_mod_sqfree.py` | I5 extended | $\gcd(p_d', p_d'') = 1$ exact for $d = 62..300$ (239 records) + stdlib cross-check at 24 primes/$d$; frozen by `extended/verify_sqfree_extended.py` (`SQFREE_EXTENDED_VERIFY_PASS`) |
| `extended/t1_extended_mod.py` | I6 extended | T1 predicates modular at odd $d = 13..25$, 6 fresh primes/$d$ (bad primes $1013 @ d=15$, $1031 @ d=19$ recorded); frozen by `extended/verify_t1_extended.py` (`T1_EXTENDED_VERIFY_PASS`) |
| `third_party/run_all.py` | second engine (no CAS) | `THIRD_PARTY_VERIFY_PASS`: 554 Bézout identities; det $JF$ exact $d = 2..12$; SQFREE $d = 2..61$ + agreement; T1 from scratch $d \in \{5,7,9,11\}$; displayed identities; roundtrips |

The instance polynomial used by every script is the §1 seed, cross-checked against `system_algebra.p_expr` (identical).

---

## 7 Questions for the reviewer

1. **Soundness of T2.** Does the $\ell$-adic argument in `t2-proof/docs/PROOF.md` (with appendices A–L) constitute, to your reading, a complete proof for all $d \ge 4$, given the certificate suite summarized in §5?
2. **Relation to prior work.** Is surjectivity for this family already contained, implicitly or explicitly, in Gallagher's preprint, the verification preprint(s), or anywhere else you know of? The attainment criterion itself derives from Gallagher's equation (4); the powerful-fiber dichotomy and the killer argument are the content presented in this bundle.
3. **Placement.** If the claims survive your scrutiny, what venue and framing do you recommend (arXiv endorsement, joint authorship, refereeing)? We would much prefer this travel through normal channels with an expert co-shepherd.
4. **The remaining corridor.** N1 (SQFREE for all $d$) — Theorem N1, a two-page elementary proof in `docs/N1_SQFREE_ALL_D.md`; a referee's second read of it is explicitly welcome. Does N2 (T1 for all $d$) look attackable by methods you know? Settling it upgrades Corollary S to all $n \ge 5$; the scaffolding is in place.
5. **The gcd bridge.** Write the one-paragraph lemma "a common root of $\mathrm{Cof}_d$ and $p_d'$ is exactly a T2 point" for general $d$. Currently the gcd form $\gcd(\mathrm{Cof}_d, p_d') = 1$ is certified by direct exact computation at $d = 4..25$ (`check_gcd_cof_pprime.py`); every use in §1–§5 is covered either by those certificates or by the incidence theorem itself. Scope: this item is **not load-bearing for any chamber of item 1** — odd chambers use only the incidence form of T2 (proved for all $d \ge 4$); the 11 even chambers use the gcd form certified directly over ℚ at $d = 4..25$. The bridge is consumed **only on corridor N2** (deducing T1 for odd $d \ge 27$ from T2 for all $d$).

---

## 8 Bundle contents

- `corollary_surjective_keller_onepage.md` — the one-page statement and proof skeleton (Corollary S).
- `t2-proof/` — the all-$d$ T2 package: `docs/PROOF.md` + appendices A–L, `scripts/`, `artifacts/`; one wrapper command re-verifies every certificate.
- `verification_scripts/` — the verification scripts listed in §6 (including `generic_I1.py` and the supplement cross-check `check_t2_conventions.py`).
- `repo_context/` — dated snapshot (commit `0e0d9ab`, 31 July 2026) of the cited repository artifacts (deck, budget law, stage-2 locks, repo README) with a citation/dependency map (`CONTEXT.md`): every repo citation in the claim is either provenance-only or superseded by in-bundle exact certificates.
- This packet.

**Self-containment:** the claim can be evaluated end-to-end from this bundle alone — construction (generic all-$d$ certificate, §2), attainment, the four killers, SQFREE/T1/T2 certificates, the holes, chamber arithmetic, and the verification trail. The original repository and the Gallagher/Alpöge preprints are cited for history and attribution, not for any ingredient.


