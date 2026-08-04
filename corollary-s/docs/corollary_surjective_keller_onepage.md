# Corollary S — Explicit surjective non-injective Keller maps on ℂ³ (one-page proof skeleton)

**Companions:** review packet `docs/review_packet.md`; proof package `t2-proof/`; vendored repository context `repo_context/`.
**Status tags:** [H] = human-verifiable from this page and the cited 4-page construction; [P] = theorem proved for a whole family (human-readable proof in the T2 package), backed by a rerunnable machine certificate suite; [C] = finite exact certificate over ℚ (runnable script, stated range; independent modular cross-checks where noted).
**Scope:** ℂ (char. 0), affine 3-space, constant Jacobian. **Not claimed:** char p, other varieties, all n unconditionally.
**Status:** machine-verified; expert review pending (explicitly invited).

---

**Corollary S.** For **every odd** integer $n\ge5$ and **every even** integer $n$ with $6\le n\le26$ — the set
$$\{\,n\ \text{odd}:\ n\ge 5\,\}\ \cup\ \{\,n\ \text{even}:\ 6\le n\le 26\,\}$$
— an **infinite family** of odd chambers, plus $11$ even ones ($n$ is the generic fiber degree; the chamber-$n$ map is $F_{n-1}$) — the explicitly displayed map $F_{d}:\mathbb C^3\to\mathbb C^3$ of §2 with $d=n-1$ satisfies
(i) $\det JF_d \equiv 1$ (Keller); (ii) $F_d$ is **surjective**; (iii) $F_d$ is **not injective** — the generic fiber has exactly $n$ points.
These chambers are **unconditional** (in the standard sense: no unproved statement is assumed — though not in the sense "human-surveyable": the 11 even chambers rest in part on exact finite computations, independently rerunnable in seconds; the odd side rests on two proved theorems): every ingredient is certified in §7 — I1–I3 in closed form for all $d$, T2 for all $d\ge4$ (proved in the companion package), SQFREE for all $d\ge2$ (Theorem N1, proved in `N1_SQFREE_ALL_D.md`; exact machine corroboration for $d=2..300$), T1 for all odd $d\in\{5,7,\dots,25\}$ (exact for $d\le11$, modular for $d=13..25$; the modular certificates lift to ℚ by good reduction — see the review packet). Exactly one ingredient remains range-bound: **T1** (certified for odd $d\le25$), which gates only the even side — even $n\ge28$ stay conditional on T1 (corridor **N2**, §7). The other former corridor, N1 (SQFREE for all $d$), was closed by Theorem N1; T2 already holds for all $d\ge4$.

---

## 1 The two exceptions: $n = 3$ (flex tangent) and $n = 4$ (bitangent)

Below the threshold of Corollary S, exactly two chambers fail — and the same machinery that proves the theorem *finds* both failures exactly (fiber notation as in §3: to a target $T=(A,B,C)$ one associates $f_T(w)=R(w)-Pw+Q$ with $P=BC$, $Q=C^2A$; the maps $F_d$ are defined in §2).

- **$n = 3$ ($d = 2$):** $f_T$ at $(P,Q)=(\tfrac13,\tfrac1{27})$ equals $-(w-\tfrac13)^3$ — a single triple contact (the line tangent at a *flex*) ⇒ missed curve $\{(\tfrac{1}{27C^2},\tfrac{1}{3C},C)\}$, $C\ne0$ — the base chamber's non-surjectivity (independently stated in [4], Thm 5.1).
- **$n = 4$ ($d = 3$):** $f_T$ at $(P,Q)=(-1,-1)$ equals $-\tfrac14(w^2+w-2)^2$ (two ordinary double contacts $w\in\{1,-2\}$ — a *bitangent*) ⇒ missed curve $\{(-\tfrac{1}{C^2},-\tfrac{1}{C},C)\}$ — recovering exactly the deck's node for the first counterexample chamber.

**Alpöge's map is the $n = 3$ chamber.** The announced map [1], as displayed in its explainer [2] (§2 there) — $F=\bigl(u^3 z + y^2 u(4+3xy),\ y + 3 x u^2 z + 3 x y^2 (4+3xy),\ 2x - 3x^2 y - x^3 z\bigr)$ with $u = 1+xy$, component polynomial degrees $(7,6,4)$ — satisfies the **exact identity**
$$F \;=\; \operatorname{diag}(1,2,2)\;\circ\; F_2 \;\circ\; \operatorname{diag}\bigl(1,1,-\tfrac12\bigr),$$
where $F_2$ is this bundle's $d=2$ map of §2. The determinant bookkeeping matches: the diagonal factors contribute $4\cdot(-\tfrac12)=-2$, the announcement's normalization $\det JF=-2$, against this bundle's $\det JF_2=1$. A diagonal conjugation is a bijection, so surjectivity transfers verbatim; in the announced coordinates the missed curve is $\{(\tfrac{1}{27C^2},\tfrac{2}{3C},2C)\}$.

Both factorizations and the $\gcd(f_T,f_T')$ degeneracy of the missed targets are recomputed exactly by `verification_scripts/check_sqfree_holes.py`; Gröbner-basis impossibility at sample missed points by `check_holes_exact.py`.

## 2 The maps (Gallagher's normalization, b = c = 1)

Seed $p_d(w)=2w-3w^2+w(1-w)\bigl(w^{d-2}-\tfrac{6}{d(d+1)}\bigr)$, $d\ge2$. Then $p_d(0)=0$, $p_d(1)=-1$, $\int_0^1 p_d=0$, $\kappa_d:=p_d'(1)=-5+\tfrac{6}{d(d+1)}\in(-5,-4]$, lead term $-w^d$ ($d\ge3$).
Define $q$ by $q(0)=0,\ q'=w\,p_d'$;  set $a_d=-\dfrac{1+\kappa_d}{2+\kappa_d}$, and in $v=xy,\ t=x^2z,\ u=1+v,\ \gamma=1+a_d v+t,\ w=u\gamma$:
$$F_d(x,y,z)=\Bigl(\tfrac{\alpha}{x^2},\tfrac{\beta}{x},x\gamma\Bigr),\qquad \beta=1+\tfrac{p_d(w)}{\gamma},\quad \alpha=u+\tfrac{q(w)}{\gamma^2}.$$
**[H1]** $F_d$ is polynomial, $\det JF_d=1$, generic fiber degree $d+1$. *Proof:* Gallagher, *An infinite family of counterexamples…* [2] (20 Jul 2026; DOI 10.5281/zenodo.21479195, code: github.com/algal/jacobianfun), Thm 1 + Prop 1 + Cor 1 (Gallagher's engine: $\partial(P,Q)/\partial(w,\gamma)=-\gamma$ from $q'=wp'$). Independently certified in this bundle: `verification_scripts/generic_I1.py` proves polynomiality and $\det JF_d=1$ **symbolically for all $d\ge2$ at once** (closed form $\det JF=(\gamma+q'(w)-w\,p'(w))/\gamma$, which collapses to $1$ exactly when $q'=wp'$); explicit exact witnesses $\det JF_d=1$ for $d=2..7$ (`check_keller2.py`, `check_keller3.py`), modular witnesses $d\in\{8,10,12\}$.

## 3 Attainment criterion

Let $R(w)=\int_0^w p_d$ (degree $n=d+1$). For a target $T=(A,B,C)$, $C\ne0$, set $P=BC,\ Q=C^2A$ and
$$f_T(w):=R(w)-Pw+Q.$$
**[H2] Lemma (fiber bijection).** $\{\text{preimages of }T\}\ \longleftrightarrow\ \{\text{roots } w^* \text{ of } f_T \text{ with } f_T'(w^*)\ne0\}$, via $\gamma=-f_T'(w^*),\ x=C/\gamma,\ u=w^*/\gamma,\ y=(u-1)/x,\ z=(\gamma-1-a_d(u-1))/x^2$. Direct substitution shows the displayed point maps to $T$ (cf. Gallagher eq. (4): $R(w)=wP-Q$); conversely, any preimage has $\gamma\ne0$ — else $x\gamma=0\ne C$ — and yields the root $w^*=u\gamma$ with $f_T(w^*)=0$, $f_T'(w^*)=-\gamma\ne0$.
**Corollary.** $T$ (with $C\ne0$) is **missed ⟺ $f_T$ is powerful**: $f_T=c_0\prod_{i}(w-\beta_i)^{e_i}$, distinct $\beta_i$, all $e_i\ge2$.
*Divisor phrasing [context]:* the preimages of $T$ are exactly the **reduced** points of the divisor $\operatorname{Div}(f_T)$ on the $w$-line, and "missed" says every point of that divisor is fat — this is the $f_T$-translation of the symmetric-power picture of the public discussion [5] (strictly literal as a $\operatorname{Sym}$-statement only at $n=3$; here it is used for all $n$ only as a dictionary).

## 4 The C = 0 sheet

**[H3] Lemma (all d).** $F_d(0,y,z)=\bigl(A_d\,y^2+(\kappa_d+2)\,z,\ -y/(2+\kappa_d),\ 0\bigr)$ for some $A_d\in\mathbb Q$; since $\kappa_d\ne-2$ both displayed coefficients are nonzero, hence every target $(A,B,0)$ is hit.
*Proof.* Taylor-expand at $x=0$ ($v=t=0\Rightarrow u=\gamma=1,\ w=1$): $\beta$'s $v$-coefficient is $\kappa_d(1+a_d)+a_d=-\tfrac{1}{2+\kappa_d}$ (from $a_d=-\tfrac{1+\kappa_d}{2+\kappa_d}$); $\alpha$'s $v$-coefficient is $1+\kappa_d+a_d(\kappa_d+2)=0$ by the choice of $a_d$, so $\alpha/x^2|_{x=0}=A_dy^2+(\kappa_d+2)z$. Machine-verified $d=2..5$ (series extraction; `verification_scripts/check_sheet_and_attainment.py`). $\square$

## 5 Why $n = 5$: the dimension count (heuristic)

*Orientation only — the certificates of §6 are the proof; nothing in this section is load-bearing.*

As the target varies, the fiber polynomial $f_T(w)=R(w)-Pw+Q$ moves through an **affine 2-plane** of degree-$n$ polynomials (only the coefficients of $w^1,w^0$ move). A missed target is a point $(P,Q)$ where this plane meets the **powerful locus** — polynomials whose every root is multiple. The powerful locus stratifies by partitions of $n$ into parts $\ge2$; the stratum of a partition with $k$ parts has dimension $k$ (the $k$ distinct roots vary freely). The naive expected dimension of plane ∩ stratum is
$$2 + k - n.$$

| $n$ | strata (partitions, all parts $\ge2$) | max stratum dim $k$ | max expected $2+k-n$ | actual locus in the $(P,Q)$-plane |
|---|---|---|---|---|
| 3 | $(3)$ | 1 | **0** | one point: $(\tfrac13,\tfrac1{27})$ — the hole of §1 |
| 4 | $(4),\ (2,2)$ | 2 | **0** | one point: $(-1,-1)$ — the hole of §1 |
| 5 | $(5),\ (3,2)$ | 2 | $-1$ | empty |
| 6 | $(6),\ (4,2),\ (3,3),\ (2,2,2)$ | 3 | $-1$ | empty |
| 7 | $(7),\ (5,2),\ (4,3),\ (3,2,2)$ | 3 | $-2$ | empty |

So the count **flips sign exactly at $n=5$**: at $n=3,4$ the plane is *expected* to meet the powerful locus in isolated points — and does (the two holes of §1); from $n=5$ on no stratum is expected to meet it — and none does, which is what the four killers of §6 certify per stratum.

**Caveat.** This is a *naive* count: the fiber plane is not a generically placed plane — at $n=3,4$ it *does* meet the powerful locus, so "expected dimension $\ge0$" held there but would prove nothing in general, and at $n\ge5$ "expected dimension $<0$" does not by itself prove emptiness (non-transversality could defeat either implication). The count says **where** the threshold is; the certificates say **that** it is. The "actual" column is recomputed by exact elimination of the root variables with a distinct-roots saturation in `verification_scripts/dimension_count_note.py` (~1 s; exploratory, not proof-critical).

## 6 The killers as per-stratum transversality certificates

Suppose $f_T=c_0\prod_{i=1}^{k}(w-\beta_i)^{e_i}$ powerful, $n=\sum e_i$. At each $\beta_i$: $f'=0\Rightarrow p_d(\beta_i)=P$ ("one line"), and $f=0\Rightarrow R(\beta_j)-R(\beta_i)=(\beta_j-\beta_i)P$ ("area").
- **part $e_i\ge4$:** $\beta_i$ is a multiple root of $p_d'$ → killed by **SQFREE**.
- **part $e_i=3$ with a companion part:** $(a,b)=(\beta_i,\beta_j)$ satisfies $p_d'(a)=0$, $p_d(a)=p_d(b)$, $R(b)-R(a)=(b-a)p_d(a)$ — an inflectional bitangent → killed by **T2**.
- **single part** ($k=1$, $n\ge4$): $p_d-P=n c_0(w-\beta)^{n-1}\Rightarrow p_d'$ has $\beta$ as root of multiplicity $n-2\ge2$ → killed by **SQFREE**. ($n=3$: not killed — genuinely realized, §1.)
- **all parts $=2$, $k=n/2\ge3$:** a **tritangent-plus** of $R$ — the line $\ell(w)=Pw-Q$ is tangent to the graph of $R$ at the $k\ge3$ points $\beta_i$. The two-contact tangency system in $(t_1,t_2)$ has eliminant
$$E_d(t_2)=\operatorname{Res}_{t_1}\!\Big(\tfrac{p_d(t_1)-p_d(t_2)}{t_1-t_2},\ \tfrac{R(t_2)-R(t_1)-p_d(t_1)(t_2-t_1)}{(t_2-t_1)^2}\Big)=p_d'(t_2)\,\mathrm{Cof}_d(t_2),$$
whose roots away from $p_d'$ are the second contacts of genuine tangent pairs. **Lemma (specialization).** *The leading $t_1$-coefficients of the two divided differences are the constants $-1$ and $-d/(d+1)$; in particular both keep $t_1$-degree $d-1$ under every specialization of $t_2$, so the resultant of the specialized divided differences equals the specialization of the resultant.* Proof: $p_d$ has leading term $-w^d$, so $\frac{p_d(t_1)-p_d(t_2)}{t_1-t_2}=-\,t_1^{d-1}+O(t_1^{d-2})$ with $t_2$ absent from the leading coefficient; $R$ has leading term $-w^{d+1}/(d+1)$, so $\frac{R(t_2)-R(t_1)-p_d(t_1)(t_2-t_1)}{(t_2-t_1)^2}=-\,\frac{d}{d+1}\,t_1^{d-1}+O(t_1^{d-2})$, again with $t_2$ absent from the leading coefficient. $\square$ **Decisive lemma (partner count).** *The eliminant's vanishing order at $t_2=\tau$ equals the total number of tangent partners $t_1$ sitting over $\tau$, counted with multiplicity.* Proof: by the specialization lemma no partner escapes to infinity, so over $\overline{\mathbb Q}$ the specialized resultant factors, up to a nonzero scalar, as $\prod(\alpha_i-\beta_j)$ over root pairs, and its order of vanishing at $\tau$ is exactly the number of root pairs colliding there, with multiplicity — i.e. the tangent partners of $\tau$. $\square$ **The case supplies its own nondegeneracy.** Each $\beta_i$ is a root of $f_T$ of *exact* multiplicity $2$, so $p_d'(\beta_i)=f_T''(\beta_i)\ne0$: since $\beta_i$ has a partner it is a root of $E_d$, hence a root of $\mathrm{Cof}_d$ rather than of $p_d'$; and each partner $\beta_j$ is a *simple* root of both specialized divided differences — for the first, $\partial/\partial t_1\,\frac{p_d(t_1)-p_d(\beta_i)}{t_1-\beta_i}\big|_{t_1=\beta_j}=p_d'(\beta_j)/(\beta_j-\beta_i)\ne0$, and for the second the $t_1$-derivative of the numerator $R(\beta_i)-R(t_1)-p_d(t_1)(\beta_i-t_1)$ is $p_d'(t_1)(t_1-\beta_i)$, again nonzero at $t_1=\beta_j$. Hence a root $\tau$ of $\mathrm{Cof}_d$ — a *simple* root of $E_d$, since $\mathrm{Cof}_d$ is squarefree and coprime to $p_d'$ — carries **exactly one** partner; but three contacts on one line would force one contact to have two distinct partners — contradiction. This is **T1**; direct witness: `verification_scripts/partner_count.py` recomputes the partner gcd over $\mathrm{Cof}_d$-roots at fresh primes and finds degree $1$ at every root, and at $d = 5, 7$ the same conclusion is certified exactly over $\mathbb Q[t_2]/\mathrm{Cof}_d$ by quotient-field Euclid (`verification_scripts/partner_count_exact.py`). *Convention:* the vendored deck writes $E_d=p_d'^2\,\mathrm{Cof}_d$ ("cusp toll 2"); only the $p_d'$-power bookkeeping differs — the residual squarefree part certified by T1 is the same.

| Powerful-fiber stratum (partition of $n$, all parts $\ge2$) | Killer | Certificate |
|---|---|---|
| some part $e_i\ge4$ | SQFREE — the contact is a multiple root of $p_d'$ | I5, proved for all $d\ge2$ (Theorem N1; exact corroboration $d=2..300$) |
| a part $3$ with any companion part | T2 — an inflectional bitangent | I4, all $d\ge4$ proved |
| single part $(n)$, $n\ge4$ | SQFREE — $p_d'$ has a root of multiplicity $n-2\ge2$ | I5 |
| all parts $2$, $k=n/2\ge3$ (even $n=2k\ge6$) | T1 — a tritangent-plus | I6, odd $d\le25$ (exact/modular) |
| $(3)$ at $n=3$; $(2,2)$ at $n=4$ | **not killed — the two genuine holes** (§1): the flex tangent and the ordinary bitangent; expected dimension $0$ (§5) | recomputed exactly (`check_sqfree_holes.py`, `check_holes_exact.py`) |

Odd $n\ge5$: every all-$\ge2$ partition has a $\ge3$ part with a companion, or is $(n)$ ⇒ SQFREE ∧ T2 suffice. Even $n=2k\ge6$: the survivor $(2,\dots,2)$ needs T1 (the case supplies its own nondegeneracy — every contact is an exact double root, see the clause in (iv)). (The partition argument above is self-contained; it is the deck's Theorem A, `repo_context/jacobian_threshold_deck.md`. Deck vocabulary: its locks B3 = T1 and B4 = T2 are certified there for $d=4..12$; the companion package's T2 is the all-$d$ strengthening.)

## 7 Ingredient status

| # | Ingredient | Statement | Status |
|---|-----------|-----------|--------|
| I1 | construction, $\det=1$, generic degree $n$ | §2 | [H] (Gallagher, 4 pp., self-contained) + all-$d$ symbolic certificate `generic_I1.py`; witnesses `check_keller2.py`, `check_keller3.py` |
| I2 | attainment criterion | §3 | [H] |
| I3 | $C=0$ sheet | §4 | [H] (all d) |
| I4 | **T2**: no inflectional bitangent of $p_d$ | (ii) of §6 | **[P] all $d\ge4$** — package `t2-proof` (ℓ-adic), with machine-verified certificate suite |
| I5 | **SQFREE**: $p_d'$ squarefree | (i), (iii) of §6 | **[P] all $d\ge2$** — Theorem N1 (elementary proof in `N1_SQFREE_ALL_D.md`; machine-verified by `../verification_scripts/check_n1_proof.py`, `N1_PROOF_CHECKS_PASS`). **Independent exact corroboration $d=2..300$** [C]: exact ℚ-gcd, seconds; frozen artifact `artifacts/sqfree_extended_62_300.json` + pure-stdlib cross-check with recorded bad-reduction primes; $d=2,3$ also by discriminant |
| I6 | **T1**: $\mathrm{Cof}_d$ squarefree (no tritangent) | (iv) of §6 | **[C] all odd $d\in\{5,\dots,25\}$** — exact over ℚ for $d\in\{5,7,9,11\}$ ($E_d=p_d'\,\mathrm{Cof}_d$; `check_t1_exact.py exact`/`exactbig`; $\mathrm{Cof}$ irreducible of degrees $12,30,56,90$; independent mod-1009 cross-check `t1_mod.py`); **modular at $d=13..25$, ≥ 3 fresh primes each** (`extended/t1_extended_mod.py`, frozen `artifacts/t1_extended_odd.json`, bad-reduction primes recorded; from-scratch re-computation at $d=5..11$ by the stdlib engine `third_party/a3_t1_modp.py`); $d\le12$ also recorded in the vendored repo lock B3, `repo_context/budgetlaw_stage2.json` |

Corridors: **N1** = SQFREE for all $d$ — **closed** (Theorem N1, proof in `N1_SQFREE_ALL_D.md`): the odd chambers now cover every odd $n\ge5$. **N2** = T1 for all $d$ — open (would extend even chambers beyond 26, i.e. to $n\ge28$).

## 8 Chamber arithmetic

- **odd $n\ge5$** ($d$ even $\ge4$): I1–I5 ⇒ corollary. **Unconditional — infinitely many chambers** (this family includes $n=13$, $d=12$ — odd chambers need no T1; I5 holds for all $d$ by Theorem N1).
- **even $n\in\{6,8,\dots,26\}$** ($d=5,7,\dots,25$ odd): additionally T1 certified ⇒ **unconditional.** 11 chambers.
- **even $n\ge28$:** still needs N2 (T1 for odd $d\ge27$).
- **non-injectivity:** generic fiber degree $n\ge5$ (I1).
- **$n=3,4$ are genuine holes** (§1) — the threshold is sharp.

## 9 Two-minute verification path

1. §2: read Gallagher Thm 1/Prop 1 (self-contained; the only external input is $\int_0^1 p_d=0$, one line).
2. §3–§6: elementary; the dictionary §6 is the whole "transversality" content. (§5 is the heuristic dimension count: orientation, not an ingredient.)
3. §7 certificates: rerun I5 (`verification_scripts/check_sqfree_holes.py`, < 1 s), I6 (`verification_scripts/check_t1_exact.py exact` + `exactbig`, exact; `t1_mod.py` as modular cross-check), and the T2 suite (`t2-proof/scripts/verify_standalone_proof.sh`, printing `STANDALONE_PROOF_CERTIFICATE_CHECKS_PASS`); I4's certificate trail is indexed in `t2-proof/docs/appendices/J_CERTIFICATE_MANIFEST.md`.

**Remark (real side).** Corollary S is a statement over ℂ. Surjectivity already fails over ℝ in the two hole chambers: the missed curves of §1 contain real targets (take $C\in\mathbb R\setminus\{0\}$), and a target missed over ℂ is a fortiori missed over ℝ. Much more is true — over ℝ *no* chamber is surjective (deck Note 22, `repo_context/`; cf. Migus [9], which determines the generic degrees of real Keller maps with non-dense image — exactly the even degrees ≥ 4 in dimensions ≥ 3); that full real-side statement is external context, not certified in this bundle.

*All claims traceable to the companion documents, the cited scripts, and the cited sources. Numbered sources [1]–[20] are listed with full links in `../REFERENCES.md`.*
