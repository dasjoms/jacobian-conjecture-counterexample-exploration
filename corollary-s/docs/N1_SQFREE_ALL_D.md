# Corridor N1 is closed — $p_d'$ is squarefree for every $d \ge 2$

**Status:** theorem with complete proof below (~2 pages, elementary and self-contained), machine-verified by `verification_scripts/check_n1_proof.py` — prints `N1_PROOF_CHECKS_PASS`, runtime ~4 s — and independently corroborated at $d \le 300$ by the existing exact certificates (`check_sqfree_holes.py`, `extended/`). Like the rest of the bundle: machine-verified; expert review pending (a hand-check list is in §6).
**Consumes:** only the seed polynomial $p_d$ (normalization note in `review_packet.md`; the appendix-D display (D.2) of `t2-proof/docs/appendices/D_VALUED_FIELD_AND_FLEX_CLASSIFICATION.md`). Feeds certificate item **I5** of the review packet.
**Effect:** certificate item I5 (SQFREE) holds for all $d \ge 2$ by Theorem N1 below; the exact certificates at $d \le 300$ remain as independent corroboration. Corridor **N1** of the review packet is thereby closed, and the odd chambers of Corollary S cover **every odd $n \ge 5$** (§5).

---

## 1. Statement and shape of the proof

Write $M = d(d+1)$ and, as in display (D.2) of the T2 package,

$$P_d(w) \;:=\; M\,p_d'(w) \;=\; c_0 + c_1 w + c_2 w^{d-2} + c_3 w^{d-1} \;\in\; \mathbb Z[w],$$

$$c_0 = 2(M-3), \qquad c_1 = -6(M-2), \qquad c_2 = (d-1)M, \qquad c_3 = -dM .$$

> **Theorem N1.** For every integer $d \ge 2$, $\ \gcd(p_d', p_d'') = 1$; equivalently $P_d$ has no repeated root in $\overline{\mathbb Q}$.

Three steps:

1. **Elimination.** $P_d$ has only four terms. Two explicit multiples of $P_d$ and $P_d'$ cancel *both* top-degree terms at once, leaving a **quadratic** $Q_d$ whose coefficients are cubics in $d$. So every repeated root of $P_d$ is a root of $Q_d$ — one of at most two explicit algebraic numbers, independent of the degree $d-1$ of $P_d$.
2. **A single $\ell$-adic contradiction.** Pick any prime $\ell \ge 5$ dividing $d(d+1)$. Reducing mod $\ell$ pins down the roots of $Q_d$, and they contradict the relation a repeated root must satisfy.
3. **The exceptions.** $d(d+1)$ has no prime factor $\ge 5$ only for $d \in \{1,2,3,8\}$ (a 1343 theorem of Levi ben Gerson). Three explicit certificates finish it.

---

## 2. Step 1 — the elimination identity

> **Lemma 1.** For every $d \ge 4$, the following is an identity in $\mathbb Z[w]$:
> $$\Big[(d-1)c_3\,w + (d-2)c_2\Big]\,P_d(w) \;-\; \Big[c_3 w^2 + c_2 w\Big]\,P_d'(w) \;=\; 2M(d-1)\,Q_d(w),$$
> where
> $$Q_d(X) \;=\; \underbrace{3d(d-2)(d+2)}_{A_d}\,X^2 \;\underbrace{-\,\big(4d^3 - 5d^2 - 18d + 18\big)}_{B_d}\,X \;+\; \underbrace{d^3 - d^2 - 5d + 6}_{C_d}\;.$$

*Proof.* Two combinations each kill one top term:

$$(d-1)P_d - wP_d' = (d-1)c_0 + (d-2)c_1 w + c_2 w^{d-2},$$
$$(d-2)P_d - wP_d' = (d-2)c_0 + (d-3)c_1 w - c_3 w^{d-1}.$$

Form $c_3 w \cdot[\text{first}] + c_2 \cdot[\text{second}]$. The terms $c_2 c_3 w^{d-1}$ and $-c_2 c_3 w^{d-1}$ cancel, leaving

$$(d-2)c_1 c_3\,w^2 + \big[(d-1)c_0 c_3 + (d-3)c_1 c_2\big] w + (d-2)c_0 c_2 .$$

Substituting the $c_i$ and using $M-2 = (d+2)(d-1)$ and $M-3 = d^2+d-3$, each coefficient carries a factor $2M(d-1)$; dividing it out gives $Q_d$. $\square$

**[verified]** identically in $d$ for all $d \ge 4$ at once (placeholders $U = w^{d-2}$, $V = w^{d-1}$ with $wU = V$; the residual is exactly $0$ in $\mathbb Z[d][w]$), and re-expanded coefficient-by-coefficient for $d = 4..399$ — `check_n1_proof.py`, steps A, A′.

> **Corollary 1.** Let $d \ge 4$ and let $\alpha$ be a repeated root of $P_d$ in $\overline{\mathbb Q}$. Then
> $$\textbf{(Q)}\quad Q_d(\alpha) = 0, \qquad\qquad \textbf{(i)}\quad c_2\,\alpha^{\,d-2} = -(d-1)c_0 - (d-2)c_1\alpha .$$

*Proof.* $P_d(\alpha) = P_d'(\alpha) = 0$, so Lemma 1 gives $2M(d-1)Q_d(\alpha) = 0$ with $2M(d-1) \neq 0$; **(i)** is the first displayed combination of the proof of Lemma 1, evaluated at $\alpha$. $\square$

Note $A_d = 3d(d-2)(d+2) \neq 0$ for $d \ge 4$, so $Q_d$ is a genuine quadratic: a repeated root of $P_d$ is one of at most two explicit algebraic numbers.

---

## 3. Step 2 — the $\ell$-adic contradiction

Throughout, $\ell \ge 5$ is prime, $v = v_\ell$ is extended to $\overline{\mathbb Q_\ell}$ (values in $\mathbb Q$), and $\bar{\ \cdot\ }$ is reduction to the residue field. Since $\overline{\mathbb Q}$ embeds in $\overline{\mathbb Q_\ell}$, a repeated root of $P_d$ may be taken there. The only facts used about $\ell$ are $\ell \nmid 6$ and $\ell \nmid 9, 12, 18, 24, 27, 36$ — all valid for $\ell \ge 5$.

### Proposition A — $\ell \mid d$

> Let $d \ge 4$ and $\ell \ge 5$ prime with $\ell \mid d$. Then $P_d$ has no repeated root.

*Proof.* Put $a = v(d) \ge 1$; note $d \ge \ell \ge 5$. Since $\ell \mid d$ we have $\ell \nmid d\pm1$ and $\ell \nmid d\pm2$ (else $\ell \mid 1$ or $\ell \mid 2$). Reducing mod $\ell$ with $d \equiv 0$:

| | $c_0$ | $c_1$ | $c_2$ | $A_d$ | $B_d$ | $C_d$ |
|---|---|---|---|---|---|---|
| value mod $\ell$ | $-6$ | $12$ | — | $0$ | $-18$ | $6$ |
| valuation | $0$ | $0$ | $a$ | $a$ | $0$ | $0$ |

(For $c_2 = (d-1)d(d+1)$: $v = a$. For $A_d = 3d(d-2)(d+2)$: $v = a$.)

Suppose $\alpha$ is a repeated root. From $A_d\alpha^2 + B_d\alpha + C_d = 0$:

- if $v(\alpha) > 0$ then $v(A_d\alpha^2) > 0$ and $v(B_d\alpha) > 0$ but $v(C_d) = 0$ — impossible;
- if $v(\alpha) < 0$ then $v(B_d\alpha + C_d) = v(\alpha)$ and $v(A_d\alpha^2) = a + 2v(\alpha)$, and equality of the two forces $v(\alpha) = -a$.

So $v(\alpha) \in \{0, -a\}$.

**Case $v(\alpha) = 0$.** In **(i)**, $v(\text{LHS}) = v(c_2) + (d-2)\cdot 0 = a \ge 1$, so $\overline{\text{LHS}} = 0$, while

$$\overline{\text{RHS}} = -\overline{(d-1)}\,\bar c_0 - \overline{(d-2)}\,\bar c_1 \bar\alpha = -(-1)(-6) - (-2)(12)\bar\alpha = -6 + 24\bar\alpha .$$

As $\ell \nmid 24$, this forces $\bar\alpha = \tfrac14$. But reducing $Q_d(\alpha) = 0$, the leading term dies ($v(A_d) = a \ge 1$), leaving $\bar B_d \bar\alpha + \bar C_d = 0$, i.e. $-18\bar\alpha + 6 = 0$, so $\bar\alpha = \tfrac13$. Then $\tfrac13 = \tfrac14$ in $\mathbb F_\ell$, i.e. $\ell \mid 1$. Contradiction.

**Case $v(\alpha) = -a$.** In **(i)**, $v(\text{LHS}) = a + (d-2)(-a) = -a(d-3)$. On the right, $v\big({-(d-1)c_0}\big) = 0$ and $v\big({-(d-2)c_1\alpha}\big) = -a < 0$, so the minimum is attained exactly once and $v(\text{RHS}) = -a$. Hence $a(d-3) = a$, i.e. $d = 4$ — contradicting $d \ge \ell \ge 5$. $\square$

### Proposition B — $\ell \mid d+1$

> Let $d \ge 4$ and $\ell \ge 5$ prime with $\ell \mid d+1$. Then $P_d$ has no repeated root.

*Proof.* Put $b = v(d+1) \ge 1$ and reduce with $d \equiv -1$; then $\ell \nmid d$, $\ell \nmid d-1$, $\ell \nmid d\pm2$:

| | $c_0$ | $c_1$ | $c_2$ | $A_d$ | $B_d$ | $C_d$ |
|---|---|---|---|---|---|---|
| value mod $\ell$ | $-6$ | $12$ | — | $9$ | $-27$ | $9$ |
| valuation | $0$ | $0$ | $b$ | $0$ | $0$ | $0$ |

All three coefficients of $Q_d$ are units and $\bar C_d \neq 0$, so exactly as in Proposition A both roots have $v(\alpha) = 0$.

In **(i)**, $v(\text{LHS}) = b \ge 1$, so $\overline{\text{LHS}} = 0$, while

$$\overline{\text{RHS}} = -(-2)(-6) - (-3)(12)\bar\alpha = -12 + 36\bar\alpha ,$$

and $\ell \nmid 36$ forces $\bar\alpha = \tfrac13$. But reducing $Q_d(\alpha) = 0$ and dividing by $9$ (a unit),

$$\bar\alpha^2 - 3\bar\alpha + 1 = 0 .$$

Substituting $\bar\alpha = \tfrac13$ gives $\tfrac19 - 1 + 1 = \tfrac19 \neq 0$ in $\mathbb F_\ell$. Contradiction. $\square$

**[verified]** every table entry and both contradictions re-derived from the raw coefficient formulas for **every** pair $(d,\ell)$ with $4 \le d \le 5000$ and $\ell \ge 5$ prime dividing $d(d+1)$ — **15 145 pairs** (case A: 7 572, case B: 7 573; 868 of them with $v_\ell \ge 2$), zero failures — `check_n1_proof.py`, step B.

---

## 4. Step 3 — the exceptions, and the assembly

> **Lemma 3 (Levi ben Gerson, 1343).** For $n \ge 1$, both $n$ and $n+1$ are $3$-smooth iff $n \in \{1,2,3,8\}$.

*Proof.* One of $n, n+1$ is odd; being $3$-smooth and odd it equals $3^b$. The other is even and cannot be divisible by $3$ (else $3 \mid 1$), so it equals $2^a$. Thus $|3^b - 2^a| = 1$.

*(a) $3^b - 2^a = 1$.* If $a \ge 3$: mod $8$, $3^b \equiv 1$, so $b = 2c$ is even and $(3^c - 1)(3^c + 1) = 2^a$. Both factors are powers of $2$ differing by $2$; the only such pair is $2, 4$, giving $3^c = 3$, $c = 1$, $b = 2$, $a = 3$: the pair $(8,9)$. If $a \le 2$: $a = 0 \Rightarrow 3^b = 2$, impossible; $a = 1 \Rightarrow b = 1$: the pair $(2,3)$; $a = 2 \Rightarrow 3^b = 5$, impossible.

*(b) $2^a - 3^b = 1$.* If $b \ge 1$: mod $3$, $2^a \equiv 1$, so $a = 2c$ is even and $(2^c - 1)(2^c + 1) = 3^b$. The factors are odd and coprime, so $2^c - 1 = 1$, $c = 1$, $a = 2$, $b = 1$: the pair $(3,4)$. If $b = 0$: $a = 1$: the pair $(1,2)$. $\square$

So $d(d+1)$ has a prime factor $\ge 5$ for every $d \ge 4$ **except $d = 8$**. **[verified]** by direct sweep: $d(d+1)$ is $3$-smooth exactly for $d \in \{1,2,3,8\}$ among all $d \le 100\,000$, and $|3^b - 2^a| = 1$ has exactly the solutions $(a,b) \in \{(1,0),(1,1),(2,1),(3,2)\}$ for $a < 70$, $b < 45$ — `check_n1_proof.py`, step C.

### The three exceptional degrees

| $d$ | $P_d$ | certificate |
|---|---|---|
| $2$ | $12 - 36w$ | degree $1$ — squarefree |
| $3$ | $-36w^2 - 36w + 18$ | $\bmod\,5$: $4w^2 + 4w + 3$, discriminant $16 - 48 = -32 \equiv 3 \not\equiv 0$; $5 \nmid$ leading coefficient, so good reduction ⇒ squarefree over $\mathbb Q$ |
| $8$ | $-576w^7 + 504w^6 - 420w + 138$ | $\bmod\,5$: $\bar P = 4w^7 + 4w^6 + 3$, $\bar P' = 3w^6 + 4w^5 = w^5(3w+4)$. Roots of $\bar P'$: $w = 0$ with $\bar P(0) = 3 \neq 0$; $w = 2$ with $\bar P(2) = 4\cdot 128 + 4\cdot 64 + 3 \equiv 2 + 1 + 3 = 1 \neq 0$. So $\gcd(\bar P, \bar P') = 1$, and $5 \nmid$ leading coefficient ⇒ squarefree over $\mathbb Q$ |

All three are checkable by hand in under a minute. **[verified]** recomputed from the seed by the script, which ties out the displayed polynomials in this table exactly (`check_n1_proof.py`, step D).

### Proof of Theorem N1

Let $d \ge 2$.

- $d \in \{2,3\}$: the table above.
- $d \ge 4$ and $d(d+1)$ has a prime factor $\ell \ge 5$: since $\gcd(d, d+1) = 1$, either $\ell \mid d$ (Proposition A) or $\ell \mid d+1$ (Proposition B) applies, and $P_d$ has no repeated root.
- $d \ge 4$ and $d(d+1)$ is $3$-smooth: by Lemma 3, $d = 8$; the table above.

The cases are exhaustive, so $P_d$ — hence $p_d'$ — is squarefree for every $d \ge 2$. $\blacksquare$

**Corollary (SQFREE).** Certificate item **I5** of the review packet ($\gcd(p_d', p_d'') = 1$) holds for all $d \ge 2$. Corridor **N1** is closed (3 August 2026).

**Independent cross-check.** The theorem is also confirmed directly — with no $\ell$-adic reasoning — for $d = 2..120$ by exact gcd computation over $\mathbb Q$ straight from the seed, and for $d = 4..79, 100, 150, 200$ by $\operatorname{resultant}(Q_d, P_d) \neq 0$ over $\mathbb Q$ (`check_n1_proof.py`, steps E1–E2). At $d \le 300$ the conclusion agrees with the bundle's pre-existing exact certificates (`check_sqfree_holes.py` for $d = 2..61$; `extended/` for $d = 62..300$), which now serve as independent corroboration.

---

## 5. What this buys — and two honesty notes

Per the review packet's chamber arithmetic, an odd chamber $n \ge 5$ consumes only I1–I5: SQFREE (all parts $\ge 4$, and the one-part case) together with T2 for all $d \ge 4$ (a part $3$ with a companion). SQFREE is certified exactly for $d \le 300$ in the bundle's scripts (`check_sqfree_holes.py`, `extended/` — kept as corroboration); Theorem N1 proves it for all $d$. T2 is proved for all $d \ge 4$ (`t2-proof/`). Therefore:

| range covered | by the exact $d \le 300$ certificates alone | with Theorem N1 |
|---|---|---|
| odd $n$ | every odd $5 \le n \le 301$ (149 chambers) | **every odd $n \ge 5$** — an infinite family |
| even $n$ | every even $6 \le n \le 26$ (11 chambers) | unchanged (still gated on T1 = corridor **N2**, open) |

Two honesty notes, carried into every document that quotes the range:

1. **The Appendix-H caveat stays.** The infinite odd statement inherits *exactly* the dependency the odd chambers already had — T2 for all $d \ge 4$, proved in the `t2-proof` package (its Appendix H and the $q = 1$ subcases are the recommended focus for expert attention).
2. **Corridor N2 remains genuinely open.** The elimination trick here works *because* $P_d$ is a quadrinomial: two multiples of $P_d, P_d'$ annihilate both top terms simultaneously. $\mathrm{Cof}_d$ (the T1 polynomial) has degree $(d-1)(d-2)$ and is dense, so no analogue is available. Even chambers beyond $n = 26$ still require T1 for all $d$.

---

## 6. Verification and what to check by hand

`python3 verification_scripts/check_n1_proof.py` (sympy, deterministic, no network; accepts an optional sweep bound, default $d = 4..5000$) prints `N1_PROOF_CHECKS_PASS` in ~4 s. It verifies:

- **A, A′** — Lemma 1 symbolically in $d$ (all $d \ge 4$ at once) and per-degree for $d = 4..399$;
- **B** — the Proposition A/B tables and both contradictions for all 15 145 pairs $(d,\ell)$, $4 \le d \le 5000$, zero failures;
- **C** — Lemma 3 by sweep ($\{1,2,3,8\}$; the four $|3^b - 2^a| = 1$ solutions);
- **D** — the exceptions $d = 2, 3, 8$ from the seed (exact over $\mathbb Q$; mod-5 certificates; good reduction);
- **E** — the independent cross-check (gcd over $\mathbb Q$ for $d = 2..120$; resultants nonzero).

What still needs expert verification by hand:

1. the derivation of Lemma 1 from the two displayed combinations (the cancellation of $c_2 c_3 w^{d-1}$);
2. that $\ell \ge 5$ excludes every small divisor used: $6, 9, 12, 18, 24, 27, 36$;
3. that $\ell \mid d$ with $\ell \ge 5$ forces $d \ge 5$ — the hinge of Proposition A's second case.

Everything else has machine confirmation from at least two independent directions.

---

*August 2026. All claims traceable to `review_packet.md`, the T2 package's appendix D display (D.2), and `../verification_scripts/check_n1_proof.py`.*
