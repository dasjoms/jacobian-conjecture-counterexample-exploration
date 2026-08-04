# Why surjectivity turns on at n = 5 — and why Alpöge's map misses a curve

*Explainer page for the release bundle. All claims below are machine-verified
in this bundle (rerunnable certificates; see `../RUNBOOK.md`), except items
explicitly marked [context]. No proof depends on this page.*

---

**Fact 1 — Alpöge's map is not surjective.** The Keller map announced by
L. Alpöge on 19 July 2026 ([1], explainer [2])

$$F=\bigl(u^3 z + y^2 u(4+3xy),\;\; y + 3 x u^2 z + 3 x y^2 (4+3xy),\;\; 2x - 3x^2 y - x^3 z\bigr), \qquad u = 1+xy,$$

(components of polynomial degrees 7,6,4; $\det JF=-2$, a constant — hence a
counterexample to the Jacobian conjecture *if* it is not injective, which it
isn't) **misses a rational curve of targets**:

$$\Bigl\{\Bigl(\tfrac{1}{27C^2},\ \tfrac{2}{3C},\ 2C\Bigr):\ C\ne 0\Bigr\}.$$

Why this is visible in the bundle: with the bundle's normalized map $F_2$
(n=3 chamber, det $+1$), the announced map satisfies the **exact identity**

$$F \;=\; \operatorname{diag}(1,2,2)\circ F_2 \circ \operatorname{diag}\bigl(1,1,-\tfrac12\bigr)$$

—a diagonal conjugation, hence a bijection of $\mathbb C^3$, so surjectivity is
the same for both (the constants even account for the determinant: $4\cdot(-\tfrac12)=-2$).
The bundle's scripts recompute the missed curve in the normalized coordinates,
$\{(1/(27C^2),\,1/(3C),\,C)\}$, and the conjugation maps one to the other.
The same non-surjectivity was independently stated in the verification note [4]
(Thm 5.1).

**Fact 2 — surjectivity turns on at n = 5 and stays on.** The tower
$F_d:\mathbb C^3\to\mathbb C^3$ ($d = n-1$; Keller, generic fiber exactly $n$
points, hence non-injective) is **surjective for every odd $n \ge 5$ — an
infinite family — and for every even $6 \le n \le 26$**. The two failures
below the threshold are exactly $n = 3$ (Alpöge's chamber: missed curve above)
and $n = 4$ (missed curve $\{(-1/C^2,\,-1/C,\,C)\}$). Proofs: the all-$d$
theorem T2 (no inflectional bitangent of the seed), SQFREE for all $d \ge 2$
(Theorem N1, `N1_SQFREE_ALL_D.md` — corridor N1 closed, with the
exact $d \le 300$ certificates kept as corroboration), and T1 certified for
odd $d \le 25$. Exactly one open corridor remains — N2 (T1 for all $d$),
bounding the even side — the current reach of the T1 certificates, not a
feature of the theorem.

**The picture — a dimension count flips sign at the threshold.** *(Heuristic;
the certificates, not the count, are the proof.)* For a target $T$, the fiber
equation is $f_T(w) = R(w) - Pw + Q$: only the two lowest coefficients move, so
the targets form an **affine 2-plane** of degree-$n$ polynomials. "Target
missed" ⟺ "$f_T$ is powerful" (all roots multiple). The powerful locus
stratifies by the root partition; a stratum with $k$ distinct roots has
dimension $k$, and the naive expected intersection with the plane has dimension
$2 + k - n$:

| $n$ | strata | max expected dim | actual locus in the $(P,Q)$-plane |
|---|---|---|---|
| 3 | (3) | **0** — and a hole *is* expected | one point $(1/3,\,1/27)$: the flex-tangent hole |
| 4 | (2,2), (4) | **0** | one point $(-1,\,-1)$: the bitangent hole |
| 5 | (3,2), (5) | $-1$ | empty |
| 6 | (2,2,2), (4,2), (3,3), (6) | $-1$ | empty |
| 7 | (3,2,2), (5,2), (4,3), (7) | $-2$ | empty |

**Why the count flips:** the attainable fibers form a 2-dimensional family,
while "all roots multiple" costs at least $n - \lfloor n/2 \rfloor \ge 3$
conditions once $n \ge 5$; only at $n = 3, 4$ is the balance nonnegative.

**The caveat.** A naive dimension count proves nothing:
the fiber plane is not generically placed — at $n = 3, 4$ it *does* meet the
powerful locus (in exactly the two holes), and at $n \ge 5$ a non-transverse
incidence could in principle defeat "expected $< 0$ ⇒ empty". The count tells
you *where* to look; the proof that the loci really are empty, stratum by
stratum, is the four killers of the one-pager (§6): SQFREE kills parts $\ge 4$
and singletons $(n)$, T2 kills 3-parts with a companion (inflectional
bitangents), T1 kills all-double strata with $\ge 3$ contacts
(tritangent-plus). The table's "actual" column is recomputed exactly by
`verification_scripts/dimension_count_note.py` (~1 s, exploratory).

**Over ℝ** [context]: surjectivity fails already at $n = 3,4$ for real targets
(the curves above contain real points); the full real picture — no chamber
surjective over ℝ — is deck-sourced (deck Note 22, `../repo_context/`); cf. [9]
for the surrounding theory of real Keller maps with non-dense image. Everything
here is a statement over ℂ.

---

*Where to verify:* `corollary_surjective_keller_onepage.md` (proof skeleton),
`review_packet.md` (ingredients, certificates, open questions),
`../HOW_TO_BREAK_THIS.md` (five shortest attacks), `../RUNBOOK.md` (every
script, expected markers, runtimes). Numbered sources [1]–[20]:
`../REFERENCES.md`.

