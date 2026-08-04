# Direct T2 theorem for the seed family

*Status: machine-verified; expert review has not yet occurred — the claims below are pending that review, which is explicitly invited.*

## 1. Statement and scope

For an integer `d >= 4`, define

$$
p_d(t)=2t-3t^2+t(1-t)\left(t^{d-2}-\frac6{d(d+1)}\right).
$$

Equivalently,

$$
p_d(t)=Et+At^2+t^{d-1}-t^d,
$$

where

$$
M=d(d+1),\qquad E=2-\frac6M, \qquad A=-3+\frac6M.
$$

Let `Phi_d` be any antiderivative of `p_d`.

*Provenance.* The seed family arises from Gallagher's one-parameter Keller
family [2] (built on the announcement [1]); this package uses only the stated
polynomial `p_d` and its displayed properties, every one of which is verified
independently inside the review bundle (external sources: `../../REFERENCES.md`).

**Theorem T2.** For every integer `d >= 4`, there are no distinct finite
`a,b in overline(Q)` satisfying
$$
p_d'(a)=0, \qquad p_d(a)=p_d(b), \qquad \Phi_d(b)-\Phi_d(a)-(b-a)p_d(a)=0. \qquad (T2)
$$

This proof concerns only the direct T2 incidence statement above. It does not assert T1, full transversality, monodromy, surjectivity, or any broader statement about the seed-family tower.

The proof is organized as a stand-alone computer-assisted proof: finite-range and symbolic identity checks are allowed only after the text states exactly which algebraic objects and identities are being certified.

---

## 2. Notation

Throughout the proof,

$$
M=d(d+1)
$$

is the integer scaling factor. In valuation arguments, the maximal ideal of a valuation ring is denoted by

$$
\mathfrak m,
$$

so that the symbol `M` and the ideal `mathfrak m` are never conflated.

It is useful to clear the denominators of `p_d` by setting

$$
P_d(t)=M p_d(t) =(2M-6)t+(-3M+6)t^2+Mt^{d-1}-Mt^d. \qquad (2.1)
$$

For ratio coordinates we write

$$
b=ar.
$$

The diagonal case is `r=1`; T2 requires `a != b`, hence `r != 1` whenever ratio coordinates are used.

> **How to read the symbol `D`.**  All formulas involving `D` are polynomial/rational identities in `Q(D)[a, r, ...]`, proved for the indeterminate `D` (Appendix A) and only afterwards specialized: (i) to integers `d >= 4`, where `scripts/system_algebra.py` ties each closed form back to the true finite-degree equations — `finite_direct_system` re-derives `Q_1, Q_2` symbolically from the defining divided differences `slope`/`tangent` at each integer `d` (its two asserts), while `generic_core` carries the same construction with `D` as a free coefficient parameter; or (ii) `ell`-adically to `-1 + eta` with `eta = d + 1` ((H.28)), licensed because specialization is a ring homomorphism `Q[D][...] -> O` preserving the stated identities termwise. Resultants are used only in the *necessity* direction (a T2 point forces the reduced equations); no converse is ever invoked. When a formula is stated with lowercase `d`, it has already been specialized.

---

## 3. Proof roadmap

The proof has three conceptual stages.

1. **Global algebraic reduction.**  Boundary cases and denominator components are excluded. Every hypothetical T2 point is reduced to a flex equation together with a quadratic core equation and one solved-power equation:
   $$
   C_d(a)=0, \qquad K_d(a,r)=0, \qquad r^d=Z_d(a,r). \qquad (3.1)
   $$

2. **Finite range.**  For `4 <= d <= 60`, exact modular Bezout/Mignotte certificates prove that the relevant flex polynomial and one-root obstruction polynomial are coprime over `Q`.

3. **Large degree.**  For `d >= 61`, one chooses a prime `ell > 3` dividing `d(d+1)`, classifies the flex branches by Newton polygons, selects the only compatible core branch, and obtains a formal-group valuation contradiction.

This file records the common algebraic foundation for all subsequent stages. The complete formulas for the direct equations, the core `K`, and the solved-power rational function `Z` are in Appendix A. The boundary exclusions and legal division ledger are in Appendix B.

```mermaid
flowchart TD
  T2["hypothetical T2 point (a,b), b = a r"] --> A["App. A: divided differences<br/>reduce to (3.1):<br/>C_d(a)=0, K_d(a,r)=0, r^d = Z_d(a,r)"]
  A --> B{"App. B ledger:<br/>a, b, r−1, ar−1, B_d(a) ≠ 0<br/>(all divisions legal)"}
  B --> C["4 ≤ d ≤ 60: App. C<br/>gcd(C_d, H_d) = 1<br/>modular Bézout + Mignotte<br/><b>CONTRADICTION</b>"]
  B --> D["d ≥ 61: App. D<br/>ℓ > 3 divides d(d+1) (D.2)<br/>Newton-polygon flex classification"]
  D --> E["App. E: medium branches<br/>core selection, r ≡ −2 (mod m)"]
  D --> F["App. F: integral and extreme<br/>branches excluded<br/><b>CONTRADICTION</b>"]
  E --> G["App. G + H: Hensel lifts<br/>local estimates<br/>v(Z−1+3d) &gt; q, v(W−1) = q"]
  G --> I["App. I: via (I.32), either (−2)^(d+1) ≢ 1 (mod m)<br/>— first summand a unit —<br/>or v((−2)^(d+1) − 1) &gt; q;<br/>both contradict v(r^(d+1) − 1) = q<br/><b>CONTRADICTION</b>"]
```

*Worked examples calibrating each stage are collected in Appendix L (`appendices/L_WORKED_EXAMPLES.md`): a full finite certificate at `d = 5`, and the prime-selection computation at `d = 61`.*

---

## 4. Boundary and component exclusions

The following facts are proved in Appendix B.

**Proposition 4.1 — Component ledger.**  Let `(a,b)` be a hypothetical T2 point and put `b=ar`. Then
$$
a\ne0, \qquad b\ne0, \qquad r\ne0, \qquad r\ne1, \qquad ar\ne1, \qquad B_d(a)\ne0, \qquad (4.1)
$$
where
$$
B_d(a)=3d^2a-d^2+3da-d-6a+3. \qquad (4.2)
$$

The factors in (4.1) are precisely the global factors divided by in the reduction to the core and solved-power equations.

---

## 5. Direct equations

Define

$$
L=(d-1)-da, \qquad (5.1)
$$

and for `j >= 0`,

$$
H_j=1+r+\cdots+r^j. \qquad (5.2)
$$

For `k >= 1`, define the polynomial

$$
T_k=\frac{r^{k+1}-(k+1)r+k}{(k+1)(r-1)^2}. \qquad (5.3)
$$

The numerator in (5.3) has a double zero at `r=1`, so `T_k in Q[r]`.

Set

$$
C=E+2Aa+a^{d-2}L, \qquad (5.4)
$$

$$
Q_1=EL+Aa(r+1)L-(E+2Aa)(H_{d-2}-aH_{d-1}), \qquad (5.5)
$$

and

$$
Q_2=L\left(\frac E2+AaT_2\right)-(E+2Aa)(T_{d-1}-aT_d). \qquad (5.6)
$$

Appendix A proves the divided-difference identities

$$
Q_1 = L\frac{p_d(ar)-p_d(a)}{a(r-1)} -C(H_{d-2}-aH_{d-1}), \qquad (5.7)
$$

and

$$
Q_2 = L\frac{\Phi_d(ar)-\Phi_d(a)-a(r-1)p_d(a)}{a^2(r-1)^2} -C(T_{d-1}-aT_d). \qquad (5.8)
$$

At a T2 point, `C=0` is exactly the flex condition `p_d'(a)=0`; moreover `a != 0` and `r != 1` by Proposition 4.1. Therefore (5.7) and (5.8) imply

$$
C=Q_1=Q_2=0. \qquad (5.9)
$$

---

## 6. The quadratic core and solved-power equation

Appendix A introduces a formal coefficient parameter `D` and derives universal rational identities in `Q(D,a,r)`. For the actual degree `d`, the formulas are specialized at `D=d`. The exponent in the original polynomial remains the fixed integer `d`; the parameter `D` is used only to display the coefficients of already-derived rational formulas uniformly.

After replacing `r^d` by a new variable `z` in `Q_1,Q_2` and eliminating `z`, Appendix A proves

$$
\operatorname{Res}_z(Q_1,Q_2) = -2(d-1)(r-1)^2B_d(a)K_d(a,r). \qquad (6.1)
$$

The core is quadratic in `r`:

$$
K_d(a,r)=A_K(d,a)r^2+B_K(d,a)r+C_K(d,a). \qquad (6.2)
$$

The same calculation solves `Q_1=0` for `z=r^d` and gives

$$
r^d=Z_d(a,r)=\frac{N_Z(d,a,r)}{D_Z(d,a,r)}, \qquad (6.3)
$$

where

$$
D_Z(d,a,r)=2(ar-1)B_d(a). \qquad (6.4)
$$

By Proposition 4.1, the factors `(r-1)`, `(ar-1)`, and `B_d(a)` do not vanish at a hypothetical T2 point. Thus no component is lost when passing from (5.9) to the core and solved-power equations.

**Proposition 6.1 — Global core reduction.**  Every hypothetical T2 point gives a pair `(a,r)` satisfying
$$
C=0, \qquad K_d(a,r)=0, \qquad r^d=Z_d(a,r), \qquad (6.5)
$$
with all divisions used in defining `r` and `Z_d` legal at that point.

The rest of the proof starts from Proposition 6.1.

---

## 7. Finite range `4 <= d <= 60`

For fixed `d`, Appendix C defines two primitive integer polynomials:

$$
C_d(a), \qquad H_d(a).
$$

Here `C_d` is the cleared flex polynomial, and `H_d` is the one-root obstruction obtained by combining the quadratic core `K_d(a,r)=0` with the solved-power equation `r^d=Z_d(a,r)` inside the quotient by the flex equation.

Appendix C proves that a finite-range T2 point would force

$$
C_d(a)=H_d(a)=0. \qquad (7.1)
$$

For every `4 <= d <= 60`, the artifact

```text
artifacts/finite_modular_certificates_4_60.json
```

contains modular Bezout/Mignotte certificates proving

$$
\gcd_{\mathbb Q[a]}(C_d,H_d)=1. \qquad (7.2)
$$

Therefore no T2 point exists for `4 <= d <= 60`.

---

## 8. Large degree setup

For `d >= 61`, Appendix D proves that there is a prime

$$
\ell>3, \qquad \ell\mid d(d+1). \qquad (8.1)
$$

If a T2 point exists over `overline(Q)`, it may be embedded into a complete algebraically closed extension of `Q_ell`; the valuation is normalized by `v(ell)=1`.

Using the scaled polynomial

$$
P_d(t)=d(d+1)p_d(t),
$$

Appendix D classifies all roots of `P_d'`, equivalently all flexes `a`.

If `ell | d`, the flexes are exactly:

1. one integral branch, with `v(a)=0`;
2. `d-3` medium branches, with
   $$
   v(a)=-\frac{v(d)}{d-3};
   $$
3. one extreme branch, with
   $$
   v(a)=-v(d).
   $$

If `ell | d+1`, the flexes are exactly:

1. one integral branch, with `v(a)=0`;
2. `d-2` medium branches, with
   $$
   v(a)=-\frac{v(d+1)}{d-2}.
   $$

Thus the large-degree analysis is reduced to these explicitly listed valuation branches.

---

## 9. Medium and non-medium branch reduction

Appendix E treats the medium branches. On the `d`-side, with `ell | d`, a medium flex is written `a=x^{-1}` and satisfies

$$
d-12x^{d-3}\in x^{d-2}O. \qquad (9.1)
$$

On the `d+1`-side, with `eta=d+1`, a medium flex satisfies

$$
\eta-12x^{d-2}\in x^{d-1}O. \qquad (9.2)
$$

These congruences imply the partner valuation result

$$
v(r)=0 \qquad (9.3)
$$

on every medium branch. Combining this with the quadratic core selects a unique compatible residual core root:

$$
r\equiv -2\pmod{\mathfrak m}. \qquad (9.4)
$$

Appendix F excludes all integral flex branches and the extreme branch. Therefore, for `d >= 61`, every hypothetical T2 point must lie on one of the selected medium branches satisfying (9.4).

Appendix G records the Hensel/Newton estimate used to lift the selected residual core root in the local analysis.

---

## 10. Local lifts and final valuation contradiction

Appendix H proves the local estimates for the selected medium branches.

On the `d`-side, with `ell | d`, `q=v(d)`, and `a=x^{-1}`, the selected root satisfies

$$
r+2-x-\frac{2d}{x}\in x^{d-3}O, \qquad (10.1)
$$

and

$$
Z_d(a,r)-1+3d\in x^{d-2}O. \qquad (10.2)
$$

Since `r^d=Z_d(a,r)`, this gives

$$
v(r^d-1+3d)>q. \qquad (10.3)
$$

On the `d+1`-side, with `eta=d+1`, the selected root satisfies

$$
r+2+\frac32x^2\in x^3O, \qquad (10.4)
$$

and, for `W=rZ_d(a,r)`,

$$
W-1+3\eta\in \eta xO+\eta^2O. \qquad (10.5)
$$

Thus

$$
v(r^{d+1}-1)=v(W-1)=v(\eta). \qquad (10.6)
$$

Appendix I proves the formal-group valuation lemma and applies it to

$$
r=-2(1+u).
$$

The local estimates force

$$
v(u)=\frac{v(d)}{d-3}
$$

on the `d`-side and

$$
v(u)=\frac{2v(d+1)}{d-2}
$$

on the `d+1`-side. In both cases, the formal-group valuation of `(1+u)^N-1` is not equal to the relevant valuation `q`; comparison with the expansions of `r^d` and `r^{d+1}` contradicts (10.3) and (10.6), respectively.

Therefore no T2 point exists for `d >= 61`. Together with the finite certificate result for `4 <= d <= 60`, this proves Theorem T2 for every integer `d >= 4`. ∎

---

## 11. Review guide

The proof is logically linear:

1. Appendices A and B reduce any T2 point to the core system with all divisions justified.
2. Appendix C handles the finite range `4 <= d <= 60` by exact modular certificates.
3. Appendix D sets up the large-degree valued-field argument and classifies all flex branches.
4. Appendices E and F reduce the large-degree case to the selected medium branches.
5. Appendix H proves the selected-branch local estimates, using Appendix G.
6. Appendix I applies the formal-group valuation lemma and obtains the final contradiction.

Appendix J lists the proof-critical verification commands and artifact hashes. Appendix K gives a dependency graph for reviewers. Appendix L collects worked numerical examples.

**Where this proof can fail, and what checks it.**

1. *Boundary ledger (Appendix B)*: if some excluded component could host a T2 point, the reduction loses it. Checks: B.1 and the identities (B.4)/(B.11)/(B.17); an independent route — a raw Gröbner computation on the unsaturated system exhibits exactly the diagonal-flex component, machine-verified at `d = 4..20` in `scripts/check_t2_flex_locus.py`.
2. *Resultant direction*: every elimination is used only as necessity; if a resultant factor were *wrong*, the certificates could still pass vacuously. Checks: the identities (A.16)–(A.25) by polynomial division or a fresh resultant computation on samples (`scripts/system_algebra.py`, `finite_direct_system`).
3. *Certificates imply Q-coprimality*: a single bad prime could give a spurious modular gcd picture. Checks: the Bézout + Mignotte argument of Appendix C; the artifact uses several primes per `d`; already a single *good* prime suffices to prove gcd `= 1` over `Q`. Isolated bad primes genuinely occur: at some primes the core system has modular common roots — e.g. `gcd(C_34, H_34)` has degree `2` at `p = 107`, while every certificate prime used for `d = 34` (`13, 23, 29, 37, 41, 43, 47, 53, 59, 61`) gives gcd degree `0`. Such modular points are expected and harmless: a prime dividing the integer resultant `Res(C_d, H_d)` destroys coprimality on reduction without any `Q`-point behind it — over `Q` the gcd is `1`, so no common root exists to lift from — and by C.1 a single degree-preserving good prime settles the `Q`-verdict; the certificate simply records its primes. The same principle certifies the extended corridors: SQFREE exactly for `d = 62..300` (`verification_scripts/extended/check_sqfree_extended.py`) with an independent pure-stdlib GF(p) cross-check (`verification_scripts/third_party/pp_mod_sqfree.py`; isolated bad-reduction primes are recorded in the frozen artifacts), and T1 at odd `d = 13..25` (`verification_scripts/extended/t1_extended_mod.py`). The single command `verification_scripts/third_party/run_all.py` replays all of this with a pure-standard-library independent implementation — Bézout certificates (554 identities, A0), det `JF` exact at `d = 2..12` (A1), SQFREE good-prime certificates at `d = 2..61` with agreement through `d = 300` (A2), T1 rebuilt from divided differences and a from-scratch Sylvester resultant at `d = 5..11` (A3), the displayed identities of this text (A4), and attainment roundtrips (A5) — so no single computer-algebra engine is load-bearing.
4. *Hensel lift = selected root (Appendix H)*: the final contradiction applies only if the lifted root is the actual T2 core root. Check: Appendix E's uniqueness — the selected residual class carries exactly one integral core root — and the explicit identification stated in Appendix H ((H.13), end of section H.2).
5. *The `q = 1` subcases (Appendix I)*: `d = 61` (with `ell = 31`) is the minimal live instance; the generic inequalities do not cover `q = 1` — verify the displayed subcase arguments. Worked through numerically in Appendix L. 2.

---

## Appendices

- Appendix A: [`appendices/A_GLOBAL_ALGEBRA.md`](appendices/A_GLOBAL_ALGEBRA.md)
- Appendix B: [`appendices/B_BOUNDARY_COMPONENTS.md`](appendices/B_BOUNDARY_COMPONENTS.md)
- Appendix C: [`appendices/C_FINITE_CERTIFICATES.md`](appendices/C_FINITE_CERTIFICATES.md)
- Appendix D: [`appendices/D_VALUED_FIELD_AND_FLEX_CLASSIFICATION.md`](appendices/D_VALUED_FIELD_AND_FLEX_CLASSIFICATION.md)
- Appendix E: [`appendices/E_MEDIUM_PARTNER_AND_CORE.md`](appendices/E_MEDIUM_PARTNER_AND_CORE.md)
- Appendix F: [`appendices/F_INTEGRAL_AND_EXTREME_BRANCHES.md`](appendices/F_INTEGRAL_AND_EXTREME_BRANCHES.md)
- Appendix G: [`appendices/G_HENSEL_NEWTON.md`](appendices/G_HENSEL_NEWTON.md)
- Appendix H: [`appendices/H_LOCAL_LIFTS.md`](appendices/H_LOCAL_LIFTS.md)
- Appendix I: [`appendices/I_FORMAL_GROUP_AND_FINAL_CONTRADICTION.md`](appendices/I_FORMAL_GROUP_AND_FINAL_CONTRADICTION.md)
- Appendix J: [`appendices/J_CERTIFICATE_MANIFEST.md`](appendices/J_CERTIFICATE_MANIFEST.md)
- Appendix K: [`appendices/K_DEPENDENCY_GRAPH.md`](appendices/K_DEPENDENCY_GRAPH.md)
- Appendix L: [`appendices/L_WORKED_EXAMPLES.md`](appendices/L_WORKED_EXAMPLES.md)
