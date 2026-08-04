# Appendix C. Finite certificates for `4 <= d <= 60`

This appendix defines the finite-range obstruction polynomials and the modular certificate principle used to prove that they have no common root for `4 <= d <= 60`.

The finite computation is exact. It uses rational arithmetic to construct the relevant polynomials and modular arithmetic to certify coprimality over `Q`.

---

## C.1. The flex polynomial

For fixed `d`, define the rational flex polynomial

$$
C_d^{\mathrm{raw}}(a) = E+2Aa+a^{d-2}((d-1)-da) \in \mathbb Q[a]. \qquad (C.1)
$$

This is exactly `p_d'(a)`. Let

$$
C_d(a)\in\mathbb Z[a] \qquad (C.2)
$$

be the primitive integer polynomial obtained from `C_d^{raw}` by clearing denominators and dividing by the content.

The equation `C_d(a)=0` is equivalent to the flex condition `p_d'(a)=0`.

---

## C.2. The one-root obstruction polynomial

For fixed `d`, write the quadratic core as

$$
K_d(a,r)=\kappa_2(a)r^2+\kappa_1(a)r+\kappa_0(a), \qquad (C.3)
$$

where the coefficients are those of Appendix A after specializing `D=d`.

Let

$$
\mathcal A_d=\mathbb Q[a]/(C_d^{\mathrm{raw}}(a)). \qquad (C.4)
$$

The verifier checks that every denominator inverted below is a unit in `A_d`; equivalently, each such denominator is coprime to `C_d^{raw}` in `Q[a]`.

In `A_d`, the leading coefficient `kappa_2` is invertible for **every** `d >= 4` (proved in the next display; machine-checked at `d = 4..200` in `scripts/verify_appendix_supplements.py`, item S4).
Indeed `kappa_2(a) = d a^2 (d-2) (d+2) (d(a-1)+1)`: the rational factors `d, d-2, d+2` are nonzero for `d >= 3`; `a` is coprime to `C_d^{raw}` since `C_d^{raw}(0) = E != 0`; and `d(a-1)+1` has the unique root `a_0 = (d-1)/d`, at which
`C_d^{raw}(a_0) = E + 2A(d-1)/d = -2(2d^3 - d^2 - 6d + 6)/(d^2(d+1)) != 0` for every integer `d >= 2` (the cubic in the numerator is positive and increasing for `d >= 2`, hence nonzero; in fact the statement holds for all `d >= 2`).
Therefore the quadratic core gives the reduction rule

$$
r^2=u_d r+v_d, \qquad (C.5)
$$

where

$$
u_d=-\frac{\kappa_1}{\kappa_2}, \qquad v_d=-\frac{\kappa_0}{\kappa_2}
$$

inside `A_d`.

Using (C.5), reduce `r^d` to a linear expression

$$
r^d=U_d(a)r+V_d(a) \qquad\text{in }\mathcal A_d[r]/(K_d). \qquad (C.6)
$$

Next reduce the numerator and denominator of `Z_d` from Appendix A modulo the same quadratic relation:

$$
N_Z(d,a,r)\equiv n_1(a)r+n_0(a), \qquad (C.7)
$$

and

$$
D_Z(d,a,r)\equiv e_1(a)r+e_0(a). \qquad (C.8)
$$

Then the solved-power equation

$$
D_Z(d,a,r)r^d-N_Z(d,a,r)=0 \qquad (C.9)
$$

reduces modulo `K_d` to a linear equation

$$
L_d(a)r+M_d(a)=0. \qquad (C.10)
$$

The condition that the quadratic equation (C.3) and the linear equation (C.10) have a common root is the resultant condition

$$
H_d^{\mathrm{raw}}(a) = \kappa_2 M_d^2-\kappa_1 L_dM_d+\kappa_0 L_d^2 =0 \qquad\text{in }\mathcal A_d. \qquad (C.11)
$$

Represent the class of `H_d^{raw}` by its unique polynomial representative of degree less than `deg C_d`, clear denominators, and divide by the content. The resulting primitive integer polynomial is denoted

$$
H_d(a)\in\mathbb Z[a]. \qquad (C.12)
$$

---

## C.3. Why `gcd(C_d,H_d)=1` proves finite-range T2 emptiness

Suppose a T2 point exists for a fixed `d` in the finite range. By the global reduction of Appendix A and the component exclusions of Appendix B, its ratio coordinate `r=b/a` satisfies

$$
C_d(a)=0, \qquad K_d(a,r)=0, \qquad D_Z(d,a,r)r^d-N_Z(d,a,r)=0. \qquad (C.13)
$$

The denominator and leading-coefficient inversions used in constructing `H_d` are certified to be legal modulo `C_d`. Therefore the same point must also satisfy

$$
H_d(a)=0. \qquad (C.14)
$$

Thus a finite-range T2 point would give a common root of `C_d` and `H_d`. Hence, if

$$
\gcd_{\mathbb Q[a]}(C_d,H_d)=1, \qquad (C.15)
$$

no such T2 point exists for that `d`.

---

## C.4. Modular Bezout/Mignotte certificate principle

**Lemma C.1.** Let `C,H in Z[a]` be primitive polynomials. Suppose there are primes `p_1,...,p_s` and polynomials
$$
S_i,T_i\in\mathbb F_{p_i}[a]
$$
such that
$$
S_iC+T_iH\equiv1\pmod {p_i} \qquad (C.16)
$$
for every `i`. Suppose further that
$$
\prod_i p_i > 2^{\deg C}\|C\|_2. \qquad (C.17)
$$
Then
$$
\gcd_{\mathbb Q[a]}(C,H)=1.
$$

**Proof.** Suppose, to the contrary, that `C` and `H` have a nonconstant common factor over `Q`. Since `C` and `H` are primitive, Gauss's lemma gives a primitive nonconstant common factor

$$
F\in\mathbb Z[a].
$$

For each listed prime `p_i`, the reduction of `F` modulo `p_i` cannot be nonconstant. If it were, it would divide both reductions of `C` and `H`, contradicting the Bezout identity (C.16). Because `F` is primitive, its reduction is not the zero polynomial. Therefore the reduction of `F` modulo each `p_i` is constant.

Hence every nonconstant coefficient of `F` is divisible by every `p_i`, and therefore by

$$
P=\prod_i p_i.
$$

Mignotte's factor bound gives

$$
\|F\|_\infty\le 2^{\deg C}\|C\|_2. \qquad (C.18)
$$

By (C.17), every nonzero nonconstant coefficient of `F` would have absolute value strictly larger than the upper bound (C.18). Thus all nonconstant coefficients of `F` vanish, contradicting that `F` is nonconstant. ∎

The verifier compares squares to avoid floating-point arithmetic: it checks

$$
\left(\prod_i p_i\right)^2 4^{\deg C}\|C\|_2^2. \qquad (C.19)
$$

This is equivalent to (C.17).

---

## C.5. Finite-range certificate artifacts

The artifact

```text
artifacts/finite_modular_certificates_4_60.json
```

contains, for every `4 <= d <= 60`:

1. the primitive integer polynomial `C_d`;
2. the primitive integer polynomial `H_d`;
3. a list of primes `p`;
4. modular Bezout polynomials `S_p,T_p` satisfying
   $$
   S_pC_d+T_pH_d\equiv1\pmod p;
   $$
5. the prime-product and Mignotte-bound data proving (C.19).

The artifact-only verifier

```bash
python3 scripts/verify_gcd_certificate_artifact.py
```

checks the stored polynomials, modular Bezout identities, and Mignotte inequalities.

The definition-level verifier

```bash
python3 scripts/verify_finite_modular_certificates.py
```

reconstructs `C_d` and `H_d` from the formulas in Appendices A and C, checks that the reconstructed polynomials match the artifact, and verifies the stored modular certificates.

Together with Lemma C.1, these certificates prove

$$
\gcd_{\mathbb Q[a]}(C_d,H_d)=1 \qquad (4\le d\le60). \qquad (C.20)
$$

Therefore T2 is empty for every `4 <= d <= 60`.
