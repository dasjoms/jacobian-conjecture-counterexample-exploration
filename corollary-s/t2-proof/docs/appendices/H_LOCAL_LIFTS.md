# Appendix H. Local lifts on the selected medium branches

This appendix proves the local estimates for the selected medium core root satisfying

$$
r\equiv -2\pmod{\mathfrak m}.
$$

These estimates are the input for the final formal-group contradiction.

Throughout, `d >= 61`, `ell > 3` divides `d(d+1)`, the valuation is normalized by `v(ell)=1`, and `O` is the valuation ring with maximal ideal `mathfrak m`.

The universal core and solved-power functions are those of Appendix A:

$$
K_D(a,r), \qquad Z_D(a,r)=\frac{N_Z(D,a,r)}{D_Z(D,a,r)}.
$$

The parameter `D` is a coefficient parameter in these rational formulas. In the actual degree-`d` problem, it is specialized to `D=d`.

---

## H.1. The selected `d`-side medium branch

Assume

$$
\ell\mid d, \qquad q=v(d), \qquad h=d-3.
$$

On a medium branch write

$$
a=x^{-1}, \qquad v(x)=\frac qh. \qquad (H.1)
$$

The medium flex congruence of Appendix E gives

$$
d-12x^h\in x^{h+1}O. \qquad (H.2)
$$

In particular,

$$
D=d\in x^hO. \qquad (H.3)
$$

Here (H.2) is the medium flex congruence (E.6) of Appendix E with the medium-branch parameter `h = d-3` instantiated (so `x^{h+1} = x^{d-2}`), and (H.3) follows at once: every term on the right-hand side of (H.2) lies in `x^h O`, hence so does `d`.

The selected core branch from Appendix E satisfies

$$
r\equiv -2\pmod{\mathfrak m}. \qquad (H.4)
$$

Define the scaled core

$$
G(D,x,r)=xK_D(x^{-1},r). \qquad (H.5)
$$

On the selected branch, `G` is integral in `r`: after substituting `a=x^{-1}`, multiplication by `x` clears the unique negative-power contribution at `D=0`, while every remaining term with `D` has coefficient valuation at least `(h-2)v(x)>0`.

Set

$$
r_0=-2+x+\frac{2D}{x}. \qquad (H.6)
$$

Since `D/x in x^{h-1}O`, the approximation satisfies

$$
r_0\equiv -2\pmod{\mathfrak m}. \qquad (H.7)
$$

---

## H.2. The `d`-side core residual

Direct substitution into the exact core formula gives

$$
G(D,x,r_0)=-\frac{D}{x^4}H(D,x), \qquad (H.8)
$$

where

$$
\begin{aligned} H(D,x)={}&4D^5x-4D^5-4D^4x^2-2D^3x^3+6D^3x^2-16D^3x+16D^3\\ &+2D^2x^4+4D^2x^3+12D^2x^2+Dx^5-3Dx^4+12Dx^3\\ &-28Dx^2+x^5-8x^4. \end{aligned} \qquad (H.9)
$$

*Certificate note:* identity (H.8) is verified exactly in `scripts/verify_appendix_supplements.py` (item S1).

Because `D in x^hO` and `h >= 58`, every term of `D H(D,x)/x^4` lies in `x^hO`. The term coming from `-8x^4` has precisely the expected order `x^h`. Hence

$$
G(D,x,r_0)\in x^hO. \qquad (H.10)
$$

At `D=0`, one has the exact derivative identity

$$
G_r(0,x,-2+x)=6. \qquad (H.11)
$$

*Certificate note:* identity (H.11) is verified exactly in `scripts/verify_appendix_supplements.py` (item S5).

Therefore, at the actual parameter `D=d`,

$$
G_r(D,x,r_0)\in O^\times. \qquad (H.12)
$$

By the Hensel estimate of Appendix G, the selected root satisfies

$$
r-r_0\in x^hO. \qquad (H.13)
$$

Equivalently,

$$
\boxed{r+2-x-\frac{2d}{x}\in x^{d-3}O.} \qquad (H.14)
$$

*Remark (root identification).*  Appendix E selects the *unique* integral core root in the residual class `r = -2` (the Newton-polygon compatibility argument of E.5 leaves only the unit root with this reduction). The Hensel construction of Appendix G produces an integral root in the same class ((H.13)). They coincide by that uniqueness, so the lifted root *is* the selected core root: the estimates derived here apply to the actual T2 core root.

---

## H.3. The `d`-side estimate for `Z`

At the approximate root (H.6), the solved-power function satisfies the exact identity

$$
Z_D(x^{-1},r_0)-(1-3D) = -\frac{D\,J(D,x)} {4x^2(x-D)(D^2x-3D^2+Dx-3D-3x+6)}, \qquad (H.15)
$$

where

$$
\begin{aligned} J(D,x)={}&24D^5x-24D^5+28D^4x^3-100D^4x^2+72D^4x-24D^4\\ &+10D^3x^5-62D^3x^4+130D^3x^3-130D^3x^2+48D^3\\ &+D^2x^7-9D^2x^6+29D^2x^5-65D^2x^4+54D^2x^3+162D^2x^2-96D^2x\\ &-3Dx^6-2Dx^5+93Dx^4-204Dx^3+60Dx^2\\ &-x^7+12x^6-33x^5+30x^4. \end{aligned} \qquad (H.16)
$$

*Certificate note:* identity (H.15) is verified exactly in `scripts/verify_appendix_supplements.py` (item S2).

The factor `x-D` is `x` times a unit, and the final parenthesized factor in the denominator is a unit. Hence the denominator in (H.15) has valuation `3v(x)`. The numerator has valuation at least `(h+4)v(x)`, with the term `30Dx^4` giving the lowest possible order. Therefore

$$
Z_D(x^{-1},r_0)-(1-3D) \in x^{h+1}O. \qquad (H.17)
$$

It remains to pass from `r_0` to the actual lifted root `r`. Write

$$
r=-2+xR. \qquad (H.18)
$$

This parametrization is legitimate: from (H.13) and (H.6), `r+2 = x + 2d/x + x^h u` with `u in O`, where `v(x) = s` and `v(2d/x) = (h-1)s > s`, so no cancellation occurs and `v(r+2) = v(x)`; in particular `R = (r+2)/x in O` (even a unit).

After substituting `a=x^{-1}`, the rational function `Z_r/x` has denominator

$$
2x(Rx-x-2)^2(D^2x-3D^2+Dx-3D-3x+6). \qquad (H.19)
$$

Its numerator lies in the polynomial ideal `(x,D)` in `Z[D,x,R]`. On the `d`-side branch, `D in x^hO`, so this numerator lies in `xO`; after the displayed factor `x` in the denominator is removed, all remaining denominator factors are units. Thus

$$
Z_r\in xO \qquad (H.20)
$$

on the selected ball.

Combining (H.13), (H.17), and (H.20), Taylor expansion gives

$$
Z_D(x^{-1},r)-1+3D \in x^{h+1}O. \qquad (H.21)
$$

Specializing `D=d` and `h=d-3`, this becomes

$$
\boxed{Z_d(a,r)-1+3d\in x^{d-2}O.} \qquad (H.22)
$$

Since `v(x^{d-2})=q+v(x)>q`, one has

$$
v(Z_d(a,r)-1+3d)>q. \qquad (H.23)
$$

At a T2 point, the solved-power equation gives `r^d=Z_d(a,r)`. Hence

$$
\boxed{v(r^d-1+3d)>q.} \qquad (H.24)
$$

---

## H.4. The selected `d+1`-side medium branch

Assume

$$
\ell\mid d+1, \qquad \eta=d+1, \qquad q=v(\eta), \qquad h=d-2.
$$

On a medium branch write

$$
a=x^{-1}, \qquad v(x)=\frac qh. \qquad (H.25)
$$

The medium flex congruence of Appendix E gives

$$
\eta-12x^h\in x^{h+1}O, \qquad (H.26)
$$

so in particular

$$
\eta\in x^hO. \qquad (H.27)
$$

Set

$$
D=-1+\eta \qquad (H.28)
$$

and define the scaled core

$$
G(x,\eta,r)=x^3K_{-1+\eta}(x^{-1},r). \qquad (H.29)
$$

Because the core coefficients have degree at most three in `a`, the polynomial `G` belongs to `O[r]` on this branch.

At `eta=0`, write

$$
G_0(x,r)=x^3K_{-1}(x^{-1},r).
$$

A direct simplification gives

$$
G_0(x,r) =-3(-2r^2x+r^2+2rx^2-5rx+2r+x^2-2x). \qquad (H.30)
$$

Let

$$
r_0=-2-\frac32x^2. \qquad (H.31)
$$

Then

$$
G_0(x,r_0)=\frac94x^3(6x^2+x+6), \qquad (H.32)
$$

and

$$
(G_0)_r(x,r_0)=-3(2x-1)(3x^2+x+2). \qquad (H.33)
$$

*Certificate note:* displays (H.30), (H.32), and (H.33) are verified exactly in `scripts/verify_appendix_supplements.py` (item S5).

The derivative in (H.33) is a unit. The perturbation from `eta=0` to the actual `eta` lies in `eta O[r]`, and `eta in x^hO subset x^3O`. Therefore

$$
G(x,\eta,r_0)\in x^3O, \qquad G_r(x,\eta,r_0)\in O^\times. \qquad (H.34)
$$

By Appendix G, the selected lifted core root satisfies

$$
\boxed{r+2+\frac32x^2\in x^3O.} \qquad (H.35)
$$

---

## H.5. The `d+1`-side estimate for `W=rZ`

Let

$$
W_D(a,r)=rZ_D(a,r). \qquad (H.36)
$$

At `D=-1`, the numerator of `W_D-1` — taken in the normalization of `sp.together(W-1).as_numer_denom()`, the convention in which `scripts/verify_local_identity_certificates.py` asserts the display literally — has the exact factorization

$$
\operatorname{num}(W_D-1)|_{D=-1} =-\frac{2(r-1)^2}{a}K_{-1}(a,r). \qquad (H.37)
$$

Therefore, on the exact selected core branch at `D=-1`, one has

$$
W_{-1}=1. \qquad (H.38)
$$

Let the total derivative of `W_D` along the implicit core branch be

$$
T=\partial_D W_D-\partial_r W_D\,\frac{\partial_D K_D}{\partial_r K_D}. \qquad (H.39)
$$

After substituting `D=-1` and `a=x^{-1}`, reducing modulo the exact quadratic equation `G_0=0`, the representative of `T+3` has numerator divisible by `x`. More explicitly, the reduced numerator contains the factor

$$
\frac{9x(x-2)}{2x-1} \qquad (H.40)
$$

multiplying

$$
\begin{aligned} &-20rx^5+50rx^4-74rx^3+163rx^2-140rx+36r\\ &\qquad+18x^6-57x^5+40x^4-30x^3+86x^2-36x, \end{aligned} \qquad (H.41)
$$

and the denominator is

$$
6(-r+x)^2(x-2)^2(2x-1)(-2r+x-2), \qquad (H.42)
$$

which is a unit at `x=0`, `r=-2`. Hence

$$
T=-3+xU, \qquad U\in O. \qquad (H.43)
$$

The rational function `W_D` is regular in the local integral algebra defined by the selected core branch. Indeed, in the denominator of `Z_D`, both factors

$$
ar-1, \qquad B_D(a)
$$

are `x^{-1}` times units on the selected branch; multiplying numerator and denominator by `x^2` gives a regular function with unit denominator.

**Lemma (η²-tail integrality).** *Suppose (i) the core `K_D` is a polynomial in `(D, x, r)` whose `r`-derivative is a unit on the selected branch ((H.34); Appendix E), (ii) `ar-1` and `B_D(a)` are `x^{-1}` times units on the branch (boundary ledger), and (iii) `W_D` is rational with denominators only `ar-1` and `B_D(a)`. Then every Taylor coefficient of `W_{-1+eta}` in `eta` beyond order 0 lies in `O`; precisely `W_{-1+eta} - 1 = eta·T + eta^2·S` with `T = -3 + xU`, `U` in `O`, and `S` in `O`.*

*Proof.* By (i) and implicit-function (Hensel) lifting, the branch `r(D) = -2 + x·(unit series)` is integral. By (ii)–(iii), substituting the integral branch into `W_D` leaves every `eta`-order integral; the first-order form `T = -3 + xU` is (H.43). ∎

*Machine certificate (supplement S6).* `scripts/verify_eta2_integrality.py` builds the branch by exact rational Hensel lifting to total degree `6` in `(eta, x)` (the Hensel derivative at the origin is `6 = 2·3`, so the lift itself introduces only 2- and 3-power denominators), verifies `W_{-1} = 1` through `x^6` ((H.38)), and checks that every coefficient of `U` through `x^4` — anchored at `U(0) = 27/4` — and of `S` through `x^4` has denominators supported on `{2, 3}`, hence is integral for every prime `ell > 3`. The certificate is order-bounded; the general integrality conclusion above rests on the unit-denominator structure argued in the lemma.

Taylor expansion in `eta` now gives

$$
W_{-1+\eta}-1+3\eta \in \eta xO+\eta^2O. \qquad (H.44)
$$

Since `v(eta)=q`, `v(x)>0`, and `ell > 3`, the leading term `-3eta` has valuation `q`, while the error terms have valuation strictly greater than `q`. Therefore

$$
\boxed{v(W_{d}-1)=q,} \qquad (H.45)
$$

where `D=d=-1+eta`.

At a T2 point, `r^d=Z_d(a,r)`, so

$$
r^{d+1}=rZ_d(a,r)=W_d. \qquad (H.46)
$$

Thus

$$
\boxed{v(r^{d+1}-1)=q.} \qquad (H.47)
$$

---

## H.6. Exact identity verification

The proof-critical symbolic identities used in this appendix are checked by

```bash
python3 scripts/verify_local_identity_certificates.py
```

This verifier checks the exact algebraic identities behind:

- the denominator and ideal-membership certificate for `Z_r/x` in (H.19)--(H.20);
- the factorization (H.37) for `W_D-1` at `D=-1`;
- the total-derivative divisibility statement (H.40)--(H.43);
- the extreme-branch core initial form used in Appendix F.
