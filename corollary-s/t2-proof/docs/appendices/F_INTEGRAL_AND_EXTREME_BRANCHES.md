# Appendix F. Integral and extreme branch exclusions

This appendix excludes every large-degree flex branch except the selected medium branches described in Appendix E.

Throughout, `d >= 61`, `ell > 3` divides `d(d+1)`, the valuation is normalized by `v(ell)=1`, and `O` is the valuation ring with maximal ideal `mathfrak m`.

---

## F.1. Integral flexes

On either side, because `ell | d(d+1)`, the scaled derivative satisfies

$$
P_d'(t) \equiv -6+12t \pmod{\mathfrak m}. \qquad (F.1)
$$

Hence the unique integral flex satisfies

$$
a\equiv\frac12\pmod{\mathfrak m}. \qquad (F.2)
$$

Also

$$
P_d(t) \equiv -6t+6t^2=6t(t-1) \pmod{\mathfrak m}, \qquad (F.3)
$$

so

$$
P_d(a)\equiv -\frac32 \pmod{\mathfrak m}. \qquad (F.4)
$$

In particular, `P_d(a)` is a unit.

---

## F.2. Integral branch when `ell | d`

Assume

$$
\ell\mid d, \qquad q=v(d)>0.
$$

At the integral flex, the core coefficients satisfy

$$
v(A_K)=q, \qquad v(B_K)=0, \qquad C_K\in\mathfrak m \quad\text{or}\quad C_K=0. \qquad (F.5)
$$

Indeed:

- `A_K=d a^2(d-2)(d+2)(da-d+1)` has exactly one factor of valuation `q`; all other factors are units at `a congruent 1/2 modulo mathfrak m`.
- In `B_K`, the factor `a` is a unit, `da-d+1` is a unit, and the final bracket is congruent to `6` modulo `mathfrak m`.
- At `D=0`, the constant coefficient is `12a-6`, which lies in `mathfrak m` at the integral flex; every term involving `d` has positive valuation.

If `C_K != 0`, the Newton polygon of the core gives root valuations

$$
v(r)>0 \qquad\text{or}\qquad v(r)=-q. \qquad (F.6)
$$

If `C_K=0`, the roots are `r=0` and one root of valuation `-q`.

These alternatives contradict `P_d(b)=P_d(a)`:

1. If `v(r)>0`, then `v(b)>0`, because `a` is a unit. In `P_d(b)`, the linear term has positive valuation and all other terms have still larger valuation. Thus `v(P_d(b))>0`, contradicting that `P_d(a)` is a unit.

2. If `r=0`, then `b=0`, which is excluded by the component ledger in Appendix B.

3. If `v(r)=-q`, then `v(b)=-q`. The term `-Mb^d` has valuation
   $$
   q-dq=-(d-1)q,
   $$
   and it is the unique term of smallest valuation in `P_d(b)`. Hence `P_d(b)` has negative valuation, again contradicting that `P_d(a)` is a unit.

Therefore no T2 point lies on the integral branch when `ell | d`.

---

## F.3. Integral branch when `ell | d+1`

Assume

$$
\ell\mid d+1.
$$

At the limiting parameter `D=-1` and residue `a=1/2`, the leading core coefficient is

$$
A_K=-3a^2(a-2)=\frac98, \qquad (F.7)
$$

a unit. Therefore, at the actual integral flex, `A_K` remains a unit. After dividing the core by `A_K`, the core is monic with integral coefficients. Hence every core root `r` is integral, and therefore

$$
b=ar
$$

is integral.

Reducing the equality `P_d(b)=P_d(a)` modulo `mathfrak m` and using (F.3)--(F.4), one obtains

$$
6b(b-1)=-\frac32. \qquad (F.8)
$$

Equivalently,

$$
(2b-1)^2=0 \pmod{\mathfrak m}. \qquad (F.9)
$$

Thus

$$
b\equiv\frac12\equiv a \pmod{\mathfrak m}. \qquad (F.10)
$$

Since `P_d'(a)=0`, exact polynomial division gives

$$
P_d(b)-P_d(a)=(b-a)^2U(a,b), \qquad (F.11)
$$

where `U` is a polynomial with coefficients in `O` and

$$
U(a,a)=\frac{P_d''(a)}2. \qquad (F.12)
$$

Modulo `mathfrak m`, one has `P_d''(t) congruent 12`, so

$$
U(a,a)\equiv6 \pmod{\mathfrak m}. \qquad (F.13)
$$

Thus `U(a,b)` is a unit whenever `a` and `b` both reduce to `1/2`. The equality `P_d(b)=P_d(a)` then forces

$$
b=a,
$$

contrary to T2. Hence no T2 point lies on the integral branch when `ell | d+1`.

---

## F.4. The extreme branch when `ell | d`

The extreme branch occurs only in the case `ell | d`. Let

$$
q=v(d), \qquad d=\delta\varepsilon, \qquad v(\varepsilon)=q,
$$

with `delta` a unit. On the extreme flex branch, write

$$
a=\frac u\varepsilon. \qquad (F.14)
$$

By Appendix D, the flex residual is

$$
u\equiv-\delta^{-1} \pmod{\mathfrak m}. \qquad (F.15)
$$

---

## F.5. Partner valuation on the extreme branch

Let `b` satisfy `P_d(b)=P_d(a)`, and write

$$
b=\frac y\varepsilon. \qquad (F.16)
$$

Expanding gives

$$
\begin{aligned} \varepsilon^{d-1}\bigl(P_d(y/\varepsilon)-P_d(u/\varepsilon)\bigr) ={}&(2M-6)\varepsilon^{d-2}(y-u)\\ &+(-3M+6)\varepsilon^{d-3}(y^2-u^2)\\ &+M(y^{d-1}-u^{d-1})\\ &-M\varepsilon^{-1}(y^d-u^d). \end{aligned} \qquad (F.17)
$$

All coefficients lie in `O`. The first three displayed lines vanish modulo `mathfrak m`, while

$$
-M\varepsilon^{-1} =-\delta(1+\delta\varepsilon)
$$

is a unit. Therefore the reduction is

$$
-\delta(y^d-u^d). \qquad (F.18)
$$

Since `u` and `delta` are units, the leading and constant coefficients are units. Thus the Newton polygon is horizontal, and every root `y` satisfies

$$
v(y)=0. \qquad (F.19)
$$

Consequently

$$
v(b)=v(a)=-q, \qquad v(r)=0. \qquad (F.20)
$$

---

## F.6. Core obstruction on the extreme branch

Substitute

$$
D=\delta\varepsilon, \qquad a=\frac u\varepsilon
$$

into the universal core `K_D(a,r)`. For unit `delta`, `u`, and `r`, one has the expansion

$$
K_{\delta\varepsilon}(u/\varepsilon,r) = \varepsilon^{-1}\left(-2uQ(\delta,u,r)+\varepsilon R(\varepsilon,\delta,u,r)\right), \qquad (F.21)
$$

where `R` is integral and

$$
Q=2\delta^2r^2u^2+4\delta^2ru^2+2\delta r^2u+\delta ru-3r-6. \qquad (F.22)
$$

Using the flex residual (F.15), we reduce `Q` modulo `mathfrak m`. Substituting `u=-delta^{-1}` gives exactly

$$
Q=-6. \qquad (F.23)
$$

Thus

$$
Q\equiv -6 \pmod{\mathfrak m},
$$

which is a unit because `ell > 3`. Since `u` is also a unit, the factor

$$
-2uQ
$$

is a unit. Therefore

$$
\varepsilon K_{\delta\varepsilon}(u/\varepsilon,r)
$$

is a unit, and in particular

$$
K_d(a,r)\ne0.
$$

This contradicts the global core equation. Hence no T2 point lies on the extreme branch.

---

## F.7. Branches remaining after Appendix F

For `d >= 61`, Appendices D--F leave only the selected medium branches:

- if `ell | d`, a `d`-side medium branch with
  $$
  r\equiv -2\pmod{\mathfrak m};
  $$
- if `ell | d+1`, a `d+1`-side medium branch with
  $$
  r\equiv -2\pmod{\mathfrak m}.
  $$

These selected medium branches are the input for the local lift estimates and the final formal-group contradiction.
