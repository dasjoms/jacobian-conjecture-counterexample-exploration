# Appendix E. Medium branches: flex congruences, partner valuations, and core selection

This appendix treats the medium flex branches in the large-degree valuation argument. Throughout, `d >= 61`, `ell > 3` divides `d(d+1)`, the valuation is normalized by `v(ell)=1`, and `O` is the valuation ring with maximal ideal `mathfrak m`.

Recall

$$
M=d(d+1), \qquad P_d(t)=M p_d(t),
$$

so that

$$
P_d'(t)=(2M-6)+2(-3M+6)t+M(d-1)t^{d-2}-Md\,t^{d-1}. \qquad (E.1)
$$

The medium branches are those classified in Appendix D.

---

## E.1. The `d`-side medium flex congruence

Assume

$$
\ell\mid d, \qquad q=v(d), \qquad h=d-3.
$$

Let `a` be a medium flex. Write

$$
a=x^{-1}, \qquad v(x)=s=\frac qh. \qquad (E.2)
$$

The flex equation is `P_d'(x^{-1})=0`. Multiplying by `x^{d-2}=x^{h+1}` gives the exact identity

$$
0=(2M-6)x^{h+1}+2(-3M+6)x^h+M(d-1)-\frac{Md}{x}. \qquad (E.3)
$$

Since

$$
M(d-1)=d(d+1)(d-1)=d^3-d,
$$

we may rewrite (E.3) as

$$
d-12x^h=R_d, \qquad (E.4)
$$

where

$$
R_d=(2M-6)x^{h+1}-6Mx^h+d^3-\frac{Md}{x}. \qquad (E.5)
$$

Each term of `R_d` lies in `x^{h+1}O`:

| term | valuation lower bound | comparison with `v(x^{h+1})=q+s` |
|---|---:|---:|
| `(2M-6)x^{h+1}` | `q+s` | equality |
| `6Mx^h` | `q+hs=2q` | `2q >= q+s` |
| `d^3` | `3q` | `3q >= q+s` |
| `Md/x` | `2q-s` | `2q-s >= q+s` |

The last comparison uses `h >= 2`. Hence

$$
\boxed{d-12x^{d-3}\in x^{d-2}O.} \qquad (E.6)
$$

Equivalently,

$$
dx^{-(d-3)}=12+xU, \qquad U\in O. \qquad (E.7)
$$

---

## E.2. The `d+1`-side medium flex congruence

Assume

$$
\ell\mid d+1, \qquad \eta=d+1, \qquad q=v(\eta), \qquad h=d-2.
$$

Let `a` be a medium flex. Write

$$
a=x^{-1}, \qquad v(x)=s=\frac qh. \qquad (E.8)
$$

Since `d=-1+eta`, one has

$$
M=d(d+1)=-\eta+\eta^2. \qquad (E.9)
$$

The flex equation `P_d'(x^{-1})=0`, multiplied by `x^{d-1}=x^{h+1}`, gives

$$
0=(2M-6)x^{h+1}+2(-3M+6)x^h+M(d-1)x-Md. \qquad (E.10)
$$

Using

$$
-Md=-\eta+2\eta^2-\eta^3,
$$

we rewrite (E.10) as

$$
\eta-12x^h=R_+, \qquad (E.11)
$$

where

$$
R_+=(2M-6)x^{h+1}-6Mx^h+M(d-1)x+2\eta^2-\eta^3. \qquad (E.12)
$$

Each term of `R_+` lies in `x^{h+1}O`:

| term | valuation lower bound | comparison with `v(x^{h+1})=q+s` |
|---|---:|---:|
| `(2M-6)x^{h+1}` | `q+s` | equality |
| `6Mx^h` | `q+hs=2q` | `2q >= q+s` |
| `M(d-1)x` | `q+s` | equality, since `d-1` is a unit |
| `2eta^2-eta^3` | `2q` | `2q >= q+s` |

Thus

$$
\boxed{(d+1)-12x^{d-2}\in x^{d-1}O.} \qquad (E.13)
$$

Equivalently,

$$
\eta x^{-(d-2)}=12+xU, \qquad U\in O. \qquad (E.14)
$$

---

## E.3. Partner valuations on the `d`-side medium branch

Assume `ell | d` and let `a=x^{-1}` be a medium flex. Let `b` satisfy

$$
P_d(b)=P_d(a).
$$

Write

$$
b=\frac yx. \qquad (E.15)
$$

Define

$$
F(y)=x^3\bigl(P_d(y/x)-P_d(1/x)\bigr). \qquad (E.16)
$$

Expanding directly from the formula for `P_d` gives

$$
\begin{aligned} F(y)={}&(2M-6)x^2(y-1)+(-3M+6)x(y^2-1)\\ &+Mx^{4-d}(y^{d-1}-1)-Mx^{3-d}(y^d-1). \end{aligned} \qquad (E.17)
$$

By (E.7),

$$
Mx^{3-d} =d(d+1)x^{-(d-3)} =(d+1)(12+xU) \in O^\times, \qquad (E.18)
$$

and, reducing modulo `mathfrak m`,

$$
Mx^{3-d}\equiv12. \qquad (E.19)
$$

Also

$$
Mx^{4-d}=x\,Mx^{3-d}\in xO. \qquad (E.20)
$$

Therefore `F(y) in O[y]`, and its reduction modulo `mathfrak m` is

$$
\overline F(y)=12(1-y^d). \qquad (E.21)
$$

The constant and leading coefficients of `F` are units. Hence the lower Newton polygon of `F` is horizontal, and every root `y` of `F` satisfies

$$
v(y)=0. \qquad (E.22)
$$

Consequently every partner `b` satisfies

$$
v(b)=v(a)=-v(x), \qquad v(r)=v(b/a)=0. \qquad (E.23)
$$

No separability assertion is used here. In fact, the residual polynomial `1-y^d` is inseparable modulo `ell` because `ell | d`.

---

## E.4. Partner valuations on the `d+1`-side medium branch

Assume `ell | d+1` and let `a=x^{-1}` be a medium flex. Let `b` satisfy

$$
P_d(b)=P_d(a).
$$

Write again

$$
b=\frac yx. \qquad (E.24)
$$

Define

$$
F(y)=x^2\bigl(P_d(y/x)-P_d(1/x)\bigr). \qquad (E.25)
$$

Expanding gives

$$
\begin{aligned} F(y)={}&(2M-6)x(y-1)+(-3M+6)(y^2-1)\\ &+Mx^{3-d}(y^{d-1}-1)-Mx^{2-d}(y^d-1). \end{aligned} \qquad (E.26)
$$

By (E.14),

$$
Mx^{2-d} =d\eta x^{-(d-2)} =d(12+xU) \in O^\times. \qquad (E.27)
$$

Since `d=-1+eta`, reduction modulo `mathfrak m` gives

$$
Mx^{2-d}\equiv -12. \qquad (E.28)
$$

Also

$$
Mx^{3-d}=x\,Mx^{2-d}\in xO. \qquad (E.29)
$$

Therefore `F(y) in O[y]`, and reducing (E.26) modulo `mathfrak m` gives

$$
\overline F(y) =6(y^2-1)+12(y^d-1) =6(2y^d+y^2-3). \qquad (E.30)
$$

Again the constant and leading coefficients are units because `ell > 3`. Hence the Newton polygon is horizontal, so every root `y` has

$$
v(y)=0. \qquad (E.31)
$$

Thus

$$
v(b)=v(a), \qquad v(r)=0. \qquad (E.32)
$$

---

## E.5. Core selection on the `d`-side medium branch

Assume `ell | d`, let `q=v(d)`, set `h=d-3`, and let

$$
a=x^{-1}, \qquad v(x)=s=\frac qh.
$$

The core is

$$
K_d(a,r)=A_Kr^2+B_Kr+C_K,
$$

with coefficients from Appendix A.

For the leading coefficient,

$$
A_K=d a^2(d-2)(d+2)(da-d+1).
$$

Here `d-2`, `d+2`, and `da-d+1` are units: indeed

$$
v(da)=q-s>0, \qquad v(d)>0.
$$

Therefore

$$
v(A_K)=q-2s=(d-5)s. \qquad (E.33)
$$

For the middle coefficient,

$$
B_K=a(da-d+1)(2d^3a-2d^3-d^2-8da+10d+6).
$$

The factor `da-d+1` is a unit, and the final bracket is congruent to `6` modulo `mathfrak m`. Hence

$$
v(B_K)=-s. \qquad (E.34)
$$

For the constant coefficient, the term `12a` has valuation `-s`, while every other term has strictly larger valuation. Hence

$$
v(C_K)=-s. \qquad (E.35)
$$

Multiplying by `x`, the reduction of the core is

$$
xK_d(a,r)\equiv 6r+12=6(r+2) \pmod{\mathfrak m}. \qquad (E.36)
$$

The Newton polygon of the quadratic has root valuations

$$
0 \qquad\text{and}\qquad -(d-4)s. \qquad (E.37)
$$

By the partner-valuation result (E.23), a T2 point on a medium branch must have `v(r)=0`. Therefore the only compatible core root is the unit root, and (E.36) gives

$$
\boxed{r\equiv -2\pmod{\mathfrak m}.} \qquad (E.38)
$$

*Remark (license for the parametrization `r = -2 + xR`).*  On the selected branch the congruence (E.38) upgrades to `v(r+2) >= v(x)`: with the Hensel approximation `r_0` of (H.6) one has `r-r_0 in x^hO` by (H.13), while `r_0+2 = x + 2D/x` satisfies `v(x) = s` and `v(2D/x) = (h-1)s >= s`; hence `v(r+2) >= v(x)`, so `R = (r+2)/x in O`. This licenses the substitution `r = -2 + xR` used in (H.18) and in the local-identity certificates.

---

## E.6. Core selection on the `d+1`-side medium branch

Assume `ell | d+1`, put

$$
\eta=d+1, \qquad a=x^{-1}, \qquad v(x)=\frac{v(\eta)}{d-2}.
$$

At the limiting parameter `D=-1`, the core coefficients are

$$
A_K=-3a^2(a-2), \qquad B_K=-3a(a-2)(2a-1), \qquad C_K=3a(2a-1). \qquad (E.39)
$$

Substituting `a=x^{-1}` and multiplying by `x^3` gives

$$
x^3K_{-1}(x^{-1},r) \equiv -3r(r+2) \pmod{\mathfrak m}. \qquad (E.40)
$$

Now `d=-1+eta`. Since the core coefficients are polynomial in `D` and have degree at most three in `a`, the difference

$$
x^3K_d(x^{-1},r)-x^3K_{-1}(x^{-1},r)
$$

lies in `eta O[r]`, hence in `mathfrak m O[r]`. Therefore

$$
x^3K_d(a,r) \equiv -3r(r+2) \pmod{\mathfrak m}. \qquad (E.41)
$$

The residual root `r=0` is incompatible with the partner-valuation result `v(r)=0`. Thus the only compatible residual root is `r=-2`, and

$$
\boxed{r\equiv -2\pmod{\mathfrak m}.} \qquad (E.42)
$$

The residual root `-2` is simple, since the derivative of `-3r(r+2)` at `r=-2` is `6`, a unit for `ell > 3`.
