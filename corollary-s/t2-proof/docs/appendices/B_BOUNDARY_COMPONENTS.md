# Appendix B. Boundary exclusions and component ledger

This appendix proves the boundary and component exclusions used by the global algebraic reduction.

Throughout this appendix,

$$
M=d(d+1), \qquad E=2-\frac6M, \qquad A=-3+\frac6M,
$$

and

$$
p_d(t)=Et+At^2+t^{d-1}-t^d.
$$

---

## B.1. Squarefreeness of `p_d`

**Lemma B.1.** For every integer `d >= 4`, the polynomial `p_d` is squarefree over `Q`.

Write

$$
p_d(t)=t f_d(t), \qquad f_d(t)=E+At+t^{d-2}(1-t).
$$

The root `t=0` is simple, since

$$
p_d'(0)=E=2-\frac6{d(d+1)}\ne0.
$$

Now suppose `t != 0` is a multiple root. Then

$$
f_d(t)=0, \qquad f_d'(t)=0.
$$

Set

$$
\Lambda(t)=(d-2)-(d-1)t.
$$

Then

$$
f_d'(t)=A+t^{d-3}\Lambda(t).
$$

If `Lambda(t)=0`, then `f_d'(t)=A`, and `A != 0` for `d >= 4`; hence this cannot occur at a multiple root. Therefore one may eliminate `t^{d-3}` using

$$
t^{d-3}=-\frac A{\Lambda(t)}.
$$

Substitution into `f_d(t)=0` gives the quadratic condition

$$
R_d(t):=(E+At)\Lambda(t)-At(1-t)=0. \qquad (B.1)
$$

Its discriminant is

$$
\operatorname{disc}(R_d) = \frac{(d-1)(d^3-12d^2-d+48)}{d(d+1)}. \qquad (B.2)
$$

For `d >= 16`, the two roots of `R_d` lie in `(0,1)`, with one below `4/5` and one above `4/5`. Indeed,

$$
R_d(0)>0, \qquad R_d(1)=1, \qquad R_d(4/5)= -\frac{2(d^3-11d^2-9d-6)}{25d(d+1)}<0. \qquad (B.3)
$$

Because `R_d` is quadratic and its values have signs `+,-,+` at `0,4/5,1`, it has exactly one root in `(0,4/5)` and exactly one root in `(4/5,1)`. Denote them by

$$
0<\alpha_-<\frac45<\alpha_+<1.
$$

For the lower root, one has

$$
\alpha_-^{d-3}<\left(\frac45\right)^{d-3}<\frac2{d-2}<-\frac{A}{\Lambda(\alpha_-)}. \qquad (B.4)
$$

Here is the verification of the two non-immediate inequalities in (B.4). The estimate

$$
\left(\frac45\right)^{d-3}<\frac2{d-2}
$$

holds at `d=16`, and induction preserves it because for `d > 6`,

$$
\frac45\cdot \frac2{d-2}<\frac2{d-1}.
$$

Also, since `0<alpha_-<4/5` and `d>=16`, one has

$$
0<\Lambda(\alpha_-)<d-2.
$$

Moreover

$$
-A=3-\frac6{d(d+1)}>2.
$$

Therefore

$$
-\frac A{\Lambda(\alpha_-)}>\frac2{d-2}.
$$

Thus the lower root cannot satisfy the necessary equation

$$
t^{d-3}=-\frac A{\Lambda(t)}.
$$

For the upper root, put

$$
s_d=\frac{d-2+A}{d-1}, \qquad t_0=\frac{d-2}{d-1}.
$$

Then

$$
\Lambda(s_d)=-A, \qquad \Lambda(t_0)=0.
$$

A direct simplification gives

$$
R_d(s_d)= -\frac{3(d+2)P(d)}{d^3(d-1)(d+1)^3}, \qquad (B.5)
$$

where

$$
P(d)=d^6-16d^5-2d^4+96d^3-15d^2-132d+72.
$$

For `d >= 16`, write `d=16+u` with `u >= 0`; then

$$
P(16+u)=u^6+80u^5+2558u^4+40928u^3+329201u^2+1088924u+256264>0.
$$

Thus `R_d(s_d)<0`. Also `R_d(t_0)>0`, because `Lambda(t_0)=0` and

$$
R_d(t_0)=-A t_0(1-t_0)>0
$$

for `d >= 4`. Therefore the upper root satisfies

$$
s_d<\alpha_+<t_0.
$$

Consequently

$$
0<\Lambda(\alpha_+)<-A,
$$

and therefore

$$
-\frac A{\Lambda(\alpha_+)}>1>\alpha_+^{d-3}. \qquad (B.6)
$$

The upper root also cannot satisfy `t^{d-3}=-A/Lambda(t)`. Hence no nonzero multiple root exists for `d >= 16`.

For the remaining degrees `4 <= d <= 15`, squarefreeness is certified exactly by the artifact

```text
artifacts/boundary_squarefree.json
```

and the verifier

```bash
python3 scripts/boundary_squarefree.py
```

from the original certificate suite. The artifact records exact gcd computations proving

$$
\gcd(p_d,p_d')=1
$$

for the finite exceptional range.

This proves Lemma B.1.

---

## B.2. Excluding `a=0` and `b=0`

At a T2 point, `a` is a flex:

$$
p_d'(a)=0.
$$

Since

$$
p_d'(0)=E\ne0,
$$

one has

$$
a\ne0. \qquad (B.7)
$$

If `b=0`, then `p_d(b)=0`. The equality `p_d(a)=p_d(b)` gives

$$
p_d(a)=0.
$$

Together with `p_d'(a)=0`, this contradicts the squarefreeness of `p_d`. Hence

$$
b\ne0. \qquad (B.8)
$$

Since `a != 0`, ratio coordinates

$$
b=ar
$$

are legitimate. Since `b != 0`, they also give

$$
r\ne0. \qquad (B.9)
$$

Finally, T2 assumes `a != b`, so

$$
r\ne1. \qquad (B.10)
$$

---

## B.3. Excluding the branch `b=1`

The condition `b=1` is equivalent to

$$
ar=1.
$$

Substituting `r=1/a` into the direct slope equation `Q_1` gives the exact specialization (a uniform identity in the degree parameter, machine-verified with symbolic `d` in `scripts/verify_appendix_supplements.py`, item S3, plus a finite coherence cross-check at `d = 4, 5, 6, 13, 61`)

$$
Q_1(a,1/a)=\frac{(d-1)(a-1)}{d(d+1)}\,\left(3d^2a+d^2+d-12a\right). \qquad (B.11)
$$

On a non-diagonal T2 point with `b=1`, one has `a != 1`; hence (B.11) forces

$$
a=-\frac{d(d+1)}{3(d^2-4)}. \qquad (B.12)
$$

This number is negative. At (B.12),

$$
E>0, \qquad 2Aa>0, \qquad (d-1)-da>0. \qquad (B.13)
$$

If `d` is even, then `a^{d-2}>0`, so every term in

$$
p_d'(a)=E+2Aa+a^{d-2}((d-1)-da)
$$

is positive. Hence `p_d'(a) != 0`.

If `d` is odd, then `d >= 5`, `|a| < 1/2`, and

$$
|a|^{d-2}((d-1)+d|a|) <\frac{3d}{2^{d-1}} \le \frac{15}{16} <E. \qquad (B.14)
$$

Since `2Aa>0`, this again gives `p_d'(a)>0`. Therefore no T2 point can satisfy `b=1`, and hence

$$
ar-1\ne0. \qquad (B.15)
$$

The identity (B.11) is recorded in the same boundary certificate artifact as the finite squarefreeness checks.

---

## B.4. Excluding the factor `B_d(a)`

Define

$$
B_d(a)=3d^2a-d^2+3da-d-6a+3. \qquad (B.16)
$$

A direct simplification gives

$$
E+2Aa=-\frac{2B_d(a)}{d(d+1)}. \qquad (B.17)
$$

Suppose a T2 point had `B_d(a)=0`. Then (B.17) gives

$$
E+2Aa=0.
$$

The flex equation is

$$
0=p_d'(a)=E+2Aa+a^{d-2}((d-1)-da).
$$

Hence

$$
a^{d-2}((d-1)-da)=0.
$$

Thus either

$$
a=0 \qquad\text{or}\qquad a=\frac{d-1}{d}.
$$

The first is impossible by (B.7). The second does not satisfy `B_d(a)=0`; indeed

$$
B_d\left(\frac{d-1}{d}\right) =2d^2-d-6+\frac6d \ne0
$$

for `d >= 4`. Therefore

$$
B_d(a)\ne0 \qquad (B.18)
$$

at every T2 point.

---

## B.5. Component ledger

Combining the previous sections, every hypothetical T2 point satisfies

$$
a\ne0, \qquad b\ne0, \qquad r\ne0, \qquad r\ne1, \qquad ar-1\ne0, \qquad B_d(a)\ne0. \qquad (B.19)
$$

These are exactly the global nonzero factors required in Appendix A:

| factor | use | reason it is nonzero |
|---|---|---|
| `a` | ratio coordinate `b=ar`; divided differences | `p_d'(0)=E != 0` |
| `b`, hence `r` | ratio/geometric formulas | `b=0` contradicts squarefreeness |
| `r-1` | divided differences and resultant factor | T2 assumes `a != b` |
| `ar-1` | denominator of `Z_d` | the branch `b=1` is excluded |
| `B_d(a)` | denominator of `Z_d` and resultant factor | excluded by the flex equation |

Thus the reduction to

$$
C=0, \qquad K_d(a,r)=0, \qquad r^d=Z_d(a,r)
$$

uses only legal divisions at a hypothetical T2 point.
