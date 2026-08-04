# Appendix I. Formal-group valuation and final contradiction

This appendix proves the valuation lemma used in the last step of the large-degree argument and applies it to the selected medium branches from Appendix H.

Throughout, `ell > 3`, `v(ell)=1`, and `O` is a complete valuation ring containing the relevant algebraic numbers.

---

## I.1. A formal-group valuation lemma

Let

$$
N=\ell^q n, \qquad q\ge1, \qquad \ell\nmid n,
$$

and let `u` satisfy

$$
v(u)=w>0.
$$

Consider

$$
F_q(T)=(1+T)^{\ell^q}-1.
$$

For `1 <= k < ell^q`, one has

$$
v_\ell\binom{\ell^q}{k}=q-v_\ell(k). \qquad (I.1)
$$

Indeed,

$$
\binom{\ell^q}{k} =\frac{\ell^q}{k}\binom{\ell^q-1}{k-1},
$$

and the second factor is an `ell`-adic unit.

Thus the lower Newton polygon of `F_q` has vertices

$$
(\ell^i,q-i), \qquad 0\le i\le q. \qquad (I.2)
$$

The slopes change exactly when

$$
w=\frac1{\ell^{i-1}(\ell-1)} \qquad (1\le i\le q). \qquad (I.3)
$$

If `w` is not one of the critical values in (I.3), then a unique term of `F_q(u)` has minimal valuation, and therefore

$$
v(F_q(u)) = \min_{0\le i\le q}\left(q-i+\ell^i w\right). \qquad (I.4)
$$

Now

$$
(1+u)^N-1 =\left((1+u)^{\ell^q}\right)^n-1 =(1+F_q(u))^n-1.
$$

Since `n` is an `ell`-adic unit and `v(F_q(u))>0`, raising to the unit exponent `n` does not change the valuation:

$$
v((1+F_q(u))^n-1)=v(F_q(u)).
$$

Hence, away from the critical slopes (I.3),

$$
\boxed{ v((1+u)^N-1) = \min_{0\le i\le q}\left(q-i+\ell^i v(u)\right). } \qquad (I.5)
$$

---

## I.2. The `d`-side slope is noncritical

Assume

$$
\ell\mid d, \qquad q=v(d), \qquad h=d-3.
$$

On the selected `d`-side medium branch, Appendix H gives

$$
v(u)=\frac qh. \qquad (I.6)
$$

Suppose this were a critical slope. Then for some `1 <= i <= q`,

$$
\frac qh=\frac1{\ell^{i-1}(\ell-1)},
$$

so

$$
h=q\ell^{i-1}(\ell-1). \qquad (I.7)
$$

If `i >= 2`, the right side is divisible by `ell`, whereas

$$
h=d-3\equiv -3\pmod\ell,
$$

impossible because `ell > 3`.

If `i=1`, then

$$
d=q(\ell-1)+3. \qquad (I.8)
$$

Since `ell^q | d`, for `q=1` this gives `ell | ell+2`, hence `ell | 2`, impossible. For `q >= 2`, the elementary inequality

$$
\ell^q>q(\ell-1)+3 \qquad (I.9)
$$

holds for every `ell >= 5`, again contradicting `ell^q | d=q(ell-1)+3`.

Therefore the `d`-side slope `q/(d-3)` is noncritical.

---

## I.3. The `d`-side formal-group value is not `q`

With

$$
w=\frac qh, \qquad h=d-3,
$$

the `i=0` candidate in (I.5) is

$$
q+w>q.
$$

If an `i >= 1` candidate were equal to `q`, then

$$
q-i+\ell^i\frac qh=q,
$$

so

$$
\ell^i q=ih. \qquad (I.10)
$$

But `ell` does not divide `h`, because

$$
h=d-3\equiv -3\pmod\ell.
$$

Taking `ell`-adic valuations in (I.10) gives

$$
i+v_\ell(q)=v_\ell(i), \qquad (I.11)
$$

which is impossible since `v_ell(i)<i` for every `i >= 1`.

Hence

$$
v((1+u)^d-1)\ne q \qquad (I.12)
$$

on the `d`-side selected medium branch.

---

## I.4. The `d+1`-side slope is noncritical

Assume

$$
\ell\mid d+1, \qquad q=v(d+1), \qquad h=d-2.
$$

On the selected `d+1`-side medium branch, Appendix H gives

$$
v(u)=\frac{2q}{h}. \qquad (I.13)
$$

Suppose this were a critical slope. Then for some `1 <= i <= q`,

$$
\frac{2q}{h}=\frac1{\ell^{i-1}(\ell-1)},
$$

so

$$
h=2q\ell^{i-1}(\ell-1). \qquad (I.14)
$$

If `i >= 2`, the right side is divisible by `ell`, whereas

$$
h=d-2\equiv -3\pmod\ell,
$$

impossible.

If `i=1`, then

$$
d+1=2q(\ell-1)+3. \qquad (I.15)
$$

Since `ell^q | d+1`, for `q=1` this gives `ell | 2ell+1`, hence `ell | 1`, impossible. For `q >= 2`, the elementary inequality

$$
\ell^q>2q(\ell-1)+3 \qquad (I.16)
$$

holds for every `ell >= 5`, contradicting `ell^q | d+1=2q(ell-1)+3`.

Therefore the `d+1`-side slope `2q/(d-2)` is noncritical.

---

## I.5. The `d+1`-side formal-group value is not `q`

With

$$
w=\frac{2q}{h}, \qquad h=d-2,
$$

the `i=0` candidate in (I.5) is

$$
q+w>q.
$$

If an `i >= 1` candidate were equal to `q`, then

$$
q-i+\ell^i\frac{2q}{h}=q,
$$

so

$$
2\ell^i q=ih. \qquad (I.17)
$$

Because `ell > 3`, the factor `2` is a unit. Also `ell` does not divide `h`, since

$$
h=d-2\equiv -3\pmod\ell.
$$

Taking `ell`-adic valuations in (I.17) gives

$$
i+v_\ell(q)=v_\ell(i), \qquad (I.18)
$$

again impossible. Hence

$$
v((1+u)^{d+1}-1)\ne q \qquad (I.19)
$$

on the `d+1`-side selected medium branch.

---

## I.6. Final contradiction on the `d`-side

Assume `ell | d`. From Appendix H,

$$
r=-2+x+\frac{2d}{x}+e, \qquad e\in x^{d-3}O. \qquad (I.20)
$$

Write

$$
r=-2(1+u). \qquad (I.21)
$$

Since

$$
v(x)=\frac q{d-3}, \qquad v(d/x)=q-\frac q{d-3}>\frac q{d-3}, \qquad v(e)\ge q,
$$

one gets

$$
v(u)=\frac q{d-3}. \qquad (I.22)
$$

Appendix H also gives

$$
v(r^d-1+3d)>q. \qquad (I.23)
$$

On the other hand,

$$
r^d-1+3d = \bigl((-2)^d-1+3d\bigr) +(-2)^d\bigl((1+u)^d-1\bigr). \qquad (I.24)
$$

If `(-2)^d` is not congruent to `1` modulo `mathfrak m`, then the first summand in (I.24) is a unit, while the second has positive valuation. Thus the left side has valuation `0`, contradicting (I.23).

It remains to consider the case

$$
(-2)^d\equiv1\pmod{\mathfrak m}. \qquad (I.25)
$$

Write

$$
d=\ell^q n, \qquad \ell\nmid n.
$$

Since reduction commutes with Frobenius in residue characteristic `ell`, (I.25) implies

$$
(-2)^n\equiv1\pmod{\mathfrak m}.
$$

The usual repeated-power/LTE calculation then gives

$$
v((-2)^d-1)>q. \qquad (I.26)
$$

Consequently

$$
v((-2)^d-1+3d)=q, \qquad (I.27)
$$

because `v(3d)=q` and `ell > 3`.

By (I.12), the second summand in (I.24) has valuation different from `q`. Therefore the right side of (I.24) has valuation at most `q`, never greater than `q`. This contradicts (I.23).

Thus no T2 point lies on the selected `d`-side medium branch.

---

## I.7. Final contradiction on the `d+1`-side

Assume `ell | d+1`. From Appendix H,

$$
r=-2-\frac32x^2+e, \qquad e\in x^3O. \qquad (I.28)
$$

Write

$$
r=-2(1+u). \qquad (I.29)
$$

Since

$$
v(x)=\frac q{d-2},
$$

one gets

$$
v(u)=\frac{2q}{d-2}. \qquad (I.30)
$$

Appendix H gives

$$
v(r^{d+1}-1)=q. \qquad (I.31)
$$

But

$$
r^{d+1}-1 = \bigl((-2)^{d+1}-1\bigr) +(-2)^{d+1}\bigl((1+u)^{d+1}-1\bigr). \qquad (I.32)
$$

If `(-2)^{d+1}` is not congruent to `1` modulo `mathfrak m`, then the first summand is a unit and the second has positive valuation, contradicting (I.31).

Otherwise, write

$$
d+1=\ell^q n, \qquad \ell\nmid n.
$$

As before,

$$
(-2)^n\equiv1\pmod{\mathfrak m},
$$

and repeated powering gives

$$
v((-2)^{d+1}-1)>q. \qquad (I.33)
$$

By (I.19), the second summand in (I.32) has valuation different from `q`. Since the first summand has valuation greater than `q`, the whole sum has valuation different from `q`. This contradicts (I.31).

Thus no T2 point lies on the selected `d+1`-side medium branch.

---

## I.8. Large-degree conclusion

For `d >= 61`, Appendix D classifies all flex branches. Appendices E and F reduce any hypothetical T2 point to one of the selected medium branches. Sections I.6 and I.7 exclude those selected branches.

Therefore T2 is empty for every `d >= 61`.

Together with the finite certificate result for `4 <= d <= 60` in Appendix C, this proves Theorem T2 for all `d >= 4`.
