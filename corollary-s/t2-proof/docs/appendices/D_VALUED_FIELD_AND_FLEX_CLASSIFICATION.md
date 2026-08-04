# Appendix D. Valued fields, prime selection, and flex classification

This appendix sets up the valuation-theoretic large-degree argument and proves the Newton-polygon classification of flexes for `d >= 61`.

---

## D.1. Valued-field realization

**Lemma D.1.** Suppose a T2 point `(a,b)` exists over `overline(Q)`. Let `ell` be any rational prime. Then the field `Q(a,b)` embeds into a finite extension of `Q_ell`, and the T2 equations remain valid after this embedding.

**Proof.** The field `K=Q(a,b)` is a number field. Choose a prime of `K` above `ell`; the completion `K_v` is a finite extension of `Q_ell`. The natural embedding `K -> K_v` sends the rational-coefficient equations defining T2 to the same equations in `K_v`. Extending scalars further to an algebraically closed complete extension does not change their validity. ∎

Hence, for the large-degree argument, a hypothetical T2 point may be studied in a complete algebraically closed nonarchimedean field containing `Q_ell`. The valuation is normalized by

$$
v(\ell)=1.
$$

Let `O` be the valuation ring and `mathfrak m` its maximal ideal.

---

## D.2. Choice of a prime `ell > 3`

**Lemma D.2.** If `d >= 61`, then there exists a prime
$$
\ell>3
$$
such that
$$
\ell\mid d(d+1).
$$

**Proof.** Suppose every prime divisor of `d(d+1)` belongs to `{2,3}`. Since `d` and `d+1` are coprime, the odd one is a power of `3` or is equal to `1`.

If the even one were divisible by `3`, then the odd one, being congruent to `+1` or `-1` modulo `3`, could not be a positive power of `3`; hence the odd one would have to be `1`, giving only the small pair `{1,2}`. Apart from this small case, the even one is a power of `2` and the odd one is a power of `3`.

Thus one of the equations

$$
3^c-1=2^a, \qquad 3^c+1=2^a \qquad (D.1)
$$

must hold.

For `3^c-1=2^a`: if `c` is odd, then

$$
3^c-1=2(1+3+\cdots+3^{c-1}),
$$

and the second factor is odd. Hence it must be `1`, giving `c=1` and `2^a=2`. If `c` is even, write `c=2e`. Then

$$
3^c-1=(3^e-1)(3^e+1).
$$

Both factors are powers of `2`, and they differ by `2`. Therefore they are `2` and `4`, giving `e=1`, `c=2`, and `2^a=8`.

For `3^c+1=2^a`: if `c` is even and positive, then `3^c+1 == 2 mod 8`, impossible for a power of `2` larger than `2`. If `c` is odd, then

$$
3^c+1=4(3^{c-1}-3^{c-2}+\cdots-3+1),
$$

and the second factor is odd. Hence it must be `1`, giving `c=1` and `2^a=4`. Including the case `c=0` gives the small solution `1+1=2`.

Consequently the only possible consecutive pairs with prime divisors in `{2,3}` give

$$
d\in\{1,2,3,8\}.
$$

This is incompatible with `d >= 61`. Therefore some prime `ell > 3` divides `d(d+1)`. ∎

---

## D.3. The scaled derivative

Recall

$$
P_d(t)=M p_d(t), \qquad M=d(d+1).
$$

Then

$$
P_d'(t) =(2M-6)+2(-3M+6)t+M(d-1)t^{d-2}-Md\,t^{d-1}. \qquad (D.2)
$$

A flex is a root of `P_d'`, equivalently a root of `p_d'`.

The Newton polygon of (D.2) is formed from the points

$$
(0,v(2M-6)), \quad (1,v(2(-3M+6))), \quad (d-2,v(M(d-1))), \quad (d-1,v(Md)).
$$

The Newton-polygon theorem says that an edge of slope `lambda` and horizontal length `h` contributes exactly `h` roots, counted with multiplicity, of valuation `-lambda` in the algebraically closed field.

---

## D.4. Flex classification when `ell | d`

Assume

$$
\ell\mid d, \qquad q=v(d)>0.
$$

Then `d+1` is a unit, so

$$
v(M)=q.
$$

The coefficient valuations in (D.2) are:

| exponent | coefficient | valuation |
|---:|---|---:|
| `0` | `2M-6` | `0` |
| `1` | `2(-3M+6)` | `0` |
| `d-2` | `M(d-1)` | `q` |
| `d-1` | `-Md` | `2q` |

The equalities in the first two rows hold because `ell > 3` and `M in mathfrak m`, so

$$
2M-6\equiv -6\pmod{\mathfrak m}, \qquad 2(-3M+6)\equiv 12\pmod{\mathfrak m}.
$$

The equality in the third row holds because `d-1` is a unit. The fourth row has valuation `v(M)+v(d)=2q`.

Therefore the lower Newton polygon has three edges:

1. from `(0,0)` to `(1,0)`, of slope `0`;
2. from `(1,0)` to `(d-2,q)`, of slope `q/(d-3)`;
3. from `(d-2,q)` to `(d-1,2q)`, of slope `q`.

Thus the roots of `P_d'` consist of:

- one **integral flex**, with
  $$
  v(a)=0;
  $$
- `d-3` **medium flexes**, with
  $$
  v(a)=-\frac q{d-3};
  $$
- one **extreme flex**, with
  $$
  v(a)=-q.
  $$

The initial equation on the integral edge is

$$
-6+12\bar a=0,
$$

so an integral flex satisfies

$$
a\equiv\frac12\pmod{\mathfrak m}. \qquad (D.3)
$$

For a medium flex, put

$$
a=x^{-1}, \qquad v(x)=\frac q{d-3}.
$$

The leading terms of `x^{d-2}P_d'(x^{-1})=0` give the residual relation

$$
12x^{d-3}\equiv d
$$

at valuation `q`; the exact congruence form is obtained by retaining the higher-valuation terms.

For the extreme flex, write

$$
d=\delta\varepsilon, \qquad v(\varepsilon)=q,
$$

with `delta` a unit, and put

$$
a=u/\varepsilon.
$$

The initial equation on the extreme edge is

$$
\delta u^{d-2}(-1-\delta u)=0.
$$

Since `u` is a unit, this gives

$$
u\equiv-\delta^{-1}\pmod{\mathfrak m}. \qquad (D.4)
$$

---

## D.5. Flex classification when `ell | d+1`

Assume

$$
\ell\mid d+1, \qquad q=v(d+1)>0.
$$

Then `d` is a unit and

$$
v(M)=q.
$$

The coefficient valuations in (D.2) are:

| exponent | coefficient | valuation |
|---:|---|---:|
| `0` | `2M-6` | `0` |
| `1` | `2(-3M+6)` | `0` |
| `d-2` | `M(d-1)` | `q` |
| `d-1` | `-Md` | `q` |

The point `(d-2,q)` lies strictly above the line joining `(1,0)` and `(d-1,q)`, because that line has height

$$
\frac{q(d-3)}{d-2}<q
$$

at `x=d-2`. Therefore the lower Newton polygon has two edges:

1. from `(0,0)` to `(1,0)`, of slope `0`;
2. from `(1,0)` to `(d-1,q)`, of slope `q/(d-2)`.

Thus the roots of `P_d'` consist of:

- one **integral flex**, with
  $$
  v(a)=0;
  $$
- `d-2` **medium flexes**, with
  $$
  v(a)=-\frac q{d-2}.
  $$

There is no extreme flex in this case.

The integral residual equation is again

$$
-6+12\bar a=0,
$$

so the integral flex satisfies

$$
a\equiv\frac12\pmod{\mathfrak m}. \qquad (D.5)
$$

For a medium flex, put

$$
\eta=d+1, \qquad a=x^{-1}, \qquad v(x)=\frac q{d-2}.
$$

The leading terms of `x^{d-1}P_d'(x^{-1})=0` give the residual relation

$$
12x^{d-2}\equiv \eta
$$

at valuation `q`; the exact congruence form is obtained by retaining the higher-valuation terms.

---

## D.6. Branch exhaustion for the large-degree argument

For `d >= 61`, choose `ell > 3` dividing `d(d+1)` by Lemma D.2.

If `ell | d`, every flex belongs to exactly one of the following classes:

1. the integral branch;
2. a `d`-side medium branch;
3. the `d`-side extreme branch.

If `ell | d+1`, every flex belongs to exactly one of the following classes:

1. the integral branch;
2. a `d+1`-side medium branch.

These are the only flex branches that can occur in the large-degree analysis.
