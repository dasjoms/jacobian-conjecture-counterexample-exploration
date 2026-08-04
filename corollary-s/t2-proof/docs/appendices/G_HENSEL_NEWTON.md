# Appendix G. Hensel and Newton estimates

This appendix records the local lifting principle used in the selected medium branches. The later local estimates apply this lemma to scaled versions of the core equation.

Let `K` be a complete nonarchimedean field with valuation `v`, valuation ring `O`, and maximal ideal `mathfrak m`.

---

## G.1. Hensel correction with an explicit ideal

**Lemma G.1.** Let `I` be a nonzero ideal of `O` with `I subset mathfrak m`. Let
$$
G(T)\in O[T]
$$
and let `r_0 in O`. Suppose
$$
G(r_0)\in I, \qquad G'(r_0)\in O^\times. \qquad (G.1)
$$
Then there exists a unique root `r` of `G` in the residue class
$$
r_0+I. \qquad (G.2)
$$
In particular,
$$
r-r_0\in I. \qquad (G.3)
$$

**Proof.** The derivative condition says that the image of `r_0` is a simple root of the reduction of `G` modulo `mathfrak m`. Hensel's lemma gives a unique root `r` with

$$
r\equiv r_0\pmod{\mathfrak m}.
$$

It remains to prove the sharper congruence modulo `I`. Since `r-r_0 in mathfrak m` and `G` has integral coefficients, Taylor expansion gives

$$
0=G(r)=G(r_0)+(r-r_0)U,
$$

where

$$
U=G'(r_0)+(r-r_0)V
$$

for some `V in O`. Because `G'(r_0)` is a unit and `(r-r_0)V in mathfrak m`, the element `U` is a unit. Hence

$$
r-r_0=-\frac{G(r_0)}{U}\in I.
$$

Uniqueness in the Hensel residue class gives uniqueness in the smaller class `r_0+I`. ∎

---

## G.2. Valuation form

A frequently used special case is obtained by taking

$$
I=\{x\in O:v(x)\ge \alpha\}
$$

for some positive value `alpha` in the value group. Then Lemma G.1 says:

If

$$
v(G(r_0))\ge\alpha, \qquad v(G'(r_0))=0,
$$

then the lifted root satisfies

$$
v(r-r_0)\ge\alpha. \qquad (G.4)
$$

This is the form used to turn exact residual identities for the scaled core into estimates for the selected root `r`.

---

## G.3. Propagating estimates through regular functions

The local lift arguments also use the following elementary consequence of Taylor expansion.

**Lemma G.2.** Let `F(T)` be a rational function that is regular on the ball `r_0+I`, and suppose
$$
F'(T)\in J
$$
throughout that ball, where `J` is an ideal of `O`. If
$$
r-r_0\in I,
$$
then
$$
F(r)-F(r_0)\in IJ+I^2. \qquad (G.5)
$$

**Proof.** Since `F` is regular on the ball, Taylor expansion gives

$$
F(r)-F(r_0)=(r-r_0)F'(r_0)+(r-r_0)^2W
$$

with `W in O` after clearing the unit denominator on the ball. The first term lies in `IJ`, and the second lies in `I^2`. ∎

The local appendices identify the relevant scaled polynomial, approximate root, residual ideal, unit derivative, and regularity bounds before invoking these lemmas.
