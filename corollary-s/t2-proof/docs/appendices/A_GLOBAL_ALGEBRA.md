# Appendix A. Global algebra and the quadratic core

This appendix records the algebraic identities used to reduce T2 to a flex equation, a quadratic core equation, and a solved-power equation. All identities are identities of rational functions over `Q` before specialization to a particular integer `d >= 4`.

---

## A.1. The flex equation

Write

$$
p_d(t)=Et+At^2+t^{d-1}-t^d, \qquad E=2-\frac6{d(d+1)}, \qquad A=-3+\frac6{d(d+1)}.
$$

Then

$$
p_d'(t)=E+2At+t^{d-2}((d-1)-dt).
$$

For a point `a`, define

$$
L=(d-1)-da, \qquad C=E+2Aa+a^{d-2}L.
$$

Therefore

$$
C=p_d'(a). \qquad (A.1)
$$

Thus the flex condition `p_d'(a)=0` is exactly `C=0`.

---

## A.2. Divided-difference identities

Assume temporarily that `a != 0` and `r != 1`, and put `b=ar`. Define

$$
H_j=1+r+\cdots+r^j.
$$

Then

$$
\frac{p_d(ar)-p_d(a)}{a(r-1)} =E+Aa(r+1)+a^{d-2}(H_{d-2}-aH_{d-1}). \qquad (A.2)
$$

Indeed, the four terms of `p_d` give respectively

$$
E, \qquad Aa(r+1), \qquad a^{d-2}H_{d-2}, \qquad -a^{d-1}H_{d-1}.
$$

Let

$$
S=H_{d-2}-aH_{d-1}.
$$

Using (A.1) and (A.2), one obtains the polynomial identity

$$
L\frac{p_d(ar)-p_d(a)}{a(r-1)}-CS = EL+Aa(r+1)L-(E+2Aa)S. \qquad (A.3)
$$

This motivates the definition

$$
Q_1=EL+Aa(r+1)L-(E+2Aa)(H_{d-2}-aH_{d-1}). \qquad (A.4)
$$

Hence

$$
Q_1 = L\frac{p_d(ar)-p_d(a)}{a(r-1)} -C(H_{d-2}-aH_{d-1}). \qquad (A.5)
$$

For the antiderivative equation, define for `k >= 1`

$$
T_k=\frac{r^{k+1}-(k+1)r+k}{(k+1)(r-1)^2}. \qquad (A.6)
$$

The numerator has a double zero at `r=1`, so `T_k` is a polynomial in `r`.

A direct monomial calculation gives

$$
\frac{\Phi_d(ar)-\Phi_d(a)-a(r-1)p_d(a)}{a^2(r-1)^2} =\frac E2+AaT_2+a^{d-2}(T_{d-1}-aT_d). \qquad (A.7)
$$

Indeed:

- the term `Et` contributes `E/2`;
- the term `At^2` contributes `AaT_2`;
- the term `t^{d-1}` contributes `a^{d-2}T_{d-1}`;
- the term `-t^d` contributes `-a^{d-1}T_d`.

Using `C=E+2Aa+a^{d-2}L`, one obtains

$$
L\frac{\Phi_d(ar)-\Phi_d(a)-a(r-1)p_d(a)}{a^2(r-1)^2} -C(T_{d-1}-aT_d)
$$

$$
= L\left(\frac E2+AaT_2\right)-(E+2Aa)(T_{d-1}-aT_d). \qquad (A.8)
$$

Define

$$
Q_2=L\left(\frac E2+AaT_2\right)-(E+2Aa)(T_{d-1}-aT_d). \qquad (A.9)
$$

Then

$$
Q_2 = L\frac{\Phi_d(ar)-\Phi_d(a)-a(r-1)p_d(a)}{a^2(r-1)^2} -C(T_{d-1}-aT_d). \qquad (A.10)
$$

Consequently, at any T2 point satisfying the boundary conditions `a != 0` and `r != 1`, the three equations

$$
C=Q_1=Q_2=0 \qquad (A.11)
$$

hold.

---

## A.3. Introducing the solved power

The expressions `Q_1` and `Q_2` contain the high power `r^d`. To isolate it, introduce a new variable

$$
z=r^d.
$$

For the universal coefficient formulas below, use a formal parameter `D`. This parameter records the coefficients of the rational formulas before specialization. For the actual polynomial of degree `d`, one substitutes `D=d`. The exponent in the original T2 problem remains the fixed integer `d`; no analytic variation of the exponent is being made.

With `z=r^D`, the relevant finite sums are written rationally as

$$
H_{D-2}=\frac{z-r}{r(r-1)}, \qquad H_{D-1}=\frac{z-1}{r-1}, \qquad (A.12)
$$

and

$$
T_{D-1}=\frac{z-Dr+D-1}{D(r-1)^2}, \qquad T_D=\frac{rz-(D+1)r+D}{(D+1)(r-1)^2}. \qquad (A.13)
$$

Substitute (A.12) and (A.13) into the universal versions of `Q_1,Q_2`, clear their displayed denominators, and eliminate `z`.

The resultant factorization is

$$
\operatorname{Res}_z(Q_1,Q_2) = -2(D-1)(r-1)^2B_D(a)K_D(a,r), \qquad (A.14)
$$

where

$$
B_D(a)=3D^2a-D^2+3Da-D-6a+3. \qquad (A.15)
$$

For the integer degree `d`, substituting `D=d` gives

$$
B_d(a)=3d^2a-d^2+3da-d-6a+3
$$

and

$$
\operatorname{Res}_z(Q_1,Q_2) = -2(d-1)(r-1)^2B_d(a)K_d(a,r). \qquad (A.16)
$$

---

## A.4. The quadratic core

The core is quadratic in `r`:

$$
K_D(a,r)=A_K(D,a)r^2+B_K(D,a)r+C_K(D,a). \qquad (A.17)
$$

*Normalization remark.* Specializing `K_D` at `D=d` recovers the quadratic obtained by eliminating `z` from the degree-`d` system only up to a nonzero rational scalar (the factor depends on `d` and on how the degree-`d` numerators are normalized — e.g. `4` at `d ∈ {4,7}` and `36` at `d ∈ {5,6}` in one standard normalization). Since the scalar is a nonzero constant, the zero locus — and hence the reduction used throughout — is identical in either normalization.

The coefficients are

$$
A_K(D,a)=D a^2(D-2)(D+2)(Da-D+1), \qquad (A.18)
$$

$$
B_K(D,a)=a(Da-D+1)(2D^3a-2D^3-D^2-8Da+10D+6), \qquad (A.19)
$$

and

$$
\begin{aligned} C_K(D,a)={}&-2D^4a^2+3D^4a-D^4-D^3a+8D^2a^2-17D^2a \\ &+6D^2+2Da-D+12a-6. \end{aligned} \qquad (A.20)
$$

For the actual degree `d`, write

$$
K_d(a,r)=K_D(a,r)\big|_{D=d}. \qquad (A.21)
$$

---

## A.5. The solved-power rational function

Solving the cleared `Q_1=0` equation for `z` gives

$$
z=Z_D(a,r)=\frac{N_Z(D,a,r)}{D_Z(D,a,r)}. \qquad (A.22)
$$

The denominator is

$$
D_Z(D,a,r)=2(ar-1)B_D(a). \qquad (A.23)
$$

The numerator has the form

$$
N_Z(D,a,r)=r\,\mathcal N_Z(D,a,r), \qquad (A.24)
$$

where

$$
\begin{aligned} \mathcal N_Z(D,a,r)={}&3D^3a^2r^2-3D^3a^2-3D^3ar^2-2D^3ar+5D^3a+2D^3r-2D^3 \\ &+3D^2a^2r^2+3D^2a^2-2D^2ar-6D^2a+2D^2 \\ &-6Da^2r^2+12Da^2+9Dar^2+6Dar-23Da-8Dr+10D \\ &-12a^2-6ar^2+24a+6r-12. \end{aligned} \qquad (A.25)
$$

Thus, after specializing `D=d`, every point satisfying `Q_1=0` and avoiding the denominator components satisfies

$$
r^d=Z_d(a,r)=\frac{N_Z(d,a,r)}{2(ar-1)B_d(a)}. \qquad (A.26)
$$

---

## A.6. Consequence for T2 points

Let `(a,b)` be a T2 point, put `b=ar`, and assume the component exclusions of Appendix B. Then `a != 0`, `r != 0`, `r != 1`, `ar != 1`, and `B_d(a) != 0`.

From (A.11), the point satisfies `C=Q_1=Q_2=0`. Since the excluded factors in the resultant identity (A.16) are nonzero, (A.16) gives

$$
K_d(a,r)=0. \qquad (A.27)
$$

Since `ar-1` and `B_d(a)` are nonzero, the denominator of `Z_d` in (A.26) is nonzero. Therefore `Q_1=0` gives the solved-power equation

$$
r^d=Z_d(a,r). \qquad (A.28)
$$

Hence every T2 point surviving the boundary exclusions satisfies

$$
C=0, \qquad K_d(a,r)=0, \qquad r^d=Z_d(a,r). \qquad (A.29)
$$

These are the global equations used in the finite and valuation parts of the proof.

---

## A.7. Exact verification

The included algebra module

```text
scripts/system_algebra.py
```

reconstructs the divided-difference equations from the definitions of `p_d` and `Phi_d` and derives the universal core and solved-power expressions used by the finite and local verifiers. The mathematical identities encoded there are exactly (A.5), (A.10), (A.14), and (A.22)--(A.25).
