#!/usr/bin/env python3
"""Supplement S6: exact arithmetic certificate for the (H.44) eta^2-tail.

Text claim being certified (H.5, immediately before display (H.44)):
on the selected core branch near (D, a, r) = (-1, 1/x, -2),

    W_{-1+eta} - 1 = eta*T + eta^2*S,   T = -3 + xU,   U in O,  S in O,

i.e. every Taylor coefficient of W_{-1+eta} in eta beyond order 0 is integral
for every prime ell > 3.  This script computes the branch and the coefficients
EXACTLY (rational arithmetic, Hensel lifting shell by shell) and checks:

  (i)   G = x^3*K_{-1+eta}(1/x, r) is a polynomial with (Hensel unit)
        G_r(0, 0, -2) = 6 = 2*3; hence the lifted branch
        r(eta, x) = -2 + ... has only 2- and 3-power denominators;
  (ii)  eta^0 coefficient of the branch pullback of W_D is 1 (display (H.38));
  (iii) eta^1 coefficient T satisfies T = -3 + xU with U's coefficients
        through x^4 having denominators supported on {2, 3}
        (U(0) = 27/4 as a concrete anchor; display (H.43));
  (iv)  eta^2 coefficient S has coefficients through x^4 with denominators
        supported on {2, 3};
  (v)   self-test: every denominator encountered is nonzero mod ell for
        ell = 5, 7, 11.

Scope: integrality is certified to the displayed expansion orders (branch to
total degree 6, coefficient checks through x^4).  Together with the text
argument (only denominators ar-1 and B_D(a), each x^{-1} times a {2,3}-unit)
this covers the load-bearing step.
"""
from __future__ import annotations

import sympy as sp
from system_algebra import generic_core, a, r, D

eta, x, t = sp.symbols("eta x t")
N = 6       # branch lifted to total degree 6 in (eta, x)
XORD = 5    # coefficients of U, S checked through x^(XORD-1)


def support_ok(q) -> bool:
    """True if denominator primes of the rational q are a subset of {2,3}."""
    q = sp.Rational(q)
    return set(sp.factorint(int(q.q))) <= {2, 3}


def shell(poly, s: int):
    """Homogeneous part of total degree s in (eta, x), via the t-scaling trick."""
    sub = sp.expand(poly.subs({eta: t * eta, x: t * x}))
    return sp.expand(sub.coeff(t, s))


def truncate(poly, n=N):
    """Drop terms of total (eta, x)-degree > n."""
    sub = sp.expand(poly.subs({eta: t * eta, x: t * x}))
    out = 0
    for s in range(n + 1):
        out += sub.coeff(t, s)
    return sp.expand(out.subs(t, 1))


def main() -> None:
    core = generic_core()
    K, Z = core["K"], core["Z"]

    # (i) cleared core defining equation and the Hensel unit -----------------
    Ks = sp.together(K.subs({D: -1 + eta, a: 1 / x}))
    num, den = sp.fraction(Ks)
    assert den == x**3, "unexpected x-adic denominator in K at a = 1/x"
    G = sp.expand(num)
    Gr = sp.diff(G, r)
    assert sp.simplify(G.subs({eta: 0, x: 0, r: -2})) == 0, "(-2) not a root at origin"
    u0 = sp.simplify(Gr.subs({eta: 0, x: 0, r: -2}))
    assert u0 == 6, "Hensel derivative is expected to be 6 = 2*3"

    # exact branch lift: shell s contributes Delta_s = -(shell s of G(r_s))/u0
    r_ser = sp.Integer(-2)
    for s in range(1, N + 1):
        res_shell = shell(G.subs(r, r_ser), s)
        r_ser = sp.expand(r_ser - res_shell / u0)
    # every branch coefficient has {2,3}-denominator (Hensel unit 6)
    rpoly = sp.Poly(sp.expand(r_ser + 2), eta, x)
    assert all(support_ok(c) for c in rpoly.coeffs()), "branch left {2,3}-denominators"
    # lift is genuinely solving G = 0 through degree N
    assert truncate(G.subs(r, r_ser)) == 0, "residual at branch lift"

    # (ii)-(iv) pullback of W_D = r*Z_D --------------------------------------
    W = sp.cancel(r * Z)
    nw, dw = sp.fraction(sp.together(W))
    # denominators are 2*(a*r-1)*B_D(a): each factor is x^{-1} * {2,3}-unit
    NW = sp.expand(nw.subs({D: -1 + eta, a: 1 / x, r: r_ser}) * x**2)   # x^{-2} cleared
    sp.Poly(NW, eta, x)                                                  # raises if not polynomial
    DWn = sp.together(dw.subs({D: -1 + eta, a: 1 / x, r: r_ser}) * x**2)
    dn = sp.Poly(sp.expand(DWn), eta, x)          # must be a polynomial in (eta, x)
    dn = sp.expand(DWn)
    U0 = sp.simplify(dn.subs({eta: 0, x: 0}))
    assert support_ok(U0) and U0 != 0, "denominator unit not a {2,3}-unit at origin"
    inv = sp.Integer(0)
    delta = sp.expand(dn - U0)
    # geometric inversion of U0 + delta truncated to total degree N;
    # W_sub = NW/dn since nw_sub = NW/x^2 and dw_sub = dn/x^2 (x^2 cancels)
    term = sp.Integer(1)
    for _ in range(N + 1):
        inv += term
        term = sp.expand(-term * delta / U0)
    W_ser = truncate(NW * inv / U0)

    w0 = sp.expand(W_ser.coeff(eta, 0))
    assert sp.expand(w0 - 1) == 0, "W_{-1} != 1 through x^N (H.38)"

    T = sp.expand(W_ser.coeff(eta, 1))
    assert sp.simplify(T.subs(x, 0)) == -3, "constant of eta^1 coefficient is not -3"
    U = sp.Poly(sp.expand((T + 3) / x), x)
    print("U(x) through x^4:", [sp.simplify(c) for c in [U.nth(k) for k in range(XORD)]])
    assert all(support_ok(c) for c in U.all_coeffs()), "U coefficient left {2,3}-denominators"
    assert support_ok(U.nth(0)) and U.nth(0) == sp.Rational(27, 4), "U(0) anchor changed"

    S = sp.expand(W_ser.coeff(eta, 2))
    Sco = [sp.simplify(S.coeff(x, k)) for k in range(XORD)]
    print("S(x) coefficients x^0..x^4:", Sco)
    assert all(support_ok(c) for c in Sco if c != 0), "S coefficient left {2,3}-denominators"

    # (v) self-test: denominators are ell-units for ell = 5, 7, 11 ------------
    dens = {sp.Rational(c).q for c in list(rpoly.coeffs()) + list(U.all_coeffs()) + Sco if c != 0}
    for ell in (5, 7, 11):
        assert all(d % ell != 0 for d in dens), f"denominator visible mod {ell}"
    print(f"denominator primes encountered: {sorted({p for d in dens for p in sp.factorint(d)})}; "
          f"ell-integral for ell = 5, 7, 11 (and every ell > 3)")

    print("ETA2_INTEGRALITY_VERIFY_PASS")


if __name__ == "__main__":
    main()
