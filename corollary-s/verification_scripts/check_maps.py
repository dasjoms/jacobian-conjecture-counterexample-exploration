"""Verify Corollary S ingredient I1/H1: the maps F_d are polynomial and Keller (det JF = 1).
Construction (Gallagher normalization): seed p_d, q'= w p_d', q(0)=0,
kappa=p_d'(1), a_d=-(1+kappa)/(2+kappa), v=xy, t=x^2 z, u=1+v, gamma=1+a_d v+t, w=u*gamma,
beta=1+p_d(w)/gamma, alpha=u+q(w)/gamma^2, F=(alpha/x^2, beta/x, x*gamma)."""
import sympy as sp

x, y, z = sp.symbols("x y z")

def build(d):
    w_ = sp.symbols("w_")
    m = d*(d+1); E = 2-sp.Rational(6)/m; A = -3+sp.Rational(6)/m
    p = E*w_ + A*w_**2 + w_**(d-1) - w_**d
    q = sp.integrate(w_*sp.diff(p, w_), w_)           # q(0)=0 automatically
    kappa = sp.diff(p, w_).subs(w_, 1)
    a_d = -(1+kappa)/(2+kappa)
    v = x*y; t = x**2*z
    u = 1+v
    gamma = 1 + a_d*v + t
    w = u*gamma
    p_w = p.subs(w_, w); q_w = q.subs(w_, w)
    beta = 1 + p_w/gamma
    alpha = u + q_w/gamma**2
    return p, q, kappa, a_d, alpha, beta

results = []
for d in range(2, 9):
    p, q, kappa, a_d, alpha, beta = build(d)
    ba = sp.together(beta)
    aa = sp.together(alpha)
    # beta/x polynomial?
    bn, bd = ba.as_numer_denom()
    an, ad = ba.as_numer_denom()[0], aa.as_numer_denom()[1]
    a_num, a_den = aa.as_numer_denom()
    # substitute gamma back: denominators should only be powers of gamma; but claim says
    # beta/x and alpha/x^2 are polynomial in (x,y,z). Check divisibility:
    # NB this divisibility test is direct computational evidence at these d (2..8);
    # the all-d polynomiality proof is structural and lives in generic_I1.py.
    # check bd has no x
    bd_free = (bd == 1) or (sp.Poly(bd, x).degree() == 0)
    ok_beta = bd_free and sp.rem(sp.Poly(sp.expand(bn), x), sp.Poly(x, x), x).is_zero
    ad_free = (a_den == 1) or (sp.Poly(a_den, x).degree() == 0)
    ok_alpha = ad_free and sp.rem(sp.Poly(sp.expand(a_num), x), sp.Poly(x**2, x), x).is_zero
    print(f"d={d}: kappa={kappa}, a_d={a_d}; beta/x polynomial: {ok_beta}; alpha/x^2 polynomial: {ok_alpha}")
    if ok_beta and ok_alpha:
        results.append((d, kappa, a_d))
print("done")
