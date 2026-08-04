import sympy as sp
x, y, z = sp.symbols("x y z")

def build_F(d):
    w_ = sp.symbols("w_")
    m = d*(d+1); E = 2-sp.Rational(6)/m; A = -3+sp.Rational(6)/m
    p = E*w_ + A*w_**2 + w_**(d-1) - w_**d
    q = sp.integrate(w_*sp.diff(p, w_), w_)
    kappa = sp.diff(p, w_).subs(w_, 1)
    a_d = -(1+kappa)/(2+kappa)
    v = x*y; t = x**2*z
    u = 1+v; gamma = 1 + a_d*v + t; w = u*gamma
    beta = sp.cancel(1 + p.subs(w_, w)/gamma)
    alpha = sp.cancel(u + q.subs(w_, w)/gamma**2)
    bn, bd = beta.as_numer_denom()
    an_, ad = alpha.as_numer_denom()
    F1 = sp.expand(sp.expand(an_)/x**2) / ad
    F2 = sp.expand(sp.expand(bn)/x) / bd
    F3 = sp.expand(x*gamma)
    return F1, F2, F3

print("== exact det over Q: d=2,3,4 ==")
for d in [2, 3, 4]:
    F1, F2, F3 = build_F(d)
    J = sp.Matrix([F1, F2, F3]).jacobian([x, y, z])
    det = sp.factor(J.det())
    print(f"d={d}: det JF_d = {det}")
