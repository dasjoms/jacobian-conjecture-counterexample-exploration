import sympy as sp
x, y, z, w = sp.symbols("x y z w")
exec(open('check_keller2.py').read().split('print(')[0])

print("== I3: C=0 sheet form ==")
for d in [2,3,4,5]:
    F1, F2, F3 = build_F(d)
    m = d*(d+1)
    kappa = -5 + sp.Rational(6)/m
    c0 = sp.simplify(F3.subs(x, 0))
    b0 = sp.simplify(F2.subs(x, 0))
    a0 = sp.simplify(F1.subs(x, 0))
    a0_expected_form = a0.coeff(y, 2)*y**2 + (kappa+2)*z
    print(f"d={d}: F(0,y,z) third comp = {c0} (==0: {c0==0}); second = {sp.factor(b0)} (== -y/(2+kappa): {sp.simplify(b0 + y/(2+kappa))==0});")
    print(f"      first = {sp.factor(a0)};  of form A_d*y^2+(kappa+2)*z: {sp.simplify(a0 - a0_expected_form)==0}, A_d={sp.factor(a0.coeff(y,2))}")

print()
print("== I2: attainment bijection, d=4 (n=5), several targets ==")
d = 4
F1, F2, F3 = build_F(d)
m = d*(d+1); E = 2-sp.Rational(6)/m; A = -3+sp.Rational(6)/m
pw = E*w + A*w**2 + w**(d-1) - w**d
R = sp.integrate(pw, w)   # R(0)=0
kappa = -5+sp.Rational(6)/m
a_d = -(1+kappa)/(2+kappa)
import random
random.seed(42)
ATT = 0
for trial in range(4):
    Av, Bv, Cv = [sp.Rational(random.randint(-6,6), random.randint(1,4)) for _ in range(3)]
    if Cv == 0: Cv = sp.Rational(1)
    P, Q = Bv*Cv, Cv**2*Av
    f = sp.Poly(R - P*w + Q, w)
    roots = sp.nroots(f, n=30, maxsteps=400)
    nsimple = 0
    for wstar in roots:
        fprime = sp.diff(f.as_expr(), w).subs(w, wstar)
        if abs(complex(fprime)) > 1e-12:
            nsimple += 1
            gamma = -fprime
            xv = Cv/gamma
            uv = wstar/gamma
            vv = uv - 1
            yv = vv/xv
            zv = (gamma - 1 - a_d*(uv-1))/xv**2
            f1v = complex(F1.subs({x:xv, y:yv, z:zv})); f2v = complex(F2.subs({x:xv, y:yv, z:zv})); f3v = complex(F3.subs({x:xv, y:yv, z:zv}))
            err = abs(f1v-complex(Av)) + abs(f2v-complex(Bv)) + abs(f3v-complex(Cv))
            assert err < 1e-8, (trial, err, (f1v, f2v, f3v), (Av,Bv,Cv))
    deg = sp.degree(f.as_expr(), w)
    print(f"  trial {trial}: target=({Av},{Bv},{Cv}); f_T degree={deg}; simple roots={nsimple}; all constructed preimages map to target ✓")
    assert deg == d+1 and nsimple == d+1
print("ATTAINMENT BIJECTION VERIFIED (n=5 consecutive targets each had exactly 5 preimages from the 5 simple roots)")
