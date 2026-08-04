import sympy as sp, os
w, x, y, z = sp.symbols("w x y z")
_here = os.path.dirname(os.path.abspath(__file__))
exec(open(os.path.join(_here, 'check_keller2.py')).read().split('print(')[0])

def simple_root_degree(f, w):
    dec = sp.sqf_list(sp.Poly(f, w))
    total = 0
    for fac, e in dec[1]:
        if e == 1:
            total += sp.Poly(fac, w).degree()
    return total

# exact no-solution proof for d=2 missed point via groebner = [1]
F1,F2,F3 = build_F(2)
T = [(F1 - sp.Rational(1,27)), (F2 - sp.Rational(1,3)), (F3 - 1)]
G = sp.groebner(T, x, y, z)
print("d=2 missed point: groebner =", [str(g)[:60] for g in G.polys])

# d=3 missed curve
d=3; m=d*(d+1); E=2-sp.Rational(6)/m; A=-3+sp.Rational(6)/m
pw3 = E*w + A*w**2 + w**(d-1) - w**d
R3 = sp.integrate(pw3, w)
for C in [1, -2, 5]:
    Av, Bv, Cv = sp.Rational(-1, C**2), sp.Rational(-1, C), C
    P, Q = Bv*Cv, Cv**2*Av
    f = R3 - P*w + Q
    srd = simple_root_degree(f, w)
    print(f"d=3, C={C}: f_T factor = {sp.factor(f)}; simple roots = {srd} -> {'MISSED' if srd==0 else 'hit'}")
# exact no-solution for d=3 missed point
F1,F2,F3 = build_F(3)
T3 = [(F1 + 1), (F2 + 1), (F3 - 1)]
G3 = sp.groebner(T3, x, y, z)
print("d=3 missed point (-1,-1,1): groebner =", [str(g)[:60] for g in G3.polys])
