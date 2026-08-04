import sympy as sp
x, y, z = sp.symbols("x y z")
exec(open('check_keller2.py').read().split('print(')[0])
for d in [5, 6, 7]:
    F1, F2, F3 = build_F(d)
    J = sp.Matrix([F1, F2, F3]).jacobian([x, y, z])
    det = sp.factor(J.det())
    print(f"d={d}: det JF_d = {det}  (exact, over Q)")
# mod p spot, d=8..12 (checks det-1 has no support mod several primes; denominators invertible)
import random
for d in [8, 10, 12]:
    F1, F2, F3 = build_F(d)
    exprs = (F1, F2, F3)
    ok = True
    for p_ in [101, 103]:
        def red(e, p_=p_):
            tot = 0
            for (i,j,k), c in sp.Poly(sp.expand(e), x, y, z).terms():
                c = sp.Rational(c)
                tot = (tot + int(c.numerator)*pow(int(c.denominator)%p_, -1, p_)*x**i*y**j*z**k) 
            return tot
        det = sp.Poly(sp.Matrix([red(e) for e in exprs]).jacobian([x,y,z]).det(), x, y, z)
        # reduce each coefficient mod p
        terms = []
        for (i,j,k), c in sp.Poly(det, x,y,z, modulus=None).terms():
            pass
        # simpler: recompute det mod p via polynomial modular arithmetic is messy; just compare remaining support
        rem = sp.Poly(det - 1, x, y, z, modulus=p_)
        if not rem.is_zero:
            ok = False
    print(f"d={d}: det-1 == 0 (mod 101,103): {ok}")
