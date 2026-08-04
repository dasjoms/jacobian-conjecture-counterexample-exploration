import sympy as sp, random, os
import importlib.util
_ck2_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_keller2.py')
spec = importlib.util.spec_from_file_location('ck2', _ck2_path); ck2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(ck2)
x,y,z,w = sp.symbols('x y z w')
random.seed(42)
def p_seed(d):
    m = d*(d+1); E = 2-sp.Rational(6)/m; A = -3+sp.Rational(6)/m
    return sp.expand(E*w + A*w**2 + w**(d-1) - w**d)
def roundtrip(d, trials=6):
    F1,F2,F3 = ck2.build_F(d)
    pd = p_seed(d); R = sp.integrate(pd, w)
    kappa = sp.diff(pd, w).subs(w,1); a_d = -(1+kappa)/(2+kappa)
    done=0
    for tr in range(trials):
        pt = {x: sp.Rational(random.randint(1,4), random.randint(1,3)),
              y: sp.Rational(random.randint(-4,4), random.randint(1,3)),
              z: sp.Rational(random.randint(-4,4), random.randint(1,3))}
        A = sp.simplify(F1.subs(pt)); B = sp.simplify(F2.subs(pt)); C = sp.simplify(F3.subs(pt))
        if C==0 or A==0: continue
        P, Q = B*C, C**2*A
        fT = R - P*w + Q
        assert sp.degree(fT, w) == d+1 and fT != 0
        wstar = sp.expand((1+x*y)*(1+a_d*x*y+x**2*z)).subs(pt)
        gam = -sp.diff(fT,w).subs(w,wstar)
        assert sp.simplify(fT.subs(w,wstar))==0, 'prescribed point is not a root'
        assert gam != 0, 'root not simple at prescribed point'
        xx = sp.simplify(C/gam); uu = sp.simplify(wstar/gam)
        yy = sp.simplify((uu-1)/xx); zz = sp.simplify((gam-1-a_d*(uu-1))/xx**2)
        assert sp.simplify(xx-pt[x])==0 and sp.simplify(yy-pt[y])==0 and sp.simplify(zz-pt[z])==0, 'roundtrip mismatch'
        sq = sp.sqf_list(sp.Poly(fT, w))[1]
        nsimple = sum(sp.degree(f,w) for f,e in sq if e==1)
        done+=1
        print(f'  d={d} t{tr}: C={C}, A={A}: root+simple+roundtrip OK; simple-part degree {nsimple}/{d+1}')
    print(f'd={d}: {done} successful exact roundtrips through the fiber-bijection formulas')
roundtrip(6)
roundtrip(12)
