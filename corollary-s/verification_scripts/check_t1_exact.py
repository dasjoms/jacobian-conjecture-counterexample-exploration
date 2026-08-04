import sympy as sp, time, sys
w, x, t1, t2 = sp.symbols("w x t1 t2")

def p_compact(d):
    m = d*(d+1); E = 2-sp.Rational(6)/m; A = -3+sp.Rational(6)/m
    return sp.Poly(E*w + A*w**2 + w**(d-1) - w**d, w)

# 0) Instance: the seed p_d used below IS the package instance p_d(t) = E t + A t^2 + t^(d-1) - t^d
#    (identity with system_algebra.p_expr verified in generic_I1.py / check_t2_conventions.py).
#    (An auxiliary 'double-root at 1' convention seen elsewhere in the repo ecosystem is a
#     different polynomial used for other bookkeeping; it is NOT the object certified here.)

def divided(a, b, f):
    return sp.div(sp.Poly(f.subs(w,a)-f.subs(w,b), a, b), sp.Poly(a-b, a, b))[0].as_expr()
def second_dd(a, b, R, p):
    num = R.subs(w,b) - R.subs(w,a) - p.subs(w,a)*(b-a)
    return sp.div(sp.Poly(num, a, b), sp.Poly((b-a)**2, a, b))[0].as_expr()

def certify_exact(d):
    p = p_compact(d).as_expr(); R = sp.integrate(p, w)
    A12 = divided(t1, t2, p); B12 = second_dd(t1, t2, R, sp.Poly(p,w))
    t0=time.time()
    Ep = sp.Poly(sp.resultant(A12, B12, t1), t2, domain=sp.QQ)
    el=time.time()-t0
    dp1 = sp.Poly(sp.diff(p, w).subs(w, t2), t2, domain=sp.QQ)
    cof, rem = sp.div(Ep, dp1); assert rem.is_zero
    lead, facs = sp.factor_list(cof.as_expr())
    sqfree = all(e == 1 for f, e in facs)
    g = sp.gcd(cof, dp1)
    print(f'  d={d} EXACT: deg E={Ep.degree()} = (d-1)^2={(d-1)**2}; deg Cof={cof.degree()} = (d-1)(d-2)={(d-1)*(d-2)}; '
          f'Cof squarefree: {sqfree}; factors: {[(sp.Poly(f,t2).degree(),e) for f,e in facs]}; gcd(Cof,p\')deg={sp.Poly(g.as_expr(),t2).degree()}  [{el:.0f}s]', flush=True)

MOD=1009
def certify_mod(d):
    p = p_compact(d).as_expr(); R = sp.integrate(p, w)
    P1 = sp.Poly(p,w); 
    def dd_mod(a,b,f):
        return sp.quo(sp.Poly(f.subs(w,a)-f.subs(w,b),a,b,modulus=MOD), sp.Poly(a-b,a,b,modulus=MOD)).as_expr()
    A12 = dd_mod(t1,t2,p)
    num = R.subs(w,t2) - R.subs(w,t1) - p.subs(w,t1)*(t2-t1)
    B12 = sp.quo(sp.Poly(sp.Poly(num,t1,t2).as_expr(),t1,t2,modulus=MOD), sp.Poly((t2-t1)**2,t1,t2,modulus=MOD)).as_expr()
    t0=time.time()
    E = sp.Poly(sp.resultant(A12, B12, t1, modulus=MOD), t2, modulus=MOD)
    el=time.time()-t0
    dp = sp.Poly(sp.diff(p,w).subs(w,t2), t2, modulus=MOD)
    cof, rem = sp.div(E, dp); assert rem==0
    sqf = sp.gcd(cof, cof.diff(t2)) == 1
    g = sp.gcd(cof, dp)
    print(f'  d={d} MOD {MOD}: deg E={E.degree()}; deg Cof={cof.degree()}; Cof squarefree: {sqf}; gcd(Cof,p\')deg={sp.Poly(g.as_expr(),t2).degree()}  [{el:.0f}s]', flush=True)

which = sys.argv[1] if len(sys.argv)>1 else '5'
if which=='exact': 
    for d in [5,7]: certify_exact(d)
elif which=='exactbig':
    for d in [9,11]: certify_exact(d)
else:
    for d in [9,11]: certify_mod(d)
