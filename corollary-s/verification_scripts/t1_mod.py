import sympy as sp, time, sys
w, t1, t2 = sp.symbols("w t1 t2")
MOD = 1009
def p_seed(d):
    m = d*(d+1); E = 2-sp.Rational(6)/m; A = -3+sp.Rational(6)/m
    return E*w + A*w**2 + w**(d-1) - w**d
def certify_mod(d):
    K = d*(d+1)*sp.ilcm(*range(1, d+3))   # clears p and R denominators uniformly
    pI = sp.expand(K*p_seed(d)); RI = sp.expand(K*sp.integrate(p_seed(d), w))
    pId = sp.diff(pI, w)
    A12 = sp.div(sp.Poly(sp.expand(pI.subs(w,t1)-pI.subs(w,t2)), t1,t2, modulus=MOD), sp.Poly(t1-t2,t1,t2, modulus=MOD))[0]
    num = sp.expand(RI.subs(w,t2) - RI.subs(w,t1) - pI.subs(w,t1)*(t2-t1))
    B12 = sp.div(sp.Poly(num, t1,t2, modulus=MOD), sp.Poly((t2-t1)**2, t1,t2, modulus=MOD))[0]
    t0=time.time()
    E = A12.resultant(B12); el=time.time()-t0
    Ep = sp.Poly(sp.expand(E.as_expr()), t2, modulus=MOD)
    dp = sp.Poly(pId.subs(w,t2), t2, modulus=MOD)
    cof, rem = sp.div(Ep, dp)
    rem0 = (rem==0)
    sqf = (sp.gcd(cof, cof.diff(t2))==1) if rem0 else None
    g = sp.gcd(cof, dp) if rem0 else None
    print(f'd={d} MOD {MOD}: deg E={Ep.degree()} (exp {(d-1)**2}); pI\'|E: {rem0}; deg Cof={cof.degree() if rem0 else "?"} (exp {(d-1)*(d-2)}); Cof sqfree: {sqf}; gcd(Cof,pI\')deg={g.degree() if rem0 else "?"} [{el:.0f}s]', flush=True)
for d in [int(a) for a in sys.argv[1:]] or [9, 11]:
    certify_mod(d)
