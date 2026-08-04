import sympy as sp
D, a, r, x = sp.symbols('D a r x')
AK = D*a**2*(D-2)*(D+2)*(D*a-D+1)
BK = a*(D*a-D+1)*(2*D**3*a-2*D**3-D**2-8*D*a+10*D+6)
CK = (-2*D**4*a**2+3*D**4*a-D**4-D**3*a+8*D**2*a**2-17*D**2*a
      +6*D**2+2*D*a-D+12*a-6)
K = AK*r**2 + BK*r + CK
G = x*K.subs(a, 1/x)
r0 = -2 + x + 2*D/x
Hdisp = (4*D**5*x-4*D**5-4*D**4*x**2-2*D**3*x**3+6*D**3*x**2-16*D**3*x+16*D**3
         +2*D**2*x**4+4*D**2*x**3+12*D**2*x**2+D*x**5-3*D*x**4+12*D*x**3
         -28*D*x**2+x**5-8*x**4)
print('(H.8)/(H.9) identity:', sp.expand(sp.expand(G.subs(r, r0))*x**4 + D*Hdisp)==0)
NZ = r*(3*D**3*a**2*r**2-3*D**3*a**2-3*D**3*a*r**2-2*D**3*a*r+5*D**3*a+2*D**3*r-2*D**3
        +3*D**2*a**2*r**2+3*D**2*a**2-2*D**2*a*r-6*D**2*a+2*D**2
        -6*D*a**2*r**2+12*D*a**2+9*D*a*r**2+6*D*a*r-23*D*a-8*D*r+10*D
        -12*a**2-6*a*r**2+24*a+6*r-12)
BD = 3*D**2*a-D**2+3*D*a-D-6*a+3
Z = NZ/(2*(a*r-1)*BD)
Jdisp = (24*D**5*x-24*D**5+28*D**4*x**3-100*D**4*x**2+72*D**4*x-24*D**4
         +10*D**3*x**5-62*D**3*x**4+130*D**3*x**3-130*D**3*x**2+48*D**3
         +D**2*x**7-9*D**2*x**6+29*D**2*x**5-65*D**2*x**4+54*D**2*x**3+162*D**2*x**2-96*D**2*x
         -3*D*x**6-2*D*x**5+93*D*x**4-204*D*x**3+60*D*x**2
         -x**7+12*x**6-33*x**5+30*x**4)
Za = Z.subs(a, 1/x).subs(r, r0)
rhs = -D*Jdisp/(4*x**2*(x-D)*(D**2*x-3*D**2+D*x-3*D-3*x+6))
print('(H.15)/(H.16) identity:', sp.expand(sp.together(Za - (1-3*D) - rhs).as_numer_denom()[0])==0, flush=True)

def kappa2_unit_check(DMAX=200):
    """gcd(kappa2, C_d^raw) = 1 for d = 4..DMAX, plus the closed-form root check."""
    aa = sp.Symbol('a')
    bad = []
    for d_ in range(4, DMAX+1):
        mm = d_*(d_+1); EE = 2-sp.Rational(6)/mm; AA = -3+sp.Rational(6)/mm
        Craw = EE + 2*AA*aa + aa**(d_-2)*((d_-1)-d_*aa)
        k2 = d_*aa**2*(d_-2)*(d_+2)*(d_*(aa-1)+1)
        if sp.degree(sp.gcd(Craw, k2, aa), aa) > 0: bad.append(d_)
    print(f'gcd(kappa_2, C_raw)=1 for all d=4..{DMAX}:', bad==[])
    DD = sp.Symbol('D')
    mm = DD*(DD+1); EE = 2-6/mm; AA = -3+6/mm
    val = sp.factor(sp.together(EE + 2*AA*(DD-1)/DD))
    print('C_raw((d-1)/d) =', val, '; numerator 2D^3-D^2-6D+6 nonzero for all integers d>=2:',
          all(sp.together(val).subs(DD,kk)!=0 for kk in range(2,60)))
kappa2_unit_check()
