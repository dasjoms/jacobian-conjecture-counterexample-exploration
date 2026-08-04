#!/usr/bin/env python3
"""Independent formal-x experiments for the infinite-branch claims.

For a fixed exponent n, impose the *exact* flex equation at a=1/x.
It determines m=D(D+1) exactly.  We then inspect coefficient x-orders
of partner polynomials and series of the selected quadratic-core root.
This is experimentation/evidence, not a substitute for a uniform proof.
Runtime grows quickly with n (minutes for the full default list); pass
--nmax N to run only the cases with n <= N for a quicker smoke.
"""
import sys
from pathlib import Path
import sympy as s
sys.path.insert(0, str(Path(__file__).parent))
from system_algebra import generic_core, D, a, r
x,y=s.symbols('x y')
core=generic_core(); K=core['K']; Z=core['Z']

def xord(expr):
    expr=s.cancel(expr)
    num,den=s.together(expr).as_numer_denom()
    pn=s.Poly(s.expand(num),x); pd=s.Poly(s.expand(den),x)
    return min(e[0] for e,c in pn.terms() if c)-min(e[0] for e,c in pd.terms() if c)

def flex_m(n):
    # x^(n-1) P'_n(1/x)=m*A+B, hence m=-B/A exactly
    A=2*x**(n-1)-6*x**(n-2)+(n-1)*x-n
    B=-6*x**(n-1)+12*x**(n-2)
    return s.cancel(-B/A)

def partner_check(n):
    m=flex_m(n)
    P=lambda z:(2*m-6)*z+(-3*m+6)*z**2+m*z**(n-1)-m*z**n
    rows=[]
    for label,scale in [('d-side',3),('dplus-side',2)]:
        F=s.cancel(x**scale*(P(y/x)-P(1/x)))
        pol=s.Poly(s.together(F).as_numer_denom()[0],y)
        den=s.together(F).as_numer_denom()[1]
        # Orders of actual coefficients including common denominator
        ds=xord(den)
        vals=[(e[0],xord(c)-ds) for e,c in pol.terms()]
        minv=min(v for _,v in vals)
        minterms=[e for e,v in vals if v==minv]
        # residual: divide x^min and set x=0
        residual=s.factor(s.limit(F/x**minv,x,0))
        rows.append((label,minv,minterms,residual, vals[0],vals[-1]))
    return rows

def branch_D(n, side):
    m=flex_m(n)
    root=s.sqrt(1+4*m)
    return s.cancel((-1+root)/2 if side=='d' else (-1-root)/2)

def root_selected(n,side,order):
    dd=branch_D(n,side)
    kk=s.cancel(K.subs({D:dd,a:1/x}))
    roots=s.solve(kk,r)
    cand=[]
    for rr in roots:
        # evaluate enough series to choose constant -2
        ss=s.series(rr,x,0,3).removeO()
        if s.limit(rr,x,0)==-2: cand.append(rr)
    if len(cand)!=1: raise RuntimeError((n,side,len(cand)))
    rr=cand[0]
    zz=s.cancel(Z.subs({D:dd,a:1/x,r:rr}))
    return dd,rr,zz

def local_check(n):
    ans=[]
    # d side: h=n-3, examine series at terms up to h+2
    h=n-3
    dd,rr,zz=root_selected(n,'d',h+3)
    # Avoid huge full print: calculate exact remainder order after subtract formulas
    Rr=s.cancel(rr-(-2+x+2*dd/x))
    Rz=s.cancel(zz-(1-3*dd))
    ans.append(('d',xord(dd),xord(rr+2),xord(Rr),xord(zz-1+3*dd),
                s.series(rr,x,0,4),s.series(zz,x,0,3)))
    dd,rr,zz=root_selected(n,'dplus',6)
    eta=dd+1; W=s.cancel(rr*zz)
    ans.append(('dplus',xord(eta),xord(rr+2+s.Rational(3,2)*x**2),
                xord(W-1+3*eta),xord(eta*x),xord(eta**2),
                s.series(rr,x,0,5),s.series(W,x,0,4)))
    return ans

if __name__=='__main__':
  ns=[4,5,6,10,20,61,62,64,65,100]
  if '--nmax' in sys.argv:
      cap=int(sys.argv[sys.argv.index('--nmax')+1]); ns=[n for n in ns if n<=cap]
  for n in ns:
    print('\nN=',n)
    print('partner',partner_check(n))
    if n<=65: print('local',local_check(n))
