#!/usr/bin/env python3
"""Supplement certificates: exact verifiers for the appendix identities below.

Certifies exactly:
  S1  identity (H.8)/(H.9):  G(D,x,r0) = -(D/x^4) H(D,x),  G = x*K_D(x^-1,r) (H.5), r0 (H.6)
  S2  identity (H.15)/(H.16): Z_D(x^-1,r0)-(1-3D) = -D*J(D,x)/(4x^2(x-D)(...))
  S3  (B.11): Q1(a, 1/a) = (d-1)(a-1)(3d^2 a + d^2 + d - 12a)/(d(d+1)),
      verified uniformly in d (symbolic degree parameter, via the generic z-core)
      plus a finite coherence cross-check at d in {4,5,6,13,61}
      (optional flag --deep: re-check every d = 4..60, ~30 s)
  S4  universal kappa2-unit lemma: gcd(kappa_2, C_d^raw) = 1 for all d=4..200,
      with closed form C_raw((d-1)/d) = -2(2d^3-d^2-6d+6)/(d^2(d+1)) != 0 for d>=2.
  S5  Hensel unit-step displays (H.11), (H.30), (H.32), (H.33), from the typed
      core coefficients (A.18)-(A.20) (regular at D=0 and D=-1)
"""
import sympy as sp, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from system_algebra import (
    finite_direct_system, generic_core,
    a as A_SYM, r as R_SYM, D as D_PAR, z as Z_PAR,
)

D, x = sp.symbols('D x')

AK = D*A_SYM**2*(D-2)*(D+2)*(D*A_SYM-D+1)
BK = A_SYM*(D*A_SYM-D+1)*(2*D**3*A_SYM-2*D**3-D**2-8*D*A_SYM+10*D+6)
CK = (-2*D**4*A_SYM**2+3*D**4*A_SYM-D**4-D**3*A_SYM+8*D**2*A_SYM**2-17*D**2*A_SYM
      +6*D**2+2*D*A_SYM-D+12*A_SYM-6)
K = AK*R_SYM**2 + BK*R_SYM + CK
G = x*K.subs(A_SYM, 1/x)
r0 = -2 + x + 2*D/x

Hdisp = (4*D**5*x-4*D**5-4*D**4*x**2-2*D**3*x**3+6*D**3*x**2-16*D**3*x+16*D**3
         +2*D**2*x**4+4*D**2*x**3+12*D**2*x**2+D*x**5-3*D*x**4+12*D*x**3
         -28*D*x**2+x**5-8*x**4)
assert sp.expand(sp.expand(G.subs(R_SYM, r0))*x**4 + D*Hdisp) == 0
print('S1 (H.8)/(H.9): verified exact rational identity', flush=True)

NZ = R_SYM*(3*D**3*A_SYM**2*R_SYM**2-3*D**3*A_SYM**2-3*D**3*A_SYM*R_SYM**2-2*D**3*A_SYM*R_SYM+5*D**3*A_SYM+2*D**3*R_SYM-2*D**3
        +3*D**2*A_SYM**2*R_SYM**2+3*D**2*A_SYM**2-2*D**2*A_SYM*R_SYM-6*D**2*A_SYM+2*D**2
        -6*D*A_SYM**2*R_SYM**2+12*D*A_SYM**2+9*D*A_SYM*R_SYM**2+6*D*A_SYM*R_SYM-23*D*A_SYM-8*D*R_SYM+10*D
        -12*A_SYM**2-6*A_SYM*R_SYM**2+24*A_SYM+6*R_SYM-12)
BD = 3*D**2*A_SYM-D**2+3*D*A_SYM-D-6*A_SYM+3
Z = NZ/(2*(A_SYM*R_SYM-1)*BD)
Jdisp = (24*D**5*x-24*D**5+28*D**4*x**3-100*D**4*x**2+72*D**4*x-24*D**4
         +10*D**3*x**5-62*D**3*x**4+130*D**3*x**3-130*D**3*x**2+48*D**3
         +D**2*x**7-9*D**2*x**6+29*D**2*x**5-65*D**2*x**4+54*D**2*x**3+162*D**2*x**2-96*D**2*x
         -3*D*x**6-2*D*x**5+93*D*x**4-204*D*x**3+60*D*x**2
         -x**7+12*x**6-33*x**5+30*x**4)
rhs = -D*Jdisp/(4*x**2*(x-D)*(D**2*x-3*D**2+D*x-3*D-3*x+6))
Za = Z.subs(A_SYM, 1/x).subs(R_SYM, r0)
assert sp.expand(sp.together(Za - (1-3*D) - rhs).as_numer_denom()[0]) == 0
print('S2 (H.15)/(H.16): verified exact rational identity', flush=True)

# S3 (B.11), uniform in d.  The generic z-core replaces r^D by z in the finite
# geometric sums; at r = 1/a that replacement is z = a^(-D).  Specializing the core
# there and comparing against the claimed right-hand side verifies (B.11) with the
# degree parameter symbolic — i.e. for every d at once.  A finite coherence
# self-test ties the z-core to the direct finite system at sample degrees, and the
# opt-in flag --deep re-checks the whole certificate range 4..60 (~30 s).
core = generic_core()
claimU = ((D_PAR-1)*(A_SYM-1)*(3*D_PAR**2*A_SYM + D_PAR**2 + D_PAR - 12*A_SYM)
          / (D_PAR*(D_PAR+1)))
Q1u = sp.together(core['Q1'].subs({R_SYM: 1/A_SYM}))
Q1u = sp.together(Q1u.subs({Z_PAR: A_SYM**(-D_PAR)}))
assert sp.simplify(Q1u - claimU) == 0, 'uniform (B.11) failed'
for d_ in [4, 5, 6, 13, 61]:
    Q1v = sp.simplify(finite_direct_system(d_)['Q1'].subs(R_SYM, 1/A_SYM))
    claim = (d_-1)*(A_SYM-1)*(3*d_**2*A_SYM + d_**2 + d_ - 12*A_SYM)/(d_*(d_+1))
    assert sp.simplify(Q1v - claim) == 0, d_
print('S3 (B.11): uniform identity (symbolic D) + coherence cross-check at d in {4,5,6,13,61}', flush=True)
if '--deep' in sys.argv:
    bad = []
    for d_ in range(4, 61):
        Q1v = sp.simplify(finite_direct_system(d_)['Q1'].subs(R_SYM, 1/A_SYM))
        claim = (d_-1)*(A_SYM-1)*(3*d_**2*A_SYM + d_**2 + d_ - 12*A_SYM)/(d_*(d_+1))
        if sp.simplify(Q1v - claim) != 0: bad.append(d_)
    assert not bad, bad
    print('S3 --deep: (B.11) re-checked at every d = 4..60', flush=True)

bad = []
for d_ in range(4, 201):
    mm = d_*(d_+1); EE = 2-sp.Rational(6)/mm; AA = -3+sp.Rational(6)/mm
    Craw = EE + 2*AA*A_SYM + A_SYM**(d_-2)*((d_-1)-d_*A_SYM)
    k2 = d_*A_SYM**2*(d_-2)*(d_+2)*(d_*(A_SYM-1)+1)
    if sp.degree(sp.gcd(Craw, k2, A_SYM), A_SYM) > 0: bad.append(d_)
assert bad == []
DD = sp.Symbol('D')
mm = DD*(DD+1); val = sp.together((2-6/mm) + 2*(-3+6/mm)*(DD-1)/DD)
assert all(sp.simplify(val.subs(DD,k)) != 0 for k in range(2, 60))
print('S4 kappa2-unit: gcd=1 for d=4..200; C_raw((d-1)/d) =', sp.factor(val), '!= 0 for all integers d>=2', flush=True)

# S5: Hensel-lift unit-step displays, from the typed core coefficients above
# (K = AK r^2 + BK r + CK encodes (A.18)-(A.20); G = x K(1/x, r) is (H.5)).
# All checks are polynomial evaluations/differentiations of the typed displays,
# hence regular at the degeneration points D=0 and D=-1 (the m=0 singularity of
# the eta branch never appears in display form).
assert sp.expand(sp.diff(G, R_SYM).subs({D: 0, R_SYM: -2+x}) - 6) == 0          # (H.11)
G0 = x**3*K.subs({D: -1, A_SYM: 1/x})                                           # G_0(x,r) (H.29)
H30 = -3*(-2*R_SYM**2*x + R_SYM**2 + 2*R_SYM*x**2 - 5*R_SYM*x + 2*R_SYM + x**2 - 2*x)
assert sp.expand(G0 - H30) == 0                                                 # (H.30)
r0m = -2 - sp.Rational(3, 2)*x**2                                               # (H.31)
assert sp.expand(G0.subs(R_SYM, r0m) - sp.Rational(9, 4)*x**3*(6*x**2 + x + 6)) == 0        # (H.32)
assert sp.expand(sp.diff(G0, R_SYM).subs(R_SYM, r0m) - (-3*(2*x-1)*(3*x**2+x+2))) == 0      # (H.33)
print('S5 (H.11)/(H.30)/(H.32)/(H.33): Hensel unit-step displays verified exact', flush=True)
print('SUPPLEMENTS_VERIFY_PASS')
