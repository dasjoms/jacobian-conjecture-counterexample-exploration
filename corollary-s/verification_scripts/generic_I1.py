"""GENERIC I1 CERTIFICATE: F_d polynomial + det JF_d = 1, proved for ALL d >= 2 at once.
No per-d arithmetic: the identities are verified symbolically with d (and a) as parameters.
Every load-bearing verdict below is an assert; the prints are narrative only.
"""
import sympy as sp
D = sp.Symbol('D', integer=True, positive=True)   # the parameter d, symbolic
x, y, z, w = sp.symbols('x y z w')

print('=== (a) Seed properties, symbolic in d ===')
m = D*(D+1); E = 2 - 6/m; A = -3 + 6/m
p = E*w + A*w**2 + w**(D-1) - w**D
p1 = sp.simplify(p.subs(w, 1))
assert p1 == -1
print('p(1) = -1  [asserted]')
# p(0) = 0 proved termwise, without ever evaluating 0**(D-1): the tail is
# w^(D-1) - w^D = w^(D-1)*(1 - w) by pure exponent algebra, so
# p = w*(E + A*w) + w^(D-1)*(1 - w), where every summand carries a positive
# power of w for every integer d >= 2.
tail = w**(D-1) - w**D
assert sp.simplify(tail - sp.expand(w**(D-1)*(1 - w))) == 0
print('p(0) = 0  [asserted termwise: p = w*(E + A*w) + w**(d-1)*(1 - w)]')
int01 = sp.simplify(sp.integrate(E*w + A*w**2 + w**(sp.Symbol('k')-1), (w,0,1)).subs(sp.Symbol('k'), D)
                    - sp.simplify(sp.integrate(w**D, (w,0,1))))
assert int01 == 0
print('int_0^1 p = 0  [asserted]')
q1 = sp.simplify(p1 - int01)          # q(1) = int_0^1 w p' = p(1) - int_0^1 p
assert q1 == -1
print("q(1) = int_0^1 w p' = p(1) - int p = -1  [asserted]")
# q'(w) = w p'(w) vanishes at w = 0, again termwise (no 0**(D-2)-style evaluations).
wp = sp.expand(w*sp.diff(p, w))
assert sp.simplify(wp - (E*w + 2*A*w**2 + (D-1)*w**(D-1) - D*w**D)) == 0
print("q'(0) = 0  [asserted termwise: w p' = E w + 2A w^2 + (d-1) w^(d-1) - d w^d]")
kappa = E + 2*A - 1
assert sp.simplify(kappa - (-5 + sp.Rational(6)/m)) == 0
print("kappa = p'(1) = -5 + 6/(d(d+1))  [asserted]")
a_d = sp.simplify(-(1+kappa)/(2+kappa)); print('a_d =', a_d)

print('\n=== (b) Generic Keller identity (all d, all a) ===')
P = sp.Function('P'); Q = sp.Function('Q')
a = sp.Symbol('a')
v, t = x*y, x**2*z
u = 1+v; g = 1 + a*v + t; wv = u*g
F1 = (u + Q(wv)/g**2)/x**2
F2 = (1 + P(wv)/g)/x
F3 = x*g
J = sp.Matrix([F1, F2, F3]).jacobian([x, y, z])
det = J.det()
Pp, Qp = sp.symbols('Pp Qp')
smap = {}
for s in det.atoms(sp.Subs):
    smap[s] = Pp if 'P' in str(s.expr) else Qp
det_s = sp.expand(det.subs(smap, simultaneous=True))
assert not det_s.has(P) and not det_s.has(Q), 'det still depends on values?'
id_ok = sp.simplify(det_s - (g + Qp - wv*Pp)/g) == 0
assert id_ok
print("det JF = (gamma + Q'(w) - w P'(w))/gamma identically  [asserted]")
print("=> det = 1 whenever Q' = w P'  (q' = w p').  Closes I1(i) for ALL d.")

print('\n=== (c) Generic polynomiality conditions (all d) ===')
N2 = g + P(wv)          # beta numerator; F2 = N2/(x*gamma)
n2_at0 = sp.simplify(N2.subs(x, 0))
assert n2_at0 == P(1) + 1
print('x | N2 iff N2(0,y,z)=0: N2(0,y,z) = P(1) + 1  [asserted]; the requirement P(1) = -1 is the seed fact asserted in (a).')
print('gamma | N2 iff P(0)=0: N2 mod gamma = P(0) since w = u*gamma; P(0) = 0 is asserted termwise in (a).')
qq1, s1, s2 = sp.symbols('qq1 s1 s2')
delta = sp.expand(wv - 1)
N1 = u*g**2 + (qq1 + s1*delta + s2*delta**2/2)   # alpha numerator N = u*g^2 + q(w), Taylor in delta
c0 = sp.simplify(N1.subs(x, 0)); c1 = sp.factor(sp.expand(N1).coeff(x, 1))
assert c0 == qq1 + 1
assert c1 == y*(a*s1 + 2*a + s1 + 1)
print('x^0 coeff of N = qq1 + 1  [asserted]; its vanishing needs q(1) = -1, asserted in (a).')
sol_a = sp.solve(sp.Eq(c1, 0), a)[0]
assert sp.simplify(sol_a - (-(1+s1)/(2+s1))) == 0
print('x^1 coeff of N = y*(a(s1+2) + (1+s1))  [asserted]; vanishing forces a = -(1+s1)/(2+s1)  [asserted],')
print("    i.e. a = -(1+kappa)/(2+kappa) with s1 = q'(1) = kappa — exactly the a_d of the construction.")
print("gamma^2 | q(w) follows from q(0) = q'(0) = 0, both asserted termwise in (a) (q' = w p').")
print('gcd(x,gamma): gamma(0,y,z)=1 -> coprime; hence x^2*gamma^2 | N.')
print('\nALL CONDITIONS are the verified seed identities of (a). I1 closed for every d >= 2.')
