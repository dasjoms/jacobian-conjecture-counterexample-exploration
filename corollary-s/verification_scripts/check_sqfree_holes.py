import sympy as sp, time
w = sp.symbols("w")

print("== I5: SQFREE certificate, d=2..60 ==")
bad = []
t0 = time.time()
for d in range(2, 61):
    m = d*(d+1); E = 2-sp.Rational(6)/m; A = -3+sp.Rational(6)/m
    p = sp.Poly(E*w + A*w**2 + w**(d-1) - w**d, w, domain=sp.QQ)
    dp = p.diff(); ddp = dp.diff()
    g = sp.gcd(dp, ddp)
    if not g.is_one:
        bad.append((d, g.degree()))
print(f"  gcd(p'_d, p''_d)=1 for all d in 2..60: {len(bad)==0}  (in {time.time()-t0:.1f}s; exceptions: {bad})")

print()
print("== section 7: the two genuine holes ==")
# Display of the hole fiber equations + simple-root metric. The full exact
# non-attainment certificates (simple roots = 0 at sampled curve points AND
# Groebner ideal <1> for the preimage system) are in check_holes_exact.py.
def simple_root_degree(f, w):
    # degree of the multiplicity-1 part of f (sqf_list); a target with C != 0
    # is attained from x != 0 iff this is > 0  (preimage bijection, one-pager sect. 2)
    dec = sp.sqf_list(sp.Poly(f, w))
    return sum(sp.Poly(fac, w).degree() for fac, e in dec[1] if e == 1)

# d=2 (n=3): missed curve T(C) = (1/(27 C^2), 1/(3C), C). Along it P = BC = 1/3 and
# Q = C^2 A = 1/27 are constant, so the fiber polynomial f_T = R - P w + Q is the SAME
# perfect cube -(3w-1)^3/27 at every point of the curve.
d=2; m=d*(d+1); E=2-sp.Rational(6)/m; A=-3+sp.Rational(6)/m
pw = E*w + A*w**2 + w**(d-1) - w**d
R = sp.integrate(pw, w)
f = sp.expand(R - sp.Rational(1,3)*w + sp.Rational(1,27))
print(f"d=2: f_(1/3,1/27) = {sp.factor(f)}   == -(w-1/3)^3: {sp.expand(f + (w-sp.Rational(1,3))**3)==0}")
for Cv in [1, 2]:
    Av, Bv = sp.Rational(1, 27*Cv**2), sp.Rational(1, 3*Cv)
    P, Q = Bv*Cv, Cv**2*Av
    f_ = sp.Poly(R - P*w + Q, w)
    s = simple_root_degree(f_, w)
    print(f"d=2 target {(Av,Bv,Cv)} (on the missed curve): deg f={f_.degree()}, simple-root degree = {s} -> missed iff 0: {s==0}")

# d=3 (n=4): missed curve T(C) = (-1/C^2, -1/C, C); again P = BC = -1, Q = C^2 A = -1
# are constant along it, so f_T = R + w - 1 is the same square of a quadratic.
d=3; m=d*(d+1); E=2-sp.Rational(6)/m; A=-3+sp.Rational(6)/m
pw = E*w + A*w**2 + w**(d-1) - w**d
R3 = sp.integrate(pw, w)
f3 = sp.expand(R3 + w - 1)
print(f"d=3: f_(-1,-1) = {sp.factor(f3)}   == -1/4(w^2+w-2)^2: {sp.expand(f3 + sp.Rational(1,4)*(w**2+w-2)**2)==0}")
s3 = simple_root_degree(f3, w)
print(f"d=3: simple-root degree at the hole = {s3} -> missed iff 0: {s3==0}  (0 => target (A,B,C) with P=BC=-1,Q=C^2A=-1 missed)")

# and: for d=3 check a generic target IS hit (non-surjectivity is about a specific curve, not everything)
f3g = sp.Poly(R3 - 2*w + 1, w)
s3g = simple_root_degree(f3g, w)
print(f"d=3 generic target (P,Q)=(2,1): simple-root degree = {s3g} > 0 -> hit: {s3g>0}")
