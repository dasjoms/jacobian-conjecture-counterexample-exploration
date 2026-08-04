#!/usr/bin/env python3
"""External symbolic experiments for the large-d branch analysis.

This is deliberately an experimental/audit program, not a proof generator.
It uses exact SymPy arithmetic.  It neither modifies nor writes into the
original t2-proof directory.

Run from the extracted t2-proof directory:
    python3 ../../../gap_closure/scripts/branch_experiments.py
or pass --proof-root /absolute/path/to/t2-proof.
"""
from __future__ import annotations
import argparse
import sys
from pathlib import Path
import sympy as sp

x, y = sp.symbols("x y")


def xord(expr: sp.Expr) -> int:
    expr = sp.cancel(expr)
    num, den = sp.together(expr).as_numer_denom()
    pn = sp.Poly(sp.expand(num), x)
    pd = sp.Poly(sp.expand(den), x)
    return min(e[0] for e, _ in pn.terms()) - min(e[0] for e, _ in pd.terms())


def partner_scan(lo: int, hi: int) -> None:
    """Check coefficient integrality and leading residuals under the leading
    formal branch substitutions used in the draft."""
    for n in range(lo, hi + 1):
        for side in ("d", "dplus"):
            if side == "d":
                D = 12 * x ** (n - 3)
                scale = 3
                expected = 12 * (1 - y**n)
            else:
                D = -1 + 12 * x ** (n - 2)
                scale = 2
                expected = 6 * (2 * y**n + y**2 - 3)
            m = D * (D + 1)
            P = lambda v: (2*m-6)*v + (-3*m+6)*v**2 + m*v**(n-1) - m*v**n
            F = sp.cancel(x**scale * (P(y/x)-P(1/x)))
            num, den = sp.together(F).as_numer_denom()
            denord = xord(den)
            vals = [xord(c) - denord for _, c in sp.Poly(sp.expand(num), y).terms()]
            assert min(vals) == 0 and all(v >= 0 for v in vals), (n, side, vals)
            residual = sp.factor(sp.limit(F, x, 0))
            assert sp.factor(residual - expected) == 0, (n, side, residual)
    print(f"partner scan {lo}..{hi}: PASS")


def core_scan(lo: int, hi: int, K: sp.Expr, D: sp.Symbol, a: sp.Symbol, r: sp.Symbol) -> None:
    for n in range(lo, hi + 1):
        h = n - 3
        dcore = sp.Poly(sp.cancel(K.subs({D: 12*x**h, a: 1/x})), r)
        vals = [xord(c) for c in dcore.all_coeffs()]
        assert vals == [n-5, -1, -1], (n, vals)

        h = n - 2
        pcore = sp.Poly(sp.cancel(K.subs({D: -1+12*x**h, a: 1/x})), r)
        vals = [xord(c) for c in pcore.all_coeffs()]
        assert vals == [-3, -3, -2], (n, vals)
        residual = sp.factor(sp.limit(pcore.as_expr()/x**(-3), x, 0))
        assert sp.factor(residual + 3*r*(r+2)) == 0, (n, residual)
    print(f"medium-core scan {lo}..{hi}: PASS")


def local_series(K: sp.Expr, Z: sp.Expr, D: sp.Symbol, a: sp.Symbol, r: sp.Symbol) -> None:
    """Exact generic d+1-side selected-root series at D=-1."""
    Kx = sp.cancel(K.subs({D: -1, a: 1/x}))
    roots = sp.solve(Kx, r)
    selected = [rr for rr in roots if sp.limit(rr, x, 0) == -2]
    assert len(selected) == 1
    r0 = selected[0]
    W = sp.cancel(r*Z)
    rD = sp.cancel((-sp.diff(K, D)/sp.diff(K, r)).subs({D: -1, a: 1/x, r: r0}))
    Wtotal = sp.cancel((sp.diff(W, D)+sp.diff(W, r)*rD).subs({D: -1, a: 1/x, r: r0}))
    assert sp.cancel(W.subs({D: -1, a: 1/x, r: r0}) - 1) == 0
    print("selected d+1 core root:", sp.series(r0, x, 0, 6))
    print("total derivative of W along branch:", sp.series(Wtotal, x, 0, 5))
    assert sp.limit((r0+2)/x**2, x, 0) == -sp.Rational(3, 2)
    assert sp.limit(Wtotal, x, 0) == -3
    print("d+1 exact-branch series: PASS")


def extreme_initial(K: sp.Expr, D: sp.Symbol, a: sp.Symbol) -> None:
    eps, delta, u = sp.symbols("eps delta u")
    E = sp.cancel(K.subs({D: delta*eps, a: u/eps}))
    e = xord(E.subs(eps, x))
    initial = sp.factor(sp.limit(E.subs(eps, x)/x**e, x, 0))
    bracket = sp.factor(initial/(-2*u))
    assert sp.factor(bracket.subs(u, -1/delta)+6) == 0
    print("extreme initial bracket:", bracket)
    print("extreme core obstruction: PASS")


def main() -> None:
    parser = argparse.ArgumentParser()
    default = Path(__file__).resolve().parents[1]
    parser.add_argument("--proof-root", type=Path, default=default)
    parser.add_argument("--min", type=int, default=61)
    parser.add_argument("--max", type=int, default=100,
                        help="100 is a moderate exact-symbolic scan; larger ranges can be slow")
    args = parser.parse_args()
    sys.path.insert(0, str(args.proof_root / "scripts"))
    from system_algebra import generic_core, D, a, r
    core = generic_core()
    partner_scan(args.min, args.max)
    core_scan(args.min, args.max, core["K"], D, a, r)
    local_series(core["K"], core["Z"], D, a, r)
    extreme_initial(core["K"], D, a)
    print("EXPERIMENTAL_AUDIT_PASS")

if __name__ == "__main__":
    main()
