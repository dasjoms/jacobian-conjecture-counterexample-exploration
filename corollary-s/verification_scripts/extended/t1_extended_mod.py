"""Extended T1 modular certificates (corridor N2): Cof_d squarefree, gcd(Cof_d, p'_d)=1 at odd d.

Same eliminant construction as verification_scripts/t1_mod.py (K-cleared integer polys,
E = Res_{t1}(A12, B12) over GF(p)), parametrized in d and the prime list.

Outcome per (d, prime):
  "success"    deg E = (d-1)^2, p' | E exactly, deg Cof = (d-1)(d-2), Cof squarefree,
               gcd(Cof, p') = 1  (mod p)
  "bad_prime"  degree drop / divisibility failure at p (recorded, not counted)

Rigor note: E = p'.Cof holds over Q a priori (diagonal common root at every critical
point). A "success" prime preserves all degrees, so its Cof is the true reduction of the
rational Cof; squarefree mod p at even one good prime implies squarefree over Q
(a repeated rational factor would persist mod p at preserved degree). We still target
>= MIN_SUCC success primes per d for redundancy.

Verified per d => T1 at that odd d => chamber n = d+1 (even) unconditional.

Usage: python3 t1_extended_mod.py d [prime ...]
Appends to artifacts/t1_extended_odd.jsonl (resumable; (d, prime) pairs present are skipped).
"""
import json
import sys
import time
from pathlib import Path
import sympy as sp

w, t1, t2 = sp.symbols("w t1 t2")
OUT = Path(__file__).resolve().parents[2] / "artifacts" / "t1_extended_odd.jsonl"
MIN_SUCC = 3
DEFAULT_PRIMES = [p for p in sp.primerange(1013, 1100)][:6]


def p_seed(d):
    m = d * (d + 1)
    E = 2 - sp.Rational(6) / m
    A = -3 + sp.Rational(6) / m
    return E * w + A * w**2 + w ** (d - 1) - w**d


def run_prime(d, MOD):
    K = d * (d + 1) * sp.ilcm(*range(1, d + 3))
    pI = sp.expand(K * p_seed(d))
    RI = sp.expand(K * sp.integrate(p_seed(d), w))
    pId = sp.diff(pI, w)
    A12 = sp.div(sp.Poly(sp.expand(pI.subs(w, t1) - pI.subs(w, t2)), t1, t2, modulus=MOD),
                 sp.Poly(t1 - t2, t1, t2, modulus=MOD))[0]
    num = sp.expand(RI.subs(w, t2) - RI.subs(w, t1) - pI.subs(w, t1) * (t2 - t1))
    B12 = sp.div(sp.Poly(num, t1, t2, modulus=MOD),
                 sp.Poly((t2 - t1) ** 2, t1, t2, modulus=MOD))[0]
    t0 = time.time()
    Ep = sp.Poly(sp.expand(A12.resultant(B12).as_expr()), t2, modulus=MOD)
    wall_ms = int(round((time.time() - t0) * 1000))
    dp = sp.Poly(pId.subs(w, t2), t2, modulus=MOD)
    exp_E = (d - 1) ** 2
    exp_C = (d - 1) * (d - 2)
    deg_E = Ep.degree()
    cof, rem = sp.div(Ep, dp) if deg_E >= dp.degree() else (None, None)
    rec = {"d": d, "prime": MOD, "deg_E": deg_E, "deg_E_expected": exp_E,
           "pp_divides_E": (rem == 0) if rem is not None else False,
           "deg_Cof": cof.degree() if cof is not None and rem == 0 else None,
           "deg_Cof_expected": exp_C,
           "cof_squarefree": (sp.gcd(cof, cof.diff(t2)) == 1) if rem == 0 else None,
           "gcd_cof_pp_deg": sp.gcd(cof, dp).degree() if rem == 0 else None,
           "wall_ms": wall_ms}
    good = (deg_E == exp_E and rec["pp_divides_E"] and rec["deg_Cof"] == exp_C)
    rec["status"] = "success" if good else "bad_prime"
    if good and not (rec["cof_squarefree"] and rec["gcd_cof_pp_deg"] == 0):
        # degrees/divisibility fine but squarefree/gcd failed at this prime:
        # candidate bad prime (p | Disc(Cof) or p | Res(Cof, p')); NOT a Q-level verdict
        # by itself (one squarefree prime elsewhere still certifies Cof over Q).
        rec["status"] = "sqfree_fail"
    return rec


def main():
    args = sys.argv[1:]
    d = int(args[0])
    primes = [int(a) for a in args[1:]] or DEFAULT_PRIMES
    OUT.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if OUT.exists():
        for line in OUT.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                done.add((r["d"], r["prime"]))
    succ = 0
    with OUT.open("a") as fh:
        for MOD in primes:
            if (d, MOD) in done:
                print(f"  skip (already recorded): d={d} p={MOD}")
                continue
            rec = run_prime(d, MOD)
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            tag = rec["status"]
            succ += (tag == "success")
            print(f"  d={d} p={MOD}: degE={rec['deg_E']}/{rec['deg_E_expected']} p'|E={rec['pp_divides_E']} "
                  f"degCof={rec['deg_Cof']}/{rec['deg_Cof_expected']} sqfree={rec['cof_squarefree']} "
                  f"gcd(Cof,p')deg={rec['gcd_cof_pp_deg']} [{rec['wall_ms']} ms] -> {tag}", flush=True)
            if tag == "sqfree_fail":
                print(f"    (candidate bad prime: needs >= one success prime elsewhere for the Q-verdict)", flush=True)
    # verdict across the whole JSONL for this d
    all_recs = [json.loads(l) for l in OUT.read_text().splitlines() if l.strip()]
    n_succ = sum(1 for r in all_recs if r["d"] == d and r["status"] == "success")
    n_fail = sum(1 for r in all_recs if r["d"] == d and r["status"] == "sqfree_fail")
    print(f"d={d}: success primes total: {n_succ} (need >= {MIN_SUCC}); candidate bad primes: {n_fail}")
    if n_succ >= MIN_SUCC:
        print(f"T1_EXTENDED_d{d}_PASS")
    elif n_succ == 0 and n_fail > 0:
        print(f"T1_EXTENDED_d{d}_INCONCLUSIVE_MODULAR — no success prime; needs exact Q computation before any corridor conclusion")


if __name__ == "__main__":
    main()
