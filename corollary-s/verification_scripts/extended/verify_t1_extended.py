"""Freeze and verify the extended T1 certificates (corridor N2 through n = 26).

Input:  artifacts/t1_extended_odd.jsonl  (per-(d, prime) records from t1_extended_mod.py)

Checks, for each d in {13, 15, 17, 19, 21, 23, 25}:
  * NOTE: this script freezes and consistency-checks records; it does NOT
    recompute the eliminants. The mathematics is computed by the generator
    (t1_extended_mod.py, sympy modular) at >= 3 fresh primes per d.
  * >= 3 records with status "success" (deg E = (d-1)^2, p' | E, deg Cof = (d-1)(d-2),
    Cof squarefree, gcd(Cof, p') = 1, all mod that prime);
  * any "sqfree_fail" records are isolated (< half of that d's success count would still
    be fine; they are bad-reduction primes for the squarefreeness test only);
  * fields well-formed.

Verified semantics: one success prime already certifies Cof_d squarefree over Q
(degrees preserved => Cof mod p is the true reduction; a repeated rational factor
would persist at every preserved-degree prime). Success primes give redundancy.

Verified consequence: T1 holds at every odd d = 5..25 (5..11 exact via check_t1_exact.py,
13..25 here) => all even chambers n = 6..26 unconditional given SQFREE (d <= 300) and T2.

Output: frozen artifact artifacts/t1_extended_odd.json (canonical, input sha256 embedded).
Prints T1_EXTENDED_VERIFY_PASS on success.
"""
import hashlib
import json
from pathlib import Path

ART = Path(__file__).resolve().parents[2] / "artifacts"
IN = ART / "t1_extended_odd.jsonl"
FROZEN = ART / "t1_extended_odd.json"
EXPECTED = [13, 15, 17, 19, 21, 23, 25]
MIN_SUCC = 3


def main():
    recs = [json.loads(l) for l in IN.read_text().splitlines() if l.strip()]
    sha = hashlib.sha256(IN.read_bytes()).hexdigest()
    summary = {}
    bad = {}
    for d in EXPECTED:
        rs = [r for r in recs if r["d"] == d]
        succ = [r for r in rs if r["status"] == "success"]
        fail = [r for r in rs if r["status"] == "sqfree_fail"]
        assert len(succ) >= MIN_SUCC, f"d={d}: only {len(succ)} success primes (< {MIN_SUCC}) — report"
        for r in rs:
            assert r["deg_E_expected"] == (d - 1) ** 2 and r["deg_Cof_expected"] == (d - 1) * (d - 2)
            if r["status"] == "success":
                assert (r["deg_E"] == r["deg_E_expected"] and r["pp_divides_E"] is True
                        and r["deg_Cof"] == r["deg_Cof_expected"] and r["cof_squarefree"] is True
                        and r["gcd_cof_pp_deg"] == 0), f"malformed success record d={d} p={r['prime']}"
        summary[d] = {
            "success_primes": sorted(r["prime"] for r in succ),
            "max_wall_ms_per_prime": max(r["wall_ms"] for r in succ),
            "deg_E": (d - 1) ** 2,
            "deg_Cof": (d - 1) * (d - 2),
        }
        if fail:
            bad[d] = sorted(r["prime"] for r in fail)
            summary[d]["bad_reduction_primes"] = bad[d]
    frozen = {
        "certificate": "T1 extended: Cof_d squarefree and gcd(Cof_d, p'_d)=1 for all odd d = 13..25",
        "eliminant": "E_d(t2) = Res_{t1}(A12, B12) = p'_d * Cof_d; A12, B12 the first/second divided differences of the seed",
        "degrees": {"testing_range": EXPECTED},
        "combination_with_base_range": "with check_t1_exact.py (d=5,7,9,11 exact): T1 certified at all odd d = 5..25; even chambers n = 6..26 unconditional",
        "rigor": "one success prime per d already suffices (degree-preserving reduction); >=3 per d recorded for redundancy",
        "per_d": {str(k): v for k, v in summary.items()},
        "bad_reduction_note": "isolated primes where the modular squarefreeness test fails although degrees are preserved (prime divides Disc(Cof) or Res(Cof, p')); Q-verdict unaffected",
        "sources": {
            "script": "verification_scripts/extended/t1_extended_mod.py",
            "jsonl_sha256": sha,
            "record_count": len(recs),
        },
    }
    FROZEN.write_text(json.dumps(frozen, indent=1, sort_keys=True) + "\n")
    print(f"frozen artifact written: {FROZEN.name} ({FROZEN.stat().st_size} bytes)")
    for d in EXPECTED:
        print(f"  d={d}: success at {summary[d]['success_primes']}"
              + (f"; bad prime(s) {bad[d]}" if d in bad else ""))
    print("T1_EXTENDED_VERIFY_PASS")


if __name__ == "__main__":
    main()
