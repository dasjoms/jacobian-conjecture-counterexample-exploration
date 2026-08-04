"""Freeze and verify the extended SQFREE certificate bundle (corridor N1 through n = 301).

Inputs:
  artifacts/sqfree_extended_62_300.jsonl          (sympy-exact sweep, one JSON record per d)
  artifacts/sqfree_extended_mod_crosscheck.jsonl  (stdlib modular cross-check, fresh primes)

Checks:
  * NOTE: this script freezes and consistency-checks records; it does NOT
    recompute the gcds. The mathematics is computed by the generators
    (check_sqfree_extended.py, sympy-exact) and independently recomputed by
    the zero-dependency cross-check (third_party/pp_mod_sqfree.py).
  * exact sweep: 239 contiguous records d = 62..300, every gcd_is_one true,
    deg_pprime2 = d-2 (shape sanity), fields well-formed;
  * cross-check: same d-range; every d certified (>=1 constant-gcd good prime);
    bad-reduction primes are isolated (< half of the 12 primes at any d);
  * d-sets agree.

Output: frozen single-file artifact artifacts/sqfree_extended_62_300.json
(canonical bytes, sha256 of both JSONL inputs embedded; byte-reproducible given inputs).
Prints SQFREE_EXTENDED_VERIFY_PASS on success.
"""
import hashlib
import json
from pathlib import Path

ART = Path(__file__).resolve().parents[2] / "artifacts"
EXACT = ART / "sqfree_extended_62_300.jsonl"
MODC = ART / "sqfree_extended_mod_crosscheck.jsonl"
FROZEN = ART / "sqfree_extended_62_300.json"


def load_jsonl(path):
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]


def sha256_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    exact = load_jsonl(EXACT)
    modc = load_jsonl(MODC)

    ds_exact = sorted(r["d"] for r in exact)
    assert ds_exact == list(range(62, 301)), f"exact sweep not contiguous 62..300 ({len(ds_exact)} records)"
    for r in exact:
        assert r["gcd_is_one"] is True, f"gcd != 1 at d={r['d']} — do not proceed, report"
        assert r["deg_pprime2"] == r["d"] - 2, f"shape mismatch at d={r['d']}"
        assert isinstance(r["wall_ms"], int) and r["wall_ms"] >= 0

    ds_modc = sorted(r["d"] for r in modc)
    assert ds_modc == ds_exact, "cross-check d-range disagrees with exact sweep"
    bad = {}
    for r in modc:
        assert r["certified"] is True, f"d={r['d']} has no constant-gcd witness prime — report"
        assert all(v >= 0 for v in r["gcd_degrees"].values())
        if r["bad_reduction_primes"]:
            assert len(r["bad_reduction_primes"]) < len(r["primes"]) // 2, f"too many bad primes at d={r['d']}"
            bad[r["d"]] = r["bad_reduction_primes"]

    frozen = {
        "certificate": "SQFREE extended: gcd(p'_d, p''_d) = 1 over Q for all d = 62..300",
        "seed": "p_d(w) = E*w + A*w^2 + w^(d-1) - w^d, E = 2 - 6/m, A = -3 + 6/m, m = d(d+1)",
        "range": [62, 300],
        "count": len(exact),
        "all_gcd_one": True,
        "combination_with_base_range": "together with check_sqfree_holes.py (d=2..60): SQFREE certified for all d = 2..300",
        "modular_crosscheck": {
            "engine": "pure-stdlib GF(p) arithmetic (verification_scripts/third_party/pp_mod_sqfree.py)",
            "rigor": "one constant-gcd good prime per d suffices: monic Q-gcd of the integer polys m*p', m*p'' has integer coefficients (Gauss) and reduces mod every prime p not dividing m*(d-1)*d*(d+1)",
            "primes_per_d": modc[0]["primes"],
            "bad_reduction_primes": {str(k): v for k, v in sorted(bad.items())},
        },
        "sources": {
            "exact_sweep_script": "verification_scripts/extended/check_sqfree_extended.py",
            "exact_sweep_jsonl_sha256": sha256_file(EXACT),
            "modular_crosscheck_script": "verification_scripts/third_party/pp_mod_sqfree.py",
            "modular_crosscheck_jsonl_sha256": sha256_file(MODC),
        },
        "records": sorted(exact, key=lambda r: r["d"]),
    }
    FROZEN.write_text(json.dumps(frozen, indent=1, sort_keys=True) + "\n")
    print(f"frozen artifact written: {FROZEN.name} ({FROZEN.stat().st_size} bytes, 239 records + cross-check manifest)")
    print(f"bad-reduction primes (isolated, expected): {bad}")
    print("SQFREE_EXTENDED_VERIFY_PASS")


if __name__ == "__main__":
    main()
