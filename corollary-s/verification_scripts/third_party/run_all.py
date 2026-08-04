#!/usr/bin/env python3
"""run_all -- the zero-dependency third-party verification pass.

Pure Python standard library.  No sympy, no pip, nothing: this pass
re-verifies the computable pillars of the package with an implementation
written independently of the packaged scripts.  Agreement between this pass
and the packaged (sympy-based) certificates means the identities hold under
two disjoint code paths -- shielding the package from single-engine bugs.

Sections
  SELFTEST  pp_poly engine property tests (the verifier verifies itself first)
  A0        finite modular gcd certificates d=4..60: 554 Bezout identities
            S_p C_d + T_p H_d == 1 over GF(p), primality, primitivity,
            Mignotte margins -- re-checked from the artifact in big-int
            arithmetic
  A1        det JF_d == 1 exactly for d=2..12 (integer polynomial identity)
  A2        SQFREE good-prime certificates for p'_d, p''_d at d=2..61 over 12
            fresh primes + agreement with the frozen extended artifact
            (d=62..300) and the sympy base reference
  A3        T1 predicates rebuilt from scratch (Sylvester resultant over
            GF(p)[t2][t1]) at d in {5,7,9,11} x 3 fresh primes, cross-tab
            with the frozen extended T1 artifact for d=13..25
  A4        displayed identities (A.16)-(A.25), (H.8)/(H.9), (H.15)/(H.16),
            (B.11) re-derived and checked as exact polynomial/rational
            identities
  A5        attainment fiber-bijection roundtrips at d in {4,6} on rational
            points (root exists, root simple, inverse formulas exact)

Agreement references (sympy-side, read-only): artifacts/
reference_sqfree_base_2_61.json, artifacts/sqfree_extended_62_300.json,
artifacts/t1_extended_odd.json, t2-proof/artifacts/
finite_modular_certificates_4_60.json, and the packaged scripts
check_sqfree_holes.py / t1_mod.py / check_t1_exact.py /
verify_appendix_supplements.py semantics.

Output: console PASS lines, third_party_log.json, final marker
THIRD_PARTY_VERIFY_PASS iff every section passes; exit code 0/1.
"""
from __future__ import annotations

import importlib
import json
import sys
import time
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))


def run_section(name, fn):
    t0 = time.time()
    try:
        rc = fn()
        ok = (rc in (0, None))
    except Exception:
        traceback.print_exc()
        ok = False
    dt = time.time() - t0
    print(f"--- {name}: {'PASS' if ok else 'FAIL'} ({dt:.1f}s) ---", flush=True)
    return {"ok": ok}


def main() -> int:
    t_all = time.time()
    results: dict = {}

    import pp_poly
    results["SELFTEST"] = run_section("SELFTEST pp_poly", lambda: pp_poly.selftest() or 0)

    import a0_finite_certs
    target = HERE.parents[1] / "t2-proof" / "artifacts" / "finite_modular_certificates_4_60.json"
    results["A0"] = run_section("A0 finite modular certificates", lambda: a0_finite_certs.verify(target))

    import a1_det_jf
    results["A1"] = run_section("A1 det JF_d = 1 (d=2..12)", lambda: a1_det_jf.main())

    import a2_sqfree_q
    results["A2"] = run_section("A2 SQFREE d=2..61 + extended agreement", lambda: a2_sqfree_q.main())

    import a3_t1_modp
    results["A3"] = run_section("A3 T1 from scratch d=5..11 + extended cross-tab", lambda: a3_t1_modp.main())

    import a4_identities
    results["A4"] = run_section("A4 displayed appendix identities", lambda: a4_identities.main())

    import a5_roundtrip
    results["A5"] = run_section("A5 attainment roundtrips d=4,6", lambda: a5_roundtrip.main())

    overall = all(r["ok"] for r in results.values())
    # NOTE: the log is deterministic by design (no timestamps / wall-clock fields),
    # so its entry in SHA256SUMS.txt and Appendix J.5 verifies after every rerun.
    # Timings stay on stdout, not in the log.
    log = {
        "verifier": "verification_scripts/third_party (pure Python stdlib, zero dependencies)",
        "sections": results,
        "overall": "THIRD_PARTY_VERIFY_PASS" if overall else "THIRD_PARTY_VERIFY_FAIL",
    }
    (HERE / "third_party_log.json").write_text(json.dumps(log, indent=1, sort_keys=True) + "\n")
    print()
    print(json.dumps({k: v["ok"] for k, v in results.items()}, indent=1))
    print(f"total: {time.time()-t_all:.2f}s")
    print(log["overall"])
    return 0 if overall else 1


if __name__ == "__main__":
    sys.exit(main())
