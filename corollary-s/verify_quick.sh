#!/usr/bin/env bash
# verify_quick.sh -- a ~85 second confidence pass over the whole bundle.
# Run from anywhere; paths resolve relative to this file.
# Each command prints its own PASS marker; this script fails fast on the first
# non-zero exit. The full slow tier is documented in RUNBOOK.md.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

step() { printf '\n== %s ==\n' "$1"; }

step "supplements S1-S5 (H.8/9, H.15/16, B.11, kappa2-unit, Hensel units)"
python3 t2-proof/scripts/verify_appendix_supplements.py | tail -1

step "finite gcd certificate artifact (d=4..60)"
python3 t2-proof/scripts/verify_gcd_certificate_artifact.py | tail -1

step "raw T2 flex-locus certificate (Groebner, d=4..20)"
python3 t2-proof/scripts/check_t2_flex_locus.py | tail -1

step "SQFREE base d=2..60 + hole-fiber display"
(cd verification_scripts && python3 check_sqfree_holes.py | grep -E "2..60|missed iff 0")

step "hole curves n=3,4: exact non-attainment (simple roots 0, Groebner <1>)"
(cd verification_scripts && python3 check_holes_exact.py | grep -E "MISSED|Poly\(1" )

step "SQFREE extended d=62..300 (frozen, recomputed)"
python3 verification_scripts/extended/verify_sqfree_extended.py | tail -1

step "SQFREE all d >= 2 (Theorem N1, corridor N1 closed)"
python3 verification_scripts/check_n1_proof.py | tail -1

step "T1 extended odd d=13..25 (frozen, recomputed)"
python3 verification_scripts/extended/verify_t1_extended.py | tail -1

step "T1 exact d=5,7 and modular d=9,11"
(cd verification_scripts && python3 check_t1_exact.py exact | tail -1 && python3 t1_mod.py | tail -2)

step "T1 partner-uniqueness exact at d=5,7 (quotient-field Euclid)"
(cd verification_scripts && python3 partner_count_exact.py | tail -1)

step "generic I1 (det JF = 1, polynomiality, all d)"
(cd verification_scripts && python3 generic_I1.py | tail -1)

step "supplement cross-check"
(cd verification_scripts && python3 check_t2_conventions.py | tail -2)

step "third-party zero-dependency pass"
python3 verification_scripts/third_party/run_all.py | tail -1

step "artifact regeneration tier (byte-identity vs pins)"
bash t2-proof/scripts/verify_regeneration.sh | tail -1

printf '\nQUICK_VERIFY_ALL_PASS\n'
