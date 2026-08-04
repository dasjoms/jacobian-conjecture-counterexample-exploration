#!/usr/bin/env bash
# Non-writing certificate verification runner for the stand-alone T2 proof package.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/verify_local_identity_certificates.py
python3 scripts/verify_eta2_integrality.py
python3 scripts/verify_gcd_certificate_artifact.py
python3 scripts/verify_finite_modular_certificates.py
python3 scripts/verify_appendix_supplements.py
python3 scripts/check_t2_flex_locus.py
printf '\nSTANDALONE_PROOF_CERTIFICATE_CHECKS_PASS\n'
