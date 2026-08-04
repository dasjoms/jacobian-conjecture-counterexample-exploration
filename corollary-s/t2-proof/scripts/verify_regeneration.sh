#!/usr/bin/env bash
# Regeneration tier: recompute the two proof-referenced artifacts that every
# other tier intentionally leaves alone (the standalone wrapper is chartered
# non-writing), then gate on byte-identity against the SHA256SUMS.txt pins.
#
#   boundary_squarefree.py   -> artifacts/boundary_squarefree.json   (B.1, d <= 15)
#   valuation_lemma.py       -> artifacts/valuation_lemma.json       (Appendix I scan, d <= 100000)
set -euo pipefail
cd "$(dirname "$0")/.."
python3 scripts/boundary_squarefree.py
python3 scripts/valuation_lemma.py
cd ..
grep -E "t2-proof/artifacts/(boundary_squarefree|valuation_lemma)\.json$" SHA256SUMS.txt | sha256sum -c -
echo "REGENERATION_VERIFY_PASS"
