# Contributing / how to report an issue with this bundle

The bundle is a proof artifact: the fastest way to engage is to **attack a
specific, numbered statement** and say which one failed for you. The intended
attack surface is written down in `t2-proof/docs/PROOF.md` §11
("Where this proof can fail, and what checks it") — start there.

## Route by issue type

**Mathematics (a step in the text is wrong or unconvincing).**
Quote the document, section, and display number (e.g. PROOF.md §6, or Appendix H,
(H.18)); state whether the objection is to (a) a stated identity — then it is
machine-checkable, see below — or (b) a reduction/derivation step (ℓ-adic lifts,
valuation comparisons), which is human territory: a concrete counter-instance or a
broken inequality calculation is the most valuable possible report.

**Certificates / scripts (a check fails on your machine, or you find a code bug).**
Include: OS, `python3 --version`, `pip show sympy | head -2`, the exact command, and
the last ~20 lines of output. Expected markers and measured runtimes for every
script are in `RUNBOOK.md`; the ~80 s whole-bundle pass is `bash verify_quick.sh`.
If you get a PASS where you expected a math problem (or vice versa), that is
precisely the report we want — the falsifiability map in PROOF.md §11 tells you
which statement your observation touches.

**The second engine disagrees.**
`python3 verification_scripts/third_party/run_all.py` re-verifies the certificate
pillars with a pure-stdlib implementation. A disagreement between that pass and a
packaged (sympy) script is a high-priority report: name the sections that differ.

**Documentation (typos, unclear definitions, broken links).**
File/line plus the proposed wording. Conventions worth knowing before suggesting
renames: the eliminant normalization `E = p'·Cof` (see the one-pager's convention
note), and the chamber/corridor arithmetic (every odd n ≥ 5 via Theorem N1 —
corridor N1 closed; even n ≤ 26, with corridor N2 open beyond).

## Pull requests

Yes, subject to: (i) no change to a numbered display or a proof formula without a
failing certificate exhibiting the problem it fixes; (ii) new certificates must be
exact (integer/rational/modular) and rerunnable from `RUNBOOK.md`; (iii) prose
edits keep the [H]/[P]/[C] status tagging conventions of the one-pager.
