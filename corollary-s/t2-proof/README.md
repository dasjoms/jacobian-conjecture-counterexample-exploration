# Stand-alone T2 proof package

This directory is a review-oriented rewrite of the direct T2 proof for the seed family

$$
p_d(t)=2t-3t^2+t(1-t)\left(t^{d-2}-\frac6{d(d+1)}\right),\qquad d\ge 4.
$$

The package is organized as a stand-alone computer-assisted proof in the following sense: all mathematical objects are defined in the text, proof-critical exact identities and finite certificates are named explicitly, and the included scripts/artifacts are used only as verifiers of stated algebraic certificates.

## Current structure

- `docs/PROOF.md` — theorem statement, notation, proof roadmap, finite-range conclusion, and large-degree setup.
- `docs/appendices/A_GLOBAL_ALGEBRA.md` — divided-difference identities, the quadratic core `K`, and the rational power expression `Z`.
- `docs/appendices/B_BOUNDARY_COMPONENTS.md` — boundary exclusions and the component ledger justifying the divisions used in the global reduction.
- `docs/appendices/C_FINITE_CERTIFICATES.md` — definition of the finite obstruction polynomials and the modular Bezout/Mignotte certificate principle.
- `docs/appendices/D_VALUED_FIELD_AND_FLEX_CLASSIFICATION.md` — valued-field realization, prime selection, and Newton-polygon classification of all large-degree flex branches.
- `docs/appendices/E_MEDIUM_PARTNER_AND_CORE.md` — medium-flex congruences, partner valuation lemmas, and core-root selection.
- `docs/appendices/F_INTEGRAL_AND_EXTREME_BRANCHES.md` — exclusions of the integral and extreme flex branches.
- `docs/appendices/G_HENSEL_NEWTON.md` — the Hensel/Newton estimate used in the selected local branches.
- `docs/appendices/H_LOCAL_LIFTS.md` — local lift estimates for the selected medium core roots and the associated `Z`/`W` estimates.
- `docs/appendices/I_FORMAL_GROUP_AND_FINAL_CONTRADICTION.md` — formal-group valuation lemma, arithmetic exclusions, and final contradiction.
- `docs/appendices/J_CERTIFICATE_MANIFEST.md` — proof-critical certificate commands, expected pass strings, and hashes.
- `docs/appendices/K_DEPENDENCY_GRAPH.md` — logical dependency graph and suggested human review order.
- `docs/appendices/L_WORKED_EXAMPLES.md` — two fully numerical worked examples (finite certificate at d = 5; prime selection at d = 61, all numbers script-produced) plus the extended certificate ranges.
- `artifacts/` — exact finite and symbolic certificate artifacts.
- `scripts/` — exact certificate verifiers.

The package contains the full proof structure from global reduction through the finite certificates, large-degree branch analysis, local lifts, final formal-group contradiction, and reproducibility manifest.

## Reading across documents

Two conventions to keep straight when comparing this package with the repository
material in `../repo_context/` and the Corollary S documents in `../docs/`:

- **The eliminant normalization.**  This package (like the certificate scripts and the
  one-page skeleton) writes the bitangent eliminant as `E = p' · Cof` (diagonal counted
  once). The repository deck writes `E_d = (p_d')² · Cof_d` ("cusp toll 2"). Only the
  `p'`-power bookkeeping differs; the residual squarefree part — hence the content of
  T1 — is identical.
- **Letter reuse.**  The repository certifies the same structural statements at
  `d = 4..12` as *locks B3 (T1), B4 (T2)*; this package's T2 is the all-`d` theorem
  strengthening that lock. The file `../repo_context/CONTEXT.md` maps every repository
  citation used here to its dependency status.

## External sources

The seed family of this proof comes from Alexis Gallagher's one-parameter Keller
family (Zenodo record, DOI `10.5281/zenodo.21479195`), which in turn builds on the
Alpöge counterexample of 19 July 2026. This package relies only on the polynomial
`p_d` itself and re-verifies every property it uses (see `docs/PROOF.md` §1).
Full links and [rely on]/[context] tags for all external sources are collected in
`../REFERENCES.md`.

## Verification commands

The proof-critical certificate checks are:

```bash
bash scripts/verify_standalone_proof.sh
```

This runs:

```bash
python3 scripts/verify_local_identity_certificates.py
python3 scripts/verify_gcd_certificate_artifact.py
python3 scripts/verify_finite_modular_certificates.py
python3 scripts/verify_appendix_supplements.py
python3 scripts/check_t2_flex_locus.py
```

and ends with:

```text
STANDALONE_PROOF_CERTIFICATE_CHECKS_PASS
```

An optional consistency spot check beyond the certified finite range remains
separate from the proof certificate wrapper (about 31 s per degree at d = 61..66,
not part of any verification tier):

```bash
python3 scripts/check_gcd_beyond_range.py
```

The optional experimental scan remains separate from the proof certificates:

```bash
python3 scripts/experimental_branch_sanity_check.py --max 100
```
