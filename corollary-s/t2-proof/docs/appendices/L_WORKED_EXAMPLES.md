# Appendix L. Worked examples

This appendix runs the machinery of the proof on two concrete instances end to end,
with real numbers. It contains no new mathematics; every number printed below is
produced by the stated script, and rerunning the script reproduces the block exactly.

---

## L.1. The finite certificate at `d = 5`

Appendix C proves `gcd(C_d, H_d) = 1` over `Q` for `4 <= d <= 60` by Bézout
certificates modulo several primes plus a Mignotte bound. Here is what that looks
like at `d = 5`. Produced by:

```bash
python3 scripts/example_finite_d5.py
```

```text
Appendix L.1 -- the finite modular certificate at d = 5
  (numbers below are read from the stored artifact and re-checked here)

  C_5(a), primitive integer flex polynomial (degree 4):
    (9)*a^0 + (-28)*a^1 + (20)*a^3 + (-25)*a^4
  H_5(a), primitive integer obstruction polynomial (mod C-part) (degree 3):
    (10304883891123156)*a^0 + (-42908087358738257)*a^1 + (45376052950705810)*a^2 + (-26040523469629870)*a^3

  Mignotte: |C_5|^2 = 1890;  (bound for factor coeff. sup-norm)^2 = 483840;
  so any nonconstant rational factor of C_5 has a coefficient |c| <= 695 (rounded down).

  Bézout primes used: [13, 17, 23];  product = 5083 > 695 (beats the bound)

  p = 13: S = [2], T = [10, 9]
       S*C_5 + T*H_5 mod 13 = [1, 0, 0, 0, 0]  ->  identity holds (== [1])
  p = 17: S = [2, 6, 16], T = [0, 14, 16, 15]
       S*C_5 + T*H_5 mod 17 = [1, 0, 0, 0, 0, 0, 0]  ->  identity holds (== [1])
  p = 23: S = [17, 20, 19], T = [20, 13, 16, 8]
       S*C_5 + T*H_5 mod 23 = [1, 0, 0, 0, 0, 0, 0]  ->  identity holds (== [1])

EXAMPLE_FINITE_D5_PASS
```

How to read it: at each prime `p`, the displayed polynomials `S, T` certify
`gcd(C_5, H_5) = 1` over `GF(p)` (a common factor would have to divide the constant 1).
If `C_5, H_5` shared a nonconstant factor over `Q`, that factor divides `C_5`, so by
Mignotte it would have a coefficient of size at most 695; but the same factor persists
modulo each of 13, 17, 23, so every such coefficient is divisible by `5083 = 13·17·23`
— hence zero, contradicting the bound. The full batch for `4 <= d <= 60` is stored in
`artifacts/finite_modular_certificates_4_60.json` and re-verified from the proof's own
formulas by the checks of J.1.2 and J.1.3.

---

## L.2. The prime selection of Lemma D.2 at `d = 61`

For the large-degree stage one needs a prime `ell > 3` dividing `d(d+1)` (Lemma D.2).
The smallest live instance of the whole `ell`-adic argument is `d = 61`. Produced by:

```bash
python3 scripts/example_ladic_d61.py
```

```text
Appendix L.2 -- Lemma D.2 made concrete
----------------------------------------
  d = 61:  d(d+1) = 3782 = 2 * 31 * 61
    primes > 3 dividing d(d+1): [31, 61]  (Lemma D.2 guarantees a nonempty list for d >= 61)
    take ell = 31 (any candidate prime works):  v_31(M) = 1 = q;  it divides the d+1 side (v_31(d) = 0, v_31(d+1) = 1)
    Newton data of P_d'(t) at ell = 31:
      t^0: coefficient 7558, v_31 = 0
      t^1: coefficient -22680, v_31 = 0
      t^59: coefficient 226920, v_31 = 1
      t^60: coefficient 230702, v_31 = 1
    generic q >= 2 inequality: ell^q = 31  vs  q(ell-1)+3 = 33  ->  FAILS: the q = 1 subcases of Appendix I are needed

  d = 245:  d(d+1) = 60270 = 2 * 3 * 5 * 7^2 * 41
    primes > 3 dividing d(d+1): [5, 7, 41]  (Lemma D.2 guarantees a nonempty list for d >= 61)
    take ell = 7 (any candidate prime works):  v_7(M) = 2 = q;  it divides the d side (v_7(d) = 2, v_7(d+1) = 0)
    Newton data of P_d'(t) at ell = 7:
      t^0: coefficient 120534, v_7 = 0
      t^1: coefficient -361608, v_7 = 0
      t^243: coefficient 14705880, v_7 = 2
      t^244: coefficient 14766150, v_7 = 4
    generic q >= 2 inequality: ell^q = 49  vs  q(ell-1)+3 = 15  ->  holds; generic arguments apply

EXAMPLE_LADIC_D61_PASS
```

How to read it: the valuation table of `P_d' (D.2)` at `ell = 31` has shape
`(0, 0, 1, 1)` at exponents `(0, 1, 59, 60)`, so the Newton polygon is the lower hull
`(0,0) -> (1,0) -> (60,1)`: a flat segment of width 1 at height 0 (**one** integral
flex root, a unit), then a segment of width 59 and slope `1/59` — the remaining
**59** flex roots have valuation `-1/59`. This is the medium case of Appendix D
(`ell | d+1`: one integral root plus `d-2 = 59` medium roots with
`v(a) = -q/(d-2) = -1/59`), fed into the selected-branch
analysis of Appendices E–I with `q = 1`. Because the generic inequality
`ell^q > q(ell-1)+3` fails at `(ell, q) = (31, 1)`, `d = 61` runs through the explicit
`q = 1` subcase arguments of Appendix I rather than the generic estimates — this is the
minimal instance where the subcases are load-bearing. The contrast instance `d = 245`
(`ell = 7, q = 2`) shows a row where the generic inequality holds.

---

## L.3. Extended certificate ranges (corridors N1 and N2)

The enclosing review bundle extends the two certified corridors beyond this package's
base ranges. All records below are produced and frozen in the bundle; each row lists
its verifier (rerun commands in the bundle `RUNBOOK.md`).

| certificate | range | method | result | artifact (bundle `artifacts/`) | verifier |
|---|---|---|---|---|---|
| SQFREE extended | `d = 62..300` | exact `gcd(p'_d, p''_d)` over Q | 239/239 gcd = 1 (max 48 ms per `d`) | `sqfree_extended_62_300.json` (frozen, input hashes embedded) | `verification_scripts/extended/check_sqfree_extended.py`, frozen/verified by `verify_sqfree_extended.py` (`SQFREE_EXTENDED_VERIFY_PASS`) |
| SQFREE cross-check | same | pure-stdlib GF(p) arithmetic, 24 primes per `d` (12 replay + 12 fresh ≥ 10007) | `PP_MOD_SQFREE_CROSSCHECK_PASS`; one good prime per `d` already proves the rational gcd | `sqfree_extended_mod_crosscheck.jsonl` | `verification_scripts/third_party/pp_mod_sqfree.py` |
| T1 extended | odd `d = 13..25` | eliminant `E = p'·Cof` mod 6 fresh primes per `d`; degrees/squarefree/coprimality | all `d` pass at ≥ 5 primes (`T1_EXTENDED_d{d}_PASS`) | `t1_extended_odd.json` (frozen, input hash embedded) | `verification_scripts/extended/t1_extended_mod.py`, frozen/verified by `verify_t1_extended.py` (`T1_EXTENDED_VERIFY_PASS`) |
| Second engine (full pass) | all ranges above + finite `d = 4..60` | pure Python stdlib, zero CAS: 554 Bézout identities (A0), det `JF` exact `d = 2..12` (A1), SQFREE `d = 2..61` + agreement to `d = 300` (A2), T1 from scratch `d = 5..11` (A3), displayed identities (A4), roundtrips (A5) | `THIRD_PARTY_VERIFY_PASS` (~11 s) | `verification_scripts/third_party/third_party_log.json` | `verification_scripts/third_party/run_all.py` (self-tested engine in `pp_poly.py`) |

Recorded bad-reduction primes (isolated; expected; rational verdicts unaffected —
see the one-good-prime principle in C and §11, item 3): SQFREE cross-check
`d = 111 @ 1009`, `d = 137 @ 10099` (fresh set), `d = 260 @ 1051`;
T1 modular `d = 15 @ 1013`, `d = 19 @ 1031`.

Combined with this package's base ranges (SQFREE `d = 2..60` in
`verification_scripts/check_sqfree_holes.py`; T1 exact at odd `d = 5, 7, 9, 11` in
`verification_scripts/check_t1_exact.py`), the certified corridors now read:

- **N1 (SQFREE):** `p'_d` squarefree for **all `d = 2..300`**, realizing the odd
  chambers of Corollary S through `n = 301`. (Corridor N1 was since closed
  outright — Theorem N1, bundle `docs/N1_SQFREE_ALL_D.md`: `p'_d`
  is squarefree for every `d >= 2`; these exact records now serve as
  independent machine corroboration.)
- **N2 (T1):** `Cof_d` squarefree and coprime to `p'_d` at **all odd `d = 5..25`**,
  realizing the even chambers through `n = 26`.
