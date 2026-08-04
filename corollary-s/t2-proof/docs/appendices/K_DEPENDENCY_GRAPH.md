# Appendix K. Logical dependency graph and review route

This appendix summarizes the proof dependencies in the order in which a human reviewer can check them.

---

## K.1. Statement being proved

The theorem is the direct T2 nonincidence statement for

$$
p_d(t)=2t-3t^2+t(1-t)\left(t^{d-2}-\frac6{d(d+1)}\right), \qquad d\ge4.
$$

It asserts that there are no distinct finite `a,b in overline(Q)` satisfying

$$
p_d'(a)=0, \qquad p_d(a)=p_d(b), \qquad \Phi_d(b)-\Phi_d(a)-(b-a)p_d(a)=0.
$$

---

## K.2. Global reduction dependencies

1. **Squarefreeness and boundary exclusions** — Appendix B proves that at a hypothetical T2 point,
   $$
   a\ne0, \qquad b\ne0, \qquad r=b/a\ne0, \qquad r\ne1, \qquad ar\ne1, \qquad B_d(a)\ne0.
   $$

2. **Divided-difference equations** — Appendix A derives the identities giving
   $$
   C=Q_1=Q_2=0
   $$
   at every T2 point.

3. **Quadratic core and solved power** — Appendix A eliminates `z=r^d` from `Q_1,Q_2` and obtains
   $$
   K_d(a,r)=0, \qquad r^d=Z_d(a,r).
   $$

4. **Legal divisions** — Appendix B shows that every denominator or resultant factor used in this reduction is nonzero at a hypothetical T2 point.

Thus every T2 point gives

$$
C_d(a)=0, \qquad K_d(a,r)=0, \qquad r^d=Z_d(a,r).
$$

---

## K.3. Finite range dependencies

For `4 <= d <= 60`:

1. Appendix C defines the primitive integer polynomials `C_d` and `H_d`.
2. A T2 point would imply `C_d(a)=H_d(a)=0`.
3. The finite certificate artifact supplies modular Bezout identities and Mignotte-bound margins.
4. Lemma C.1 proves that these certificates imply
   $$
   \gcd_{\mathbb Q[a]}(C_d,H_d)=1.
   $$

Therefore no T2 point exists for `4 <= d <= 60`.

---

## K.4. Large-degree branch dependencies

For `d >= 61`:

1. **Prime choice and valued field** — Appendix D chooses `ell > 3` dividing `d(d+1)` and embeds a hypothetical T2 point into an `ell`-adic valued field.

2. **Flex classification** — Appendix D classifies all flexes by the Newton polygon of `P_d'`.

   If `ell | d`, the branches are:
   - one integral branch;
   - `d-3` medium branches;
   - one extreme branch.

   If `ell | d+1`, the branches are:
   - one integral branch;
   - `d-2` medium branches.

3. **Medium branch analysis** — Appendix E proves the medium flex congruences, partner valuation `v(r)=0`, and core-root selection
   $$
   r\equiv -2\pmod{\mathfrak m}.
   $$

4. **Non-medium branch exclusions** — Appendix F excludes all integral branches and the extreme branch.

Thus every large-degree T2 point would lie on a selected medium branch with `r equiv -2 modulo mathfrak m`.

---

## K.5. Local and formal-group dependencies

1. **Hensel/Newton principle** — Appendix G states the lifting estimate used to control the selected core root.

2. **Local lifts** — Appendix H proves:

   On the `d`-side,
   $$
   r+2-x-\frac{2d}{x}\in x^{d-3}O, \qquad Z_d(a,r)-1+3d\in x^{d-2}O.
   $$
   Hence
   $$
   v(r^d-1+3d)>v(d).
   $$

   On the `d+1`-side,
   $$
   r+2+\frac32x^2\in x^3O, \qquad W-1+3(d+1)\in (d+1)xO+(d+1)^2O,
   $$
   where `W=rZ_d(a,r)`. Hence
   $$
   v(r^{d+1}-1)=v(d+1).
   $$

3. **Formal-group valuation** — Appendix I proves the valuation formula for `(1+u)^N-1` and shows that in both selected medium branches the resulting valuation is not the value forced by Appendix H.

Therefore the selected medium branches are impossible.

---

## K.6. Full proof conclusion

The proof covers all degrees and all branches:

- `4 <= d <= 60`: excluded by finite certificates.
- `d >= 61`: all flex branches are classified; integral and extreme branches are excluded; selected medium branches contradict the formal-group valuation.

Hence Theorem T2 holds for every integer `d >= 4`.

---

## K.7. Suggested review order

A reviewer who wants to audit the proof efficiently can proceed in this order:

1. Appendix B: boundary exclusions and legal divisions.
2. Appendix A: global algebraic reduction to `C=0`, `K=0`, `r^d=Z`.
3. Appendix C: finite certificate principle and verifier meaning.
4. Appendix D: prime choice and Newton-polygon flex classification.
5. Appendix E: medium partner valuations and core-root selection.
6. Appendix F: integral and extreme branch exclusions.
7. Appendix H: local lift estimates.
8. Appendix I: formal-group valuation and final contradiction.
9. Appendix J: certificate manifest and reproducibility commands.

Appendix G is a general local lifting lemma used by Appendix H.
