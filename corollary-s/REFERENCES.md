# References

External sources cited anywhere in this bundle. Tags: **[rely on]** = a stated
ingredient of the package's argument is taken from the source (always with an
independent internal certification); **[context]** = history, attribution, or parallel
work; nothing in the proof depends on it.

**[1]** L. Alpöge, announcement of an explicit counterexample to the Jacobian
conjecture in dimension three — opening line of the post: "Hello there the
Jacobian conjecture is false" — X (Twitter), 19 July 2026.
https://x.com/__alpoge__/status/2079028340955197566  — **[context]** (the original
counterexample; the seed polynomial built from it reaches this bundle through [2]).
The post credits the question to Akhil Mathew and the example to Fable (as
recorded in [4]'s introduction). No detailed write-up by the author had appeared
as of 4 August 2026; public technical accounts: [2], [4], [14].

**[2]** A. Gallagher, *An infinite family of counterexamples to the Jacobian
Conjecture in dimension three: every generic fiber degree n ≥ 3 occurs*, preprint,
20 July 2026. DOI: https://doi.org/10.5281/zenodo.21479195; code and certificates:
https://github.com/algal/jacobianfun; explainer: https://jacobianfun.org/jacobian-explained.
— **[rely on]**: the maps `F_d` in the normalization `b = c = 1` — polynomiality,
`det JF_d = 1`, generic fiber degree `d+1` (Thm 1, Prop 1, Cor 1 there). These three
properties are independently certified inside this bundle for all `d`
(`verification_scripts/generic_I1.py`, `check_keller2.py`, `check_keller3.py`).

**[3]** O.-H. Keller, *Ganze Cremona-Transformationen*, Monatsh. Math. Phys. **47**
(1939), 299–306;  L. A. Campbell, *A condition for a polynomial map to be
invertible*, Math. Ann. **205** (1973), 243–248;  A. van den Essen, *Polynomial
Automorphisms and the Jacobian Conjecture*, Progress in Mathematics **190**,
Birkhäuser, 2000.  — **[context]** (Jacobian conjecture and Keller-map background).

**[4]** *A Counterexample to the Jacobian Conjecture* (unsigned institutional
expository note), https://ulam.ai/research/jacobian.pdf, 20 July 2026.
— **[context]** (independent verification account of the announced counterexample:
a properness refinement for the family (Prop 2.1, Thm 2.2 there), the image
complement of the base map (Thm 4.2 there: the omitted set is the curve
{(1/(3t²), 2/t, 2t/3)} — the same fiber this bundle's scripts recompute, at
t = 3C, cf. the one-page document, §1), and the parametrized family form
(Thm 5.1 there). The same note also constructs, independently of [2], a
nonproper Keller map ℂ³ → ℂ³ with the three-point collision at every generic
fiber degree ≥ 3 (Thm 5.2, Cor 5.3 there). Cited as landscape content of the
source; nothing in this bundle uses it.)

**[5]** D. Speyer, *The new counterexample to the Jacobian conjecture*, Secret
Blogging Seminar, 20 July 2026.
https://sbseminar.wordpress.com/2026/07/20/the-new-counterexample-to-the-jacobian-conjecture/
— **[context]** (public discussion thread).

**[6]** *Galois structure of the new counterexample to the Jacobian conjecture*,
MathOverflow question 513387, July 2026. https://mathoverflow.net/questions/513387
— **[context]**.

**[7]** MathOverflow discussion 513440, July 2026.
https://mathoverflow.net/questions/513440  — **[context]** (public thread where the
threshold/chamber analysis underlying Corollary S was first posted, 22 July 2026).

**[8]** Z. Jelonek, *On mappings with Jacobian one*, preprint
arXiv:2607.20597 [math.AC], 22 July 2026. https://arxiv.org/abs/2607.20597
— **[context]** (Keller maps organized as a parameter space: every irreducible
component of the set A(n, d) of polynomial maps with Jacobian 1 consists
generically of automorphisms or generically of counterexamples to the Jacobian
conjecture and has dimension at least n² − 1; if X(n, d) is irreducible and
n ≥ 3, d ≥ 6, a generic element is a counterexample).

**[9]** P. Migus, *Generic degrees of real polynomial Keller maps with non-dense
image*, preprint arXiv:2607.21572 [math.AG], v1 23 July 2026, v2 30 July 2026.
https://arxiv.org/abs/2607.21572  — **[context]** (real side: in every dimension
n ≥ 3, the possible generic degrees of real Keller maps with non-dense image are
exactly the even integers d ≥ 4, realized in dimension three by an explicit
family G_d no member of which omits a half-space. The bundle's stronger reading
— no chamber of the tower is surjective over ℝ — is deck-sourced (Note 22,
`repo_context/`); the closing remark of the one-page document records the
bundle-supported real failures at n = 3, 4.)

**[10]** H. Bass, E. H. Connell, D. Wright, *The Jacobian Conjecture: reduction
of degree and formal expansion of the inverse*, Bull. Amer. Math. Soc. (N.S.)
**7** (1982), no. 2, 287–330.  — **[context]** (the classical degree-reduction
to cubic-homogeneous Keller form; used as the route in [17]).

**[11]** Z. Jelonek, *The set of points at which a polynomial map is not proper*,
Ann. Polon. Math. **58** (1993), no. 3, 259–266. https://eudml.org/doc/262458
— **[context]** (the non-properness set S_F is either empty or a uniruled
hypersurface; classical companion to [8]).

**[12]** The Stacks Project, §37.44 *Applications of Zariski's Main Theorem, I*
(Tag 0F2P) — Lemma 37.44.1 (Tag 02LS): a morphism of schemes is finite iff it is
proper with finite fibres, iff it is proper and locally quasi-finite.
https://stacks.math.columbia.edu/tag/0F2P  — **[context]** (the
proper-plus-quasi-finite criterion cited by [4]).

**[13]** K. Zwart, *Mathieu's approach to the Jacobian Conjecture*, preprint
arXiv:2511.16561 [math.RT], 20 November 2025. https://arxiv.org/abs/2511.16561
— **[context]** (background on Mathieu's approach; the failure for SU(3) is
recorded as a direct consequence of the counterexample in [16]).

**[14]** T. Tao, *A digestion of the Jacobian conjecture counterexample*,
What's New (blog), 21 July 2026.
https://terrytao.wordpress.com/2026/07/21/a-digestion-of-the-jacobian-conjecture-counterexample/
— **[context]** (expository account of the announced counterexample).

**[15]** T. Shaska, *Graded Keller maps and the Jacobian Conjecture*, preprint
arXiv:2607.20210 [math.AG], v1 22 July 2026, v2 25 July 2026.
https://arxiv.org/abs/2607.20210  — **[context]** (the announced map is
equivariant for the weights (1, −1, −2); positive-weight equivariant Keller
maps — and, in dimension two, all sign patterns — are automorphisms).

**[16]** Z. Zhang, *Direct Consequences of the Three-Dimensional Counterexample
to the Jacobian Conjecture*, note, 20 July 2026.
https://zzhang-iu.github.io/papers/direct-consequences-jacobian/  — **[context]**
(direct corollaries: the Mathieu conjecture fails for SU(3); the Gaussian
Moments Conjecture, Zhao's Vanishing Conjecture, and the Image Conjecture each
fail in some finite dimension).

**[17]** C. D. Long, *Small Counterexamples to the Gaussian Moments Conjecture*,
preprint arXiv:2607.18186 [math.PR], 20 July 2026.
https://arxiv.org/abs/2607.18186  — **[context]** (explicit Gaussian-moments
failures in every dimension n ≥ 3, not derived from the announced map; a
Bass–Connell–Wright reduction [10] of that map gives a conservative
cubic-homogeneous counterexample in 79 variables, hence GMC(158) fails).

**[18]** Formal verification around the announced counterexample: pull request
#4474 (*feat: add Jacobian disproof*) to `google-deepmind/formal-conjectures`,
July 2026, https://github.com/google-deepmind/formal-conjectures/pull/4474;
the Lean 4 repository `deancureton/jacobian` (with the formal theorem
`not_jacobianConjecture_all_char`), https://github.com/deancureton/jacobian;
and the audit repository `DrAlexHarrison/jacobian-anatomy`,
https://github.com/DrAlexHarrison/jacobian-anatomy.  — **[context]** (community
Lean 4 work; independent of, and not used by, this bundle's certificate scripts).

**[19]** G. Meng, L. Yang, *A five-variable counterexample to the Hessian
conjecture, and the low-dimensional status of the Jacobian and Hessian
conjectures*, preprint arXiv:2607.22198 [math.AC], v1 24 July 2026, v2 27 July
2026. https://arxiv.org/abs/2607.22198  — **[context]** (HC₅ fails: an explicit
five-variable polynomial of total degree 14 with constant Hessian determinant
128; the Hessian-conjecture status becomes true for n ≤ 3, false for n ≥ 5, and
open only at n = 4, with exactly JC₂ and HC₄ unsettled and HC₄ ⇒ JC₂.
Terminology caution: there n is the ambient dimension, whereas this bundle's n
is the generic fiber degree.)

**[20]** D. E. Speyer, *The geometry and structure of Gallagher's counterexamples
to the Jacobian Conjecture*, note, July 2026.
https://sbseminar.wordpress.com/wp-content/uploads/2026/07/jacobiantangentsweep.pdf
— **[context]** (a write-up of the "tangent sweep" construction behind [2]'s
family; distinct from the discussion thread [5]).

**Classical note (unnumbered).** The fact that the only consecutive 3-smooth
integer pairs are (1,2), (2,3), (3,4), (8,9) — equivalently |3^b − 2^a| = 1 has
only the four elementary solutions — is a 1343 theorem of Levi ben Gerson. It is
used in `docs/N1_SQFREE_ALL_D.md` as Lemma 3, with a self-contained elementary
proof there.

*Content notice for this file: the bibliographic data above were
compiled against the live sources on 4 August 2026.*
