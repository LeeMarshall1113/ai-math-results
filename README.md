# ai-math-results

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23748157.svg)](https://doi.org/10.5281/zenodo.23748157)

**Computer-assisted mathematical results, each shipped with its certificates and a checker you can run yourself**, plus December 2026 proof papers on invariant subspaces, Borel graphs, convex geometry and number theory (see [Proof papers](#proof-papers-december-2026)).

By Lee Marshall, produced with AI assistance (Claude, Anthropic). The rule of this repository: you should not have to trust us. Every folder states exactly what is proved, what earlier work exists, and what the check does and does not cover.

**Not a mathematician?** Try the [interactive page](https://leemarshall1113.github.io/ai-math-results/) (four of the problems as things you can play with), or read [In plain words](PLAIN-LANGUAGE.md): what each result says, why it mattered, and why a computer-checked proof can be trusted.

**All records:** [Zenodo community lee-marshall-math](https://zenodo.org/communities/lee-marshall-math) · ORCID [0009-0002-3071-6328](https://orcid.org/0009-0002-3071-6328)

**Status at a glance:** 2 results reviewed by a domain expert · 2 with Lean 4 components · 7 with proofs checked by the formally verified checker `cake_lpr` · none peer reviewed by a journal yet.

## Start here: check one in a minute

```
git clone https://github.com/LeeMarshall1113/ai-math-results
cd ai-math-results/results/ulam-explicit-radius && python certify.py          # about 1 s
cd ../thickness-k14/code && bash check_all.sh                                  # about 1 min
cd ../../polygon-n4/proof/indep3 && python -I check3.py                        # about 5 min, standard library only
```

## Headline results

### New (December 2026): the exact size of networks that select the three largest elements
U_3(n), the least number of comparators in a network that moves the three largest of $n$ inputs to three fixed lines, equals $2n-6+\lceil\log_2(n-2)\rceil$ for all $n\ge 4$. The upper bound is Yao's; Tomar proved equality for $n\le 18$ and conjectured it for all $n$. This supersedes the last-merger bound below.

- **Evidence:** A written proof requiring no computer search. OpenAI Codex found the proof; Claude wrote the manuscript and refereed it, and a separate Codex session also refereed it. Both referees ran computer checks, included as code. Only AI models have refereed the proof so far. It awaits human review.
- **Check:** Download `code.zip` from the Zenodo record and follow its README.
- **Links:** [folder](results/yao-selection-networks) · [DOI 10.5281/zenodo.25642117](https://doi.org/10.5281/zenodo.25642117)

### New (December 2026): f-vectors of 6-polytopes are unimodal
Every convex 6-polytope satisfies $f_2-f_1\ge 14$, with equality only for the simplex, so by duality the f-vector of every 6-polytope is unimodal. Unimodality was known up to dimension 5 and is false from dimension 8. A second argument gives $f_1<f_2$ for every $d$-polytope with $d\ge 6$, which settles Björner's outer-quarters conjecture for $d\le 9$.

- **Evidence:** a written proof that splits $2(f_2-f_1)$ into local terms, one per vertex, each bounded in two independent ways; reviewed line by line by AI agents. No independent human expert has checked it yet.
- **Check:** the paper is on Zenodo; there is no separate runnable check.
- **Links:** [folder](results/fvec6-polytopes) · [DOI 10.5281/zenodo.25608344](https://doi.org/10.5281/zenodo.25608344) (all versions)

### New (December 2026): double-lattice packings of every odd regular polygon, conditionally
For regular polygons with an odd number of sides $n\ge 7$, we reduce the optimality of the double lattice to explicit local inequalities. For odd $n\ge 15$ the conclusion holds under stated hypotheses; with the earlier bounds for $n=7,9,11,13$ it extends to every odd $n\ge 7$. This is conditional: several hypotheses and checking steps are still open and are listed in the paper.

- **Evidence:** computer-assisted, with a frozen archive of certificates and a receipts bundle whose hashes verify. Produced with AI agents and reviewed by AI agents; no independent human expert has checked the proofs, and it is not peer reviewed.
- **Check:** the archive (89 MB) and receipts are on Zenodo only; see the folder for what the manifests cover.
- **Links:** [folder](results/allodd-polygons) · [DOI 10.5281/zenodo.25554413](https://doi.org/10.5281/zenodo.25554413)

### Superseded (December 2026): A last-merger bound for three-element selection networks
_Superseded by the exact formula above; kept for the record._

We prove that any comparison network selecting the three largest of $n$ keys needs at least $2n-6+\lfloor\log_2 n\rfloor$ comparisons for $n\ge 5$, within one comparison of Yao's upper bound. The bounds coincide at $n=2^j, 2^j+1, 2^j+2$ for every $j\ge 3$. The exact values for $j\ge 5$ are new to our knowledge, while Tomar's computations had already established the cases $j=3,4$.

- **Evidence:** A written proof requiring no computer search, with separate computational checks of small cases. OpenAI Codex found the proof and Claude independently checked it. Only AI models have refereed the proof so far. It awaits human review.
- **Check:** Download `yao-lastmerger-code.zip` from the Zenodo record, extract it and run `python reproduce.py` with NumPy installed. The checks take a few minutes.
- **Links:** [DOI 10.5281/zenodo.25500096](https://doi.org/10.5281/zenodo.25500096).

### New (December 2026): packing regular polygons with 9, 11 and 13 sides
How much of the plane can identical regular polygons cover without overlapping? For each of these three shapes, the proposed upper bound matches a double lattice: two repeating arrangements of the shape that fit together. If the argument holds, no packing can do better, even with free rotation and no repeating pattern.

- **Evidence:** joining the polygon centres forms triangles whose areas control the density. An interval calculation checks whole ranges of configurations, splitting them as needed and recording a certificate (a checkable record) for each estimate. Computer-assisted; the written arguments were reviewed by AI referees and await human refereeing.
- **Check:** the full certificate trees (several GB) are available on request through Zenodo or a GitHub issue until their release with a forthcoming more general result. No runnable check is published yet.
- **Links:** [DOI 10.5281/zenodo.25474380](https://doi.org/10.5281/zenodo.25474380)

### New (December 2026): a packing of Reuleaux triangles denser than any double lattice
A repeating pattern of identical Reuleaux triangles (rounded, curved triangles) in three orientations covers about 92.96% of the plane. A certificate shows every double lattice (two repeating arrangements of the shape that fit together) covers at most 92.8343%.

- **Evidence:** an explicit closed-form construction of density about 0.929567; an interval certificate for the double-lattice bound; a second certificate proving, for each finite period, strict local optimality up to moving the whole packing. Not yet peer reviewed.
- **Check:** code and reference outputs accompany the record on Zenodo.
- **Earlier work:** Atkinson, Jiao and Torquato (Phys. Rev. E 86 (2012) 031302, [arXiv:1405.0245](https://arxiv.org/abs/1405.0245)) studied curved triangles, including the Reuleaux triangle at k = 1/√3. Their main text reports dense packings for nearby members of that family (k measures the curvature of the sides) but gives no density for the Reuleaux triangle itself. We have not consulted their Supplemental Material.
- **Links:** [DOI 10.5281/zenodo.25474565](https://doi.org/10.5281/zenodo.25474565)

### New (December 2026): affine maps that collapse no orbit
A negative answer to a question asked by Frick (2017) and by Blagojević, Frick and Sadovek (2026): for every r divisible by 6, 10 or 14, every dimension d ≥ 1 and every k in the range from their threshold up to rd/2, there is an affine map from the k-fold join of the 2r-cycle to ℝ^d, with integer vertex labels, that collapses no Z/r-orbit. Explicit base cases r = 6, 10, 14 plus a lifting argument.

- **Evidence:** exact verification of each base case (r = 10: all 320,000 face representatives; r = 14: a certificate with rigorous error bounds, plus an independent exact replay of about 964 million faces); hostile AI referee reads. Not yet peer reviewed.
- **Check:** `python verify.py`, `python verify10.py`, `python verify14.py` in the repository (each under 10 s).
- **Links:** [repository](https://github.com/LeeMarshall1113/affine-orbit-collapse) · [release v2.0](https://github.com/LeeMarshall1113/affine-orbit-collapse/releases/tag/v2.0) · [DOI 10.5281/zenodo.24990982](https://doi.org/10.5281/zenodo.24990982)

### New (December 2026): graphs with no triangles or 4-cycles (Erdős #573)
limsup ex(n, {C3, C4}) / (n/2)^{3/2} ≥ 1.0000968…, up from 1.0000452… (Howe, Huffman, Kohlmeyer and Kruer, Nov 2026). Their construction and girth proof are used unchanged; the improvement is a larger parameter set that their argument allows.

- **Evidence:** exact rational constants; an exact girth ≥ 5 check of the full 859,995-vertex graph (about 6 min, one core); hostile AI referee read.
- **Check:** `python vcheck.py 659 1,2,3,4,5,6,7 1,2,3,4,5,6,7,8,9,10,11` in `code/`.
- **Links:** [repository](https://github.com/LeeMarshall1113/c3c4-free-bound) · [release v1.0](https://github.com/LeeMarshall1113/c3c4-free-bound/releases/tag/v1.0) · [DOI 10.5281/zenodo.24990979](https://doi.org/10.5281/zenodo.24990979)

### Regular heptagons: the double lattice is the densest packing
Every packing of congruent regular heptagons in the plane has density at most the Kuperberg double-lattice density (2/97)(−111 + 492u − 356u²), u = cos(π/7), about 0.8927. This was the conjectured optimum; local optimality is due to Kallus–Kusner, and the method follows Hales–Kusner for the pentagon.

- **Evidence:** rigorous interval branch-and-bound plus a certified tube of 1,530 charts. Version 1.3 of the Zenodo record adds a stored certificate for the 99-slice sweep (99 tapes) with a separate checker in Arb ball arithmetic. Not formally verified, not peer reviewed, and the geometric lemmas have not been reviewed by a human referee. A [third party](https://github.com/bochencs/pc854-regular-heptagon-packing-proof) reports that an independent clean-room re-sweep of an earlier release closed all 99 of 99 roots with none stuck.
- **Check:** the certificate, checker and `verify_release.sh` are in the v1.3 Zenodo record; the folder here holds the earlier sweep code (`cd results/heptagon-packing`, then see the README).
- **Links:** [folder](results/heptagon-packing) · [standalone repository](https://github.com/LeeMarshall1113/heptagon-packing) · [DOI 10.5281/zenodo.25703991](https://doi.org/10.5281/zenodo.25703991) (v1.3) · [all versions 10.5281/zenodo.24451167](https://doi.org/10.5281/zenodo.24451167)

### No two-intersection set of type (2,5) in PG(3,9)
No set of points of PG(3,9) meets every line in exactly 2 or exactly 5 points (so no set of type (2,5) or (5,8) with respect to lines). Stated as the first open case by Gavrilyuk–Matkin (2018) and Ihringer (2025).

- **Evidence:** SAT with cube splitting; every refutation has an LRAT proof checked by `cake_lpr`; full local regeneration; adversarially reviewed by OpenAI's GPT, run through Codex (no human referee yet). The planar classification agrees with Penttila–Royle's (Des. Codes Cryptogr. 6 (1995)) in class counts and stabiliser orders; no point-by-point comparison.
- **Check:** `cd results/pg39-type25`, then the replay scripts in the README (about 11 min, one thread).
- **Links:** [folder](results/pg39-type25) · [standalone repository](https://github.com/LeeMarshall1113/pg39-type25) · [DOI 10.5281/zenodo.24451165](https://doi.org/10.5281/zenodo.24451165) · [certificates DOI 10.5281/zenodo.24259948](https://doi.org/10.5281/zenodo.24259948)

### The Agaev–Chebotarev polygon conjecture, n = 4
Λ₄ = S₄. Together with n ≤ 3 (2005) and Chebotarev's disproof for n ≥ 5 (2026), this settles the conjecture. An earlier computer-assisted proof by D. Z. Liu is credited in the folder.

- **Evidence:** reviewed by a domain expert. Exact certificates for 836 face inequalities; two independent full replays (one using only the Python standard library) plus a partial third check.
- **Check:** `cd results/polygon-n4/proof && bash fullcheck.sh`, or `cd indep3 && python -I check3.py` (about 5 min).
- **Links:** [folder](results/polygon-n4) · [DOI 10.5281/zenodo.23748158](https://doi.org/10.5281/zenodo.23748158)

### Collatz: no cycle with 111 or fewer local minima
No nontrivial positive Collatz cycle has 111 or fewer local minima. An extension to 133 is computed (two independent codes per table value, two chain implementations per m) but not formally verified. Q. Gu reports an improved bound in the preprint [“Nontrivial Collatz cycles have at least 170 local minima”](https://doi.org/10.5281/zenodo.25225225) (15 Dec 2026; not checked by us).

- **Evidence:** reviewed by a domain expert. Lean 4, kernel-checked, conditional on one published input (Barina's verification to 2^71), stated in the folder.
- **Check:** `lake build Collatz && lake env lean scripts/Statement.lean` in [collatz-m-cycles](https://github.com/LeeMarshall1113/collatz-m-cycles) (about 9–10 h).
- **Links:** [folder](results/collatz-m-cycles) · [DOI 10.5281/zenodo.23748153](https://doi.org/10.5281/zenodo.23748153)

## More results

| Result | Evidence | Check | Folder |
|---|---|---|---|
| **Karp's evasiveness conjecture, n = 10 (partial).** A non-evasive monotone graph property on ten vertices must be of Angel–Borja type 5; eight of the nine types are excluded, four of them new. Type 5 is open, so n = 10 is not settled | Exact finite checks on explicit permutation groups, conditional on cited theorems of Smith and Oliver; replayed by the authors only | about 2 min, standard library | [karp10-partial](results/karp10-partial) |
| **No projective (75,4,12,5) set in PG(3,7).** Equivalently, no two-weight [75,4,63] code over GF(7) with weights 63 and 70 | LRAT proofs checked by `cake_lpr` | see repository | [pg37-two-weight](https://github.com/LeeMarshall1113/pg37-two-weight) · [DOI 10.5281/zenodo.24990986](https://doi.org/10.5281/zenodo.24990986) |
| **X-ray numbers in ℝ³: six incompatible points force a prism, and Conjecture C (X ≥ 5 ⇒ X = ω) for 3-polytopes with at most 8 vertices.** Related to the Bezdek–Zamfirescu X-ray conjecture | Written proof of Theorem P; DRUP proofs replayed end to end (two checkers for n ≤ 7), exact Farkas identity for one type | about 5 s quick check; full replay about 27 CPU-hours | [xray3-convex](results/xray3-convex) · [DOI 10.5281/zenodo.24890822](https://doi.org/10.5281/zenodo.24890822) |
| **No torus with 10 convex quadrilateral faces.** The F = 10 case of Grünbaum–Szilassi Conjecture 3.2; with Seamons's 11-face torus (2026) it settles which face counts occur | LRAT proofs checked by `cake_lpr`; two independently written encoders agree | about 2 min | [torus-quad10](results/torus-quad10) · [DOI 10.5281/zenodo.23842783](https://doi.org/10.5281/zenodo.23842783) |
| **Geometric thickness of K₁₄ is 4.** With the Dillencourt–Eppstein–Hirschberg upper bound (2000), this completes θ̄(Kₙ) for n ≤ 16 | LRAT proofs checked by `cake_lpr`; two encoders with separate case trees agree | about 1 min (full: 3.5 h) | [thickness-k14](results/thickness-k14) · [DOI 10.5281/zenodo.23842785](https://doi.org/10.5281/zenodo.23842785) |
| **Lonely runner, tight instances for 6 and 7 speeds.** Classifies every speed set attaining the bound; answers Perarnau–Serra's Problem 1 for 7 and 8 runners and gives Kravitz's Conjecture 8.3 for 7 and 8 speeds | Strict Malikiosis–Santos–Schymura bound (proved in full) plus prime gates; two independent implementations agree exactly | about 2 h | [lonely-runner-tight-6-7](results/lonely-runner-tight-6-7) |
| **Erdős problem #580 (vertex form)** for n ≤ 21; n = 20 and 21 are new | LRAT proofs checked by `cake_lpr`, plus cited theorems | quick mode; full run about 6 CPU-hours | [erdos-580](results/erdos-580) |
| **Ulam's packing conjecture near the ball.** Holds for origin-symmetric convex bodies within Banach–Mazur distance 1 + 6·10⁻⁸ of the ball | Interval arithmetic | about 1 s | [ulam-explicit-radius](results/ulam-explicit-radius) |
| **Lonely runner, 8, 9 and 10 runners.** Formally checked certificates for cases already proved in the literature (not new theorems) | LRAT proofs checked by `cake_lpr` | see folder | [lonely-runner-8-10](results/lonely-runner-8-10) |
| **Hadwiger covering in ℝ³: H₃ ≤ 13**, improving Prymak's 14 (2023) and correcting two points in that argument. Since superseded by Aiger–Har-Peled–Zuzic, who prove the sharp bound 8 ([arXiv:2611.32334](https://arxiv.org/abs/2611.32334)); kept as an exact, checkable certificate | Exact LP certificate (7.56 million leaves), two separately written exact checkers; reduction in Lean 4 with the certificate as an axiom | about 4 min sample; full check about 45 CPU-hours ([DOI](https://doi.org/10.5281/zenodo.24451161)) | [hadwiger-h3](results/hadwiger-h3) |
| **Turán density of K₄⁻:** π(K₄⁻) < 0.28674302. Since superseded by Lidický–Volec (0.2865, arXiv 2610.33850); kept as an exact, checkable certificate | Exact rational flag-algebra certificate | about 25 min | [turan-k4minus](results/turan-k4minus) |

Exact commands are in each folder's README.

## Proof papers (December 2026)

Conventional proofs rather than certificates, each refereed by independent hostile AI reads and not yet peer reviewed.

**Invariant subspace problem.** These build on the ℓ² counterexample of Claude (Anthropic, 2 Dec 2026).

- **One operator for every L^p.** A single operator with no non-trivial closed invariant subspace on every L^p[0,1], 1 < p < ∞, and on every separable rearrangement-invariant space (including L^1, Lorentz and Orlicz spaces), with a version on [0,∞). [repository](https://github.com/LeeMarshall1113/isp-lp-reflexive) · [DOI 10.5281/zenodo.24990977](https://doi.org/10.5281/zenodo.24990977)
- **Transfer.** Every separable Banach space with a complemented copy of ℓ² carries a transitive operator. [repository](https://github.com/LeeMarshall1113/isp-l2-transfer) · [DOI 10.5281/zenodo.24990975](https://doi.org/10.5281/zenodo.24990975)
- **Noncommutative L^p.** The same for the hyperfinite II_∞ factor, L^p([0,1]; S_p) and related spaces. [repository](https://github.com/LeeMarshall1113/isp-noncommutative-lp)

**Borel graphs and Hedetniemi's conjecture (new, December 2026).** For every finite n ≥ 3 there are Borel graphs G and H with Borel chromatic numbers (ℵ₀, n+1, n) for G, H and G × H. By Hajnal's theorem no such triple occurs for ordinary chromatic numbers. This answers, for every gap-one pair (n, n+1) with n ≥ 4, a question of J. He (arXiv:2612.03444), whose construction gives n = 3; the note builds directly on He's preprint and states exactly what it uses. Two AI referee reads. [repository](https://github.com/LeeMarshall1113/borel-hedetniemi)

**Hadwiger's covering problem in ℝ³, equality case (working draft).** Is I(K) = 8 only for parallelepipeds? Proved when K contains seven pairwise antipodal points (then I(K) = 7 unless K is a parallelepiped), with reductions of the general case and partial results for polytopes. Not yet read by a human expert. [repository](https://github.com/LeeMarshall1113/hadwiger-equality-r3) · [DOI 10.5281/zenodo.25028835](https://doi.org/10.5281/zenodo.25028835)

**Number theory:** [zero density for quadratic twists](https://github.com/LeeMarshall1113/zero-density-quadratic-twists).

## All results published on Zenodo

Each DOI is the all-versions DOI, which resolves to the latest version.

| Title | In one line | DOI |
|---|---|---|
| The exact size of networks that select the three largest elements | U_3(n) = 2n-6+⌈log₂(n-2)⌉ for all n ≥ 4. | [10.5281/zenodo.25642117](https://doi.org/10.5281/zenodo.25642117) |
| A last-merger bound for three-element selection networks | Lower bound 2n-6+⌊log₂ n⌋; superseded by the exact formula. | [10.5281/zenodo.25500096](https://doi.org/10.5281/zenodo.25500096) |
| Face numbers of 6-polytopes are unimodal | The f-vector of every convex 6-polytope is unimodal. | [10.5281/zenodo.25608344](https://doi.org/10.5281/zenodo.25608344) |
| Regular heptagon packings: the Kuperberg double-lattice density is an upper bound | No packing of congruent regular heptagons beats the double lattice (current version [v1.3](https://doi.org/10.5281/zenodo.25703991)). | [10.5281/zenodo.24451167](https://doi.org/10.5281/zenodo.24451167) |
| Conditional optimality of double-lattice packings for regular polygons with an odd number of sides n ≥ 7 | Reduction to explicit local inequalities; conditional. | [10.5281/zenodo.25554413](https://doi.org/10.5281/zenodo.25554413) |
| Packing density bounds for regular polygons with 9, 11 and 13 sides | Upper bounds matching the double lattice. | [10.5281/zenodo.25474380](https://doi.org/10.5281/zenodo.25474380) |
| A periodic packing of congruent Reuleaux triangles denser than the double lattice | A periodic packing of density about 0.92957. | [10.5281/zenodo.25474565](https://doi.org/10.5281/zenodo.25474565) |
| Priority timestamp: Blind's density bound for disc packings extended to radius ratio 0.6595 (computer-assisted) | Hash-only record dating a private proof archive; the proof is not yet public. | [10.5281/zenodo.25760707](https://doi.org/10.5281/zenodo.25760707) |
| No set of type (2,5) with respect to lines in PG(3,9) | No two-intersection set of this type exists. | [10.5281/zenodo.24451165](https://doi.org/10.5281/zenodo.24451165) |
| Certificates for the non-existence of a set of type (2,5) with respect to lines in PG(3,9) | LRAT certificates for the result above. | [10.5281/zenodo.24259947](https://doi.org/10.5281/zenodo.24259947) |
| No projective (75,4,12,5) set in PG(3,7) | Equivalently, no two-weight [75,4,63] code over GF(7) with weights 63 and 70. | [10.5281/zenodo.24990986](https://doi.org/10.5281/zenodo.24990986) |
| Affine maps on joins of cycles that collapse no orbit | Negative answer to a question of Frick and of Blagojević, Frick and Sadovek. | [10.5281/zenodo.24990982](https://doi.org/10.5281/zenodo.24990982) |
| A small improvement to the lower bound for ex(n, {C3, C4}) | Larger lower bound for graphs with no triangles or 4-cycles. | [10.5281/zenodo.24990979](https://doi.org/10.5281/zenodo.24990979) |
| One operator without non-trivial closed invariant subspaces on every separable rearrangement-invariant space on [0,1] | A single transitive operator for all these spaces, including every L^p. | [10.5281/zenodo.24990977](https://doi.org/10.5281/zenodo.24990977) |
| From l^2 to every Banach space with a complemented Hilbert subspace: transitive operators by factorization | Transfers transitive operators to such spaces. | [10.5281/zenodo.24990975](https://doi.org/10.5281/zenodo.24990975) |
| Equality case of Hadwiger's covering problem in R^3: bodies with seven antipodal points | Partial results on when eight smaller copies are needed (working draft). | [10.5281/zenodo.25028835](https://doi.org/10.5281/zenodo.25028835) |
| Every convex body in R^3 is covered by 13 smaller homothetic copies (H_3 <= 13) | Since superseded by the sharp bound 8. | [10.5281/zenodo.24451161](https://doi.org/10.5281/zenodo.24451161) |
| Six incompatible points force a prism, and the X-ray number of polytopes with few vertices | X-ray results for 3-polytopes with few vertices. | [10.5281/zenodo.24890822](https://doi.org/10.5281/zenodo.24890822) |
| collatz-m-cycles: no nontrivial positive Collatz cycle has 111 or fewer local minima (Lean 4) | Lean 4 proof, conditional on one published verification bound. | [10.5281/zenodo.23748153](https://doi.org/10.5281/zenodo.23748153) |
| The geometric thickness of K14 is 4 | Completes the thickness of Kₙ for n ≤ 16. | [10.5281/zenodo.23842785](https://doi.org/10.5281/zenodo.23842785) |
| No torus with ten convex quadrilateral faces | The F = 10 case of Grünbaum–Szilassi Conjecture 3.2. | [10.5281/zenodo.23842783](https://doi.org/10.5281/zenodo.23842783) |

## Beyond mathematics

- [Adding a digit operation to a small language model behind exact-zero gates](https://github.com/LeeMarshall1113/gated-reuse-injection) (December 2026): a new operation added to ten small trained transformers by editing weights directly. Hard gates keep the edit switched off elsewhere: on the checked inputs the edited network matches the original exactly, and the new operation is learned in 9 of 10 cases.
- [Weight-space demos](https://github.com/LeeMarshall1113/weight-space-demos): four small interactive demos of changing an AI by editing its weights.
- [Weight-space lab](https://github.com/LeeMarshall1113/weight-space-lab) is a working notebook on language models reading, writing and editing neural-network weights, with machine-checked proofs for some results. [DOI 10.5281/zenodo.24461265](https://doi.org/10.5281/zenodo.24461265)
- [jetspace-scaffold-rsi](https://github.com/LeeMarshall1113/jetspace-scaffold-rsi) measured how hints about other fields plus distractors changed accuracy compared with no hints. Accuracy rose from 2% to 74% for `state` and fell from 48% to 0% for `dob`.
- [jetspace-imitation-learning](https://github.com/LeeMarshall1113/jetspace-imitation-learning) studies imitation and reinforcement learning with a frozen JEPA world model. M0–M3 complete. The behaviour-cloning baseline reached 90.7% on held-out targets.

## How a result gets here

1. **Novelty search** of the literature, arXiv, Zenodo and GitHub. Earlier or overlapping claims are credited in the folder.
2. **Certificates, not trust.** The search code produces a certificate (an LRAT proof, an exact LP solution, an interval log, a Lean proof). A separate checker verifies it; where possible a second checker is written independently.
3. **Replay from scratch** on a clean checkout.
4. **Hostile review** by a second AI system instructed to break the argument. Reports are included where they exist.
5. **Plain statement of limits.** Each README says what is conditional, what was not checked by machine, and what a reader must still take on trust.

## What each folder contains

- the precise statement and its sources;
- prior work, including any earlier or overlapping claims;
- the method;
- how to check it, and what the check does and does not cover.

## Citing

Use the Zenodo DOI above, or the "Cite this repository" button (from `CITATION.cff`), and name the result folder. Each GitHub release is archived on Zenodo with its own version DOI.

## Corrections

If you find an error, a gap, or earlier work we missed, please open an issue. Earlier claims we learn about are credited in the relevant folder.

## AI disclosure

The work in this repository was generated with AI (Claude, from Anthropic; some later results also used OpenAI's Codex), directed by Lee Marshall. Each result was checked by independent verifiers and attacked by hostile AI referees, whose reports are included where they exist. None of it has been through human peer review unless a result's README says so. Please check the certificates yourself where a check is provided.

---

> *"But prove all things; hold fast that which is good."*
> — 1 Thessalonians 5:21 (Douay-Rheims)
