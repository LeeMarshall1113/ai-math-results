# Hostile referee report: POLYCERT checker (`polygon_cert.py`), slice-13 FULL_ACCEPT

Date: 2026-12-09. Scope: the checker code path (`main` -> `files_for` -> `verify` -> `Model.replay`)
in `research/polygon/polygon_cert.py` (the version that produced `cert13/run4.err` and
`cert13/check4_full.json`; its traceback line numbers 946/978/1102/1119 match the current file).
Line numbers below refer to that file. I did not rerun the census.

## Verdict: SOUND WITH GAPS

For slice 13, the run shows that every point of the manifest's root box is in a leaf. At every
leaf the checker establishes, in Arb, a predicate that excludes the box under the proof's
Statement (O). I found no way to build a tape that passes for this manifest without its leaf
claims being true. The gaps are about scope and the root of trust, not the arithmetic. None
makes slice 13 unsound. Three need fixing before the certificate stands for the whole theorem.

Independent checks I ran in a scratch script (read-only):
- The checker's closed-form transfer (lines 618-630, 640-659) equals the producer's 4-term
  symmetrised `FTrans.f` (`heptagon-packing/src/bnb2.py:183-184`), and so the paper's f.
  Algebraically the coefficient of F_p(a)F_q(b) is (1 - sigma_p sigma_q)(C_pq - s C_qp), which is
  the parity filter plus the factor 2 at lines 624-627. Numerically the gap is at most
  1.2e-16 over 200 random points.
- b is mirror-symmetric, b(d,x,y,t0,t1,t2) = b(d,d-x,y,pi-t1,pi-t0,pi-t2), to 1.3e-15 over 200
  points. This supports tag 11. The obtuse correction is symmetric under 0<->1 by inspection.
- The input hashes in the manifest match `heptagon-packing/runs/`. The root box's
  hi_t - 2pi/7 = +1.0e-12 (Arb), and lo_t = -1e-12. tau = 1.5326754446782214 is exact in Arb and is
  above acrit (PROOFS-DRAFT section 0).

## 1. Coverage: exact

- The checker derives every box itself, from the manifest root (line 890). The tape supplies
  only a tag per box. Tags 0-5 mean "split on axis k at the float midpoint". Both children take
  the same `cut`, with `lo < cut < hi` required (`split_box`, lines 415-420). So the union of the
  two closed children equals the closed parent exactly: there is no gap or overlap except the
  shared face.
- A tape cannot shrink or move a region, because it never states a box.
- Frames are consumed exactly like the producer's stack (lines 940-942, 994-995):
  - every popped box must get a record (lines 945-947), and surplus records are rejected (line 950);
  - the loop runs until `pending` is empty;
  - the footer counts must match (line 998), nothing may follow the footer (line 999), and
    `nodes == 2*leaves-1` (line 1001).
- A deleted record fails with "frontier left uncovered" before any record can be shifted onto the
  wrong box (this was the fix in Codex message 123).
- The boundary epsilons are ordinary float endpoints of the closed root box, and Arb handles
  negative angles without restriction. The root requires d > 0 and y > 0 (line 893), so the
  `inv`/`atan`/`sqrt` domains are safe.
- What the checker does not establish: that this root is the right slice, or that the 45 obtuse
  and 54 main slices cover the canonical domain. See gap G1.

## 2. Leaf arithmetic: what each tag establishes

All comparisons are certain-truth Arb comparisons on exact endpoints.

| Tag | Checked inequality (lines) | Needed by the proof? |
|---|---|---|
| 6 / 7 | sup\|c0c2\|^2 (or \|c1c2\|^2) < inf (2u)^2 (745-747) | Yes. A centre distance below 2·inradius means overlap. |
| 8 / 9 | inf r02 (or r12) > sup d^2 (748-751) | Yes. c0c1 is not the longest edge, so the box is non-canonical. The strict inequality keeps ties. |
| 11 | inf 2x > sup d (755-756) | Yes, given the mirror symmetry of b and of the correction (verified numerically above). |
| 12 | max(factored, endpoint) lower bound of r02·r12 - 16y^2 > 0 (757-761) | Yes. This is R > 2. Both forms are valid lower bounds, since al, bl, zl >= 0. |
| 14 / 15 | For both owners and all 7 edges k, some vertex m has sup h < 0 (781-787) | Yes. If no edge line separates the pair, the interiors overlap. This rests on the lemma that interior-disjoint convex polygons have a separating line through an edge of one of them (edge normals of P - Q). |
| 17 | inf b >= max(payload, sup(tau + C(X))), by natural extension or mean-value form (717-734, 828-832) | Yes: (O), b + Dout - Chat >= tau. |
| 18 | The same with a second-order Taylor form: b(c) + grad b(c)·δ + ½ δᵀ H(box) δ, with c a float point inside the box | Yes. |
| 19 | (DUAL1) For every recorded contact (p,o,k,m,μ), each of the 13 competing (owner, edge) axes of pair p has a vertex strictly inside (808). Then inf(b - Σ μ h) >= threshold. | Yes. Feasibility forces (o,k) to be the separating edge, so h >= 0. Any μ > 0 is admissible (858). |
| 20 | (DUAL2) Vertex m is strictly inside the other 6 half-planes of owner o (810-812). Then the same Lagrangian bound. | Yes. If h < 0, the vertex lies in the interior, so there is overlap and h >= 0 on feasible points. |

- **Signed obtuse correction (17-20).** The threshold is `max(arb(payload), (target+correction).upper())`
  (lines 796-797), and the correction is recomputed by the checker (`Table.correction`, 540-559).
  A forged payload can only raise the threshold, so it cannot weaken the check. The correction
  matches Statement (O):
  - the short edges use an upper bound of D over c in [-cos.upper, 0];
  - the obtuse branch subtracts a lower bound of D(d, γ);
  - the non-obtuse branch adds an upper bound of D(d, ·);
  - when γ straddles 0, the larger of the two branches is used.
  The bilinear corner evaluation is exact for a bilinear cell. Clipping r to <= 4 is harmless,
  because d <= 4 at canonical points. The function is taken as 0 for r below rb0 (2.5483 > RTH),
  as in the producer. D(r,0) is used where the producer uses 0, which is conservative. A
  non-finite correction fails (line 830).
- **DUAL2 sign certification (fix 128, `contact_upper` 440-482).**
  - The partial derivatives are correct: ∂d = dd·cos a, ∂x = xx·cos a, ∂y = xx·sin a,
    ∂θi = -dx sin a + dy cos a + sin(t-a), ∂θj = -sin(t-a).
  - Each sign is certified by Arb over the current box. If ∂ >= 0 on box B, the max over B is
    attained at hi, and a certified sign remains valid on the face. So the sequential endpoint
    substitution, and the second pass that recomputes signs on the restricted box, are both valid.
  - The result is min(raw, tight), both upper bounds.
  - The tightening is used only for premises. The objective's h is the plain Jet (line 672).
- **Bisection retry (909-933).**
  - A leaf passes only if the 96-bit replay passes, or if every sub-box passes at 192 bits:
    `visit` returns None only when both children return None.
  - Depth is capped by `--retry` (8), and running out of depth or out of candidate axes is a
    failure.
  - The premises and the threshold are recomputed on each sub-box (pointwise-valid).

## 3. Trust in inputs

- **Hashes.** These are checked by `files_for` (lines 114-121), called before `verify` for
  `check` (line 1091). The data files are f_w030.npy, D5_nodes.npy and D5_bins.json, and they
  match `heptagon-packing/runs`. `np.load(..., allow_pickle=False)` is used.
- **The tape is untrusted.** It contributes:
  - split axes, which are harmless;
  - tags;
  - payload thresholds, which can only raise the threshold;
  - contacts (p,o,k,m,μ). The indices are range-checked, μ must be finite and > 0, and every
    premise is re-proved. Any μ >= 0 is admissible, so a forged μ can only fail.
  Nothing from the tape enters a bound unchecked.
- **The manifest is fully trusted** (region, target, n, DR, DF, dual2, corrections). It is bound to
  the tape header (line 66). With `--log`, it is also bound to the archived producer log
  (lines 124-153), which is provenance only and does not affect soundness. The producer's log
  is otherwise unused.
- **Charts are not exercised in slice 13** (no `charts` file, and no tag 16). When used, the
  checker trusts the chart file's `ok` flags and the tube theorem behind K_c (lines 562-575, 675-715).
- **Library trust:** python-flint/Arb, numpy `.npy` loading, json.

## 4. Independence

- The `exec(compile(...))` at line 175 is in `traced_duals`, which is called only from `emit`
  (line 240). `emit` is called only from `produce7` (line 1054), via the `produce7` action.
- The `exec` at line 200 (`chart_picker`) and `runpy` at line 1040 are also producer-only.
- `verify` and `Model` call none of them, and import nothing from `heptagon-packing/src`.
  `ast`, `inspect`, `runpy` and `textwrap` are imported at top level but used only by the producer.
- The producer and checker live in one file by the same author, so a reviewer must confirm this
  by reading. See G4.

## 5. Rounding

There is no load-bearing float comparison on the verification path. The float operations are:

- `validate_leaf` (lines 849-858), which only screens. The threshold is re-maxed with the Arb
  target, and μ is used as the exact float that was checked.
- `split_box`, where the midpoint is exact by construction because the children share `cut`.
- `midpoints` (line 412). The float midpoint of two floats lies in [lo, hi], so the Taylor centre
  is inside the box.
- `retry_axis` and the `lo == hi` test in `contact_upper`, which only select an axis or skip one.
- `arb(float(...))` conversions of the table, coefficients, target and charts, which are exact.

The chart centre widening `float(lo) - 1e-15` (line 572) is outward for |lo| < 4, and it is not
used in slice 13.

## Gaps and fixes

**G1 (Medium: root of trust and global coverage).** The checker accepts whatever region, target
and corrections the manifest gives. Nothing checks three things:
- that tau >= acrit;
- that this root is obtuse slice 13 of Statement (O);
- that all slice manifests together cover the canonical domain, with the same coefficient file,
  the same `corrections` interval (HEPT_MU must be the same value in every slice, or the
  telescoping of f fails) and the same D table.

Fix: commit a slice index that lists every manifest and its sha256, and pin that hash in the
paper. Add a small Arb coverage checker, which proves that the union of the roots contains the
canonical domain and that tau >= acrit, and asserts identical `files` and `corrections` across
slices.

**G2 (Medium: semantics are re-encoded, not independently derived).** The meaning of tags 6-15,
the region bounds (y >= 0.8, x in [0,2], d >= 2.548) and the redistribution formula in
`Table.correction` mirror the producer and PROOFS-DRAFT (O). They are correct as far as I
checked, but a modelling error in the proof would be replicated. Fix: annotate each tag and
`Table.correction` with the PROOFS-DRAFT lemma it implements, and have a human referee check
that mapping, a page or so.

**G3 (Low: weak negative controls).**
- There are only two mutations, both run at `--sample 1000`.
- The bound mutation sets 2^100, which fails trivially.
- Fix: add mutations that
  - change a contact's m, k or owner, or swap DUAL1 to DUAL2;
  - relabel an area leaf as a cheap tag;
  - change one split axis;
  - widen `corrections`;
  - change one input byte, which must give a hash failure;
  - drop the footer.

  Run each at `--sample 1` until its first failure.

**G4 (Low: auditability and provenance).** The checker shares a file with the producer, and
`check4_full.json` records neither the checker's sha256 nor the python-flint version. Fix: split
`verify` and its helpers (about 650 lines) into `polycert_check.py`, with no producer imports, and
print its sha256, the flint version and the manifest sha256 in the result JSON.

**G5 (High for the main sweep, not applicable to slice 13).** Chart leaves rely on a trusted
chart file and on the tube theorem, which the referee report lists as weak point 2. Fix: an
independent Arb re-derivation of (A)-(D) for the 1,530 charts before any main-slice-39 tape is
accepted.

**G6 (Info).** One of 99 slices is taped. README line 52 still shows the pre-fix t-bound
0.8975979010256552; the log and manifest use ...266552, which is correct.
