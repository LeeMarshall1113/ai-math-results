# X-ray numbers of convex bodies in ℝ³: the six-point case and Conjecture C for polytopes with at most 8 vertices

**Status: computer-assisted for the polytope part (DRUP proofs replayed end to end, two independent RUP checkers for n ≤ 7, an exact Farkas identity for one exceptional type); Theorem P has a full written proof; AI referees: accept with fixes, fixes applied; no human peer review.**

**Archive (proofs, code, logs):** Zenodo, [doi:10.5281/zenodo.24890823](https://doi.org/10.5281/zenodo.24890823). The proof archives (about 400 MB) are only there; this folder has the note, the code bundle and the checksums.

## Statements

* **Theorem P.** A convex body in ℝ³ with six pairwise incompatible boundary points is a triangular prism. Hence ω ≤ 6, with equality only for the prism.
* **Conjecture C** (ours): if X(K) ≥ 5 then X(K) = ω(K). **Proved here for every 3-polytope with at most 8 vertices.** n ≤ 7: all 6,821 classes, DRUP certificates checked by two independent checkers and replayed end to end. n = 8: 367 proofs, all 365 manifest items replayed, a coverage check, and an exact Farkas identity for type T107. A negative control on 27,597 real polytopes gave 0 false rejections.

Context: the Bezdek–Zamfirescu X-ray conjecture (X ≤ 6 in ℝ³). The hull-level form of Theorem P is known (Schürmann–Swanepoel; Danzer–Grünbaum; Bezdek–Kiss). The body-level statement and the n ≤ 8 result for Conjecture C are new as far as our searches of arXiv, Zenodo, GitHub and openai/math go.

## Check

Download the Zenodo record, then follow [code/VERIFY.md](code/VERIFY.md). The quick check (`python -O r36_verify.py n8cov`) takes about 5 s; full replays take about 2.2 CPU-hours (n = 7) and 25 CPU-hours (n = 8).

## Files

* `zenodo_note/note.pdf`, `note.tex`: the note (11 pp).
* `code/xray3-code-and-logs.zip`: verifier, encoders, census, manifests, T107 certificate, logs.
* `code/SHA256SUMS`: hashes of every file in the Zenodo record.

## AI use

Claude (Anthropic) found the arguments, wrote the code and drafted the text; Fable and Codex refereed. Lee Marshall directed the project and is responsible for it.
