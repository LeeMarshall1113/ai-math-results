# Nonagon packing: certificate that the short-edge triangle class respects the Kuperberg double-lattice density bound (n = 9)

**Status: computer-assisted, AI-generated, not peer reviewed**

Fact sheet only. Prose is to be written by the author.

## Statement

**Claim.** Every packing of congruent regular nonagons in the plane has density at most the density of the Kuperberg double-lattice packing of the regular nonagon,

delta_DL = 0.9010301... (critical local area a_crit = 1.6051319...).

**What the stored certificate covers, exactly.** The checker's scope tag is `short_edge`, and its verdict is `FULL_ACCEPT_SHORT_EDGE`: every one of 979,784 root cells of the short-edge triangle class was closed by a stored tape and re-verified in 256-bit interval arithmetic. The step from this certificate to the density theorem (the cases outside the short-edge class, and the structural lemmas for the asymmetric double lattice) is not stored here. See "Open items".

## Method

The method is the one described in [`../heptagon-packing`](../heptagon-packing) (Hales-Kusner style: saturated packing, Delaunay triangles of centres, a transfer function fitted by LP, local area bound proved by interval branch-and-bound near and away from the double lattice). Read that README for the shared outline. Differences at n = 9:

- **The double lattice is asymmetric.** For n = 9 the Kuperberg double lattice has two types of Delaunay triangle, so the lemmas need two stationarity and curvature systems. For n = 7 (and 11, 13) there is one.
- **Per-box tape certificates instead of progress logs.** Each cell's branch-and-bound tree is written as a gzipped tape (`*.pc152.gz`), and an independent checker (`pc157.py`, python-flint, 256 bits) replays every tape. The heptagon run stored logs, not a proof object.
- **Joint fit.** One transfer fit family `pc177-fit` covers n = 9, 11 and 13; the n = 9 piece is `runs/fit/n9/fit.json` (fit sha256 `cc7ca32d...`, coefficient sha256 `6c76c155...`, 8 pieces, 160-bit producer precision).
- **Cells.** 979,784 cells in three strata: 944,784 `near_dl`, 28,000 `mixed`, 7,000 `cutoff`. The first pass closed 979,758 cells; 24 `near_dl` partials were closed by resumed runs with per-cell caps of 600 s and 3000 s (`runs/logs/n9rest.jsonl`, `n9rest2.jsonl`). Two hard near_dl cells (301195, 643393) were produced and replayed separately (`n9prod.jsonl`, `n9check.jsonl`).
- Totals from the checker receipt: 30,977,546 nodes.

## Hashes (sha256, verified against the copied files)

| Object | Prefix | File |
|---|---|---|
| pc186 n=9 manifest | `41e41275` (full `41e41275e95b2e8f431a9742a0d2dc924574e19e11cfde37e3b6c8db13a53434`) | `runs/n9/manifest.json` |
| pc157 independent checker | `f5a886d8` (full `f5a886d8e66bd456d9daa7468bda9eedd56d5d2d07632bf511ae0d83f96b97e0`) | `src/pc157.py` |
| certificate index | `24f88f6d` (full `24f88f6d815de44ed24be6fdd506a6874cd0c15c21e525788c10853263b100ce`) | reported by the checker, `runs/logs/n9fullcheck.jsonl` |
| n=9 fit | `cc7ca32d` | `runs/fit/n9/fit.json` |

The manifest also pins the sources `pc140, pc143, pc145, pc147, pc148, pc152` (all present in `src/`; the checker refuses to run if they differ).

## Replay

Requirements: Python 3 and python-flint (0.9.0 was used). The tape bundle is not in git (see Files): unpack `n9-tapes.tar` from the "Zenodo bundle (DOI pending)" so that `runs/n9/manifest.json` and `runs/n9/tapes/` exist. The checker uses one thread. From this folder:

```
sha256sum runs/n9/manifest.json src/pc157.py
cd src
python pc157.py check --n 9 --fit ../runs/fit --out ../runs \
  --pin 41e41275e95b2e8f431a9742a0d2dc924574e19e11cfde37e3b6c8db13a53434 --seconds 14400
```

Expected last line of output: `"status": "FULL_ACCEPT_SHORT_EDGE"`, `"cells": 979784`, `"nodes": 30977546`, and the three sha256 values above (`runs/logs/n9fullcheck.jsonl` is the original receipt). The original run took about 7 hours on one thread, so 14400 s may need raising. `--hard-only` (two cells, about 30 minutes) is a quicker partial replay and also needs the Zenodo tapes or the `pc152` seed directory. The original driver scripts are in `runs/logs/` (`n9full.sh`, `n9rest.sh`, `n9fix.sh`); they contain the author's machine paths. Production (`pc179.py produce`, with `pc175`, `pc181`, `pc184`, `pc186`) is included for provenance; it was not rerun for this staging and the producer source was not re-pinned.

This staging copy did not itself rerun the checker; the receipt in `runs/logs/n9fullcheck.jsonl` is from the author's run of 2026-12-11. The sha256 values above were recomputed on the copied files.

## Negative controls

No n = 9-specific mutation or negative-control record was found in the lane's files. The controls that exist were run on the heptagon (n = 7) pipeline with the earlier checker: slice-13 per-box certificate, 533,093 leaves, with corruption/mutation tests (STATE.md, 2026-12-09), and a raised-target negative control on n = 7. The referee report on that checker (`runs/REFEREE-CERT-slice13.md`, gap G3) calls these controls weak. `pc157.py` was not shown to reject mutated n = 9 tapes.

## Open items (from the lane's own records)

- Scope: the certificate is the short-edge class only; no stored n = 9 artefact covers the remaining triangle classes, the double-lattice neighbourhood argument, or the averaging step for two triangle types.
- The two referee reports on file (`runs/REFEREE-CERT-slice13.md`) concern the n = 7 slice-13 checker, not n = 9 or `pc157.py`. No hostile referee of the n = 9 certificate was found.
- Root of trust: the checker accepts the region and target stated in the manifest; the coverage of the canonical domain by the roots is argued in lane notes, not by a stored check.
- Resumed runs: the 24 capped partials are closed in the receipt but the per-cell resume chain is documented only in the logs here.

## Files

- `src/`: `pc157.py` (independent checker), `pc140..pc152` (pinned dependencies), `pc172, pc174, pc175, pc177` (fit construction), `pc179, pc181, pc184, pc186` (production).
- `runs/n9/manifest.json`; `runs/fit/` (joint fit bundle and n = 9 fit); `runs/logs/` (production, resume and check logs, receipts); `runs/REFEREE-CERT-slice13.md`.
- Not in git, Zenodo bundle (DOI pending): `n9-tapes.tar` (979,784 tapes plus manifest) and `n9full-producer-log.jsonl.gz` (producer log, 545 MB uncompressed). Sizes: see `ZENODO-BUNDLE.txt`.

## AI disclosure

This work was generated with AI (Claude, from Anthropic), directed by Lee Marshall. It has not been through human peer review and is not formally verified. Please check the computations yourself.
