# Conjecture C for 3-polytopes with at most 8 vertices: verification bundle

Author: Lee Marshall. Accompanies the note on Conjecture C for polytopes with at most 8 vertices.
Python 3.14 (tested with 3.14.0). The verifier itself needs only the standard library, plus `numpy` for the
n=7 coverage step. No SAT solver is needed to verify. `python-sat` (pysat) is needed only to regenerate
proofs (r36_t107.py, r36_run.py), `sympy` only for r35_farkas107.py, `ortools` only for some controls.

## Files in the record

| File | Content |
|---|---|
| xray3-code-and-logs.zip | code, census, manifests, T107 certificate, logs (below) |
| xray3-n7-proofs.tar | 13,642 n=7 DRUP proofs (gzip), 8,977,426 bytes |
| xray3-n8-proofs.tar.part00 ... | the n=8 proofs as one tar (367 files, 385,351,384 bytes of proofs), split in parts of at most 100 MiB |
| SHA256SUMS | SHA-256 of every file above and every part |

### Inside xray3-code-and-logs.zip (unpack into an empty directory D)

- `r36_verify.py` end-to-end verifier (modes census, n7, n8, n8cov, t107); `r36_verify_test.py` its tests.
- `r33_cnf.py` (n=7 encoder), `r35_cnf.py` (n=8 encoder), loaded by the verifier by name from source.
- `r16_lib.py`, `xexact.py` helper libraries of the encoders and controls (the n=7/n=8 encoders only run their named top-level definitions under the verifier, so pysat is not imported).
- `r36_run.py`, `r36_t107.py` producers of the n=8 and T107 proofs (need pysat); `r35_farkas107.py` Farkas computation (sympy);
  `r35_types.py` type census generator; `r34_enc.py`, `r34_drup.py`, `ref34_rup.py` n=7 encoder and the two other RUP checkers.
- `r35_types7.json`, `r35_types8.json` type census (34 and 257 types); `r29_n7.log` the n=7 risky class list;
  `r35/chi107.json` earlier T107 chirotope list.
- `r34/MANIFEST.tsv` n=7 class manifest with SHA-256 of every formula; `r36/MANIFEST8.tsv` n=8 manifest;
  `r36_t107_cert.json` the T107 certificate.
- `release/negctl8.py, proofsize8.py, ctrlA.py, thresh.py` control and size scripts.
- Logs: `r36_verify_n8cov.log`, `release/proofsize7.log, proofsize8.log, negctl8.log, ctrlA.log, thresh.log`,
  `n7_replay_ok.jsonl` (6,821 ok-lines of the n=7 replay), `n8_replay_ok.jsonl` (365 ok-lines of the n=8 replay).
  Replay totals: n=7 6,821 items, 7,833.9 s summed; n=8 365 items, 90,795.2 s summed, longest 4,756.6 s.

### Proof archives (unpack into the same directory D, they add to the same tree)

- n=7 tar: `r34/proof/all_<k>.drup.gz` (6,821, encoding A, read by the verifier), `r34/ref/ref_<k>.drup.gz` (121) and
  `ref34/real_<k>.drup.gz` (6,700) (encoding B). The 194 duplicate `r34/proof/surv_*` files are not included.
- n=8 tar: `r36/proof/enum_T*.drup.gz` (187), `r36/proof/x5type_T*.drup.gz` (178), `r36/proof/t107_A.drup.gz`, `t107_B.drup.gz`.

## Reassembling the n=8 proofs

    cat xray3-n8-proofs.tar.part* > xray3-n8-proofs.tar
    # the parts were made with:  split -b 100M -d xray3-n8-proofs.tar xray3-n8-proofs.tar.part
    sha256sum -c SHA256SUMS      # optional
    cd D; unzip ../xray3-code-and-logs.zip; tar -xf ../xray3-n7-proofs.tar; tar -xf ../xray3-n8-proofs.tar

## Verification commands (run in D)

    python -O r36_verify.py census 7        # type census n=7
    python -O r36_verify.py census 8
    python -O r36_verify.py t107            # T107 certificate only
    python -O r36_verify.py n8cov           # n=8 coverage + T107 (about 5 s)
    python -O r36_verify.py n8 [lo hi]      # coverage, then replay of manifest entries lo..hi (all 365: about 25 CPU-hours)
    python -O r36_verify.py n7 [lo hi]      # coverage, then replay of classes lo..hi (all 6,821: about 2.2 CPU-hours)

Each item prints a JSON line; the last line is a SUMMARY line; exit code 0 iff everything requested verified.
Expected SUMMARY lines:

    # SUMMARY n8cov coverage OK, t107 VERIFIED secs <t>
    # SUMMARY t107 VERIFIED secs <t>
    # SUMMARY n7 0-6820 verified 6821 failed 0 secs <t>
    # SUMMARY n8 0-<last> verified 365 failed 0 secs <t>     (ranges lo-hi as requested)

`n8cov` also prints the encoder hash `2f294be221a6e94c425585882f689903b027e086772a4d5beb0b4674eb525c55` for r35_cnf.py and
"n=8 coverage: 70 settled types ...; 187 open types ...; 18872 risky classes, class-only satisfiable =18870 in 178 x5type entries + 2
T107-certificate classes" (see `r36_verify_n8cov.log`). On Windows the script lowers its own priority and sets a CPU
affinity mask (best effort, no effect on results; the ctypes call is skipped silently elsewhere).

Controls (run in D, need the packages above): `python release/negctl8.py <secs> <seed>`, `python release/proofsize8.py`
(rewrites release/proofsize8.log), `python release/ctrlA.py <secs> <seed>` (also needs psutil or Windows), `python release/thresh.py`.
