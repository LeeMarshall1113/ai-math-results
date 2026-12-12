import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Search PC177 for counterexamples and produce private short-edge tapes."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from heapq import nsmallest
from itertools import product
import json
import os
from pathlib import Path
from random import Random
import sys
from time import monotonic, process_time

sys.dont_write_bytecode = True
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import pc175 as S

V, M, P, ctx = S.V, S.M, S.P, S.ctx
HERE = Path(__file__).resolve().parent
TEST = 5928
FIT_SHA = {
    9: "cc7ca32dcb00d7ae02bd9626d999b1874252b0a35fe0398f3de437ec93d0a427",
    11: "816ff411b264f2e00533c0b0dfca0c0581b722936ad8f6665df294f1773f4dd9",
    13: "ab68d5bab9748e9a5201d11cac9bfe1a8b009b6fc9dc00b476443ac4e68819e0",
}


def historical_cells():
    records = {}
    active = False
    with (HERE / "pc157run" / "run.out").open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.startswith("== "):
                if active:
                    break
                active = line.rstrip().endswith("--seconds 95000")
            if active and '"stage": "cell_partial"' in line:
                row = json.loads(line)
                P.need(row["stratum"] == "mixed", "unexpected capped stratum")
                records[row["index"]] = row["digest"]
    P.need(len(records) == 167 and TEST in records, "wrong capped cell cohort")
    return records


def terminal_sample(pc, body, rng, end):
    """Reservoir sample of gap and contact leaves from a completed tape."""
    pool, stack = [], [b""]
    seen = 0
    for node, _, _, tag, _ in pc.records(body):
        if node % 4096 == 0:
            P.guard(end)
        branch = stack.pop()
        if tag < 6:
            stack.extend((branch + bytes((2 * tag + 1,)),
                          branch + bytes((2 * tag,))))
        elif tag in (P.VALUE, P.TAYLOR, P.DUAL, P.DL, P.CONTACT):
            seen += 1
            if len(pool) < 512:
                pool.append(branch)
            else:
                j = rng.randrange(seen)
                if j < len(pool):
                    pool[j] = branch
    return pool


def midpoint(box):
    return S.np.array([float((lo + hi) / 2) for lo, hi in box])


def leaf_seeds(a, pc, key, root, manifest, old_model, logged_digest, rng, end):
    source = a.old_source / "n13"
    if key[1] == TEST:
        pilot = HERE / "pc172-pilot" / "n13"
        if M.pick_checkpoint(pilot, P.tape_name(*key)) is not None:
            source = pilot
    path, _, body, digest, frontier = V.snapshot(
        pc, source, key, root, manifest, end)
    branches = [branch for _, _, branch in frontier]
    kind = "old_open_leaf"
    if not branches:
        branches = terminal_sample(pc, body, rng, end)
        kind = "old_terminal_sample"

    def rank():
        for branch in branches:
            P.guard(end)
            seed = midpoint(pc.path_box(root, branch))
            gap = old_model.gap(seed)
            if S.math.isfinite(gap):
                yield gap, seed

    selected = nsmallest(a.leaf_seeds, rank(), key=lambda item: item[0])
    P.emit(stage="seed_tape", index=key[1], path=str(path), digest=digest,
           logged_digest=logged_digest, kind=kind, eligible=len(branches),
           selected_old_gaps=[gap for gap, _ in selected])
    return [(kind, seed) for _, seed in selected]


def search_cell(a, model, checker, key, root, seeds, fit_sha, end):
    bounds = [(float(lo), float(hi)) for lo, hi in root]
    attempts = unresolved = 0
    best = None
    for kind, seed in seeds:
        P.guard(end)
        if kind == "known_witness":
            choices = [(S.WITNESS_AXES,)]
            axis_sets = choices[0]
        else:
            ranked = model.best_axes(seed, 2 if key[1] == TEST else 1)
            axis_sets = product(*(tuple(row for _, row in r) for r in ranked))
        for axes in axis_sets:
            P.guard(end)
            attempts += 1

            def objective(z):
                P.guard(end)
                return model.gap(z)

            def constraints(z):
                P.guard(end)
                return model.feasible_constraints(z, axes)

            result = S.minimize(
                objective, seed, method="SLSQP", bounds=bounds,
                constraints={"type": "ineq", "fun": constraints},
                options={"ftol": 1e-13, "maxiter": 180},
            )
            for candidate in (seed, result.x):
                gap = objective(candidate)
                if not S.math.isfinite(gap):
                    continue
                best = gap if best is None else min(best, gap)
                if gap > 1e-7:
                    continue
                witness = S.rationalize(candidate, seed, checker, root, axes)
                if witness is not None:
                    P.emit(stage="local_minimum", n=13, stratum=key[0],
                           index=key[1], root=P.root_json(root), seed_kind=kind,
                           fit_sha256=fit_sha, certified_negative=witness)
                    return True
                if gap < 0:
                    unresolved += 1
                    P.emit(stage="unresolved_minimum", index=key[1],
                           seed_kind=kind, gap=gap, axes=axes,
                           point=candidate.tolist(),
                           min_constraint=float(min(constraints(candidate))))
    P.emit(stage="searched_cell", index=key[1], attempts=attempts,
           lowest_float_gap=best, unresolved_negatives=unresolved)
    return False


def localmin(a, raw, fit, outer, groups, end):
    old_args = argparse.Namespace(**dict(vars(a), fit=a.old_fit, pin=M.PIN13))
    old_raw, old_fit = P.fit_data(old_args)
    source = a.old_source / "n13"
    _, old_manifest = M.manifest_bytes(old_args, source, old_raw)
    pc = P.load("pc152")
    ctx.prec = a.check_bits
    family = pc.kk.Family(13)
    # Gap and strict point feasibility need the projected coefficients only.
    evaluation = dict(pivots=list(family.jets()[2]),
                      atlas=[[] for _ in family.charts], pieces=a.pieces)
    checker = M.checker_for(a, evaluation, fit, outer, end)
    old_checker = M.checker_for(a, evaluation, old_fit, outer, end)
    model, old_model = S.FloatingModel(checker), S.FloatingModel(old_checker)
    historical = historical_cells()
    roots = {i: root for s, i, root in P.roots(groups) if s == "mixed"}
    P.need(historical.keys() <= roots.keys(), "unknown historical cell")
    rng = Random(a.rng_seed)
    holdout = rng.sample(sorted(roots.keys() - historical.keys()), a.random_cells)
    order = [TEST, *holdout, *sorted(historical.keys() - {TEST})]
    fit_sha = P.digest(raw)
    P.emit(stage="search_plan", fit_sha256=fit_sha, old_manifest_sha256=M.PIN13,
           rng_seed=a.rng_seed, historical_cells=len(historical), holdout=holdout)
    for i in order:
        P.guard(end)
        key, root = ("mixed", i), roots[i]
        seeds = []
        if i == TEST:
            seeds.append(("known_witness", S.np.array(list(map(float, S.WITNESS)))))
        if i in historical:
            seeds.extend(leaf_seeds(a, pc, key, root, old_manifest, old_model,
                                    historical[i], rng, end))
        for _ in range(a.random_starts):
            seeds.append(("uniform", S.np.array(
                [rng.uniform(float(lo), float(hi)) for lo, hi in root])))
        if search_cell(a, model, checker, key, root, seeds, fit_sha, end):
            return 2
    P.emit(stage="localmin", status="NO_CERTIFIED_NEGATIVE", cells=len(order),
           fit_sha256=fit_sha)
    return 0


def produce(a, raw, fit, outer, groups, end):
    started = process_time()
    out = a.out / f"n{a.n}"
    path = out / "manifest.json"
    if a.pin and path.exists():
        P.need(P.digest(path.read_bytes()) == a.pin, "existing manifest pin mismatch")
    pc, model, manifest = P.configure_producer(a, end, raw, fit, out, groups)
    data = path.read_bytes()
    pin = P.digest(data)
    P.need(not a.pin or pin == a.pin, "new manifest pin mismatch")
    base = a.base / f"n{a.n}" if a.base else None
    if base is not None:
        P.need(base.resolve() != out.resolve(), "use a private shard")
        P.need((base / "manifest.json").read_bytes() == data, "base manifest differs")

    checker = (M.checker_for(a, manifest, fit, outer, end)
               if a.split != "bulk" else None)
    split_args = argparse.Namespace(**dict(
        vars(a), split="geometric" if a.split == "geometric" else "derivative"))
    history = historical_cells() if a.n == 13 and a.split == "hybrid" else {}
    counts = Counter()
    k, total = a.shard
    if a.cells:
        roots = ((a.stratum, i, pc.kk.cell(a.n, a.stratum, i)) for i in a.cells)
    else:
        roots = P.roots(groups)
    for s, i, root in roots:
        P.guard(end - 15)
        if i % total != k or (a.stratum and s != a.stratum):
            continue
        cell_start = process_time()
        name = P.tape_name(s, i)
        target, partial = out / "tapes" / name, out / "partial" / name
        if target.is_file() or (base is not None and (base / "tapes" / name).is_file()):
            counts["already_complete"] += 1
            continue
        if base is not None and not partial.is_file():
            parent = base / "partial" / name
            if parent.is_file():
                M.copy_atomic(parent, partial)
        resumed = partial.is_file()
        if a.pending_only and not resumed:
            continue
        use_pc174 = a.split in ("derivative", "geometric") or (
            a.split == "hybrid" and s == "mixed" and (i in history or resumed))
        if use_pc174:
            if resumed:
                tape = V.snapshot(pc, out, (s, i), root, manifest, end - 15)
            else:
                ctx.prec = a.precision
                tape = (None, pc.encode_header(model, s, i),
                        bytes((P.OPEN,)), None, [(1, 0, b"")])
            ctx.prec = a.check_bits
            cutoff = min(end - 15, monotonic() + a.cell_seconds)
            opened = V.advance(split_args, pc, model, checker, root, tape,
                               out, (s, i), cutoff) != 0
        else:
            ctx.prec = a.precision
            cutoff = min(end - 15, monotonic() + a.cell_seconds)
            _, work = pc.advance(model, partial if resumed else None,
                                 out / "partial", s, i, a, cutoff)
            opened = work["open"] != 0
        if not opened:
            checked = P.scan(partial, s, i, root, manifest, None, end)
            P.need(not checked["open"], "completed tape is open")
            target.parent.mkdir(parents=True, exist_ok=True)
            partial.replace(target)
        counts["partial" if opened else "completed"] += 1
        if opened or a.cells:
            P.emit(stage="production_cell", stratum=s, index=i, partial=opened,
                   method=split_args.split if use_pc174 else "pc152",
                   cpu_s=process_time() - cell_start)
    P.emit(stage="produce", counts=dict(counts), manifest_sha256=pin,
           cpu_s=process_time() - started, shard=list(a.shard))
    return 124 if counts["partial"] else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("localmin", "produce"))
    ap.add_argument("--n", type=int, choices=tuple(FIT_SHA), default=13)
    ap.add_argument("--fit", type=Path, default=HERE / "pc177-fit")
    ap.add_argument("--fit-sha256", help="expected SHA-256 of the selected fit.json")
    ap.add_argument("--old-fit", type=Path, default=HERE / "pc148" / "long")
    ap.add_argument("--old-source", type=Path, default=HERE / "pc157")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--base", type=Path)
    ap.add_argument("--pin")
    ap.add_argument("--stratum", choices=P.STRATA)
    ap.add_argument("--cells", type=lambda v: tuple(dict.fromkeys(map(int, v.split(",")))))
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--split", choices=("bulk", "hybrid", "derivative", "geometric"),
                    default="bulk")
    ap.add_argument("--pending-only", action="store_true")
    ap.add_argument("--seconds", type=float, default=1800)
    ap.add_argument("--cell-seconds", type=float, default=120)
    ap.add_argument("--random-cells", type=int, default=64)
    ap.add_argument("--random-starts", type=int, default=8)
    ap.add_argument("--leaf-seeds", type=int, default=4)
    ap.add_argument("--rng-seed", type=int, default=179)
    a = ap.parse_args(argv)
    try:
        k, total = map(int, a.shard.split("/"))
    except ValueError:
        ap.error("use --shard k/K with zero-based k")
    a.shard = k, total
    if not 0 <= k < total or (a.cells and not a.stratum):
        ap.error("invalid shard, or --cells without --stratum")
    if a.mode == "produce" and (a.out is None or a.seconds <= 15):
        ap.error("produce requires --out and more than 15 seconds")
    if a.mode == "localmin" and a.n != 13:
        ap.error("localmin requires n=13")
    if min(a.seconds, a.cell_seconds, a.random_starts, a.leaf_seeds) <= 0:
        ap.error("budgets and seed counts must be positive")
    if a.random_cells < 0:
        ap.error("random-cells must be nonnegative")
    a.precision, a.check_bits, a.pieces = 160, 256, 8
    a.max_depth, a.retry, a.quantum, a.lp_every = 168, 6, 512, 0
    ctx.threads = 1
    end = monotonic() + a.seconds
    try:
        raw, fit = P.fit_data(a)
        expected = a.fit_sha256 or FIT_SHA[a.n]
        P.need(P.digest(raw) == expected, "wrong fit hash")
        outer, groups = P.grid(a.n)
        if a.cells:
            ranges = [range(start, start + size)
                      for s, start, _, _, size in groups if s == a.stratum]
            P.need(all(any(i in group for group in ranges) for i in a.cells),
                   "unknown selected cell")
        if a.mode == "localmin":
            return localmin(a, raw, fit, outer, groups, end)
        return produce(a, raw, fit, outer, groups, end)
    except P.Deadline:
        P.emit(stage=a.mode, status="CAPPED")
        return 124
    except (ValueError, OSError, EOFError, ArithmeticError) as exc:
        P.emit(stage=a.mode, status="FAILED", reason=str(exc))
        return 1
    except Exception as exc:
        pc = sys.modules.get("pc152")
        if pc is not None and isinstance(exc, pc.p.Cap):
            P.emit(stage=a.mode, status="CAPPED")
            return 124
        raise


if __name__ == "__main__":
    raise SystemExit(main())
