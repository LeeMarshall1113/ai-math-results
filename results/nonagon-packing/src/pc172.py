import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
#!/usr/bin/env python3
"""Read-only frontier diagnostics and private PC157 production shards."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import json
import math
import os
from pathlib import Path
import shutil
import sys
from time import monotonic, process_time
from types import ModuleType

sys.dont_write_bytecode = True
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from flint import arb, ctx
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent


def load(name):
    path = HERE / (name + ".py")
    source = path.read_text(encoding="utf-8-sig")
    first, _, rest = source.partition("\n")
    if first.startswith("import ctypes; k=ctypes.windll.kernel32;"):
        source = "\n" + rest
    module = ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


P = load("pc157")
PIN13 = "09d6a3a912ea63c426de20ea76c5b7961406e9146b5cc439c3687c0f5ecab328"


def tree(root, n):
    return root / f"n{n}"


def manifest_bytes(args, root, raw):
    data = (root / "manifest.json").read_bytes()
    pin = args.pin or (PIN13 if args.n == 13 else None)
    P.need(pin and P.digest(data) == pin, "manifest pin mismatch")
    m = json.loads(data)
    P.need(m["format"] == "pc157-v1" and m["scope"] == "short_edge"
           and m["n"] == args.n and m["fit_sha256"] == P.digest(raw)
           and m["sources"] == P.pin_files() and m["precision"] == args.precision
           and m["pieces"] == args.pieces, "manifest provenance mismatch")
    return data, m


def checker_for(args, manifest, fit, outer, end):
    ctx.prec = args.check_bits
    return P.Checker(args, manifest, fit, outer, end)


def lookup(groups):
    return {(s, i): box for s, i, box in P.roots(groups)}


def pick_checkpoint(source, name):
    final = source / "tapes" / name
    partial = source / "partial" / name
    return next((path for path in (final, partial) if path.is_file()), None)


def copy_atomic(src, dst, replace=True):
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.{os.getpid()}.tmp")
    try:
        try:
            os.link(src, tmp)
        except OSError:
            with src.open("rb") as a, tmp.open("xb") as b:
                shutil.copyfileobj(a, b)
                b.flush()
                os.fsync(b.fileno())
        if not replace and dst.exists():
            return
        os.replace(tmp, dst)
    finally:
        tmp.unlink(missing_ok=True)


def center(box):
    return tuple(P.aq((a+b)/2) for a, b in box)


def taylor_lower(checker, fun, box, X):
    c = center(box)
    h = tuple(P.hull((a-b)/2, (b-a)/2) for a, b in box)
    constant = fun(c) + P.coef(fun, X, h, 2)
    joint = (constant + P.coef(fun, c, h, 1)).lower()
    separate = (constant + sum(P.coef(fun, c, u, 1)*r
                               for u, r in zip(checker.units, h))).lower()
    return max(joint, separate)


def strict_feasible(checker, z):
    d, x, y, *angles = z
    a, b = x*x+y*y, (d-x)*(d-x)+y*y
    u2 = (2*checker.u)**2
    controls = (d-2*checker.u, checker.cut-d, x, d-2*x, y,
                y*y-x*(d-x), d*d-a, d*d-b, a-u2, b-u2, 16*y*y-a*b,
                *angles, *(2*checker.angle-t for t in angles))
    if not all(v > 0 for v in controls):
        return False
    n = checker.n
    return all(any(all(checker.g(z, (i, j, m, k)) > 0 for m in range(n))
                   for i, j in ((a, b), (b, a)) for k in range(n))
               for a, b in P.EDGES)


def proposed_dual(pc, model, checker, box, X):
    # Ranking is heuristic. forces_contact and the leaf replay are Arb checks.
    picked = []
    for _, _, choices in pc.directed_candidates(model, X):
        for _, row in choices:
            if checker.forces_contact(X, row):
                picked.append(row)
                break
    if not picked:
        return ()

    c = center(box)
    radii = np.array([float((b-a)/2) for a, b in box])
    gradient = np.array([float(P.coef(checker.gap, c, u, 1).mid())
                         for u in checker.units])
    values = np.array([float(checker.g(c, row).mid()) for row in picked])
    matrix = np.array([
        [float(P.coef(lambda z: checker.g(z, row), c, u, 1).mid())
         for row in picked] for u in checker.units
    ])
    # Minimize g(center) dot lambda + r dot residual_abs.
    # The discarded constant is F(center).
    identity = np.eye(len(box))
    try:
        solved = linprog(
            np.concatenate((values, radii)),
            A_ub=np.vstack((np.hstack((-matrix, -identity)),
                            np.hstack((matrix, -identity)))),
            b_ub=np.concatenate((-gradient, gradient)),
            bounds=[(0, 4)]*len(picked)+[(0, None)]*len(box),
            method="highs",
        )
    except (ValueError, RuntimeError, ArithmeticError):
        return ()
    if not solved.success:
        return ()
    return tuple((*row, w) for row, value in zip(picked, solved.x)
                 if math.isfinite(value) and (w := float(min(4, value))) > 0)


def checked_terms(rows):
    return [(tuple(row[:4]), P.aq(Q.from_float(row[4]))) for row in rows]


def dual_margin(checker, box, X, terms):
    if not terms or not all(checker.forces_contact(X, row) for row, _ in terms):
        return None
    return taylor_lower(checker, lambda z: checker.gap(z)-sum(
        w*checker.g(z, row) for row, w in terms), box, X)


def diagnose(args, pc, checker, source, roots, end):
    key = args.stratum, args.cell
    P.need(key in roots, "unknown cell")
    s, i = key
    tape = pick_checkpoint(source, P.tape_name(s, i))
    P.need(tape is not None, "cell tape missing")
    # Structural validation checks the root, metadata, payload and footer.
    scanned = P.scan(tape, s, i, roots[key], args.manifest, None, end)
    import gzip
    with gzip.open(tape, "rb") as stream:
        stream.readline()
        data = stream.read()
    body = data[:-33]
    # Recheck the bytes actually used if the producer replaced the path
    # between the structural scan and this read.
    from hashlib import sha256
    with gzip.open(tape, "rb") as stream:
        header = stream.readline()
    P.need(data[-33:] == b"\xff"+sha256(header+body).digest()
           and data[-32:].hex() == scanned["digest"], "tape changed during read")
    frontier = pc.open_paths(body, lambda: P.guard(end))
    min_lower = min_mid = min_feasible = None
    reopened = Counter()
    widths = []
    for node, _, path in frontier:
        P.guard(end)
        box = pc.path_box(roots[key], path)
        X, z = P.bounds(box), center(box)
        width = [b-a for a, b in box]
        widths.append(width)
        point = checker.gap(z)
        raw = checker.gap(X).lower()
        taylor = taylor_lower(checker, checker.gap, box, X)
        lp = proposed_dual(pc, checker, checker, box, X)
        dual = dual_margin(checker, box, X, checked_terms(lp))
        lower = max(raw, taylor) if dual is None else max(raw, taylor, dual)
        feasible = strict_feasible(checker, z)
        min_lower = lower if min_lower is None else min(min_lower, lower)
        p_lo = point.lower()
        min_mid = p_lo if min_mid is None else min(min_mid, p_lo)
        if feasible:
            min_feasible = p_lo if min_feasible is None else min(min_feasible, p_lo)
        overlap = checker.overlap(box, X, True)
        chart = checker.chart(X)
        reopened["lp_dual_positive"] += int(dual is not None and dual > 0)
        reopened["plain_positive"] += int(max(raw, taylor) > 0)
        reopened["overlap"] += int(overlap)
        reopened["chart"] += int(chart)
        P.emit(stage="frontier_leaf", index=i, node=node, depth=len(path),
               box=P.root_json(box), widths=list(map(str, width)),
               midpoint_gap=str(point), strict_feasible_midpoint=feasible,
               raw_lower=str(raw), taylor_lower=str(taylor),
               dual_lower=None if dual is None else str(dual),
               overlap=overlap, chart=chart,
               negative_feasible=bool(feasible and point < 0))
    P.emit(stage="diagnose", status="COMPLETE", index=i, **scanned,
           checkpoint=str(tape), classifications=dict(reopened),
           open_volume_fraction=str(sum(Q(1, 2**len(path)) for _, _, path in frontier)),
           width_min=[str(min(w)) for w in zip(*widths)],
           width_max=[str(max(w)) for w in zip(*widths)],
           minimum_admissible_box_lower=str(min_lower),
           minimum_midpoint_lower=str(min_mid),
           minimum_strict_feasible_midpoint_lower=str(min_feasible))
    return 0


def selected(args, roots):
    ids = None if not args.cells else set(map(int, args.cells.split(",")))
    if ids is not None:
        P.need(all((args.stratum, i) in roots for i in ids), "unknown selected cell")
    k, count = args.shard
    return [(s, i, root) for (s, i), root in roots.items()
            if (args.stratum is None or s == args.stratum)
            and (ids is None or i in ids) and i % count == k]


def produce(args, raw, fit, outer, groups, roots, source, out, data, end):
    pc, model, manifest = P.configure_producer(args, end, raw, fit, out, groups)
    P.need((out/"manifest.json").read_bytes() == data, "private manifest differs")
    checker = checker_for(args, manifest, fit, outer, end)
    default_leaf = pc.choose_leaf
    counts = Counter()
    attempts = Counter()

    def leaf(model, box, X):
        result = default_leaf(model, box, X)
        if result is not None or args.no_lp:
            return result
        attempts["eligible"] += 1
        if (attempts["eligible"]-1) % args.lp_every:
            return None
        B = P.bounds(box)
        if max(b-a for a, b in box) > Q(1, 16):
            return None
        attempts["lp"] += 1
        rows = proposed_dual(pc, model, checker, box, B)
        terms = checked_terms(rows)
        if terms and checker.leaf(P.DUAL, box, terms):
            attempts["accepted"] += 1
            return bytes((P.DUAL, len(rows)))+b"".join(P.TERM.pack(*r) for r in rows)
        return None

    pc.choose_leaf = leaf
    try:
        for s, i, root in selected(args, roots):
            P.guard(end)
            name = P.tape_name(s, i)
            target = out/"tapes"/name
            if target.is_file() or (source/"tapes"/name).is_file():
                counts["already_complete"] += 1
                continue
            folder = out/"partial"
            checkpoint = folder/name
            shared = source/"partial"/name
            if not checkpoint.is_file() and shared.is_file():
                try:
                    copy_atomic(shared, checkpoint)
                except FileNotFoundError:
                    if (source/"tapes"/name).is_file():
                        counts["already_complete"] += 1
                        continue
                    raise
            if args.pending_only and not checkpoint.is_file():
                continue
            parent = checkpoint if checkpoint.is_file() else P.seed(args, s, i)
            attempts.clear()
            ctx.prec = args.precision
            path, work = pc.advance(model, parent, folder, s, i, args,
                                    min(end, monotonic()+args.cell_seconds))
            counts["nodes_generated"] += work["new_nodes"]
            if work["open"]:
                counts["partial"] += 1
                P.emit(stage="cell_partial", stratum=s, index=i,
                       lp_attempts=dict(attempts), **work)
                continue
            result = P.scan(path, s, i, root, manifest, None, end)
            P.need(not result["open"], "attempted to publish open tape")
            copy_atomic(path, target)
            if path == checkpoint:
                checkpoint.unlink()
            counts["completed"] += 1
            P.emit(stage="cell_completed", stratum=s, index=i,
                   lp_attempts=dict(attempts), **work)
    finally:
        pc.choose_leaf = default_leaf
    P.emit(stage="produce", status="PARTIAL" if counts["partial"] else "PRODUCED",
           counts=dict(counts), shard=list(args.shard), output=str(out))
    return 124 if counts["partial"] else 0


def merge(args, raw, fit, outer, roots, source, out, data, manifest, end):
    if out.exists():
        P.need((out/"manifest.json").read_bytes() == data, "merge manifest differs")
    else:
        P.atomic(out/"manifest.json", data)
    inputs = [source]+[tree(path, args.n) for path in args.merge_input]
    P.need(all(root.resolve() != out.resolve() for root in inputs),
           "merge output must be separate from every input")
    for root in inputs:
        P.need((root/"manifest.json").read_bytes() == data,
               f"input manifest differs: {root}")
    names = {P.tape_name(s, i): (s, i, box) for (s, i), box in roots.items()}
    checker = checker_for(args, manifest, fit, outer, end)
    counts = Counter()
    for number, root in enumerate(inputs):
        for path in sorted((root/"tapes").glob("*.gz")):
            P.guard(end)
            P.need(path.name in names, f"unexpected tape {path}")
            target = out/"tapes"/path.name
            if target.exists():
                counts["duplicate"] += 1
                continue
            s, i, box = names[path.name]
            if number:
                result = P.scan(path, s, i, box, manifest, checker, end)
                P.need(not result["open"], f"open shard tape {path}")
                counts["shard_replayed"] += 1
            copy_atomic(path, target, replace=False)
            counts["imported"] += 1
    found = {path.name for path in (out/"tapes").glob("*.gz")}
    missing = sorted(set(names)-found)
    P.emit(stage="merge", status="PARTIAL" if missing else "CENSUS_COMPLETE",
           manifest_sha256=P.digest(data), counts=dict(counts),
           missing=len(missing), first_missing=missing[:12], output=str(out))
    return 124 if missing else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("diagnose", "produce", "merge"))
    ap.add_argument("--n", type=int, choices=tuple(P.HARD), default=13)
    ap.add_argument("--source", type=Path, default=HERE/"pc157")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--merge-input", type=Path, action="append", default=[])
    ap.add_argument("--fit", type=Path, default=HERE/"pc148"/"long")
    ap.add_argument("--seed", type=Path, default=HERE/"pc152")
    ap.add_argument("--stratum", choices=P.STRATA)
    ap.add_argument("--cell", type=int)
    ap.add_argument("--cells")
    ap.add_argument("--shard")
    ap.add_argument("--pending-only", action="store_true")
    ap.add_argument("--pin")
    ap.add_argument("--seconds", type=float, default=14400)
    ap.add_argument("--cell-seconds", type=float, default=120)
    ap.add_argument("--precision", type=int, default=160)
    ap.add_argument("--check-bits", type=int, default=256)
    ap.add_argument("--pieces", type=int, default=8)
    ap.add_argument("--quantum", type=int, default=512)
    ap.add_argument("--max-depth", type=int, default=168)
    ap.add_argument("--retry", type=int, default=6)
    ap.add_argument("--lp-every", type=int, default=32)
    ap.add_argument("--no-lp", action="store_true")
    args = ap.parse_args()
    named_shard = args.shard is not None
    try:
        args.shard = tuple(map(int, args.shard.split("/"))) if named_shard else (0, 1)
        k, count = args.shard
    except ValueError:
        ap.error("use --shard k/K with zero-based k")
    if (not 0 <= k < count or min(args.seconds, args.cell_seconds, args.pieces,
                                   args.quantum, args.max_depth, args.lp_every) <= 0
            or args.retry < 0):
        ap.error("invalid shard, cap or depth")
    if (args.cells or named_shard) and not args.stratum:
        ap.error("--cells and --shard require --stratum")
    if args.mode == "diagnose":
        args.stratum = args.stratum or "mixed"
        if args.cell is None:
            ap.error("diagnose requires --cell")
    elif args.out is None:
        ap.error("produce and merge require a private --out")

    ctx.threads = 1
    end = monotonic()+args.seconds
    source = tree(args.source, args.n)
    out = tree(args.out, args.n) if args.out else None
    if out is not None and out.resolve() == source.resolve():
        ap.error("output must differ from the live source")

    pc = None
    try:
        raw, fit = P.fit_data(args)
        outer, groups = P.grid(args.n)
        roots = lookup(groups)
        data, manifest = manifest_bytes(args, source, raw)
        if args.mode == "merge":
            return merge(args, raw, fit, outer, roots, source, out, data, manifest, end)
        if args.mode == "diagnose":
            pc = P.load("pc152")
            args.manifest = manifest
            checker = checker_for(args, manifest, fit, outer, end)
            return diagnose(args, pc, checker, source, roots, end)
        return produce(args, raw, fit, outer, groups, roots, source, out, data, end)
    except P.Deadline:
        P.emit(stage=args.mode, status="CAPPED")
        return 124
    except (ValueError, EOFError, OSError) as exc:
        P.emit(stage=args.mode, status="FAILED", reason=str(exc))
        return 1
    except Exception as exc:
        module = pc or sys.modules.get("pc152")
        if module is not None and isinstance(exc, module.p.Cap):
            P.emit(stage=args.mode, status="CAPPED")
            return 124
        raise


if __name__ == "__main__":
    raise SystemExit(main())
