import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
#!/usr/bin/env python3
"""Audit mixed-cell margins and compare volume-first subdivision rules."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import heapq
import json
import math
from pathlib import Path
import sys
from time import monotonic, process_time
from types import ModuleType, SimpleNamespace

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True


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


M = load("pc172")
P, ctx = M.P, M.ctx


def snapshot(pc, source, key, root, manifest, end):
    s, i = key
    path = M.pick_checkpoint(source, P.tape_name(s, i))
    P.need(path is not None, "cell checkpoint missing")
    with gzip.open(path, "rb") as stream:
        first = stream.readline()
        data = stream.read()
    header = json.loads(first)
    expected = dict(
        magic="PC152-1", scope="blind_microbox", n=manifest["n"],
        stratum=s, index=i, root=P.root_json(root),
        coeff_sha256=manifest["coeff_sha256"], precision=manifest["precision"],
        pieces=manifest["pieces"], sources=manifest["sources"],
    )
    P.need(header == expected, "checkpoint header mismatch")
    body, footer = data[:-33], data[-33:]
    digest = sha256(first+body).digest()
    P.need(footer == b"\xff"+digest, "checkpoint hash mismatch")
    frontier = pc.open_paths(body, lambda: P.guard(end))
    return path, header, body, digest.hex(), frontier


def volume(frontier):
    return sum((Q(1, 2**len(path)) for _, _, path in frontier), Q(0))


def proposed_dual(pc, checker, box, balls):
    # The ranking routine uses model.family.n and no producer arithmetic.
    adapter = SimpleNamespace(family=SimpleNamespace(n=checker.n))
    return M.proposed_dual(pc, adapter, checker, box, balls)


def diagnose(pc, checker, key, root, tape, end):
    path, _, _, digest, frontier = tape
    bins = defaultdict(lambda: dict(
        count=0, feasible=0, min_point=None, min_feasible=None,
        min_box=None, volume=Q(0)))
    lower_records = {}
    widths = []
    negative_feasible = 0

    def keep(name, value, receipt):
        old = lower_records.get(name)
        if old is None or value < old[0]:
            lower_records[name] = (value, receipt)

    for node, _, branch in frontier:
        P.guard(end)
        depth = len(branch)
        box = pc.path_box(root, branch)
        balls, midpoint = P.bounds(box), M.center(box)
        sizes = [b-a for a, b in box]
        widths.append(sizes)
        point = checker.gap(midpoint)
        raw = checker.gap(balls).lower()
        plain = M.taylor_lower(checker, checker.gap, box, balls)
        terms = M.checked_terms(proposed_dual(pc, checker, box, balls))
        dual = M.dual_margin(checker, box, balls, terms)
        lower = max(raw, plain) if dual is None else max(raw, plain, dual)
        feasible = M.strict_feasible(checker, midpoint)
        negative_feasible += int(feasible and point < 0)
        receipt = dict(
            node=node, depth=depth, box=P.root_json(box),
            widths=list(map(str, sizes)),
            midpoint=[str((a+b)/2) for a, b in box],
            point_gap=str(point), strict_feasible=feasible,
            direct_lower=str(raw), taylor_lower=str(plain),
            dual_lower=None if dual is None else str(dual),
            admissible_box_lower=str(lower),
        )
        keep("midpoint", point.lower(), receipt)
        keep("whole_box", lower, receipt)
        if feasible:
            keep("strict_feasible_midpoint", point.lower(), receipt)

        group = bins[(depth//10)*10]
        group["count"] += 1
        group["feasible"] += int(feasible)
        group["volume"] += Q(1, 2**depth)
        fields = [("min_point", point.lower()), ("min_box", lower)]
        if feasible:
            fields.append(("min_feasible", point.lower()))
        for name, value in fields:
            old = group[name]
            group[name] = value if old is None else min(old, value)
        P.emit(stage="frontier_leaf", stratum=key[0], index=key[1], **receipt)

    for depth, row in sorted(bins.items()):
        P.emit(stage="depth_bin", first_depth=depth, last_depth=depth+9,
               **{k: v if isinstance(v, int) else str(v) for k, v in row.items()})
    P.emit(
        stage="diagnose", status="COMPLETE", stratum=key[0], index=key[1],
        checkpoint=str(path), digest=digest, root=P.root_json(root),
        open=len(frontier), open_volume_fraction=str(volume(frontier)),
        depth_min=min((len(b) for _, _, b in frontier), default=None),
        depth_max=max((len(b) for _, _, b in frontier), default=None),
        width_min=[str(min(w)) for w in zip(*widths)],
        width_max=[str(max(w)) for w in zip(*widths)],
        negative_feasible_midpoints=negative_feasible,
        minima={k: rec for k, (_, rec) in lower_records.items()},
    )
    return 0


def split_axis(pc, checker, box, root, mode):
    widths = [b-a for a, b in box]
    geometric = [width*(2 if j >= 3 else 1) for j, width in enumerate(widths)]
    fallback = max(range(6), key=geometric.__getitem__)
    if mode == "geometric":
        return fallback

    # Prevent repeated choices driven by a single large derivative from
    # leaving another coordinate essentially unsplit.
    relative = [w/(b-a) for w, (a, b) in zip(widths, root)]
    if max(relative) > 8*min(relative):
        return max(range(6), key=relative.__getitem__)

    z, balls = M.center(box), P.bounds(box)
    functions = [checker.gap]
    adapter = SimpleNamespace(family=SimpleNamespace(n=checker.n))
    pairs = []
    for i, j, rows in pc.directed_candidates(adapter, z):
        if rows:
            row = rows[0][1]
            pairs.append((i, j, row, float(checker.g(z, row).mid())))
    worst = None
    for a, b in P.EDGES:
        options = [(value, row) for i, j, row, value in pairs
                   if {i, j} == {a, b}]
        if options:
            strongest = max(options)
            if worst is None or strongest[0] < worst[0]:
                worst = strongest
    if worst is not None:
        row = worst[1]
        functions.append(lambda q: checker.g(q, row))

    scores = [0.0]*6
    for fun in functions:
        level = max(1e-5, abs(float(fun(z).mid())))
        for j, direction in enumerate(checker.units):
            derivative = P.coef(fun, balls, direction, 1)
            if not derivative.is_finite():
                return fallback
            score = float(widths[j]/2)*float(derivative.abs_upper())/level
            if not math.isfinite(score):
                return fallback
            scores[j] = max(scores[j], score)
    return max(range(6), key=lambda j: (scores[j], geometric[j]))


def validate_leaf(checker, box, record):
    tag = record[0]
    terms = []
    if tag == P.DUAL:
        rows = P.TERM.iter_unpack(record[2:])
        terms = M.checked_terms(rows)
    return checker.leaf(tag, box, terms)


def advance(args, pc, model, checker, root, tape, out, key, deadline):
    _, header, old_body, digest, inherited = tape
    roots = {}
    nodes = []          # Each new node is a leaf record or (axis, left, right).
    pending = []        # Increasing depth is decreasing box volume.
    counts = Counter()
    axes = Counter()

    def push(box, depth):
        index = len(nodes)
        nodes.append(bytes((P.OPEN,)))
        heapq.heappush(pending, (depth, index, box))
        return index

    for _, offset, path in inherited:
        roots[offset] = push(pc.path_box(root, path), len(path))

    closed = Q(0)
    start = process_time()
    while pending and monotonic() < deadline:
        depth, index, box = heapq.heappop(pending)
        balls = P.bounds(box)
        record = pc.choose_leaf(model, box, balls)
        counts["tested"] += 1
        if record is not None and not validate_leaf(checker, box, record):
            counts["producer_leaf_not_replayed"] += 1
            record = None
        if record is None and args.lp_every and counts["tested"] % args.lp_every == 0:
            rows = proposed_dual(pc, checker, box, balls)
            counts["lp_tried"] += 1
            if rows and checker.leaf(P.DUAL, box, M.checked_terms(rows)):
                record = bytes((P.DUAL, len(rows)))+b"".join(P.TERM.pack(*r) for r in rows)
                counts["lp_accepted"] += 1
        if record is not None:
            nodes[index] = record
            closed += Q(1, 2**depth)
            counts["accepted"] += 1
        elif depth == args.max_depth:
            counts["depth_open"] += 1
        else:
            axis = split_axis(pc, checker, box, root, args.split)
            left, right = P.split(box, axis)
            nodes[index] = (axis, push(left, depth+1), push(right, depth+1))
            axes[axis] += 1

    prove_cpu = process_time()-start
    result = bytearray()
    old_offset = 0
    for offset, index in sorted(roots.items()):
        result.extend(old_body[old_offset:offset])
        old_offset = offset+1
        stack = [index]
        while stack:
            item = nodes[stack.pop()]
            if isinstance(item, bytes):
                result.extend(item)
            else:
                axis, left, right = item
                result.append(axis)
                stack.extend((right, left))
    result.extend(old_body[old_offset:])
    path = out/"partial"/P.tape_name(*key)
    path.parent.mkdir(parents=True, exist_ok=True)
    new_digest = pc.write_tape(path, header, result)
    before = volume(inherited)
    remaining = before-closed
    P.need(0 <= remaining <= before, "bad frontier volume accounting")
    P.emit(
        stage="pilot", status="COMPLETE_CELL" if remaining == 0 else "PARTIAL",
        stratum=key[0], index=key[1], split=args.split, lp_every=args.lp_every,
        inherited_digest=digest, digest=new_digest, output=str(path),
        open_volume_before=str(before), open_volume_after=str(remaining),
        volume_closed=str(closed), volume_closed_float=float(closed),
        volume_closed_per_cpu_s=float(closed)/max(1e-9, prove_cpu),
        open=len(pending)+counts["depth_open"], counts=dict(counts),
        split_axes=dict(axes), proof_cpu_s=prove_cpu,
        cpu_s_including_write=process_time()-start,
    )
    return 0 if remaining == 0 else 124


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("diagnose", "pilot"))
    ap.add_argument("--cell", type=int, required=True)
    ap.add_argument("--stratum", default="mixed", choices=P.STRATA)
    ap.add_argument("--n", type=int, default=13, choices=tuple(P.HARD))
    ap.add_argument("--source", type=Path, default=HERE/"pc172-pilot")
    ap.add_argument("--out", type=Path, default=HERE/"pc174-pilot")
    ap.add_argument("--fit", type=Path, default=HERE/"pc148"/"long")
    ap.add_argument("--pin")
    ap.add_argument("--seconds", type=float, default=900)
    ap.add_argument("--precision", type=int, default=160)
    ap.add_argument("--check-bits", type=int, default=256)
    ap.add_argument("--pieces", type=int, default=8)
    ap.add_argument("--retry", type=int, default=6)
    ap.add_argument("--max-depth", type=int, default=168)
    ap.add_argument("--split", choices=("geometric", "derivative"), default="derivative")
    ap.add_argument("--lp-every", type=int, default=0)
    args = ap.parse_args()
    if (min(args.seconds, args.precision, args.check_bits,
            args.pieces, args.max_depth) <= 0
            or min(args.retry, args.lp_every) < 0):
        ap.error("invalid cap, precision or depth")

    ctx.threads = 1
    end = monotonic()+args.seconds
    proof_end = end-min(10, args.seconds/10)
    key = args.stratum, args.cell
    source, out = M.tree(args.source, args.n), M.tree(args.out, args.n)
    if args.mode == "pilot" and source.resolve() == out.resolve():
        ap.error("pilot must have a private output directory")
    pc = None
    try:
        raw, fit = P.fit_data(args)
        outer, groups = P.grid(args.n)
        roots = M.lookup(groups)
        P.need(key in roots, "unknown cell")
        data, manifest = M.manifest_bytes(args, source, raw)
        if args.mode == "diagnose":
            pc = P.load("pc152")
            tape = snapshot(pc, source, key, roots[key], manifest, end)
            checker = M.checker_for(args, manifest, fit, outer, end)
            return diagnose(pc, checker, key, roots[key], tape, end)

        pc, model, _ = P.configure_producer(args, proof_end, raw, fit, out, groups)
        P.need((out/"manifest.json").read_bytes() == data, "pilot manifest differs")
        tape = snapshot(pc, source, key, roots[key], manifest, proof_end)
        checker = M.checker_for(args, manifest, fit, outer, proof_end)
        return advance(args, pc, model, checker, roots[key], tape, out, key, proof_end)
    except P.Deadline:
        P.emit(stage=args.mode, status="CAPPED")
        return 124
    except (OSError, ValueError, ArithmeticError, EOFError) as exc:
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
