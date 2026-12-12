import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Resume the n=13 fixed-floor pilot and diagnose or reopen n=9 hard tapes."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from heapq import heappop, heappush
from itertools import count
import json
import math
from pathlib import Path
import sys
from time import monotonic

import pc184 as A

P, H, F, S, ctx, HERE = A.P, A.H, A.F, A.S, A.ctx, A.HERE
PIN9 = "41e41275e95b2e8f431a9742a0d2dc924574e19e11cfde37e3b6c8db13a53434"
HARD = (301195, 643393)
REJECTED = tuple(tuple(map(Q, row.split())) for row in (
    "37553/19200 3131/1600",
    "8789/9216 275/288",
    "12551/7680 16741/10240",
    "13223/23040 147/256",
    "1099/1920 6601/11520",
    "2569/11520 161/720",
))


def inputs9(args):
    source = args.source / "n9"
    manifest_bytes = (source / "manifest.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    raw, fit = P.fit_data(argparse.Namespace(n=9, fit=args.fit))
    P.need(P.digest(manifest_bytes) == PIN9, "wrong n=9 manifest")
    P.need(manifest["n"] == 9 and manifest["format"] == "pc157-v1"
           and manifest["sources"] == P.pin_files()
           and manifest["fit_sha256"] == P.digest(raw)
           and manifest["coeff_sha256"] == F.coefficient_hash(fit),
           "n=9 provenance mismatch")
    outer, _ = P.grid(9)
    return source, manifest_bytes, manifest, fit, outer


def checker9(manifest, fit, outer, end):
    options = argparse.Namespace(n=9, check_bits=256, retry=6)
    return H.M.checker_for(options, manifest, fit, outer, end)


def minimum(checker, root, end, max_nodes):
    """Enclose the raw box minimum, without a nonoverlap restriction."""
    gap = checker.gap
    serial = count()
    heap = []
    incumbent = best_point = None

    def evaluate(box):
        nonlocal incumbent, best_point
        P.guard(end)
        box = list(box)
        for i, unit in enumerate(checker.units):
            lo, hi = box[i]
            if lo == hi:
                continue
            derivative = P.coef(gap, P.bounds(box), unit, 1)
            if derivative > 0:
                box[i] = (lo, lo)
            elif derivative < 0:
                box[i] = (hi, hi)
        box = tuple(box)
        point = tuple((lo+hi)/2 for lo, hi in box)
        values = tuple(map(P.aq, point))
        value = gap(values)
        if incumbent is None or value.upper() < incumbent:
            incumbent, best_point = value.upper(), point

        X = P.bounds(box)
        correction = sum(
            P.coef(gap, X, checker.units[i], 1)
            * P.hull(lo-point[i], hi-point[i])
            for i, (lo, hi) in enumerate(box) if lo != hi
        )
        lower = max(gap(X).lower(), (value+correction).lower())
        if lower < incumbent:
            heappush(heap, (lower, next(serial), box))
        return all(lo == hi for lo, hi in box)

    fixed_corner = evaluate(root)
    tested = 1
    tolerance = P.aq(Q(1, 10**12))
    while heap and tested+2 <= max_nodes:
        P.guard(end)
        lower, _, box = heap[0]
        if incumbent-lower <= tolerance:
            break
        axis = max(range(len(box)), key=lambda i: box[i][1]-box[i][0])
        if box[axis][0] == box[axis][1]:
            break
        heappop(heap)
        for child in P.split(box, axis):
            evaluate(child)
        tested += 2

    lower = min(incumbent, heap[0][0]) if heap else incumbent
    P.emit(stage="raw_minimum", lower=str(lower), upper=str(incumbent),
           best_point=list(map(str, best_point)), exact_minimizing_corner=fixed_corner,
           nodes=tested, tolerance_met=bool(incumbent-lower <= tolerance))
    return best_point


def diagnose9(args, end):
    _, _, manifest, fit, outer = inputs9(args)
    pc = P.load("pc152")
    ctx.prec = manifest["precision"]
    model = pc.base.Model(9, fit, pc.p.deadline_guard(end), manifest["pieces"])
    model.build()
    atlas = [[[side, str(radius), str(width)] for side, radius, width in bands]
             for bands in model.entries]
    P.need(atlas == manifest["atlas"], "producer atlas changed")
    X = pc.box_ball(REJECTED)
    producer = bool(model.leaf(pc.p.CONTACT, REJECTED, X))
    proposed = pc.choose_leaf(model, REJECTED, X)

    checker = checker9(manifest, fit, outer, end)
    direct = bool(checker.leaf(P.CONTACT, REJECTED, []))
    retry = bool(checker.verify(P.CONTACT, REJECTED, []))
    P.emit(stage="contact_diagnosis", producer_contact=producer,
           producer_tag=None if proposed is None else proposed[0],
           checker_contact=direct, checker_retry=retry,
           checker_atlas=[[[s, str(r), str(w)] for s, r, w in bands]
                          for bands in checker.atlas],
           other_direct_tags=[tag for tag in
                              (P.GEOM, P.VALUE, P.TAYLOR, P.OVERLAP, P.TIGHT)
                              if checker.leaf(tag, REJECTED, [])])
    best = minimum(checker, REJECTED, end, args.max_nodes)
    candidates = [best, tuple((lo+hi)/2 for lo, hi in REJECTED)]
    floating = S.FloatingModel(checker)
    for point in dict.fromkeys(candidates):
        axes = tuple(rows[0][1] for rows in
                     floating.best_axes(S.np.array(list(map(float, point))), 1))
        receipt = S.replay_box(checker, REJECTED, point, axes, Q(0))
        P.emit(stage="point_probe", point=list(map(str, point)),
               strict_feasibility_receipt=receipt)
    return 0


def reopen9(args, end):
    source, data, manifest, fit, outer = inputs9(args)
    destination = args.out / "n9"
    P.need(destination.resolve() != source.resolve(), "use a private repair output")
    pin_file = destination / "manifest.json"
    if pin_file.exists():
        P.need(pin_file.read_bytes() == data, "repair manifest differs")
    else:
        F.atomic(pin_file, data)

    pc = P.load("pc152")
    checker = checker9(manifest, fit, outer, end)
    for index in args.cells:
        P.guard(end)
        stratum = "near_dl"
        root = pc.kk.cell(9, stratum, index)
        name = P.tape_name(stratum, index)
        final = destination / "tapes" / name
        partial = destination / "partial" / name
        if final.exists() or partial.exists():
            P.emit(stage="repair", index=index, status="EXISTS")
            continue

        _, header, body, digest, _ = H.V.snapshot(
            pc, source, (stratum, index), root, manifest, end)
        stack = [root]
        output = bytearray()
        opened = Counter()
        for node, start, stop, tag, rows in pc.records(body):
            if node % 256 == 0:
                P.guard(end)
            box = stack.pop()
            if tag < 6:
                left, right = P.split(box, tag)
                stack.extend((right, left))
            elif tag == P.OPEN:
                opened[tag] += 1
            else:
                terms = H.M.checked_terms(rows) if tag == P.DUAL else []
                if not checker.verify(tag, box, terms):
                    opened[tag] += 1
                    output.append(P.OPEN)
                    continue
            output.extend(body[start:stop])
        P.need(not stack, "incomplete source traversal")
        target = partial if opened else final
        target.parent.mkdir(parents=True, exist_ok=True)
        pc.write_tape(target, header, output)
        receipt = P.scan(target, stratum, index, root, manifest, None, end)
        P.need(receipt["open"] == sum(opened.values()), "repair open-count mismatch")
        P.emit(stage="repair", index=index, source_digest=digest,
               opened_by_tag=dict(opened), output=str(target), **receipt)
    return 0


def main():
    if sys.argv[1:2] == ["refit13"]:
        # Adapt pc184 within this process. The refit alone needs the alias.
        sys.argv.pop(1)
        A.P.deadline_guard = F.P.deadline_guard
        try:
            return A.main()
        finally:
            del A.P.deadline_guard

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("diagnose9", "seed9"))
    parser.add_argument("--fit", type=Path, default=HERE/"pc177-fit")
    parser.add_argument("--source", type=Path, default=HERE/"pc179-n9")
    parser.add_argument("--out", type=Path, default=HERE/"pc186-n9")
    parser.add_argument("--cells", type=int, choices=HARD, nargs="+", default=HARD)
    parser.add_argument("--seconds", type=float, default=1800)
    parser.add_argument("--max-nodes", type=int, default=4097)
    args = parser.parse_args()
    if not math.isfinite(args.seconds) or args.seconds <= 0 or args.max_nodes < 1:
        parser.error("invalid time or node budget")
    ctx.threads = 1
    end = monotonic()+args.seconds
    try:
        return diagnose9(args, end) if args.mode == "diagnose9" else reopen9(args, end)
    except (P.Deadline, F.P.Cap, TimeoutError):
        P.emit(stage=args.mode, status="CAPPED")
        return 124


if __name__ == "__main__":
    raise SystemExit(main())
