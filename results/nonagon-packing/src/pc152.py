import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Audit and resume the six pc148 hard cells with exact residual cuts."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import permutations
import json
from math import cos, pi, sin
import os
from pathlib import Path
from random import Random
import struct
import sys
from time import monotonic, process_time
from types import ModuleType


HERE = Path(__file__).resolve().parent
IDS = {13: (337, 364), 9: (301195, 643393), 11: (35569, 616177)}
TIGHT, DUAL = 24, 25
TERM = struct.Struct("<BBBBd")

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
sys.dont_write_bytecode = True


def load_pc148():
    path = HERE / "pc148.py"
    source = path.read_text(encoding="utf-8-sig")
    first, _, rest = source.partition("\n")
    if first.startswith("import ctypes; k=ctypes.windll.kernel32;"):
        source = "\n" + rest
    module = ModuleType("pc148")
    module.__file__ = str(path)
    sys.modules[module.__name__] = module
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


base = load_pc148()
p, kk = base.p, base.kk

import numpy as np
from flint import arb, ctx
from scipy.optimize import nnls


ZERO = arb(0)
SIGNED_PAIRS = tuple((i, j) for i in range(3) for j in range(3) if i != j)


def interval(x):
    return [str(x.lower()), str(x.upper())]


def box_ball(box):
    return tuple(p.enclosure(a, b) for a, b in box)


def center(box):
    return tuple(p.aq((a+b)/2) for a, b in box)


def encode_header(model, s, i):
    h = base.header(model, s, i)
    h["magic"] = "PC152-1"
    h["sources"]["pc152.py"] = sha256(Path(__file__).read_bytes()).hexdigest()
    return h


def read_tape(path, model, s, i):
    with gzip.open(path, "rb") as stream:
        first = stream.readline(32768)
        tail = stream.read()
    got = json.loads(first)
    expected = (base.header(model, s, i) if got["magic"] == "PC148-1"
                else encode_header(model, s, i))
    p.need(got == expected, f"wrong tape provenance: {path}")
    body, footer = tail[:-33], tail[-33:]
    digest = sha256(first+body)
    p.need(footer == bytes((p.END,))+digest.digest(), f"wrong frame hash: {path}")
    return body, digest.hexdigest()


def records(body):
    pos = nodes = 0
    while pos < len(body):
        start = pos
        tag = body[pos]
        nodes += 1
        pos += 1
        terms = ()
        if tag == DUAL:
            p.need(pos < len(body), "missing dual length")
            count = body[pos]
            pos += 1
            p.need(1 <= count <= 6 and pos+TERM.size*count <= len(body),
                   "invalid dual length")
            terms = tuple(TERM.unpack_from(body, pos+j*TERM.size) for j in range(count))
            pos += TERM.size*count
        else:
            p.need(tag < 6 or p.GEOM <= tag <= TIGHT, "unknown tape tag")
        yield nodes, start, pos, tag, terms


def open_paths(body, guard):
    stack = [b""]
    out = []
    for node, start, _, tag, _ in records(body):
        if node % 4096 == 0:
            guard()
        p.need(stack, "trailing tape record")
        path = stack.pop()
        if tag < 6:
            stack.extend((path+bytes((2*tag+1,)), path+bytes((2*tag,))))
        elif tag == p.OPEN:
            out.append((node, start, path))
    p.need(not stack, "uncovered tape frontier")
    return out


def path_box(root, path):
    for step in path:
        root = p.split(root, step//2)[step % 2]
    return root


def period_distance(delta, period):
    k = round(float((delta/period).mid()))
    if not abs(delta/period-k) < 1:
        # This is only a diagnostic. A conservative lower bound of
        # zero retains all possibilities when the box spans a seam.
        return ZERO, (period/2).upper()
    ds = [delta-period*j for j in (k-1, k, k+1)]
    return min(v.abs_lower() for v in ds), min(v.abs_upper() for v in ds)


def image_distance(X, image, period):
    coords = [(v.abs_lower(), v.abs_upper()) for a, b in zip(X[:3], image[:3])
              for v in (a-b,)]
    coords.extend(period_distance(a-b, period) for a, b in zip(X[3:], image[3:]))
    return max(a for a, _ in coords), max(b for _, b in coords)


def orbit(model):
    images = []
    for index, chart in enumerate(model.family.charts):
        C, T = chart.state(chart.curve(model.family.s0))
        for i, j, k in permutations(range(3)):
            e, w = p.sub(C[j], C[i]), p.sub(C[k], C[i])
            r = p.dot(e, e).sqrt()
            y = p.cross(e, w)/r
            p.need(y > 0 or y < 0, "unresolved KK image orientation")
            sign = 1 if y > 0 else -1
            phi = arb.atan2(e[1], e[0])
            image = (r, p.dot(e, w)/r, sign*y,
                     *(sign*(T[a]-phi) for a in (i, j, k)))
            images.append((index, (i, j, k), sign, image))
    return images


def contact_bound(model, X, c, axis=None):
    return model.g.contact(X, c, axis)


def directed_candidates(model, X):
    """Float midpoint choices. Every proposed index is checked with Arb."""
    n = model.family.n
    angle = pi/n
    d, x, y, *t = (float(v.mid()) for v in X)
    C = ((0., 0.), (d, 0.), (x, y))
    for i, j in SIGNED_PAIRS:
        dx, dy = (C[j][a]-C[i][a] for a in range(2))
        axes = []
        for k in range(n):
            a = t[i]+(2*k+1)*angle
            m = round((a+pi-t[j])/(2*angle)) % n
            score = dx*cos(a)+dy*sin(a)+cos(t[j]+2*m*angle-a)
            axes.append((score, (i, j, m, k)))
        yield i, j, sorted(axes, reverse=True)


def tight_upper(model, box, X, c):
    i, j, m, k = c
    d, x, y, *theta = X
    angle = model.g.p
    a, b = theta[i]+(2*k+1)*angle, theta[j]+2*m*angle
    sn, cs = a.sin_cos()
    rel = (b-a).sin()
    dd = int(j == 1)-int(i == 1)
    xx = int(j == 2)-int(i == 2)
    dx, dy = dd*d+xx*x, xx*y
    derivative = ((0, dd*cs), (1, xx*cs), (2, xx*sn),
                  (i+3, -dx*sn+dy*cs+rel), (j+3, -rel))
    restricted = list(X)
    for dim, value in derivative:
        lo, hi = box[dim]
        if value >= 0:
            restricted[dim] = p.aq(hi)
        elif value <= 0:
            restricted[dim] = p.aq(lo)
    return contact_bound(model, restricted, c).upper()


def tight_overlap(model, box, X, details=False):
    directed = {}
    for i, j, axes in directed_candidates(model, X):
        upper = None
        blocking_axis = None
        for _, c in axes:
            bound = tight_upper(model, box, X, c)
            if upper is None or bound > upper:
                upper, blocking_axis = bound, c[3]
            if bound >= 0 and not details:
                break
        directed[i, j] = (upper, blocking_axis)
        other = directed.get((j, i))
        if not details and other is not None and upper < 0 and other[0] < 0:
            return True
    if details:
        return [{"owner": i, "other": j, "axis": k, "upper": str(v)}
                for (i, j), (v, k) in directed.items()]
    return False


def strict_feasible(model, z):
    d, x, y, *t = z
    a, b = x*x+y*y, (d-x)*(d-x)+y*y
    u2 = (2*model.g.u)**2
    tests = (d-2*model.g.u, model.g.cutoff-d, x, d-2*x, y, y*y-x*(d-x),
             d*d-a, d*d-b, a-u2, b-u2, 16*y*y-a*b,
             *t, *(2*model.g.p-v for v in t))
    if not all(v > 0 for v in tests):
        return False
    n = model.family.n
    return all(any(all(contact_bound(model, z, (a, b, m, k)) > 0
                       for m in range(n))
                   for a, b in ((i, j), (j, i)) for k in range(n))
               for i, j in p.EDGES)


def premise(model, X, c):
    return all(contact_bound(model, X, c, axis) < 0
               for axis in range(model.family.n) if axis != c[3])


def dual_lower(model, box, X, terms):
    n = model.family.n
    accepted = []
    for i, j, m, k, weight in terms:
        c = (i, j, m, k)
        p.need(0 <= i < 3 and 0 <= j < 3 and i != j and 0 <= m < n and 0 <= k < n
               and 0 < weight <= 4, "invalid dual contact or weight")
        if not premise(model, X, c):
            return None
        accepted.append((c, arb(weight)))

    def gap(z):
        return model.gap(z)-sum(contact_bound(model, z, c)*w for c, w in accepted)

    middle = center(box)
    delta = tuple(p.enclosure((a-b)/2, (b-a)/2) for a, b in box)
    unit = [tuple(arb(int(i == j)) for i in range(6)) for j in range(6)]
    linear = sum(p.coef(gap(p.series(middle, v)), 1)*dx
                 for v, dx in zip(unit, delta))
    return (gap(middle)+linear+p.coef(gap(p.series(X, delta)), 2)).lower()


def propose_dual(model, box, X):
    picked = []
    for _, _, axes in directed_candidates(model, X):
        for _, c in axes[:2]:
            if premise(model, X, c):
                picked.append(c)
                break
    if not picked:
        return ()
    z = center(box)
    steps = [p.series(z, tuple(arb(int(i == j)) for i in range(6))) for j in range(6)]
    radius = np.array([float((b-a)/2) for a, b in box])
    G = np.array([[float(p.coef(contact_bound(model, v, c), 1).mid())
                   for c in picked] for v in steps])
    b = np.array([float(p.coef(model.gap(v), 1).mid()) for v in steps])
    try:
        w, _ = nnls(radius[:, None]*G, radius*b)
    except (ValueError, RuntimeError, np.linalg.LinAlgError):
        return ()
    return tuple((*c, float(min(v, 4))) for c, v in zip(picked, w) if v > 1e-6)


def choose_leaf(model, box, X):
    width = max(b-a for a, b in box)
    for tag in (p.GEOM, p.AREA, p.DL, p.VALUE, p.OVERLAP):
        if model.leaf(tag, box, X):
            return bytes((tag,))
    if tight_overlap(model, box, X):
        return bytes((TIGHT,))
    if model.leaf(p.TAYLOR, box, X):
        return bytes((p.TAYLOR,))
    if width <= Q(1, 256):
        terms = propose_dual(model, box, X)
        if terms:
            lower = dual_lower(model, box, X, terms)
            if lower is not None and lower > 0:
                return bytes((DUAL, len(terms)))+b"".join(TERM.pack(*t) for t in terms)
    if model.leaf(p.CONTACT, box, X):
        return bytes((p.CONTACT,))
    return None


def audit(model, path, s, i, short_dir, guard):
    body, digest = read_tape(path, model, s, i)
    opened = open_paths(body, guard)
    root = kk.cell(model.family.n, s, i)
    photos = orbit(model)
    period = 2*model.g.p
    prior = short_dir/f"n{model.family.n}"/f"{s}-{i}.pc148.gz"
    short = []
    if prior.exists():
        old, _ = read_tape(prior, model, s, i)
        short = [q for _, _, q in open_paths(old, guard)]
    p.emit(stage="frontier", n=model.family.n, index=i, digest=digest, open=len(opened),
           short_open=len(short), identical_open_paths=sum(q in short for _, _, q in opened),
           open_volume=str(sum((Q(1, 2**len(q)) for _, _, q in opened), Q(0))))

    for node, _, q in opened:
        guard()
        box = path_box(root, q)
        X, z = box_ball(box), center(box)
        gap = model.gap(X)
        at_center = model.gap(z)
        distances = [(image_distance(X, image, period), f, order, hand)
                     for f, order, hand, image in photos]
        nearest = min(distances, key=lambda item: item[0][0])
        distance_lo = min(item[0][0] for item in distances)
        distance_hi = min(item[0][1] for item in distances)
        charts = []
        for k, (proof, entries) in enumerate(zip(model.proofs, model.entries)):
            raw, offset, widths = proof.extent(X)
            fits = [[side, str(r), str(w)] for side, r, w in entries
                    if all(a <= p.aq(w) for a in widths)
                    and ((side < 0 and offset.lower() >= p.aq(-r) and offset.upper() <= 0)
                         or (side > 0 and offset.lower() >= 0 and offset.upper() <= p.aq(r)))]
            failure, weights, detail = proof.conditions(raw[1], widths, detailed=True)
            charts.append(dict(chart=k, matching_one_sided_bands=fits, flex=interval(offset),
                               widths=[str(w) for w in widths], check=failure,
                               nonpositive_weight_indices=[] if weights is None else
                               [j+1 for j, v in enumerate(weights) if not v > 0],
                               **detail))
        bad = at_center < 0 and strict_feasible(model, z)
        p.emit(stage="open_leaf", n=model.family.n, index=i, node=node, path=q.hex(),
               depth=len(q), box=[[str(a), str(b)] for a, b in box],
               orbit_distance=[str(distance_lo), str(distance_hi)],
               nearest_image=[nearest[1], nearest[2], nearest[3]],
               original_frame_distances=[
                   [str(v) for v in image_distance(X, c.canonical, period)]
                   for c in model.family.charts],
               atlas_accept=model.chart_only(X), charts=charts,
               raw_gap=interval(gap), centered_taylor=interval(model.taylor(box)),
               midpoint_gap=interval(at_center), midpoint_overlap=model.overlap(z),
               separating_axis_uppers=tight_overlap(model, box, X, details=True),
               conclusion="NEGATIVE_FEASIBLE_POINT" if bad else
               "POSSIBLE_DL_BOX" if distance_lo == 0 else "AWAY_FROM_DL_ORBIT")
        if bad:
            p.emit(status="COUNTEREXAMPLE_CANDIDATE", n=model.family.n, index=i,
                   point=[str((a+b)/2) for a, b in box], gap=interval(at_center))


def write_tape(path, h, body):
    first = p.canonical(h)+b"\n"
    digest = sha256(first+body)
    tmp = path.with_suffix(".tmp")
    with gzip.open(tmp, "wb", compresslevel=3) as stream:
        stream.write(first)
        stream.write(body)
        stream.write(bytes((p.END,))+digest.digest())
    tmp.replace(path)
    return digest.hexdigest()


def advance(model, parent, folder, s, i, args, deadline):
    guard = p.deadline_guard(deadline)
    started = process_time()
    root = kk.cell(model.family.n, s, i)
    if parent is None:
        body, parent_digest = bytes((p.OPEN,)), None
    else:
        body, parent_digest = read_tape(parent, model, s, i)
    frontier = open_paths(body, guard)
    if not frontier:
        return parent, dict(open=0, new_nodes=0, cpu_s=process_time()-started,
                            inherited_digest=parent_digest)
    jobs, outputs = deque(), {}
    for node, start, q in sorted(frontier, key=lambda row: (len(row[2]), row[2])):
        out = outputs[start] = bytearray()
        jobs.append(([(path_box(root, q), len(q))], out))

    counts = Counter()
    while jobs and monotonic() < deadline:
        stack, out = jobs.popleft()
        for _ in range(args.quantum):
            if not stack or monotonic() >= deadline:
                break
            box, depth = stack.pop()
            proof = choose_leaf(model, box, box_ball(box))
            if proof is not None:
                out.extend(proof)
                counts[proof[0]] += 1
            elif depth >= args.max_depth:
                out.append(p.OPEN)
                counts[p.OPEN] += 1
            else:
                axis = max(range(6), key=lambda j: (box[j][1]-box[j][0])*(2 if j >= 3 else 1))
                a, b = p.split(box, axis)
                stack.extend(((b, depth+1), (a, depth+1)))
                out.append(axis)
                counts[axis] += 1
        if stack:
            jobs.append((stack, out))

    for stack, out in jobs:
        out.extend(bytes((p.OPEN,))*len(stack))
        counts[p.OPEN] += len(stack)
    combined = bytearray()
    pos = 0
    for start, replacement in sorted(outputs.items()):
        combined.extend(body[pos:start])
        combined.extend(replacement)
        pos = start+1
    combined.extend(body[pos:])
    folder.mkdir(parents=True, exist_ok=True)
    path = folder/f"{s}-{i}.pc152.gz"
    digest = write_tape(path, encode_header(model, s, i), combined)
    return path, dict(open=counts[p.OPEN], inherited_open=len(frontier),
                      new_nodes=sum(counts.values()), tightened_overlap=counts[TIGHT],
                      dual=counts[DUAL], new_charts=counts[p.DL]+counts[p.CONTACT],
                      inherited_digest=parent_digest, digest=digest,
                      cpu_s=process_time()-started)


def replay(model, path, s, i, guard):
    started = process_time()
    body, digest = read_tape(path, model, s, i)
    stack = [kk.cell(model.family.n, s, i)]
    counts = Counter()
    for node, _, _, tag, terms in records(body):
        if node % 128 == 0:
            guard()
        p.need(stack, "trailing tape record")
        box = stack.pop()
        counts[tag] += 1
        if tag < 6:
            a, b = p.split(box, tag)
            stack.extend((b, a))
        elif tag != p.OPEN:
            X = box_ball(box)
            if tag == TIGHT:
                ok = tight_overlap(model, box, X)
            elif tag == DUAL:
                lower = dual_lower(model, box, X, terms)
                ok = lower is not None and lower > 0
            else:
                ok = model.leaf(tag, box, X)
            p.need(ok, f"unverified node {node}, tag {tag}")
    p.need(not stack, "uncovered replay frontier")
    return dict(nodes=sum(counts.values()), open=counts[p.OPEN], digest=digest,
                cpu_s=process_time()-started,
                status="FULL_ACCEPT" if not counts[p.OPEN] else "PARTIAL_REPLAY")


def run_size(n, args, end):
    guard = p.deadline_guard(end)
    source = args.source/f"n{n}"
    out = args.out/f"n{n}"
    raw = [Q(v) for v in base.read_fit(source/"fit.json")["base"]]
    model = base.Model(n, raw, guard, args.pieces)
    model.build()
    hard = [("near_dl", i) for i in IDS[n]]
    verified = []
    for j, (s, i) in enumerate(hard):
        guard()
        archived = source/f"{s}-{i}.pc148.gz"
        checkpoint = out/f"{s}-{i}.pc152.gz"
        parent = checkpoint if checkpoint.exists() else archived
        if args.mode == "audit":
            audit(model, parent, s, i, args.short, guard)
        elif args.mode == "resume":
            now = monotonic()
            deadline = min(now+args.cell_seconds, now+(end-now)/(len(hard)-j))
            _, stats = advance(model, parent, out, s, i, args, deadline)
            p.emit(stage="resume", n=n, index=i, **stats)
            verified.append(stats["open"] == 0)
        else:
            result = replay(model, parent, s, i, guard)
            p.emit(stage="hard_replay", n=n, index=i, **result)
            verified.append(result)

    if args.mode == "audit":
        return True
    if args.mode == "resume":
        return all(verified)
    if args.mode == "check":
        return all(r["open"] == 0 for r in verified)
    if any(r["open"] for r in verified):
        p.emit(stage="projection", n=n, status="CENSORED", reason="hard tape still open")
        return False

    produce_bulk = replay_bulk = nodes_bulk = 0.
    for j, s in enumerate(p.STRATA):
        size = sum(row[2] for row in kk.grid(n, s))
        excluded = sorted(i for t, i in hard if t == s)
        ids = base.sample_ids(size, excluded, args.samples, Random(152+n*10+j))
        for i in ids:
            guard()
            file, work = advance(model, None, out/"projection", s, i, args,
                                 min(end, monotonic()+args.sample_seconds))
            check = replay(model, file, s, i, guard)
            p.emit(stage="projection_cell", n=n, stratum=s, index=i,
                   producer=work, replay=check)
            if check["open"]:
                p.emit(stage="projection", n=n, status="CENSORED",
                       reason="representative tape still open", stratum=s, index=i)
                return False
            weight = (size-len(excluded))/len(ids)
            produce_bulk += weight*work["cpu_s"]
            replay_bulk += weight*check["cpu_s"]
            nodes_bulk += weight*check["nodes"]

    p.emit(stage="projection", n=n, status="ESTIMATE",
           bulk_produce_cpu_h=produce_bulk/3600,
           hard_replay_cpu_h=sum(r["cpu_s"] for r in verified)/3600,
           total_replay_cpu_h=(replay_bulk+sum(r["cpu_s"] for r in verified))/3600,
           total_nodes=round(nodes_bulk+sum(r["nodes"] for r in verified)))
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("audit", "resume", "check", "project"))
    parser.add_argument("--n", type=int, choices=(9, 11, 13), action="append")
    parser.add_argument("--source", type=Path, default=HERE/"pc148"/"long")
    parser.add_argument("--short", type=Path, default=HERE/"pc148")
    parser.add_argument("--out", type=Path, default=HERE/"pc152")
    parser.add_argument("--seconds", type=float, default=3600)
    parser.add_argument("--cell-seconds", type=float, default=550)
    parser.add_argument("--sample-seconds", type=float, default=45)
    parser.add_argument("--samples", type=int, default=12)
    parser.add_argument("--quantum", type=int, default=512)
    parser.add_argument("--max-depth", type=int, default=168)
    parser.add_argument("--pieces", type=int, default=8)
    parser.add_argument("--precision", type=int, default=160)
    args = parser.parse_args()
    p.need(min(args.seconds, args.cell_seconds, args.sample_seconds, args.samples,
               args.quantum, args.max_depth, args.pieces) > 0, "invalid budget")
    ctx.prec, ctx.threads = args.precision, 1
    sizes = list(dict.fromkeys(args.n or list(IDS)))
    end = monotonic()+args.seconds
    results = {}
    for j, n in enumerate(sizes):
        now = monotonic()
        try:
            results[n] = run_size(n, args, now+(end-now)/(len(sizes)-j))
        except p.Cap:
            results[n] = False
            p.emit(stage=args.mode, n=n, status="CENSORED", reason="wall cap")
        finally:
            base.Proof.anchor.cache_clear()
    p.emit(stage="run_end", sizes=results, status="COMPLETE" if all(results.values()) else "PARTIAL")
    return 0 if all(results.values()) else 124


if __name__ == "__main__":
    raise SystemExit(main())
