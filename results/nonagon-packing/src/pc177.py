import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
#!/usr/bin/env python3
"""Joint DR4/DF2 refit with Arb replay and a necessary-point conflict test."""

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from time import monotonic
from types import ModuleType

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from flint import arb, arb_mat, ctx
from scipy.sparse import csr_matrix, hstack


def load(name):
    path = HERE/(name+".py")
    source = path.read_text(encoding="utf-8-sig")
    first, _, rest = source.partition("\n")
    if first.startswith("import ctypes; k=ctypes.windll.kernel32;"):
        source = "\n"+rest
    module = ModuleType(name)
    module.__file__ = str(path)
    sys.modules[name] = module
    exec(compile(source, str(path), "exec"), module.__dict__)
    return module


R = load("pc148")
K, P, KEYS = R.kk, R.p, R.KEYS
aq, mid = P.aq, R.midpoint
SIZES = (9, 11, 13)
KCOUNT = len(KEYS)


def emit(**row):
    P.emit(**row)


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode()


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name+".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)


def coefficient_hash(raw):
    # Same coefficient payload as pc145.Model and pc157.Checker.
    return sha256(canonical([str(a) for a in raw])).hexdigest()


def exact_float(x):
    return Q.from_float(float(x))


def point_values(model, z):
    rows = model.g.rows(z, KEYS)
    return (z[0]*z[2]/2-model.g.crit, *(rows[k] for k in KEYS))


def value(row, coeff):
    return row[0]+sum(a*b for a, b in zip(row[1:], coeff))


def load_witnesses(paths):
    records = Counter()
    unique = {}
    for path in paths:
        for line in path.read_text(encoding="utf-8-sig").splitlines():
            if not line.lstrip().startswith("{"):
                continue
            row = json.loads(line)
            found = row.get("certified_negative")
            if found is None and row.get("stage") == "regression":
                found = row
            if not found or found.get("refuted") is not True:
                continue
            n = int(found.get("n", row.get("n", 13)))
            point = tuple(map(Q, found["point"]))
            radius = Q(found["radius"])
            axes = tuple(tuple(map(int, a)) for a in found["axes"])
            P.need(n in SIZES and len(point) == 6 and radius >= 0 and len(axes) == 3,
                   "invalid negative-witness receipt")
            P.need({tuple(sorted((i, j))) for i, j, _ in axes}
                   == {(0, 1), (0, 2), (1, 2)}
                   and all(0 <= k < n for _, _, k in axes),
                   "invalid witness separating axes")
            key = n, point, radius, axes
            records[key] += 1
            unique.setdefault(key, {
                "id": f"w{len(unique)}", "n": n, "point": point,
                "radius": radius, "axes": axes,
            })
    for key, witness in unique.items():
        witness["records"] = records[key]
    P.need(bool(unique), "no certified-negative records")
    return list(unique.values())


def witness_box(witness, centre=False):
    r = Q(0) if centre else witness["radius"]
    return tuple(P.enclosure(x-r, x+r) for x in witness["point"])


def verify_geometry(model, witness):
    z = witness_box(witness)
    d, x, y, *t = z
    u, angle, n = model.g.u, model.g.p, witness["n"]
    a, b = x*x+y*y, (d-x)*(d-x)+y*y
    tests = (d-2*u, model.g.cutoff-d, x, d-2*x, y, y*y-x*(d-x),
             d*d-a, d*d-b, a-(2*u)**2, b-(2*u)**2, 16*y*y-a*b,
             *t, *(2*angle-v for v in t))
    P.need(all(v > 0 for v in tests), f"{witness['id']} geometry did not replay")
    for i, j, k in witness["axes"]:
        P.need(all(model.g.contact(z, (i, j, m, k)) > 0 for m in range(n)),
               f"{witness['id']} separation did not replay")


@dataclass
class Block:
    n: int
    family: object
    model: object
    free: list
    pivots: tuple
    lift: list
    offset: list
    budget: Q
    old_bytes: bytes
    old: list
    points: object
    weights: object
    floors: list
    curvature: list
    witnesses: list
    start: int = 0


def samples(n, family, end):
    geom, sampler, _ = K.previous.load_sampler()
    refs = np.array([f["z"] for c, t in geom.instances(geom.double_lattice(n))
                     for f in geom.frames(c, t, n)])
    rng = np.random.default_rng(14800+n)
    slabs = [sampler(n, refs, rng, count, end, stratum)
             for stratum, count in zip(P.STRATA, (6000, 3000, 5000))]
    old = HERE/"p122run"/f"sweep{n}.jsonl"
    for row in K.previous.logs(old):
        if row.get("stage") == "sweep_blind" and row.get("family") == "dr4_df2":
            slabs.append(np.array([row["witness"]]))
    z = np.vstack(slabs)
    diff = z[:, None, :]-refs[None, :, :]
    period = 2*np.pi/n
    diff[:, :, 3:] = (diff[:, :, 3:]+period/2) % period-period/2
    weight = np.minimum(1, (diff**2).sum(2).min(1)/.3**2)
    return z, weight


def make_block(n, witnesses, args, end):
    guard = P.deadline_guard(end)
    guard()
    family = K.Family(n)
    E, rhs, pivots, matrix, free, _, _ = K.jet_map(family)
    affine = matrix.solve(arb_mat([
        [b, *(-row[j] for j in free)] for row, b in zip(E, rhs)
    ]))
    offset = [arb(0) for _ in KEYS]
    lift = [[arb(int(j == i)) for i in free] for j in range(KCOUNT)]
    for row, j in enumerate(pivots):
        offset[j] = affine[row, 0]
        lift[j] = [affine[row, k+1] for k in range(len(free))]
    old_bytes = (args.old/f"n{n}"/"fit.json").read_bytes()
    old = list(map(Q, json.loads(old_bytes)["base"]))
    model = K.Model(family, old, guard)
    budget = 2*sum(abs(x) for x in R.previous.old_coefficients(n))
    floors, curvature = R.affine_points(family, Q(1, 64), guard)
    z, weights = samples(n, family, end)
    for witness in witnesses:
        verify_geometry(model, witness)
    return Block(n, family, model, free, tuple(pivots), lift, offset, budget,
                 old_bytes, old, z, weights, floors, curvature, witnesses)


def projected(block, row):
    b = row[0]+sum(v*a for v, a in zip(row[1:], block.offset))
    slopes = [sum(v*a for v, a in zip(row[1:], column))
              for column in zip(*block.lift)]
    return b, slopes


def radius_about_float(ball, f):
    return float((ball-aq(exact_float(f))).abs_upper())


def build(blocks, args, robust):
    count = 0
    for block in blocks:
        block.start = count
        count += len(block.free)+KCOUNT
    width = count+1
    bounds = []
    matrix_rows, rhs, records = [], [], []

    def push(block, local, intercept, meta):
        row = np.zeros(width)
        offset = block.start
        row[offset:offset+len(local)-1] = local[:-1]
        row[-1] = local[-1]
        matrix_rows.append(row)
        rhs.append(intercept)
        records.append((block, meta))

    for b in blocks:
        m = len(b.free)
        budget = float(b.budget)
        budget_lp = budget-1e-8 if robust else budget
        bounds.extend([(-budget, budget)]*m+[(0, budget)]*KCOUNT)
        lift = np.array([[mid(v) for v in row] for row in b.lift])
        base = np.array([mid(v) for v in b.offset])

        for k in range(KCOUNT):
            for sign in (-1, 1):
                local = np.r_[sign*lift[k], np.zeros(KCOUNT+1)]
                local[m+k] = -1
                push(b, local, -sign*base[k], ("absolute", k, sign))
        push(b, np.r_[np.zeros(m), np.ones(KCOUNT), 0],
             budget_lp, ("budget",))

        feature = K.float_features(b.n, b.points)
        base_gap = b.points[:, 0]*b.points[:, 2]/2-mid(b.family.critical)
        sampled = feature@lift
        constants = base_gap+feature@base
        for i, (a, offset, w) in enumerate(zip(sampled, constants, b.weights)):
            push(b, np.r_[-a, np.zeros(KCOUNT), w], offset, ("sample", i))

        for role, data, threshold in (
            ("floor", [r for _, r in b.floors], args.floor),
            ("curvature", b.curvature, args.curvature),
        ):
            for i, row in enumerate(data):
                constant, slope = projected(b, row)
                push(b, np.r_[-np.array(list(map(mid, slope))), np.zeros(KCOUNT+1)],
                     mid(constant)-float(threshold)-(1e-6 if robust else 0),
                     (role, i))

        for i, witness in enumerate(b.witnesses):
            row = point_values(b.model, witness_box(witness, centre=not robust))
            constant, slope = projected(b, row)
            a = list(map(mid, slope))
            c = mid(constant)
            # The free coefficients have l1 <= budget. This covers the
            # interval row's uncertainty over the entire witness box.
            loss = (radius_about_float(constant, c)
                    +budget*max(radius_about_float(v, f)
                                for v, f in zip(slope, a))) if robust else 0
            push(b, np.r_[-np.array(a), np.zeros(KCOUNT), 1],
                 c-loss, ("witness", i))

    bounds.append((float(args.min_margin), 1.0))
    return csr_matrix(np.vstack(matrix_rows)), np.array(rhs), bounds, records


def exact_necessary_row(block, meta, args):
    """Return local A,b for a necessary row of the point problem."""
    m = len(block.free)
    role = meta[0]
    row = [arb(0) for _ in range(m+KCOUNT+1)]
    if role == "absolute":
        k, sign = meta[1:]
        row[:m] = [sign*v for v in block.lift[k]]
        row[m+k] = arb(-1)
        return row, -sign*block.offset[k]
    if role == "budget":
        row[m:m+KCOUNT] = [arb(1)]*KCOUNT
        return row, aq(block.budget)
    if role == "sample":
        j = meta[1]
        z = tuple(aq(exact_float(x)) for x in block.points[j])
        data = point_values(block.model, z)
        target, row[-1] = Q(0), aq(exact_float(block.weights[j]))
    elif role == "witness":
        data = point_values(block.model, witness_box(block.witnesses[meta[1]], True))
        target, row[-1] = Q(0), arb(1)
    elif role == "floor":
        data, target = block.floors[meta[1]][1], args.floor
    else:
        data, target = block.curvature[meta[1]], args.curvature
    base, slope = projected(block, data)
    row[:m] = [-v for v in slope]
    return row, base-aq(target)


def conflict(blocks, args, end):
    A, b, bounds, records = build(blocks, args, robust=False)
    elastic = hstack((A, csr_matrix(-np.ones((len(b), 1)))), format="csr")
    phase = R.solve_lp(elastic, b, np.r_[np.zeros(A.shape[1]), 1],
                       bounds+[(0, None)], end)
    if not phase.success:
        emit(stage="conflict", status="ELASTIC_SOLVE_OPEN", detail=phase.message)
        return
    if phase.x[-1] <= 1e-9:
        emit(stage="conflict", status="NECESSARY_POINT_LP_NUMERICALLY_FEASIBLE",
             elastic_slack=float(phase.x[-1]))
        return

    guard = P.deadline_guard(end)
    weights = np.maximum(0, -phase.ineqlin.marginals)
    c = [arb(0) for _ in bounds]
    constant = arb(0)
    evidence = []
    for i in np.flatnonzero(weights > 0):
        guard()
        block, meta = records[i]
        w = exact_float(weights[i])
        local, limit = exact_necessary_row(block, meta, args)
        q = aq(w)
        for j, a in enumerate(local[:-1]):
            c[block.start+j] += q*a
        c[-1] += q*local[-1]
        constant -= q*limit
        evidence.append(dict(n=block.n, row=list(meta), weight=str(w)))
    # The exact variable bounds come from l1 and the shared margin range.
    exact_bounds = []
    for block in blocks:
        exact_bounds += [(-block.budget, block.budget)]*len(block.free)
        exact_bounds += [(Q(0), block.budget)]*KCOUNT
    exact_bounds.append((args.min_margin, Q(1)))
    lower = constant+sum(
        min((a*aq(lo)).lower(), (a*aq(hi)).lower())
        for a, (lo, hi) in zip(c, exact_bounds))
    status = "NECESSARY_ROWS_INFEASIBLE" if lower > 0 else "CONFLICT_UNRESOLVED"
    evidence.sort(key=lambda row: Q(row["weight"]), reverse=True)
    obj = dict(status=status, lower=str(lower), elastic_slack=float(phase.x[-1]),
               row_types=dict(Counter(row["row"][0] for row in evidence)),
               support=evidence)
    atomic(args.out/"conflict.json", canonical(obj)+b"\n")
    emit(stage="conflict", **{k: v for k, v in obj.items() if k != "support"},
         top_rows=evidence[:12])


def audit(block, raw, claim, args, end, quiet=False):
    guard = P.deadline_guard(end)
    model = K.Model(block.family, raw, guard)
    coeff = [model.coeff[k] for k in KEYS]
    if not model.l1 <= aq(block.budget):
        return False, {"reason": "l1", "bound": str(model.l1)}
    for data, minimum, tag in (
        ([row for _, row in block.floors], args.floor, "floor"),
        (block.curvature, args.curvature, "curvature"),
    ):
        margins = [value(row, coeff).lower() for row in data]
        if not all(v >= aq(minimum) for v in margins):
            return False, {"reason": tag, "bound": str(min(margins))}

    worst = None
    for w in block.witnesses:
        guard()
        gap = model.gap(witness_box(w))
        if not quiet:
            emit(stage="witness_replay", n=block.n, id=w["id"],
                 source_records=w["records"], radius=str(w["radius"]),
                 lower=str(gap.lower()), passed=bool(gap >= aq(claim)))
        if not gap >= aq(claim):
            return False, {"reason": "negative_witness", "id": w["id"],
                           "bound": str(gap.lower())}
        worst = gap.lower() if worst is None else min(worst, gap.lower())

    # Replay every binary-rational training point used by the floating LP.
    slack = None
    for i, (point, weight) in enumerate(zip(block.points, block.weights)):
        if i % 64 == 0:
            guard()
        z = tuple(aq(exact_float(x)) for x in point)
        gap = model.gap(z)-aq(claim*exact_float(weight))
        if not gap >= 0:
            return False, {"reason": "sample", "row": i, "bound": str(gap.lower())}
        slack = gap.lower() if slack is None else min(slack, gap.lower())
    return True, {"witness_min": str(worst), "training_slack_min": str(slack)}


def refit(args, witnesses, end):
    blocks = [make_block(n, [w for w in witnesses if w["n"] == n], args, end)
              for n in args.n]
    A, b, bounds, _ = build(blocks, args, robust=True)
    result = R.solve_lp(A, b, np.r_[np.zeros(A.shape[1]-1), -1], bounds, end)
    if not result.success:
        emit(stage="refit", status="ROBUST_LP_OPEN", detail=result.message)
        conflict(blocks, args, end)
        return 124

    optimum = float(result.x[-1])
    emit(stage="lp", status="NUMERICAL_SAMPLED_OPTIMUM",
         optimum_margin=optimum, rows=A.shape[0], variables=A.shape[1],
         upper_cap_reached=optimum >= 1-1e-8)
    # Move below the numerical optimum before testing exact coefficients.
    claim = max(args.min_margin, Q(str(optimum))-Q(1, 10**6))
    prepared = []
    for block in blocks:
        raw = [Q(0)]*KCOUNT
        for j, a in zip(block.free, result.x[block.start:]):
            raw[j] = exact_float(a)
        old_ok = False
        if block.n in (9, 11):
            old_ok, reason = audit(block, block.old, claim, args, end, quiet=True)
            if not old_ok:
                emit(stage="preserve", n=block.n, status="OLD_FIT_NOT_PRESERVED",
                     **reason)
        if old_ok:
            raw = block.old
            data = block.old_bytes
        else:
            ok, receipt = audit(block, raw, claim, args, end)
            if not ok:
                emit(stage="refit", n=block.n, status="ARB_REPLAY_OPEN", **receipt)
                return 124
            data = canonical(dict(
                format="pc148-fit-v1", n=block.n, base=list(map(str, raw)),
                jet_rank=len(block.pivots), fitted_radius="1/64",
                multiplier_floor=str(args.floor), raw_margin=float(claim)
            ))+b"\n"
        unchanged = data == block.old_bytes
        prepared.append((block.n, data, dict(
            n=block.n, coefficient_sha256=coefficient_hash(raw),
            fit_sha256=sha256(data).hexdigest(), unchanged=unchanged,
            certificate_replay_required=not unchanged,
        )))

    for n, data, receipt in prepared:
        atomic(args.out/f"n{n}"/"fit.json", data)
        emit(stage="fit", status="ARB_REPLAYED", certified_sampled_margin=str(claim),
             **receipt)
    bundle = dict(certified_sampled_margin=str(claim), numerical_optimum=optimum,
                  fits=[item[2] for item in prepared])
    atomic(args.out/"bundle.json", canonical(bundle)+b"\n")
    return 0


def replay(args, witnesses, end):
    guard = P.deadline_guard(end)
    bundle = json.loads((args.out/"bundle.json").read_bytes())
    claim = Q(bundle["certified_sampled_margin"])
    headers = {r["n"]: r for r in bundle["fits"]}
    passed = True
    checked = 0
    for n in args.n:
        guard()
        data = (args.out/f"n{n}"/"fit.json").read_bytes()
        raw = list(map(Q, json.loads(data)["base"]))
        P.need(sha256(data).hexdigest() == headers[n]["fit_sha256"]
               and coefficient_hash(raw) == headers[n]["coefficient_sha256"],
               f"n={n} fit hash mismatch")
        model = K.Model(K.Family(n), raw, guard)
        for w in witnesses:
            if w["n"] != n:
                continue
            guard()
            verify_geometry(model, w)
            margin = model.gap(witness_box(w)).lower()
            ok = bool(margin >= aq(claim))
            passed &= ok
            checked += w["records"]
            emit(stage="witness_replay", n=n, id=w["id"], source_records=w["records"],
                 margin_lower=str(margin), passed=ok)
    emit(stage="replay", status="COMPLETE" if passed else "FAILED",
         source_records_checked=checked, target=str(claim))
    return 0 if passed else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("refit", "replay"))
    ap.add_argument("--n", default="9,11,13")
    ap.add_argument("--seconds", type=float, default=900)
    ap.add_argument("--bits", type=int, default=192)
    ap.add_argument("--out", type=Path, default=HERE/"pc177-fit")
    ap.add_argument("--old", type=Path, default=HERE/"pc148"/"long")
    ap.add_argument("--witness-log", type=Path, action="append")
    ap.add_argument("--floor", type=Q, default=Q(1, 50))
    ap.add_argument("--curvature", type=Q, default=Q(1, 500))
    ap.add_argument("--min-margin", type=Q, default=Q(1, 5000))
    args = ap.parse_args()
    args.n = tuple(dict.fromkeys(map(int, args.n.split(","))))
    if (not args.n or any(n not in SIZES for n in args.n)
            or min(args.seconds, args.bits, args.floor, args.curvature,
                   args.min_margin) <= 0 or args.min_margin >= 1):
        ap.error("invalid polygon sizes, budget or margin")
    if args.mode == "refit" and set(args.n) != set(SIZES):
        ap.error("joint refit requires --n 9,11,13")
    logs = args.witness_log or [HERE/"pc175run"/"localmin.txt",
                                HERE/"pc175run"/"witness.txt"]
    ctx.threads, ctx.prec = 1, args.bits
    end = monotonic()+args.seconds
    try:
        witnesses = load_witnesses(logs)
        emit(stage="inputs", witness_boxes=len(witnesses),
             source_records=sum(w["records"] for w in witnesses), sizes=args.n)
        return refit(args, witnesses, end) if args.mode == "refit" else replay(
            args, witnesses, end)
    except (P.Cap, TimeoutError):
        emit(stage=args.mode, status="CAPPED")
        return 124
    except (OSError, ValueError, ArithmeticError) as exc:
        emit(stage=args.mode, status="FAILED", reason=str(exc))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
