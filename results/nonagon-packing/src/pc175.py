import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
#!/usr/bin/env python3
"""Replay a mixed-cell obstruction, search nearby contacts, and shard PC174."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import math
from pathlib import Path
import sys
from time import monotonic, process_time
from types import ModuleType

sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent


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


V = load("pc174")
M, P, ctx = V.M, V.P, V.ctx
TEST_CELL = ("mixed", 5928)
WITNESS = tuple(map(Q, "1.987010 .993493 1.677140 .31591987 .374990 .10725936".split()))
WITNESS_AXES = ((0, 1, 12), (1, 2, 3), (0, 2, 1))


def geometry(z, u, cut, angle):
    d, x, y, *t = z
    a, b = x*x+y*y, (d-x)*(d-x)+y*y
    return (d-2*u, cut-d, x, d-2*x, y, y*y-x*(d-x),
            d*d-a, d*d-b, a-(2*u)**2, b-(2*u)**2, 16*y*y-a*b,
            *t, *(2*angle-v for v in t))


def replay_box(checker, root, point, axes, radius):
    box = tuple((x-radius, x+radius) for x in point)
    if not all(lo <= a <= b <= hi for (a, b), (lo, hi) in zip(box, root)):
        return None
    z = P.bounds(box)
    geom = geometry(z, checker.u, checker.cut, checker.angle)
    separation = [
        min(checker.g(z, (i, j, m, k)).lower() for m in range(checker.n))
        for i, j, k in axes
    ]
    if not all(v > 0 for v in (*geom, *separation)):
        return None
    gap = checker.gap(z)
    return dict(point=list(map(str, point)), radius=str(radius), axes=axes,
                gap=str(gap), gap_upper=str(gap.upper()),
                geometry_lower=str(min(v.lower() for v in geom)),
                separation_lower=list(map(str, separation)),
                refuted=bool(gap < 0))


def replay_witness(checker, roots):
    if checker.n != 13 or TEST_CELL not in roots:
        return False
    result = replay_box(checker, roots[TEST_CELL], WITNESS, WITNESS_AXES, Q(1, 10**6))
    if result is None:
        P.emit(stage="regression", status="WITNESS_BOX_UNRESOLVED")
        # Resolve the exact centre even if the whole box is inconclusive.
        result = replay_box(checker, roots[TEST_CELL], WITNESS, WITNESS_AXES, Q(0))
    if result is None:
        return False
    P.emit(stage="regression",
           status="PINNED_TRANSFER_REFUTED" if result["refuted"] else "REPLAYED",
           **result)
    return result["refuted"]


class FloatingModel:
    def __init__(self, checker):
        self.n = checker.n
        self.angle = float(checker.angle.mid())
        self.u = float(checker.u.mid())
        self.cut = float(checker.cut.mid())
        self.critical = float(checker.critical.mid())
        self.weights = [(key, float(w.mid())) for key, w in checker.weights]
        self.vertices = 2*np.arange(self.n)*self.angle

    def transfer(self, r, a, b):
        v = (2*r-2*self.u-4)/(4-2*self.u)
        c = (1, v, 2*v*v-1, 4*v**3-3*v, 8*v**4-8*v*v+1)

        def trig(t):
            t *= self.n
            return 1, math.cos(t), math.sin(t), math.cos(2*t), math.sin(2*t)

        a, b = trig(a), trig(b)
        return sum(w*c[k]*(a[i]*b[j]-P.SIGNS[i]*P.SIGNS[j]*a[j]*b[i])
                   for (k, i, j), w in self.weights)

    def gap(self, z):
        d, x, y, a, b, c = z
        f1 = math.pi/2+math.atan2(d-x, y)
        f2 = -math.pi/2-math.atan2(x, y)
        return (d*y/2-self.critical+self.transfer(d, a, b)
                +self.transfer(math.hypot(d-x, y), b-f1, c-f1)
                +self.transfer(math.hypot(x, y), c-f2, a-f2))

    def slacks(self, z, row):
        d, x, y, *t = z
        centres = ((0, 0), (d, 0), (x, y))
        i, j, k = row
        a = t[i]+(2*k+1)*self.angle
        dx, dy = (centres[j][k]-centres[i][k] for k in range(2))
        return dx*math.cos(a)+dy*math.sin(a)+np.cos(t[j]+self.vertices-a)-self.u

    def best_axes(self, z, count):
        ranked = []
        for a, b in P.EDGES:
            choices = [
                (float(min(self.slacks(z, row))), row)
                for i, j in ((a, b), (b, a))
                for k in range(self.n) for row in ((i, j, k),)
            ]
            ranked.append(sorted(choices, reverse=True)[:count])
        return ranked

    def feasible_constraints(self, z, axes):
        shape = geometry(z, self.u, self.cut, self.angle)
        return np.concatenate((shape, *(self.slacks(z, row) for row in axes)))


def rationalize(result, seed, checker, root, axes):
    for amount in (0, 1e-6, 1e-5, 1e-4, 1e-3, .01, .05):
        point = tuple(Q(str(float(x+amount*(y-x)))) for x, y in zip(result, seed))
        witness = replay_box(checker, root, point, axes, Q(0))
        if witness is None:
            continue
        for radius in (Q(1, 10**6), Q(1, 10**7), Q(1, 10**8)):
            ball = replay_box(checker, root, point, axes, radius)
            if ball is not None and ball["refuted"]:
                return ball
        if witness["refuted"]:
            return witness
    return None


def localmin(args, pc, checker, roots, source, manifest, end):
    key = args.stratum, args.cell
    P.need(key in roots, "unknown localmin cell")
    refuted = replay_witness(checker, roots) if key == TEST_CELL else False
    if args.witness_only:
        return 2 if refuted else 124

    root = roots[key]
    tape = V.snapshot(pc, source, key, root, manifest, end)
    model = FloatingModel(checker)
    candidates = []
    for _, _, path in tape[-1]:
        P.guard(end)
        box = pc.path_box(root, path)
        z = np.array([float((a+b)/2) for a, b in box])
        alternatives = model.best_axes(z, args.axes_per_pair)
        chosen = tuple(options[0][1] for options in alternatives)
        if min(model.feasible_constraints(z, chosen)) > 0:
            candidates.append((model.gap(z), len(path), z, alternatives))
    candidates.sort(key=lambda item: item[0])
    bounds = [(float(a), float(b)) for a, b in root]
    started = process_time()
    attempts = 0
    for _, depth, seed, alternatives in candidates[:args.seeds]:
        for axes in product(*(tuple(row for _, row in rows) for rows in alternatives)):
            P.guard(end)
            attempts += 1

            def objective(z):
                P.guard(end)
                return model.gap(z)

            def constraints(z):
                P.guard(end)
                return model.feasible_constraints(z, axes)

            result = minimize(objective, seed, method="SLSQP", bounds=bounds,
                              constraints={"type": "ineq", "fun": constraints},
                              options={"ftol": 1e-13, "maxiter": 180})
            witness = rationalize(result.x, seed, checker, root, axes)
            refuted |= witness is not None
            P.emit(stage="local_minimum", seed_depth=depth,
                   axes=axes, point=result.x.tolist(), gap=float(result.fun),
                   minimum_constraint=float(min(constraints(result.x))),
                   optimizer_success=bool(result.success),
                   certified_negative=witness)
    P.emit(stage="localmin", status="PINNED_TRANSFER_REFUTED" if refuted else "OPEN",
           attempts=attempts, cpu_s=process_time()-started)
    return 2 if refuted else 124


def produce(args, raw, fit, outer, groups, roots, source, dest, data, manifest, end):
    checker = M.checker_for(args, manifest, fit, outer, end)
    if replay_witness(checker, roots):
        P.emit(stage="produce", status="PINNED_TRANSFER_REFUTED",
               manifest_sha256=P.digest(data))
        return 2

    pc, model, private_manifest = P.configure_producer(
        args, end, raw, fit, dest, groups)
    P.need((dest/"manifest.json").read_bytes() == data, "private manifest differs")
    checker = M.checker_for(args, private_manifest, fit, outer, end)
    counted = Counter()
    shard, total = args.shard
    for key, root in roots.items():
        P.guard(end)
        stratum, i = key
        if stratum != args.stratum or i % total != shard:
            continue
        name = P.tape_name(*key)
        if (dest/"tapes"/name).is_file() or (source/"tapes"/name).is_file():
            counted["already_complete"] += 1
            continue
        if (dest/"partial"/name).is_file():
            parent = dest
        elif (source/"partial"/name).is_file():
            parent = source
        elif args.pending_only:
            continue
        else:
            # Initialize a private one-node open tape under the new fit.
            path = dest/"partial"/name
            path.parent.mkdir(parents=True, exist_ok=True)
            ctx.prec = args.precision
            pc.write_tape(path, pc.encode_header(model, *key), bytes((P.OPEN,)))
            ctx.prec = args.check_bits
            parent = dest

        tape = V.snapshot(pc, parent, key, root, manifest, end)
        cutoff = min(end, monotonic()+args.cell_seconds)
        rc = V.advance(args, pc, model, checker, root, tape, dest, key, cutoff)
        if rc:
            counted["partial"] += 1
            continue
        path = dest/"partial"/name
        checked = P.scan(path, *key, root, manifest, None, end)
        P.need(not checked["open"], "cannot publish an open tape")
        target = dest/"tapes"/name
        M.copy_atomic(path, target)
        path.unlink()
        counted["completed"] += 1
    P.emit(stage="produce", status="PARTIAL" if counted["partial"] else "COMPLETE",
           counts=dict(counted), shard=list(args.shard))
    return 124 if counted["partial"] else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("localmin", "produce"))
    ap.add_argument("--n", type=int, default=13, choices=tuple(P.HARD))
    ap.add_argument("--cell", type=int, default=5928)
    ap.add_argument("--stratum", default="mixed", choices=P.STRATA)
    ap.add_argument("--source", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--fit", type=Path, default=HERE/"pc148"/"long")
    ap.add_argument("--pin")
    ap.add_argument("--seconds", type=float, default=900)
    ap.add_argument("--cell-seconds", type=float, default=900)
    ap.add_argument("--precision", type=int, default=160)
    ap.add_argument("--check-bits", type=int, default=256)
    ap.add_argument("--pieces", type=int, default=8)
    ap.add_argument("--retry", type=int, default=6)
    ap.add_argument("--max-depth", type=int, default=168)
    ap.add_argument("--split", default="derivative", choices=("geometric", "derivative"))
    ap.add_argument("--lp-every", type=int, default=0)
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--pending-only", action="store_true")
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--axes-per-pair", type=int, default=1)
    ap.add_argument("--witness-only", action="store_true")
    args = ap.parse_args()
    try:
        k, total = map(int, args.shard.split("/"))
        args.shard = k, total
    except ValueError:
        ap.error("use --shard k/K with zero-based k")
    if (not 0 <= k < total
            or min(args.seconds, args.cell_seconds, args.seeds, args.axes_per_pair) <= 0
            or args.lp_every < 0):
        ap.error("invalid shard, budget or search setting")
    if args.mode == "produce" and args.out is None:
        ap.error("produce requires a private --out")

    ctx.threads = 1
    end = monotonic()+args.seconds
    default = "pc172-pilot" if args.mode == "localmin" else "pc157"
    source = M.tree(args.source or HERE/default, args.n)
    dest = M.tree(args.out, args.n) if args.out else None
    if dest is not None and dest.resolve() == source.resolve():
        ap.error("output must differ from the source")
    try:
        raw, fit = P.fit_data(args)
        outer, groups = P.grid(args.n)
        roots = M.lookup(groups)
        data, manifest = M.manifest_bytes(args, source, raw)
        if args.mode == "localmin":
            pc = P.load("pc152")
            checker = M.checker_for(args, manifest, fit, outer, end)
            return localmin(args, pc, checker, roots, source, manifest, end)
        return produce(args, raw, fit, outer, groups, roots, source, dest,
                       data, manifest, end)
    except P.Deadline:
        P.emit(stage=args.mode, status="CAPPED")
        return 124
    except (ValueError, OSError, ArithmeticError, EOFError) as exc:
        P.emit(stage=args.mode, status="FAILED", reason=str(exc))
        return 1
    except Exception as exc:
        module = sys.modules.get("pc152")
        if module is not None and isinstance(exc, module.p.Cap):
            P.emit(stage=args.mode, status="CAPPED")
            return 124
        raise


if __name__ == "__main__":
    raise SystemExit(main())
