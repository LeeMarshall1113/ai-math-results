import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Uniform multiplier-floor refits and interval replay for n=9,11,13."""

import argparse
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
from random import Random
import sys
from time import monotonic, process_time
from types import ModuleType
import warnings

HERE = Path(__file__).resolve().parent

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True


def load_without_launcher(name):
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


for dependency in ("pc140", "pc143", "pc145", "pc147"):
    load_without_launcher(dependency)

import numpy as np
from flint import arb, arb_mat, arb_series, ctx
from scipy.optimize import linprog

import pc147 as previous

kk, p, Q, W = previous.kk, previous.p, previous.Q, previous.W
KEYS = kk.KEYS
ZERO, ONE = arb(0), arb(1)


def midpoint(a):
    return float(a.mid())


def read_fit(path):
    obj = json.loads(path.read_text(encoding="utf-8"))
    p.need(obj["format"] == "pc148-fit-v1", "unknown fit format")
    return obj


def box_ball(box):
    return tuple(p.enclosure(a, b) for a, b in box)


class Proof(previous.ChartProof):
    @lru_cache(maxsize=512)
    def anchor(self, m, exponent):
        s = arb(m) * arb(2)**exponent
        A, b = previous.gradient(self.chart, self.chart.curve(s), self.model)
        inv = A.inv()
        R = arb_mat([[inv[i, j].mid() for j in range(5)] for i in range(5)])
        x = R*b
        return R, arb_mat([[x[i, 0].mid()] for i in range(5)])

    def conditions(self, s, widths, detailed=False):
        chart = self.chart
        z = list(chart.curve(s))
        for j, w in zip(W, widths, strict=True):
            z[j] += (-w).union(w)
        C, _ = chart.state(z)
        info = {}
        for (i, j), axis in zip(p.EDGES, chart.axes):
            if not p.dot(p.sub(C[j], C[i]), axis) > 0:
                return "edge_direction", None, info

        hp = [(chart.g(z, row, k).upper(), row, k)
              for row in chart.contacts for k in range(chart.f.n) if k != row[3]]
        upper, contact, axis = max(hp, key=lambda x: x[0])
        if detailed:
            info.update(inactive_upper=str(upper), inactive_contact=contact,
                        inactive_axis=axis)
        if not upper < 0:
            return "contact_premise", None, info

        A, b = previous.gradient(chart, z, self.model)
        lower = None
        try:
            mantissa, exponent = map(int, s.mid().man_exp())
            R, reference = self.anchor(mantissa, exponent)
            RA = R*A
            E = arb_mat([[arb(int(i == j))-RA[i, j] for j in range(5)]
                         for i in range(5)])
            q = max(sum(E[i, j].abs_upper() for j in range(5)).upper()
                    for i in range(5))
            if detailed:
                info["neumann_q_upper"] = str(q)
            if q < 1:
                v = R*(b-A*reference)
                d = max(v[i, 0].abs_upper() for i in range(5))
                radius = (d/(1-q)).upper()
                if radius.is_finite():
                    error = arb_mat([[(-radius).union(radius)] for _ in range(5)])
                    for _ in range(6):
                        error = v+E*error
                    lower = tuple((reference[i, 0]+error[i, 0]).lower()
                                  for i in range(5))
        except (ValueError, ZeroDivisionError, ArithmeticError):
            pass

        if lower is None or not all(x > 0 for x in lower):
            determinant = A.det()
            if detailed:
                info["determinant"] = str(determinant)
            if not determinant.contains(0):
                try:
                    x = A.solve(b)
                    direct = tuple(x[i, 0].lower() for i in range(5))
                    lower = direct if lower is None else tuple(
                        max(a, b) for a, b in zip(lower, direct)
                    )
                except (ValueError, ZeroDivisionError):
                    pass
        if lower is None:
            return "invertibility_unresolved", None, info
        if detailed:
            info["multiplier_lowers"] = [str(x) for x in lower]
        return "transverse_checked", lower, info


class Model(previous.Model):
    def __init__(self, n, raw, guard, pieces):
        super().__init__(n, raw, guard, pieces)
        self.proofs = [Proof(chart, self) for chart in self.family.charts]

    def leaf(self, tag, box, X):
        if tag == p.CONTACT:
            # Broad boxes first get the ordinary exclusions and Taylor test.
            return max(b-a for a, b in box) <= Q(1, 512) and self.chart_only(X, direct=True)
        return super().leaf(tag, box, X)


def affine_points(family, radius, guard):
    floor_rows, curvature = [], []
    for chart_index, chart in enumerate(family.charts):
        for j in range(-4, 5):
            guard()
            offset = radius*j/4
            s = family.s0+p.aq(offset)
            J, rhs = chart.gradient_data(chart.curve(s), KEYS)
            det = J.det()
            p.need(det > 0 or det < 0, f"point Jacobian unresolved: {chart_index}, {offset}")
            multipliers = J.transpose().solve(arb_mat(rhs))
            for i, contact in enumerate(chart.contacts):
                name = dict(chart=chart_index, offset=str(offset),
                            multiplier=i+1, contact=contact)
                floor_rows.append((name, tuple(multipliers[i, k]
                                              for k in range(len(KEYS)+1))))
            area, rows = chart.path(arb_series([s, ONE], prec=3), KEYS)
            curvature.append(tuple(2*p.coef(x, 2)
                                   for x in (area, *(rows[k] for k in KEYS))))
    return floor_rows, curvature


def sampled_problem(family, end):
    geom, sampler, _ = kk.previous.load_sampler()
    n = family.n
    refs = np.array([f["z"] for c, t in geom.instances(geom.double_lattice(n))
                     for f in geom.frames(c, t, n)])
    rng = np.random.default_rng(14800+n)
    zs = [sampler(n, refs, rng, count, end, s)
          for s, count in zip(p.STRATA, (6000, 3000, 5000))]
    old = HERE/"p122run"/f"sweep{n}.jsonl"
    for row in kk.previous.logs(old):
        if row.get("stage") == "sweep_blind" and row.get("family") == "dr4_df2":
            zs.append(np.array([row["witness"]]))
    z = np.vstack(zs)
    period = 2*np.pi/n
    diff = z[:, None, :]-refs[None, :, :]
    diff[:, :, 3:] = (diff[:, :, 3:]+period/2) % period-period/2
    weight = np.minimum(1, (diff**2).sum(2).min(1)/.3**2)
    model = (kk.float_features(n, z), z[:, 0]*z[:, 2]/2-midpoint(family.critical), weight)
    return model, sampler, refs


def solve_lp(A, b, objective, bounds, end):
    left = end-monotonic()
    if left <= 0:
        raise p.Cap
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected")
        return linprog(objective, A_ub=A, b_ub=b, bounds=bounds, method="highs",
                       options={"threads": 1, "time_limit": left,
                                "primal_feasibility_tolerance": 1e-8,
                                "dual_feasibility_tolerance": 1e-8})


def point_only_upper(weights, floors, jets, budget):
    """Arb upper bound using only the chosen multiplier rows, jets and L1."""
    E, rhs, pivots, matrix, free, _, _ = jets
    rational = [Q.from_float(max(0., float(w))) for w in weights]
    total = sum(rational)
    if total <= 0:
        return None
    c = [ZERO for _ in range(len(KEYS)+1)]
    for weight, (_, row) in zip(rational, floors):
        if weight:
            w = p.aq(weight/total)
            for j, value in enumerate(row):
                c[j] += w*value
    dependent = matrix.solve(arb_mat([
        [b, *(-row[j] for j in free)] for row, b in zip(E, rhs)
    ]))
    intercept = c[0]+sum(c[k+1]*dependent[i, 0] for i, k in enumerate(pivots))
    slopes = [c[j+1]+sum(c[k+1]*dependent[i, a+1]
                          for i, k in enumerate(pivots))
              for a, j in enumerate(free)]
    return (intercept+p.aq(budget)*max(a.abs_upper() for a in slopes)).upper()


def refit(n, args, end):
    guard = p.deadline_guard(end)
    family = kk.Family(n)
    jets = kk.jet_map(family)
    _, _, pivots, _, free, lift, base = jets
    (F, raw_gap, weight), sampler, refs = sampled_problem(family, end)
    budget = Q(args.l1_factor)*sum(abs(c) for c in previous.old_coefficients(n))
    m, k = len(free), len(KEYS)
    target = Q(args.floor)
    target_lp = float(target) + 1e-5
    margin_floor = float(Q(args.min_margin))

    for arc_power in range(args.arc_power, args.arc_power+args.arc_attempts):
        guard()
        radius = Q(1, 2**arc_power)
        try:
            floors, curvature = affine_points(family, radius, guard)
        except (ValueError, ZeroDivisionError) as error:
            p.emit(stage="fit_arc", n=n, radius=str(radius), status="POINT_J_UNRESOLVED",
                   reason=str(error))
            continue

        L = np.array([[midpoint(v) for v in row] for _, row in floors])
        C = np.array([[midpoint(v) for v in row] for row in curvature])
        # Variables: free coefficients, 30 absolute-value auxiliaries,
        # raw maximin margin, common multiplier floor.
        A = np.vstack((
            np.c_[-F@lift, np.zeros((len(F), k)), weight, np.zeros(len(F))],
            np.c_[lift, -np.eye(k), np.zeros((k, 2))],
            np.c_[-lift, -np.eye(k), np.zeros((k, 2))],
            np.r_[np.zeros(m), np.ones(k), 0, 0][None, :],
            np.c_[-C[:, 1:]@lift, np.zeros((len(C), k+2))],
            np.c_[-L[:, 1:]@lift, np.zeros((len(L), k+1)), np.ones(len(L))],
        ))
        b = np.r_[raw_gap+F@base, -base, base, float(budget),
                  C[:, 0]+C[:, 1:]@base-.002, L[:, 0]+L[:, 1:]@base]
        bounds = [(None, None)]*m+[(0, None)]*k+[(margin_floor, None), (None, None)]
        phase = solve_lp(A, b, np.r_[np.zeros(m+k+1), -1], bounds, end)
        if not phase.success:
            p.emit(stage="fit_arc", n=n, radius=str(radius), status="BASE_LP_UNRESOLVED",
                   scipy_status=int(phase.status), detail=phase.message)
            continue

        attained = float(phase.x[-1])
        c = base+lift@phase.x[:m]
        values = L[:, 0]+L[:, 1:]@c
        weights = -phase.ineqlin.marginals[-len(L):]
        limiting = [
            dict(**floors[j][0], multiplier_value=float(values[j]), dual_weight=float(weights[j]))
            for j in sorted(range(len(L)), key=lambda j: (values[j], -weights[j]))[:8]
        ]
        if attained < target_lp:
            upper = point_only_upper(weights, floors, jets, budget)
            proved = upper is not None and upper < p.aq(target)
            p.emit(stage="fit_arc", n=n, radius=str(radius),
                   status="JET_L1_FLOOR_EXCLUDED" if proved else "FLOOR_SHORTFALL",
                   target_floor=str(target), max_common_floor=attained,
                   arb_floor_upper=None if upper is None else str(upper),
                   l1_budget=str(budget), limiting=limiting)
            continue

        final = solve_lp(A, b, np.r_[np.zeros(m+k), -1, 0],
                         bounds[:-1]+[(target_lp, None)], end)
        if not final.success:
            p.emit(stage="fit_arc", n=n, radius=str(radius),
                   status="MAXIMIN_UNRESOLVED", detail=final.message)
            continue
        raw = [Q(0)]*k
        for j, value in zip(free, final.x[:m]):
            raw[j] = Q.from_float(float(value))
        model = Model(n, raw, guard, args.pieces)
        coeff = [model.coeff[j] for j in KEYS]
        audited = [(row[0]+sum(a*v for a, v in zip(row[1:], coeff)), name)
                   for name, row in floors]
        minimum, name = min(audited, key=lambda pair: pair[0].lower())
        if not minimum >= p.aq(target):
            p.emit(stage="fit_arc", n=n, radius=str(radius), status="FROZEN_FLOOR_FAILED",
                   limiting=name, arb_min=str(minimum))
            continue
        p.emit(stage="frozen_fit", n=n, radius=str(radius), pivots=list(pivots),
               floor=str(target), certified_min_floor_lower=str(minimum.lower()),
               limiting=name, raw_margin=float(final.x[-2]), train_rows=len(F))
        rng = np.random.default_rng(148900+n)
        for s, count in zip(p.STRATA, (10000, 5000, 5000)):
            z = sampler(n, refs, rng, count, end, s)
            gap = z[:, 0]*z[:, 2]/2-midpoint(model.g.crit)
            gap += kk.float_features(n, z)@np.array([midpoint(v) for v in coeff])
            i = int(gap.argmin())
            p.emit(stage="fresh_holdout", n=n, stratum=s, count=count,
                   min_raw=float(gap[i]), witness=z[i].tolist())

        return dict(format="pc148-fit-v1", n=n, base=list(map(str, raw)),
                    jet_rank=len(pivots), fitted_radius=str(radius),
                    multiplier_floor=str(target), raw_margin=float(final.x[-2]))
    return None


def header(model, stratum, index):
    h = previous.header(model, stratum, index)
    h["magic"] = "PC148-1"
    h["sources"]["pc148.py"] = sha256(Path(__file__).read_bytes()).hexdigest()
    return h


def replay(model, path, guard):
    started = process_time()
    with gzip.open(path, "rb") as tape:
        first = tape.readline(32768)
        h = json.loads(first)
        p.need(h == header(model, h["stratum"], h["index"]), "wrong replay provenance")
        frontier = [kk.cell(model.family.n, h["stratum"], h["index"])]
        digest = sha256(first)
        counts = Counter()
        while frontier:
            guard()
            raw = tape.read(1)
            p.need(len(raw) == 1, "truncated tape")
            digest.update(raw)
            tag = raw[0]
            counts[tag] += 1
            box = frontier.pop()
            if tag < 6:
                left, right = p.split(box, tag)
                frontier.extend((right, left))
            elif tag != p.OPEN:
                p.need(model.leaf(tag, box, box_ball(box)), "unverified tape leaf")
        p.need(tape.read(33) == bytes((p.END,))+digest.digest() and not tape.read(1),
               "bad tape footer")
    return dict(replayed=True, replay_cpu_s=process_time()-started,
                replay_open=counts[p.OPEN], replay_nodes=sum(counts.values()))


def sample_ids(population, excluded, count, rng):
    ranks = rng.sample(range(population-len(excluded)),
                       min(count, population-len(excluded)))
    result = []
    for r in ranks:
        for i in excluded:
            if i <= r:
                r += 1
        result.append(r)
    return result


def cells(model, args, folder, end):
    n = model.family.n
    hard = sorted(kk.hard_cells(model))
    p.need(len(hard) == 2, "expected two archived hard cells")
    hard_set = set(hard)
    sizes = {s: sum(row[2] for row in kk.grid(n, s)) for s in p.STRATA}
    counts = {}
    for s, size in sizes.items():
        excluded = sorted(i for t, i in hard if t == s)
        counts[s] = size-len(excluded)
    samples = {
        s: [(s, i) for i in sample_ids(sizes[s], sorted(i for t, i in hard if t == s),
                                      args.samples, Random(148+n*10+j))]
        for j, s in enumerate(p.STRATA)
    } if args.mode in ("project", "run") else {}
    queue = hard + [key for keys in samples.values() for key in keys]
    measured = {}
    for s, i in queue:
        if monotonic() >= end:
            break
        key = (s, i)
        hard_cell = key in hard_set
        cap = args.cell_seconds if hard_cell else args.sample_seconds
        name = folder/f"{s}-{i}.pc148.gz"
        result = p.produce(model, header(model, s, i), args, min(end, monotonic()+cap), name)
        tags = result["leaves_by_tag"]
        chart = tags.get(p.DL, 0)+tags.get(p.CONTACT, 0)
        residual = sum(tags.get(t, 0) for t in
                       (p.GEOM, p.AREA, p.VALUE, p.TAYLOR, p.OVERLAP))
        try:
            checked = replay(model, name, p.deadline_guard(min(end, monotonic()+cap)))
        except p.Cap:
            checked = dict(replayed=False, replay_status="CAP")
        result.update(checked)
        measured[key] = result
        p.emit(stage="hard_cell" if hard_cell else "sample_cell", n=n, stratum=s, index=i,
               chart_leaves=chart, residual_closed=residual, residual_open=result["open"],
               **result)

    complete = len(measured) == len(queue) and all(
        row["replayed"] and row["open"] == row["replay_open"] == 0
        for row in measured.values()
    )
    if samples:
        uppers = None
        if complete:
            def project(field):
                total = sum(measured[key][field] for key in hard)
                for s, keys in samples.items():
                    if keys:
                        total += counts[s]*sum(measured[key][field] for key in keys)/len(keys)
                return total
            uppers = dict(produce_cpu_h=project("cpu_s")/3600,
                          replay_cpu_h=project("replay_cpu_s")/3600,
                          nodes=round(project("replay_nodes")))
        p.emit(stage="projection", n=n, status="ESTIMATE" if complete else "CENSORED",
               hard_closed=sum(k in measured and measured[k]["replayed"] and
                               measured[k]["open"] == 0 for k in hard),
               hard_total=len(hard), measured=len(measured), requested=len(queue),
               measure_produce_cpu_s=sum(r["cpu_s"] for r in measured.values()),
               measure_replay_cpu_s=sum(r.get("replay_cpu_s", 0) for r in measured.values()),
               projection=uppers)
    return complete


def run_size(n, args, end):
    folder = args.out/f"n{n}"
    folder.mkdir(parents=True, exist_ok=True)
    fit_path = folder/"fit.json"
    if args.mode in ("fit", "run") and not fit_path.exists():
        fit = refit(n, args, end)
        if fit is None:
            p.emit(stage="fit", n=n, status="NO_CERTIFIED_FLOOR_FIT")
            return False
        with fit_path.open("x", encoding="utf-8") as out:
            json.dump(fit, out, sort_keys=True)
            out.write("\n")
    fit = read_fit(fit_path)
    p.need(fit["n"] == n, "fit belongs to another polygon size")
    model = Model(n, [Q(x) for x in fit["base"]], p.deadline_guard(end), args.pieces)
    model.build()
    p.emit(stage="atlas_summary", n=n, fit_radius=fit["fitted_radius"],
           charts=[[[side, str(r), str(w)] for side, r, w in rows]
                   for rows in model.entries])
    if args.mode == "fit":
        return all(model.entries)
    if args.mode == "check":
        results = []
        for path in args.tape:
            result = replay(model, path, p.deadline_guard(end))
            p.emit(stage="check", n=n, tape=str(path), **result)
            results.append(result["replay_open"] == 0)
        return all(results)
    return cells(model, args, folder, end)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fit", "local", "project", "run", "check"))
    parser.add_argument("--n", type=int, choices=(9, 11, 13), action="append")
    parser.add_argument("--out", type=Path, default=HERE/"pc148")
    parser.add_argument("--tape", type=Path, action="append")
    parser.add_argument("--seconds", type=float, default=3600)
    parser.add_argument("--cell-seconds", type=float, default=180)
    parser.add_argument("--sample-seconds", type=float, default=15)
    parser.add_argument("--samples", type=int, default=12)
    parser.add_argument("--max-depth", type=int, default=168)
    parser.add_argument("--precision", type=int, default=160)
    parser.add_argument("--pieces", type=int, default=8)
    parser.add_argument("--floor", default=".02")
    parser.add_argument("--min-margin", default=".0002")
    parser.add_argument("--l1-factor", default="2")
    parser.add_argument("--arc-power", type=int, default=6)
    parser.add_argument("--arc-attempts", type=int, default=5)
    args = parser.parse_args()
    sizes = list(dict.fromkeys(args.n or [13, 9, 11]))
    p.need(args.mode != "check" or (len(sizes) == 1 and args.tape),
           "check requires one size and at least one tape")
    p.need(min(args.seconds, args.cell_seconds, args.sample_seconds, args.samples,
               args.max_depth, args.pieces, args.arc_attempts, args.arc_power) > 0
           and args.precision >= 128 and min(Q(args.floor), Q(args.l1_factor)) > 0,
           "invalid budgets")
    ctx.prec, ctx.threads = args.precision, 1
    end = monotonic()+args.seconds
    outcomes = {}
    for i, n in enumerate(sizes):
        now = monotonic()
        deadline = now+(end-now)/(len(sizes)-i)
        try:
            outcomes[n] = run_size(n, args, deadline)
        except (p.Cap, TimeoutError):
            outcomes[n] = False
            p.emit(stage="budget", n=n, status="CAP")
        finally:
            Proof.anchor.cache_clear()
    p.emit(stage="run_end", sizes=outcomes,
           status="COMPLETE" if all(outcomes.values()) else "PARTIAL")
    return 0 if all(outcomes.values()) else 124


if __name__ == "__main__":
    raise SystemExit(main())
