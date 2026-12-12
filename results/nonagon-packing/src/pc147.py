import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Signed contact diagnostics, one-sided KK charts, and hard-cell replay."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic, process_time

from flint import arb, arb_mat, arb_series, ctx

import pc145 as kk


p, Q, W = kk.p, kk.Q, kk.W
HERE = Path(__file__).resolve().parent
ZERO, ONE = arb(0), arb(1)


def fmt(x):
    return x.str(19)


def box_ball(box):
    return tuple(p.enclosure(a, b) for a, b in box)


def old_coefficients(n):
    name = HERE / "p122_sweep" / f"n{n}" / f"n{n}_dr4_df2_f.npy"
    return list(p.raw_coefficients(name).values())


def selected_coefficients(n, args):
    if args.fit is not None:
        name = args.fit
    elif n == 13 and not args.original:
        name = HERE / "pc143" / "fit.json"
        p.need(name.is_file(), "pc143 fit absent; use --original or --fit")
    else:
        return old_coefficients(n), "p122_DR4_DF2"
    raw = json.loads(name.read_text(encoding="utf-8-sig"))["base"]
    p.need(len(raw) == len(kk.KEYS), "wrong projected coefficient count")
    return [Q(x) for x in raw], str(name)


def half_curvature(chart, s, model):
    area, rows = chart.path(arb_series([s, ONE], prec=3), model.keys)
    return p.coef(area, 2) + sum(
        model.coeff[k] * p.coef(rows[k], 2) for k in model.keys
    )


def gradient(chart, z, model):
    J, rows = chart.gradient_data(z, model.keys)
    b = arb_mat([[row[0] + sum(v * model.coeff[k]
                               for k, v in zip(model.keys, row[1:]))]
                 for row in rows])
    return J.transpose(), b


class ChartProof:
    def __init__(self, chart, model):
        self.chart, self.model = chart, model
        self.s0 = model.family.s0
        A, b = gradient(chart, chart.curve(self.s0), model)
        # Any fixed vector gives the residual identity. Dyadic midpoints
        # keep the reference vector exact while every solve stays in Arb.
        x = A.solve(b)
        self.reference = arb_mat([[x[i, 0].mid()] for i in range(5)])

    def conditions(self, s, widths, detailed=False):
        c, model = self.chart, self.model
        z = list(c.curve(s))
        for j, w in zip(W, widths, strict=True):
            z[j] += (-w).union(w)
        C, _ = c.state(z)
        directions = [p.dot(p.sub(C[j], C[i]), axis)
                      for (i, j), axis in zip(p.EDGES, c.axes)]
        info = {}
        if detailed:
            info["min_direction_lower"] = fmt(min(v.lower() for v in directions))
        if not all(v > 0 for v in directions):
            return "edge_direction", None, info

        hp = [(c.g(z, row, k).upper(), row, k)
              for row in c.contacts for k in range(c.f.n) if k != row[3]]
        worst, row, axis = max(hp, key=lambda item: item[0])
        if detailed:
            info.update(worst_inactive_halfplane_upper=fmt(worst),
                        inactive_contact=row, inactive_axis=axis)
        if not worst < 0:
            return "contact_premise", None, info

        A, b = gradient(c, z, model)
        determinant = A.det()
        if detailed:
            info["determinant"] = fmt(determinant)
        if determinant.contains(0):
            return "contact_determinant", None, info
        try:
            first = A.solve(b)
            lower = tuple(first[i, 0].lower() for i in range(5))
            if not all(v > 0 for v in lower):
                second = self.reference + A.solve(b - A * self.reference)
                lower = tuple(max(v, second[i, 0].lower())
                              for i, v in enumerate(lower))
        except (ValueError, ZeroDivisionError):
            return "interval_solve", None, info

        if detailed:
            info["direct_multipliers"] = [fmt(first[i, 0]) for i in range(5)]
            info["multiplier_lowers"] = [fmt(v) for v in lower]
            info["half_flex_curvature"] = fmt(half_curvature(c, s, model))
        return "transverse_checked", lower, info

    def tile(self, s, widths):
        reason, lower, _ = self.conditions(s, widths)
        if lower is None:
            return reason
        if not all(v > 0 for v in lower):
            return "transverse_multiplier"
        if not half_curvature(self.chart, s, self.model) > 0:
            return "flex_curvature"
        return None

    def extent(self, X):
        z = self.chart.coordinates(X)
        curve = self.chart.curve(z[1])
        widths = tuple(abs(z[j] - curve[j]).upper() for j in W)
        return z, z[1] - self.s0, widths

    def point_report(self, n, index, offset, source):
        s = self.s0 + p.aq(offset)
        reason, lower, result = self.conditions(s, (ZERO,) * 5, detailed=True)
        if lower is not None:
            if not all(v > 0 for v in lower):
                reason = "transverse_multiplier"
            elif not half_curvature(self.chart, s, self.model) > 0:
                reason = "flex_curvature"
            else:
                reason = "PASS"
        p.emit(stage="point_control", n=n, chart=index, source=source,
               flex_offset=str(offset), width="0",
               pc145_accept=self.chart.certify(s, (ZERO,) * 5, self.model),
               result=reason, **result)

    def signed_budget(self, z, offset, widths):
        reason, lower, _ = self.conditions(z[1], widths)
        if lower is None:
            return False

        # The curvature bound must cover the segment back to s0.
        # A finite partition reduces interval inflation along that segment.
        low = min(ZERO, offset.lower())
        high = max(ZERO, offset.upper())
        cuts = [low + (high-low)*j/8 for j in range(9)]
        curvature = min(
            half_curvature(self.chart, self.s0+a.union(b), self.model).lower()
            for a, b in zip(cuts, cuts[1:])
        )
        if not curvature > 0:
            return False
        if all(v >= 0 for v in lower):
            return True

        # For a feasible point, 0 <= g_i <= the following upper bound.
        # Only a negative multiplier can spend the flex budget.
        cost = ZERO
        for lam, contact in zip(lower, self.chart.contacts):
            if lam < 0:
                upper = max(ZERO, self.chart.g(z, contact).upper())
                cost += (-lam) * upper
        distance = offset.abs_lower()
        return curvature * distance * distance - cost > 0


class Model(kk.Model):
    def __init__(self, n, raw, guard, pieces):
        super().__init__(kk.Family(n), raw, guard)
        self.proofs = [ChartProof(chart, self) for chart in self.family.charts]
        self.pieces = pieces
        self.entries = [[] for _ in self.proofs]

    def build(self):
        for index, (proof, entries) in enumerate(zip(self.proofs, self.entries)):
            failures = Counter()
            for side in (-1, 1):
                for power in range(5, 21):
                    self.guard()
                    radius = Q(1, 2**power)
                    signed = p.aq(side * radius)
                    if proof.tile(proof.s0 + signed, (ZERO,) * 5):
                        failures["outer_point_failed"] += 1
                        continue
                    lo, hi = sorted((Q(0), side * radius))
                    cuts = [lo + (hi-lo)*j/self.pieces for j in range(self.pieces+1)]
                    bands = [proof.s0 + p.enclosure(a, b)
                             for a, b in zip(cuts, cuts[1:])]

                    def works(exponent):
                        width = p.aq(Q(1, 2**exponent))
                        for s in bands:
                            self.guard()
                            reason = proof.tile(s, (width,) * 5)
                            if reason is not None:
                                failures[reason] += 1
                                return False
                        return True

                    # Search for a wide passing tube. Only a directly
                    # checked candidate is recorded.
                    if not works(27):
                        continue
                    a, b = 4, 27
                    while b-a > 1:
                        m = (a+b)//2
                        if works(m):
                            b = m
                        else:
                            a = m
                    width = Q(1, 2**b)
                    if not any(d == side and r >= radius and w >= width
                               for d, r, w in entries):
                        entries.append((side, radius, width))

            p.emit(stage="atlas_chart", n=self.family.n, chart=index,
                   bands=[[d, str(r), str(w)] for d, r, w in entries],
                   failed_checks=dict(failures))

    def extent_report(self, X):
        return [
            {"flex_bounds": [fmt(d.lower()), fmt(d.upper())],
             "max_transverse_upper": fmt(max(widths))}
            for proof in self.proofs for _, d, widths in (proof.extent(X),)
        ]

    def chart_only(self, X, direct=False):
        for proof, entries in zip(self.proofs, self.entries):
            z, d, widths = proof.extent(X)
            left = max((r for side, r, w in entries
                        if side < 0 and all(v <= p.aq(w) for v in widths)), default=Q(0))
            right = max((r for side, r, w in entries
                         if side > 0 and all(v <= p.aq(w) for v in widths)), default=Q(0))
            if (left or right) and d.lower() >= p.aq(-left) and d.upper() <= p.aq(right):
                return True
            if direct and abs(d).upper() < p.aq(Q(".05")) and max(widths) < p.aq(Q(".03")):
                if proof.signed_budget(z, d, widths):
                    return True
        return False

    def leaf(self, tag, box, X):
        if tag == p.DL:
            return self.chart_only(X)
        if tag == p.CONTACT:
            # Cheap centered bound first. The contact solve is useful
            # chiefly for small boxes that survive it.
            if self.taylor(box) > 0:
                return False  # Let the subsequent TAYLOR tag record it.
            return self.chart_only(X, direct=True)
        if tag == p.TAYLOR:
            if self.taylor(box) > 0:
                return True
            return max(b-a for a, b in box) <= Q(1, 512) and (
                kk.previous.Model.centered(self, box, self.gap) > 0
            )
        return p.Model.leaf(self, tag, box, X)


def header(model, stratum, index):
    h = kk.header(model, stratum, index)
    h["magic"] = "PC147-1"
    h["sources"]["pc147.py"] = kk.sha(Path(__file__))
    h["pieces"] = model.pieces
    return h


def replay(model, path, guard):
    with gzip.open(path, "rb") as file:
        first = file.readline(32768)
        h = json.loads(first)
        p.need(h == header(model, h["stratum"], h["index"]), "wrong replay inputs")
        stack = [kk.cell(model.family.n, h["stratum"], h["index"])]
        digest = sha256(first)
        counts = Counter()
        while stack:
            guard()
            raw = file.read(1)
            p.need(len(raw) == 1, "truncated tape")
            digest.update(raw)
            tag = raw[0]
            counts[tag] += 1
            box = stack.pop()
            if tag < 6:
                a, b = p.split(box, tag)
                stack.extend((b, a))
            elif tag != p.OPEN:
                p.need(model.leaf(tag, box, box_ball(box)), "unverified tape leaf")
        p.need(file.read(33) == bytes((p.END,)) + digest.digest() and not file.read(1),
               "bad tape footer")
    p.emit(status="PARTIAL_REPLAY" if counts[p.OPEN] else "CELL_ACCEPT",
           tape=str(path), counts=dict(counts))
    return counts[p.OPEN] == 0


def run_size(n, args, end):
    guard = p.deadline_guard(end)
    raw, source = selected_coefficients(n, args)
    model = Model(n, raw, guard, args.pieces)
    if args.mode in ("diagnose", "local"):
        original = Model(n, old_coefficients(n), guard, args.pieces)
        for i, proof in enumerate(original.proofs):
            for offset in (Q(0), Q(-1, 800), Q(1, 800)):
                proof.point_report(n, i, offset, "original_p122")
        if raw != old_coefficients(n):
            for i, proof in enumerate(model.proofs):
                proof.point_report(n, i, Q(0), source)
    p.emit(stage="selected_fit", n=n, source=source, coefficient_sha256=model.source_hash)
    model.build()

    if args.mode == "check":
        return all([replay(model, tape, guard) for tape in args.tape])

    complete = True
    folder = args.out / f"n{n}"
    for stratum, index in sorted(kk.hard_cells(model)):
        guard()
        box = kk.cell(n, stratum, index)
        X = box_ball(box)
        chart = model.chart_only(X, direct=True)
        p.emit(stage="hard_root", n=n, stratum=stratum, index=index,
               status="CHART_COVERS_CELL" if chart else "CHART_PLUS_RESIDUAL",
               extents=model.extent_report(X))
        if args.mode == "diagnose":
            continue

        folder.mkdir(parents=True, exist_ok=True)
        path = folder / f"{stratum}-{index}.pc147.gz"
        result = p.produce(model, header(model, stratum, index), args,
                           min(end, monotonic()+args.cell_seconds), path)
        counts = result["leaves_by_tag"]
        chart_leaves = counts.get(p.DL, 0) + counts.get(p.CONTACT, 0)
        residual = sum(counts.get(tag, 0) for tag in
                       (p.GEOM, p.AREA, p.VALUE, p.TAYLOR, p.OVERLAP))
        p.emit(stage="hard_cell", n=n, stratum=stratum, index=index,
               chart_leaves=chart_leaves, residual_closed_leaves=residual,
               residual_open_leaves=result["open"], **result)
        complete &= result["open"] == 0
    return complete


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("diagnose", "local", "check"))
    parser.add_argument("--n", type=int, choices=(9, 11, 13), action="append")
    parser.add_argument("--original", action="store_true")
    parser.add_argument("--fit", type=Path)
    parser.add_argument("--out", type=Path, default=HERE/"pc147")
    parser.add_argument("--tape", type=Path, action="append")
    parser.add_argument("--seconds", type=float, default=1080)
    parser.add_argument("--cell-seconds", type=float, default=150)
    parser.add_argument("--max-depth", type=int, default=168)
    parser.add_argument("--pieces", type=int, default=8)
    parser.add_argument("--precision", type=int, default=160)
    args = parser.parse_args()
    sizes = args.n or [13, 9, 11]
    p.need(min(args.seconds, args.cell_seconds, args.max_depth, args.pieces) > 0
           and args.precision >= 128, "invalid budget")
    p.need(not args.fit or len(sizes) == 1, "--fit requires one size")
    p.need(args.mode != "check" or (len(sizes) == 1 and args.tape),
           "check requires one size and at least one tape")
    ctx.prec, ctx.threads = args.precision, 1
    end, cpu = monotonic()+args.seconds, process_time()
    results = {}
    for n in sizes:
        try:
            results[n] = run_size(n, args, end)
        except p.Cap:
            results[n] = False
            p.emit(stage="budget", status="CAP", n=n)
            break
    complete = len(results) == len(sizes) and all(results.values())
    p.emit(stage="run_end", status="COMPLETE" if complete else "PARTIAL",
           sizes=results, cpu_s=process_time()-cpu)
    return 0 if complete else 124


if __name__ == "__main__":
    raise SystemExit(main())
