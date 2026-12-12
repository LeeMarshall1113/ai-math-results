import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Audit round-3 points, decouple LP margins, and pilot five n=13 cells."""

import argparse
from collections import Counter
from dataclasses import replace
from fractions import Fraction as Q
import json
import math
from pathlib import Path
from time import monotonic

import pc181 as I

H, P, S, F, ctx, HERE = I.H, I.P, I.S, I.F, I.ctx, I.HERE
R3 = HERE / "pc181run" / "round-003"
R3_PIN = "7dcb530e57846f6f26029cd9a6df735fe8375c0974f4979e88f0c8732c20c4ba"
CELLS = (5928, 20566, 20742, 22091, 22100)
LOGS = [
    *I.LOGS, HERE / "pc181run" / "initial-box.jsonl",
    *(HERE / "pc181run" / f"round-{n:03d}" / name
      for n in (1, 2) for name in ("search.jsonl", "negative-box.jsonl")),
]
EXCLUSIONS = {"OUTSIDE_GEOMETRY", "OVERLAP"}


def point_key(row):
    return tuple(Q.from_float(x) for x in row["point"])


def read_candidates():
    records = list(I.rows(R3 / "search.jsonl"))
    plans = [x for x in records if x["stage"] == "search_plan"]
    finals = [x for x in records if x.get("status") == "NO_CERTIFIED_NEGATIVE"]
    P.need(len(plans) == len(finals) == 1, "incomplete round-3 search log")
    P.need(all(x["fit_sha256"] == R3_PIN for x in plans + finals),
           "round-3 log fit mismatch")
    unique = {}
    for row in records:
        if row["stage"] == "unresolved_minimum":
            unique.setdefault(point_key(row), []).append(row)
    P.need(sum(map(len, unique.values())) == 1076, "unexpected candidate count")
    return unique


def fit_data(path):
    raw, fit = P.fit_data(argparse.Namespace(n=13, fit=path))
    return P.digest(raw), fit


def classify(checker, point, rows, outer, end):
    z = P.bounds(tuple((x, x) for x in point))
    geometry = S.geometry(z, checker.u, checker.cut, checker.angle)
    if any(g < 0 for g in geometry):
        return dict(status="OUTSIDE_GEOMETRY")
    if not z[2] > 0:
        return dict(status="OPEN_GEOMETRY")

    gap = checker.gap(z)
    if gap >= 0:
        return dict(status="GAP_NONNEGATIVE", gap=str(gap))

    selected = []
    strict = all(g > 0 for g in geometry)
    for a, b in P.EDGES:
        pair = {a, b}
        hints = [tuple(axis) for row in rows for axis in row["axes"]
                 if set(axis[:2]) == pair]
        axes = dict.fromkeys(hints + [
            (i, j, k) for i, j in ((a, b), (b, a))
            for k in range(checker.n)
        ])
        best = None
        every_axis_blocked = True
        for i, j, k in axes:
            P.guard(end)
            values = [checker.g(z, (i, j, m, k)) for m in range(checker.n)]
            if any(v < 0 for v in values):
                continue
            every_axis_blocked = False
            if all(v > 0 for v in values):
                best = ((i, j, k), True)
                break
            if all(v >= 0 for v in values):
                best = ((i, j, k), False)
        if every_axis_blocked:
            return dict(status="OVERLAP", pair=[a, b], gap=str(gap))
        selected.append(best)

    if not all(g >= 0 for g in geometry) or any(x is None for x in selected):
        return dict(status="OPEN_FEASIBILITY", gap=str(gap))
    if not gap < 0:
        return dict(status="OPEN_GAP", gap=str(gap))

    axes = tuple(x[0] for x in selected)
    result = dict(status="NEGATIVE_BOUNDARY", gap=str(gap), axes=axes)
    if strict and all(x[1] for x in selected):
        receipt = S.replay_box(checker, outer, point, axes, Q(0))
        P.need(receipt is not None and receipt["refuted"],
               "strict negative witness failed replay")
        result = dict(status="NEGATIVE", certified_negative=receipt)
    return result


def audit(path, pin, fit, candidates, outer, end, exclusions=None):
    pc = P.load("pc152")
    checker_cache = {}
    excluded = {} if exclusions is None else dict(exclusions)
    counts = Counter()
    with path.open("x", encoding="utf-8") as stream:
        for point, rows in candidates.items():
            P.guard(end)
            if point in excluded:
                result = dict(status=excluded[point], reused_geometry=True)
            else:
                for bits in (256, 512, 1024):
                    ctx.prec = bits
                    if bits not in checker_cache:
                        family = pc.kk.Family(13)
                        manifest = dict(pivots=list(family.jets()[2]), pieces=8,
                                        atlas=[[] for _ in family.charts])
                        options = argparse.Namespace(n=13, check_bits=bits, retry=6)
                        checker_cache[bits] = H.M.checker_for(
                            options, manifest, fit, outer, end)
                    result = classify(checker_cache[bits], point, rows, outer, end)
                    if not result["status"].startswith("OPEN"):
                        break
                if result["status"] in EXCLUSIONS:
                    excluded[point] = result["status"]
            counts[result["status"]] += 1
            record = dict(stage="candidate_audit", n=13, fit_sha256=pin,
                          point=list(map(str, point)), source_records=len(rows),
                          indices=sorted({r["index"] for r in rows}), **result)
            print(json.dumps(record, sort_keys=True), file=stream)
    P.emit(stage="candidate_audit_summary", fit_sha256=pin, counts=dict(counts),
           unique=len(candidates), log=str(path))
    return counts, excluded


def refit(path, audit_log, end):
    ctx.prec = 192
    args = argparse.Namespace(old=R3 / "fit", n=(13,), floor=Q(1, 50),
                              curvature=Q(1, 500), min_margin=Q(1, 5000))
    witnesses = [w for w in F.load_witnesses([*LOGS, audit_log]) if w["n"] == 13]
    point20566 = F.load_witnesses([I.PC179_LOG])[0]["point"]
    special = {
        (w["point"], w["radius"], w["axes"])
        for log in LOGS
        for row in I.rows(log)
        if row.get("index") == 20566 and row.get("certified_negative")
        for w in [row["certified_negative"]]
    } if False else set()
    for log in LOGS:
        for row in I.rows(log):
            w = row.get("certified_negative")
            if row.get("index") == 20566 and w and w.get("refuted"):
                special.add((tuple(map(Q, w["point"])), Q(w["radius"]),
                             tuple(map(tuple, w["axes"]))))

    block = F.make_block(13, witnesses, args, end)
    matrix, rhs, bounds, metadata = F.build([block], args, robust=True)
    objective = F.np.zeros(matrix.shape[1])
    objective[-1] = -1
    witness_rows = {j: witnesses[role[1]]
                    for j, (_, role) in enumerate(metadata) if role[0] == "witness"}

    def identity(w):
        return w["point"], w["radius"], w["axes"]

    def solve(label, A, b, row_ids):
        result = F.R.solve_lp(A, b, objective, bounds, end)
        if not result.success:
            P.emit(stage="lp", variant=label, status="OPEN", reason=result.message)
            return result
        dual = -result.ineqlin.marginals
        strongest = sorted(range(len(dual)), key=lambda j: -dual[j])[:12]
        P.emit(stage="lp", variant=label, optimum=float(result.x[-1]),
               dual_rows=[
                   dict(role=list(metadata[row_ids[j]][1]), weight=float(dual[j]),
                        witness=witness_rows.get(row_ids[j], {}).get("id"))
                   for j in strongest if dual[j] > 1e-9
               ])
        return result

    all_ids = list(range(len(rhs)))
    solve("shared", matrix, rhs, all_ids)
    for label, remove in (
        ("without_original_20566_point", lambda w: w["point"] == point20566
                                                   and w["radius"] == 0),
        ("without_logged_20566_rows", lambda w: identity(w) in special),
    ):
        ids = [j for j in all_ids if j not in witness_rows
               or not remove(witness_rows[j])]
        solve(label, matrix[ids], rhs[ids], ids)

    witness_floor = Q(1, 500)
    local = matrix.tolil()
    local_rhs = rhs.copy()
    for j in witness_rows:
        local[j, matrix.shape[1]-1] = 0
        local_rhs[j] -= float(witness_floor + Q(1, 10**7))
    result = solve("fixed_witness_floor", local.tocsr(), local_rhs, all_ids)
    P.need(result.success, "fixed-floor LP did not solve")
    claim = max(args.min_margin, Q(str(result.x[-1]))-Q(1, 10**6))
    raw = [Q(0)]*F.KCOUNT
    for j, coefficient in zip(block.free, result.x):
        raw[j] = F.exact_float(coefficient)

    ok, receipt = F.audit(replace(block, witnesses=[]), raw, claim, args, end)
    P.need(ok, f"training/floor/curvature audit failed: {receipt}")
    model = F.K.Model(block.family, raw, P.deadline_guard(end))
    for witness in witnesses:
        P.guard(end)
        F.verify_geometry(model, witness)
        gap = model.gap(F.witness_box(witness))
        P.need(gap >= F.aq(witness_floor), f"witness floor: {witness['id']}")
        P.emit(stage="witness_replay", id=witness["id"], gap=str(gap),
               floor=str(witness_floor), from20566=identity(witness) in special)

    data = F.canonical(dict(
        format="pc148-fit-v1", n=13, base=list(map(str, raw)),
        jet_rank=len(block.pivots), fitted_radius="1/64",
        multiplier_floor=str(args.floor), raw_margin=float(claim),
    )) + b"\n"
    F.atomic(path / "n13" / "fit.json", data)
    P.emit(stage="fit", fit_sha256=P.digest(data),
           coefficient_sha256=F.coefficient_hash(raw),
           training_margin=str(claim), witness_floor=str(witness_floor))
    return P.digest(data), raw


def replay_completed(path, pin, fit, outer, roots, end):
    directory = path / "n13"
    manifest = json.loads((directory / "manifest.json").read_bytes())
    P.need(manifest["fit_sha256"] == pin and manifest["sources"] == P.pin_files(),
           "pilot manifest mismatch")
    args = argparse.Namespace(n=13, check_bits=256, retry=6)
    checker = H.M.checker_for(args, manifest, fit, outer, end)
    completed = 0
    for i in CELLS:
        name = P.tape_name("mixed", i)
        target = directory / "tapes" / name
        partial = directory / "partial" / name
        if target.is_file() or partial.is_file():
            receipt = P.scan(target if target.is_file() else partial, "mixed", i,
                             roots[i], manifest, checker if target.is_file() else None,
                             end)
            if target.is_file():
                P.need(receipt["open"] == 0, "promoted tape has OPEN leaves")
                completed += 1
            P.emit(stage="tape_replay", index=i, semantic=target.is_file(), **receipt)
    return completed


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=HERE / "pc184run")
    ap.add_argument("--seconds", type=float, default=1800)
    a = ap.parse_args()
    if not math.isfinite(a.seconds) or a.seconds <= 0:
        ap.error("--seconds must be finite and positive")
    ctx.threads = 1
    end = monotonic() + a.seconds

    try:
        candidates = read_candidates()
        pin, fit = fit_data(R3 / "fit")
        P.need(pin == R3_PIN, "wrong round-3 coefficients")
        outer, groups = P.grid(13)
        roots = {i: root for s, i, root in P.roots(groups)
                 if s == "mixed" and i in CELLS}
        counts = Counter()
        for s, _, _, _, size in groups:
            counts[s] += size
        P.emit(stage="census", counts=dict(counts))

        a.out.mkdir(parents=True, exist_ok=False)
        old_log = a.out / "round3-audit.jsonl"
        _, exclusions = audit(old_log, pin, fit, candidates, outer, end)
        fit_path = a.out / "fit"
        pin, fit = refit(fit_path, old_log, end)
        fresh, _ = audit(a.out / "refit-audit.jsonl", pin, fit, candidates,
                         outer, end, exclusions)

        if fresh["NEGATIVE"] or fresh["NEGATIVE_BOUNDARY"]:
            P.emit(stage="pc184", status="REFIT_REFUTED")
            return 2
        pilot_path = a.out / "pilot-derivative"
        remaining = min(1100, end-monotonic()-30)
        if remaining <= 15:
            raise P.Deadline
        rc = H.main([
            "produce", "--n", "13", "--fit", str(fit_path),
            "--fit-sha256", pin, "--out", str(pilot_path),
            "--stratum", "mixed", "--cells", ",".join(map(str, CELLS)),
            "--split", "derivative", "--cell-seconds", "180",
            "--seconds", str(remaining),
        ])
        if rc not in (0, 124):
            return rc
        completed = replay_completed(pilot_path, pin, fit, outer, roots, end)
        point_open = sum(n for status, n in fresh.items() if status.startswith("OPEN"))
        closed = completed == len(CELLS) and point_open == 0
        P.emit(stage="pc184", status="PILOT_COMPLETE" if closed else "OPEN",
               completed_and_replayed=completed, refit_points_open=point_open)
        return 0 if closed else 124
    except (P.Deadline, F.P.Cap, TimeoutError):
        P.emit(stage="pc184", status="CAPPED")
        return 124


if __name__ == "__main__":
    raise SystemExit(main())
