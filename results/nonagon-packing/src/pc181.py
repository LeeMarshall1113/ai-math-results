import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Iterate the joint PC177 fit and delegate private tape production to PC179."""

import argparse
from contextlib import redirect_stdout
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
from time import monotonic, process_time

sys.dont_write_bytecode = True
import pc179 as H

P, S, ctx, HERE = H.P, H.S, H.ctx, H.HERE
F = P.load("pc177")
PC177 = HERE / "pc177-fit"
PC179_LOG = HERE / "pc179run" / "localmin.jsonl"
LOGS = [HERE / "pc175run" / "localmin.txt",
        HERE / "pc175run" / "witness.txt", PC179_LOG]


def rows(path):
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.lstrip().startswith("{"):
                yield json.loads(line)


def read_bundle(path, sizes):
    bundle = json.loads((path / "bundle.json").read_bytes())
    fits = {entry["n"]: entry for entry in bundle["fits"]}
    P.need(len(bundle["fits"]) == len(fits) and set(fits) == set(sizes),
           "wrong fit bundle census")
    for n in sizes:
        args = argparse.Namespace(n=n, fit=path)
        raw, coeff = P.fit_data(args)
        P.need(P.digest(raw) == fits[n]["fit_sha256"]
               and F.coefficient_hash(coeff) == fits[n]["coefficient_sha256"],
               f"fit bundle hash mismatch for n={n}")
    return bundle, fits


def phase(path, fn, *args):
    started = process_time()
    with path.open("x", encoding="utf-8") as stream, redirect_stdout(stream):
        try:
            code = fn(*args)
        except (P.Deadline, F.P.Cap, TimeoutError):
            code = 124
            P.emit(stage="phase", status="CAPPED")
    return code, process_time() - started


def box_one(row, fit_path, end):
    """Return a replayed negative box on the witness's fixed axis triple."""
    n = row["n"]
    raw, fit = P.fit_data(argparse.Namespace(n=n, fit=fit_path))
    P.need(P.digest(raw) == row["fit_sha256"], "wrong fit for box witness")
    outer, groups = P.grid(n)
    pc = P.load("pc152")
    ctx.prec = 256
    family = pc.kk.Family(n)
    args = argparse.Namespace(n=n, check_bits=256, retry=6)
    manifest = dict(pivots=list(family.jets()[2]), pieces=8,
                    atlas=[[] for _ in family.charts])
    checker = H.M.checker_for(args, manifest, fit, outer, end)

    key = row["stratum"], row["index"]
    root = pc.kk.cell(n, *key)
    P.need(P.root_json(root) == row["root"], "wrong witness cell")
    proof = row["certified_negative"]
    point = tuple(map(Q, proof["point"]))
    axes = tuple(tuple(axis) for axis in proof["axes"])
    center = S.replay_box(checker, root, point, axes, Q(0))
    P.need(center is not None and center["refuted"], "negative point failed replay")

    radii = tuple(Q(1, 10**k) for k in (6, 8, 10, 12, 16, 18, 20))
    model = S.FloatingModel(checker)

    def try_radii(candidate):
        for radius in radii:
            P.guard(end)
            box = S.replay_box(checker, root, candidate, axes, radius)
            if box is not None and box["refuted"]:
                return box
        return None

    def objective(z):
        P.guard(end)
        return model.gap(z)

    original_box = try_radii(point)
    if original_box is not None and Q(original_box["radius"]) >= Q(1, 10**8):
        return original_box

    z0 = S.np.array(list(map(float, point)))
    for pad in (1e-6, 1e-8):
        P.guard(end)
        bounds = [(float(lo) + pad, float(hi) - pad) for lo, hi in root]
        if any(lo >= hi for lo, hi in bounds):
            continue

        def constraints(z):
            P.guard(end)
            return model.feasible_constraints(z, axes) - pad

        result = S.minimize(
            objective, z0, method="SLSQP", bounds=bounds,
            constraints={"type": "ineq", "fun": constraints},
            options={"ftol": 1e-13, "maxiter": 120},
        )
        if not S.np.isfinite(result.x).all():
            continue
        candidate = tuple(Q(str(float(x))) for x in result.x)
        box = try_radii(candidate)
        if box is not None and (
            original_box is None or Q(box["radius"]) > Q(original_box["radius"])
        ):
            original_box = box
    return original_box


def box_receipt(path, row, fit_path, end):
    box = box_one(row, fit_path, end)
    P.emit(stage="box_attempt", index=row["index"],
           fit_sha256=row["fit_sha256"], radius=None if box is None else box["radius"])
    if box is None:
        return False
    with path.open("x", encoding="utf-8") as stream, redirect_stdout(stream):
        P.emit(**dict(row, stage="local_minimum", seed_kind="box_refinement",
                      certified_negative=box))
    return True


def search(args, fit_path, number, end):
    ctx.prec = 256
    options = argparse.Namespace(
        n=13, fit=fit_path, old_fit=HERE / "pc148" / "long",
        old_source=HERE / "pc157", precision=160, pieces=8,
        check_bits=256, retry=6, random_cells=args.random_cells,
        random_starts=args.random_starts, leaf_seeds=args.leaf_seeds,
        rng_seed=args.rng_seed + number - 1,
    )
    raw, fit = P.fit_data(options)
    outer, groups = P.grid(13)
    return H.localmin(options, raw, fit, outer, groups, end)


def iterate(a, end):
    baseline, baseline_fits = read_bundle(PC177, a.n)
    _, previous_fits = read_bundle(a.start_fit, a.n)
    previous = a.start_fit
    logs = [*LOGS, *a.witness_log]
    a.out.mkdir(parents=True, exist_ok=False)

    ctx.prec = 256
    candidates = [r for r in rows(PC179_LOG)
                  if r.get("index") == 20566 and r.get("certified_negative")]
    P.need(len(candidates) == 1, "expected one PC179 witness in cell 20566")
    initial_box_log = a.out / "initial-box.jsonl"
    if box_receipt(initial_box_log, candidates[0], PC177,
                   min(end, monotonic() + 30)):
        logs.append(initial_box_log)

    for number in range(1, a.rounds + 1):
        P.guard(end)
        started = process_time()
        directory = a.out / f"round-{number:03d}"
        directory.mkdir()
        fit_path = directory / "fit"
        options = argparse.Namespace(
            n=a.n, out=fit_path, old=previous,
            floor=Q(1, 50), curvature=Q(1, 500), min_margin=Q(1, 5000),
        )
        witnesses = F.load_witnesses(logs)
        P.emit(stage="round_start", round=number, witness_count=len(witnesses),
               witness_logs=[str(path) for path in logs], previous_fit=str(previous))

        ctx.prec = 192
        rc, cpu = phase(directory / "refit.jsonl", F.refit, options, witnesses,
                        min(end, monotonic() + a.refit_seconds))
        P.emit(stage="round_refit", round=number, returncode=rc, cpu_s=cpu)
        if rc:
            return rc

        bundle, fits = read_bundle(fit_path, a.n)
        P.emit(stage="round_fit", round=number, fit_dir=str(fit_path),
               bundle_sha256=P.digest((fit_path / "bundle.json").read_bytes()),
               previous_margin=baseline["certified_sampled_margin"] if number == 1
               else previous_margin,
               certified_sampled_margin=bundle["certified_sampled_margin"],
               fits=[dict(fits[n],
                          changed_since_pc177=(
                              fits[n]["fit_sha256"] != baseline_fits[n]["fit_sha256"]),
                          changed_since_previous=(
                              fits[n]["fit_sha256"] != previous_fits[n]["fit_sha256"]))
                     for n in a.n])

        ctx.prec = 192
        rc, cpu = phase(directory / "replay.jsonl", F.replay, options, witnesses,
                        min(end, monotonic() + a.replay_seconds))
        P.emit(stage="round_replay", round=number, returncode=rc, cpu_s=cpu)
        if rc:
            return rc

        search_log = directory / "search.jsonl"
        rc, cpu = phase(search_log, search, a, fit_path, number,
                        min(end, monotonic() + a.search_seconds))
        receipt = list(rows(search_log))
        hits = [row for row in receipt if row.get("certified_negative")]
        unresolved = sum(row.get("stage") == "unresolved_minimum" for row in receipt)
        P.emit(stage="round_search", round=number, returncode=rc, cpu_s=cpu,
               cells_completed=sum(row.get("stage") == "searched_cell" for row in receipt),
               unresolved_float_candidates=unresolved,
               hit_cells=[row["index"] for row in hits],
               round_cpu_s=process_time() - started, log=str(search_log))
        if rc == 0:
            P.need(any(row.get("status") == "NO_CERTIFIED_NEGATIVE" for row in receipt),
                   "missing completed search receipt")
            P.emit(stage="iterate", status="NO_CERTIFIED_NEGATIVE_IN_SEARCH",
                   round=number, fit_dir=str(fit_path))
            return 0
        if rc != 2:
            return rc

        P.need(len(hits) == 1 and hits[0]["fit_sha256"] == fits[13]["fit_sha256"],
               "missing or misbound negative witness")
        logs.append(search_log)
        extra = directory / "negative-box.jsonl"
        if number < a.rounds:
            try:
                if box_receipt(extra, hits[0], fit_path, min(end, monotonic() + 30)):
                    logs.append(extra)
            except P.Deadline:
                P.emit(stage="box_attempt", round=number, status="CAPPED")
        previous, previous_fits = fit_path, fits
        previous_margin = bundle["certified_sampled_margin"]

    P.emit(stage="iterate", status="ROUND_LIMIT_WITH_NEGATIVE",
           round=a.rounds, refuted_fit=str(previous), witness_log=str(search_log))
    return 2


def main():
    if sys.argv[1:2] == ["produce"]:
        return H.main(sys.argv[1:])

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("iterate",))
    ap.add_argument("--n", default="9,11,13")
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--seconds", type=float, default=7200)
    ap.add_argument("--refit-seconds", type=float, default=900)
    ap.add_argument("--replay-seconds", type=float, default=120)
    ap.add_argument("--search-seconds", type=float, default=1200)
    ap.add_argument("--out", type=Path, default=HERE / "pc181run")
    ap.add_argument("--start-fit", type=Path, default=PC177)
    ap.add_argument("--witness-log", type=Path, action="append", default=[])
    ap.add_argument("--random-cells", type=int, default=64)
    ap.add_argument("--random-starts", type=int, default=8)
    ap.add_argument("--leaf-seeds", type=int, default=4)
    ap.add_argument("--rng-seed", type=int, default=180)
    a = ap.parse_args()
    try:
        a.n = tuple(sorted(map(int, a.n.split(","))))
    except ValueError:
        ap.error("use --n 9,11,13")
    if a.n != (9, 11, 13):
        ap.error("joint refit requires --n 9,11,13")
    if min(a.rounds, a.seconds, a.refit_seconds, a.replay_seconds,
           a.search_seconds, a.random_starts, a.leaf_seeds) <= 0 or a.random_cells < 0:
        ap.error("invalid budget or seed count")
    ctx.threads = 1
    try:
        return iterate(a, monotonic() + a.seconds)
    except (P.Deadline, F.P.Cap, TimeoutError):
        P.emit(stage="iterate", status="CAPPED")
        return 124
    except (OSError, ValueError, EOFError, ArithmeticError) as exc:
        P.emit(stage="iterate", status="FAILED", reason=str(exc))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
