import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Exact-flex refit and hard-cell scheduling for the n=13 short-edge proof."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import sys
from time import monotonic

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[var] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import arb, arb_mat, arb_series, ctx, fmpq, fmpq_poly
from scipy.optimize import linprog

import pc140 as p


HERE = Path(__file__).resolve().parent
KEYS = p.KEYS
N = len(KEYS)
CONTACT_FRACTION = Q(1, 2)
HARD = ("mixed", "near_dl")


def source_hash():
    return sha256(Path(__file__).read_bytes()).hexdigest()


def logs(path):
    return [json.loads(line) for line in
            path.read_text(encoding="utf-8-sig").splitlines() if line.strip()]


def old_witnesses(path):
    found = {row["stratum"]: tuple(Q(str(x)) for x in row["witness"])
             for row in logs(path)
             if row.get("stage") == "sweep_blind" and row.get("family") == "dr4_df2"}
    p.need(set(found) == set(p.STRATA), "missing blind regression witnesses")
    return found


def load_sampler():
    # Reuse only p116/p122's sampling conventions. Worker placement stays
    # with the launcher.
    file = HERE / "p116.py"
    src = file.read_text(encoding="utf-8-sig")
    first, _, rest = src.partition("\n")
    if first.startswith("import ctypes; k=ctypes.windll.kernel32;"):
        src = "\n" + rest
    scope = {"__name__": "pc143_p116", "__file__": str(file)}
    exec(compile(src, str(file), "exec"), scope)
    import types
    geom = types.SimpleNamespace(**scope)
    file = HERE / "p122.py"
    src = file.read_text(encoding="utf-8-sig")
    p.need(src.count("import p116 as p") == 1, "p122 import anchor changed")
    scope = {"__name__": "pc143_p122", "__file__": str(file), "p": geom}
    exec(compile(src.replace("import p116 as p", ""), str(file), "exec"), scope)
    dl = geom.double_lattice(13)
    refs = np.array([f["z"] for centers, angles in geom.instances(dl)
                     for f in geom.frames(centers, angles, 13)])
    return geom, scope["sweep_sample"], refs


def mid(x):
    return float(x.mid())


def features(z):
    d, x, y, *t = z.T
    result = np.zeros((len(z), N))
    for (i, j), (r, phi) in zip(p.EDGES, (
        (d, np.zeros_like(d)),
        (np.hypot(d - x, y), np.pi / 2 + np.arctan((d - x) / y)),
        (np.hypot(x, y), -np.pi / 2 - np.arctan(x / y)),
    )):
        u = np.cos(np.pi / 13)
        radial = np.polynomial.chebyshev.chebvander((2*r - 2*u - 4)/(4 - 2*u), 4)

        def angular(angle):
            a = 13 * (angle - phi)
            return (np.ones_like(a), np.cos(a), np.sin(a), np.cos(2*a), np.sin(2*a))

        a, b = angular(t[i]), angular(t[j])
        result += np.column_stack([
            radial[:, k] * (a[l] * b[m] - p.SIGNS[l] * p.SIGNS[m] * a[m] * b[l])
            for k, l, m in KEYS
        ])
    return result


def contacts_float(z, contacts):
    d, x, y, *t = z.T
    zero = np.zeros_like(d)
    centers = ((zero, zero), (d, zero), (x, y))
    angle = np.pi / 13
    values = []
    eligible = np.ones(len(z), dtype=bool)
    for i, j, m, k in contacts:
        dx, dy = p.sub(centers[j], centers[i])
        v = t[j] + 2*m*angle
        for l in range(13):
            a = t[i] + (2*l + 1)*angle
            g = dx*np.cos(a) + dy*np.sin(a) + np.cos(v-a) - np.cos(angle)
            if l == k:
                values.append(g)
            else:
                eligible &= g < -1e-10
    return np.column_stack(values), eligible


def jet_data():
    g = p.Geometry(13)
    jets, fixed, matrix, raw_tangent, _ = g.directions()
    _, pivot, _ = p.jet_rank(g, raw_tangent)
    norm = sum(x*x for x in raw_tangent).sqrt()
    tangent = tuple(x / norm for x in raw_tangent)
    line = p.series(g.z0, tangent)
    basis = g.rows(line, KEYS)
    af = line[0] * line[2] / 2
    slope = np.array([mid(p.coef(basis[k], 1)) for k in KEYS])
    curvature = np.array([2*mid(p.coef(basis[k], 2)) for k in KEYS])
    gc = np.array([2*mid(p.coef(g.contact(line, c), 2)) for c in g.contacts])
    rhs = []
    for i in fixed:
        z = jets[i]
        row = g.rows(z, KEYS)
        rhs.append([p.coef(z[0] * z[2] / 2, 1),
                    *(p.coef(row[k], 1) for k in KEYS)])
    multipliers = matrix.transpose().solve(arb_mat(rhs))
    lam = np.array([[mid(multipliers[i, j]) for j in range(N + 1)] for i in range(5)])
    q = KEYS.index(pivot)
    free = [i for i in range(N) if i != q]
    lift = np.eye(N)[:, free]
    lift[q] = -slope[free] / slope[q]
    const = np.zeros(N)
    const[q] = -mid(p.coef(af, 1)) / slope[q]
    return (g, q, free, lift, const, lam[:, 0], lam[:, 1:],
            2*mid(p.coef(af, 2)) - gc @ lam[:, 0], curvature - gc @ lam[:, 1:])


class Model(p.Model):
    def __init__(self, coefficients, guard):
        self.g = g = p.Geometry(13)
        self.source_hash = sha256(coefficients.read_bytes()).hexdigest()
        fit = json.loads(coefficients.read_text(encoding="utf-8-sig"))
        p.need(fit["format"] == "PC143-fit-1", "unexpected fit format")
        jets, fixed, matrix, tangent, self.frame = g.directions()
        rows, pivot, derivative = p.jet_rank(g, tangent)
        p.need(list(pivot) == fit["pivot"], "fit pivot changed")
        self.pivot = pivot
        raw = {k: Q(v) for k, v in zip(KEYS, fit["base"], strict=True)}
        p.need(raw[pivot] == 0, "dependent coordinate must be zero in the input")
        along = p.series(g.z0, tangent)
        self.delta = -(p.coef(along[0]*along[2]/2, 1) + sum(
            p.aq(a) * p.coef(rows[k], 1) for k, a in raw.items() if a
        )) / derivative
        self.coeff = {k: p.aq(a) for k, a in raw.items() if a or k == pivot}
        self.coeff[pivot] = self.delta
        self.keys = tuple(self.coeff)
        self.l1 = sum(abs(v) for v in self.coeff.values())
        grad = [p.coef(self.gap(z), 1) for z in jets]
        lm = matrix.transpose().solve(arb_mat([[grad[j]] for j in fixed]))
        self.lam = tuple(lm[i, 0] for i in range(5))
        p.need(all(x > 0 for x in self.lam), "frozen fit has unresolved multiplier")
        self.guard = guard
        self.mu, self.radius = self.dl_cube()

    def adjusted(self, z):
        return self.gap(z) - sum(
            lam * self.g.contact(z, c) / 2
            for lam, c in zip(self.lam, self.g.contacts)
        )

    def centered(self, box, fun):
        center = tuple(p.aq((a+b)/2) for a, b in box)
        delta = tuple(p.enclosure((a-b)/2, (b-a)/2) for a, b in box)
        zone = tuple(p.enclosure(a, b) for a, b in box)
        linear = arb(0)
        for i, dx in enumerate(delta):
            unit = tuple(arb(int(i == j)) for j in range(6))
            linear += p.coef(fun(p.series(center, unit)), 1) * dx
        return fun(center) + linear + p.coef(fun(p.series(zone, delta)), 2)

    def leaf(self, tag, box, z):
        if tag == p.CONTACT:
            if not self.g.implies_contacts(z):
                return False
            if self.adjusted(z) > 0 or self.taylor(box, contact=True) > 0:
                return True
            return max(b-a for a, b in box) <= Q(1, 512) and (
                self.centered(box, self.adjusted) > 0
            )
        if tag == p.TAYLOR:
            if self.taylor(box) > 0:
                return True
            return max(b-a for a, b in box) <= Q(1, 512) and (
                self.centered(box, self.gap) > 0
            )
        return super().leaf(tag, box, z)


def fitted_metrics(label, z, model):
    c = np.array([mid(model.coeff.get(k, arb(0))) for k in KEYS])
    lam = np.array([mid(v) for v in model.lam])
    gap = z[:, 0]*z[:, 2]/2 - mid(model.g.crit) + features(z) @ c
    gv, ok = contacts_float(z, model.g.contacts)
    adjusted = gap - float(CONTACT_FRACTION) * np.where(ok, gv @ lam, 0)
    i, j = int(gap.argmin()), int(adjusted.argmin())
    p.emit(stage="sample_margin", sample=label, count=len(z), contact_rows=int(ok.sum()),
           min_raw=float(gap[i]), raw_witness=z[i].tolist(),
           min_adjusted=float(adjusted[j]), adjusted_witness=z[j].tolist())


def refit(args, end, witnesses):
    sampler_geom, sample, refs = load_sampler()
    g, pivot, free, lift, const, lam0, lamc, curvature0, curvaturec = jet_data()
    old = p.raw_coefficients(args.old_coefficients)
    budget = args.l1_factor * sum(abs(float(c)) for c in old.values())
    rng = np.random.default_rng(143013)
    mixed = [sample(13, refs, rng, count, end, stratum)
             for stratum, count in zip(p.STRATA, (6000, 3000, 5000))]
    hard = np.array([[float(x) for x in witnesses[s]] for s in HARD])
    jitter = np.repeat(hard, 512, axis=0) + rng.uniform(-2e-4, 2e-4, (1024, 6))
    sep = sampler_geom.separation_scale(jitter, 13)
    jitter[:, :3] *= np.maximum(1, sep[:, None]) * (1 + 1e-9)
    d, x, y = jitter[:, :3].T
    r0, r1 = x*x+y*y, (d-x)**2+y*y
    keep = ((2*x <= d) & (x >= 0) & (y*y >= x*(d-x)) & (d < mid(g.cutoff))
            & (r0 <= d*d) & (r1 <= d*d) & (r0*r1 <= 16*y*y))
    z = np.vstack((*mixed, hard, jitter[keep]))
    hard_start = sum(map(len, mixed))
    F = features(z)
    gv, eligible = contacts_float(z, g.contacts)
    G = float(CONTACT_FRACTION) * np.where(eligible[:, None], gv, 0)
    rows = F - G @ lamc
    constant = z[:, 0]*z[:, 2]/2 - mid(g.crit) - G @ lam0
    diff = z[:, None, :] - refs[None, :, :]
    period = 2*np.pi/13
    diff[:, :, 3:] = (diff[:, :, 3:] + period/2) % period - period/2
    weights = np.minimum(1., (diff*diff).sum(axis=2).min(axis=1) / .3**2)
    weights[hard_start:] = np.maximum(weights[hard_start:], .02)

    # Columns are the 29 independent coordinates, 30 absolute-value
    # auxiliaries, and the maximin margin.
    M = len(free)
    zeros = lambda n: np.zeros((n, N))
    A = np.vstack((
        np.c_[-rows @ lift, zeros(len(z)), weights],
        np.c_[lift, -np.eye(N), np.zeros(N)],
        np.c_[-lift, -np.eye(N), np.zeros(N)],
        np.r_[np.zeros(M), np.ones(N), 0][None, :],
        np.c_[-lamc @ lift, zeros(5), np.zeros(5)],
        np.r_[-curvaturec @ lift, np.zeros(N), 0][None, :],
    ))
    b = np.r_[constant + rows @ const, -const, const, budget,
              lam0 + lamc @ const - .001, curvature0 + curvaturec @ const - .002]
    left = end - monotonic()
    if left <= 0:
        raise p.Cap
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected")
        result = linprog(np.r_[np.zeros(M + N), -1], A_ub=A, b_ub=b,
                         bounds=[(None, None)]*M + [(0, None)]*N + [(None, None)],
                         method="highs", options={"threads": 1, "time_limit": left})
    p.need(result.success, f"fit did not finish: {result.message}")
    raw = ["0"] * N
    for i, value in zip(free, result.x[:M]):
        raw[i] = str(Q.from_float(float(value)))
    fit = {"format": "PC143-fit-1", "pivot": KEYS[pivot], "base": raw,
           "lp_margin": float(result.x[-1]), "train_rows": len(z),
           "l1_budget": budget, "contact_fraction": str(CONTACT_FRACTION)}
    path = args.fit.with_suffix(".candidate.json")
    path.write_text(json.dumps(fit, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    model = Model(path, p.deadline_guard(end))
    path.replace(args.fit)
    p.emit(stage="frozen_fit", file=str(args.fit), **fit,
           radius=str(model.radius), penalty=model.mu,
           exact_pivot_value=str(model.delta),
           multipliers=[str(x) for x in model.lam])
    for seed, label in (([122, 13, 42], "old_blind_regression"),
                        ([143, 13, 42], "fresh_holdout")):
        rng = np.random.default_rng(np.random.SeedSequence(seed))
        for s, count in zip(p.STRATA, (10000, 5000, 5000)):
            w = sample(13, refs, rng, count, end, s)
            fitted_metrics(f"{label}/{s}", w, model)
    return 0


def n9_chord(pair, t, trig):
    v = lambda i: trig(2*(i % 9))
    i, j = pair
    d = p.add(p.sub(v(0), v(4)), p.scale(p.sub(v(4), v(5)), t))
    e, f = p.sub(v(i+1), v(i)), p.sub(v(j), v(j+1))
    rhs = p.add(p.scale(d, fmpq(1, 2)), p.sub(v(j), v(i)))
    det, a, b = p.cross(e, f), p.cross(rhs, f), p.cross(e, rhs)
    return d, p.add(p.scale(v(i), det), p.scale(e, a)), det, a, b


def rank9():
    branches = (
        ((1, 3), 1, (-1, -1, 0),
         ((0, 2, 6, 0), (1, 0, 8, 3), (1, 2, 7, 2), (2, 0, 1, 5), (2, 1, 2, 7))),
        ((7, 6), -1, (0, 0, -1),
         ((0, 2, 5, 1), (1, 0, 0, 4), (1, 2, 7, 2), (2, 0, 1, 5), (2, 1, 3, 6))),
    )
    # zeta = exp(i*pi/18), with minimal polynomial X^12-X^6+1.
    X = fmpq_poly([0, 1])
    modulus = X**12 - X**6 + 1
    power = lambda k: X**(k % 36) % modulus

    def exact_trig(k):
        a, b = power(2*k), power(-2*k)
        return (a+b)*fmpq(1, 2), ((a-b)*power(-9)*fmpq(1, 2)) % modulus

    zero = fmpq_poly([])
    for pair, sign, turns, contacts in branches:
        for endpoint in (0, 1):
            d, top, det, _, _ = n9_chord(pair, endpoint, exact_trig)
            centers = ((zero, zero), p.scale(d, det), p.scale(top, 2))
            for i, j, m, k in contacts:
                a = int(i == 2) + sign*(2*k + 1 - 2*turns[i])
                b = int(j == 2) + sign*(2*m - 2*turns[j])
                residual = (p.dot(exact_trig(a), p.sub(centers[j], centers[i]))
                            + (exact_trig(b-a)[0] - exact_trig(1)[0])*det)
                p.need(residual % modulus == zero, "n9 affine contact identity failed")

    p9 = arb.pi()/9
    trig = lambda k: ((p9*k).cos(), (p9*k).sin())

    def point(pair, t):
        d, a, det, x, y = n9_chord(pair, t, trig)
        p.need(det > 0 or det < 0, "n9 chord determinant unresolved")
        return d, p.scale(a, 1/det), (x/det, y/det)

    d0, top0, _ = point(branches[0][0], 0)
    d_at1, top1, _ = point(branches[0][0], 1)
    _, bot0, _ = point(branches[1][0], 0)
    _, bot1, _ = point(branches[1][0], 1)
    dd = p.sub(d_at1, d0)
    w0 = p.sub(top0, bot0)
    dw = p.sub(p.sub(top1, bot1), w0)
    quad = p.cross(dd, dw)
    p.need(quad > 0, "n9 KK curvature unresolved")
    t = -(p.cross(d0, dw) + p.cross(dd, w0))/(2*quad)
    p.need(t > 0 and t < 1, "n9 stationary parameter not interior")

    for pair, sign, turns, contacts in branches:
        d, top, params = point(pair, t)
        p.need(all(a > 0 and a < 1 for a in params), "n9 chord leaves active edge")
        w = p.scale(top, 2)
        r = p.dot(d, d).sqrt()
        x, y = p.dot(d, w)/r, sign*p.cross(d, w)/r
        p.need(r*r > p.dot(w, w) and r*r > p.dot(p.sub(w, d), p.sub(w, d))
               and x > 0 and 2*x < r and y > 0 and d[0] > 0,
               "n9 canonical frame unresolved")
        phi = (d[1]/d[0]).atan()
        theta = tuple(sign*(int(i == 2)*p9-phi)-2*p9*turns[i] for i in range(3))
        geom = p.Geometry.__new__(p.Geometry)
        geom.n, geom.p, geom.u = 9, p9, p9.cos()
        geom.contacts, geom.z0 = contacts, (r, x, y, *theta)
        geom.directions()

    phi_derivative = p.cross(d, dd)/(r*r)
    radius_derivative = p.dot(d, dd)/r
    psi = (-9*phi).sin()
    determinant = (2*psi)**2 * 2*radius_derivative/(4-2*p9.cos())
    p.need(phi_derivative > 0 or phi_derivative < 0, "n9 family direction unresolved")
    p.need(determinant > 0 or determinant < 0, "n9 two-column minor unresolved")
    p.emit(n=9, projected_jet_rank=2, exact_contact_identities=10,
           contact_jacobian_ranks=[5, 5], stationary_parameter=str(t),
           value_parameter_derivative_minor=str(determinant))


def tape_frontier(path):
    with gzip.open(path, "rb") as handle:
        blob = handle.readline()
        header = json.loads(blob)
        body = handle.read()
    data, footer = body[:-33], body[-33:]
    p.need(footer == bytes((p.END,)) + sha256(blob + data).digest(), "bad tape hash")
    stack = [(p.root_from_header(header), 0)]
    opened = []
    for tag in data:
        p.need(stack, "trailing tape record")
        box, depth = stack.pop()
        if tag < 6:
            left, right = p.split(box, tag)
            stack.extend(((right, depth + 1), (left, depth + 1)))
        elif tag == p.OPEN:
            opened.append((box, depth))
    p.need(not stack, "uncovered tape frontier")
    return header, opened


def strictly_feasible(model, z):
    d, x, y, *t = z
    a, b = x*x+y*y, (d-x)**2+y*y
    u2 = (2*model.g.u)**2
    conditions = (d-2*model.g.u, model.g.cutoff-d, x, d-2*x, y,
                  y*y-x*(d-x), d*d-a, d*d-b, a-u2, b-u2,
                  16*y*y-a*b, *t, *(2*model.g.p-v for v in t))
    if not all(v > 0 for v in conditions):
        return False
    return all(any(
        all(model.g.contact(z, (a, b, m, k)) > 0 for m in range(13))
        for a, b in ((i, j), (j, i)) for k in range(13)
    ) for i, j in p.EDGES)


def audit_open(model, path, args, old=False):
    header, opened = tape_frontier(path)
    stats = Counter()
    for box, depth in opened:
        stats["before_depth_cap" if depth < args.max_depth else "depth_cap"] += 1
        zone = tuple(p.enclosure(a, b) for a, b in box)
        if not all(abs(a-b) < p.aq(model.radius) for a, b in zip(zone, model.g.z0)):
            stats["outside_certified_DL_cube"] += 1
        for fraction in (Q(1, 2), Q(1, 4), Q(3, 4)):
            point = tuple(a+fraction*(b-a) for a, b in box)
            z = tuple(map(p.aq, point))
            gap = model.gap(z)
            stats["positive_test_point" if gap > 0 else
                  "negative_test_point" if gap < 0 else "unresolved_test_point"] += 1
            if gap < 0 and strictly_feasible(model, z):
                stats["negative_feasible_point"] += 1
                p.emit(status="NEGATIVE_FEASIBLE_POINT", point=list(map(str, point)),
                       gap=str(gap), stratum=header["stratum"])
    p.emit(stage="open_audit", stratum=header["stratum"], old_tape=old,
           evaluated_with="frozen_pc143_fit", open=len(opened), counts=dict(stats),
           depths=[min(d for _, d in opened), max(d for _, d in opened)] if opened else [],
           max_width=max((float(b-a) for box, _ in opened for a, b in box), default=0))
    return stats["negative_feasible_point"] == 0


def identity(model):
    return dict(magic="PC140-1", n=13, coeff_sha256=model.source_hash,
                code_sha256=p.source_hash(), pc143_sha256=source_hash(), precision=ctx.prec)


def micro(model, args, end, witnesses):
    ok = True
    for s in HARD:
        old = args.old_tapes / f"blind-{s}.pc140.gz"
        ok &= audit_open(model, old, args, old=True)
        radius = Q(1, 2**14)
        root = [[str(x-radius), str(x+radius)] for x in witnesses[s]]
        header = dict(identity(model), scope="blind_microbox", stratum=s, index=0, root=root)
        name = args.out / f"blind-{s}.pc140.gz"
        result = p.produce(model, header, args, min(end, monotonic()+args.micro_seconds), name)
        p.emit(stage="micro", stratum=s, **result)
        ok &= result["open"] == 0
        ok &= audit_open(model, name, args)
    return 0 if ok else 124


def hard_cells(model, witnesses):
    center = tuple(Q(str(mid(a))) for a in model.g.z0)
    targets = [*(witnesses[s] for s in HARD), center]
    # 2^-14 encloses both original microboxes. For the DL this box
    # is a scheduling aid and does not enter the coverage proof.
    radius = Q(1, 2**14)
    keys = set()
    s = "near_dl"
    for i in range(p.total_cells(s)):
        box = p.cell(s, i)
        if any(all(a <= x+radius and x-radius <= b for (a, b), x in zip(box, z))
               for z in targets):
            keys.add((s, i))
    p.need(keys, "failed to locate the known hard cells")
    return keys


def verify_one(model, args, path, end):
    with gzip.open(path, "rb") as handle:
        header = json.loads(handle.readline())
    p.need(header.get("pc143_sha256") == source_hash(), "pc143 checker pin mismatch")
    return p.verify(model, path, p.deadline_guard(end))


def sweep(model, args, end, witnesses):
    hot = hard_cells(model, witnesses)
    strata = (args.stratum,) if args.stratum else p.STRATA
    populations = {
        s: [(s, i) for i in range(args.start, min(p.total_cells(s), args.stop))
            if (s, i) not in hot]
        for s in strata
    }
    hot = {key for key in hot if key[0] in strata and args.start <= key[1] < args.stop}
    p.emit(stage="hard_cells", cells=sorted(hot))
    chosen = {}
    for s, keys in populations.items():
        if args.mode == "project":
            from random import Random
            chosen[s] = Random(143 + p.STRATA.index(s)).sample(keys, min(len(keys), args.samples))
        else:
            chosen[s] = keys

    measured = {}
    for s, i in sorted(hot) + [key for s in strata for key in chosen[s]]:
        if monotonic() >= end:
            break
        header = dict(identity(model), scope="grid", stratum=s, index=i)
        path = args.out / f"{s}-{i}.pc140.gz"
        if args.mode == "full" and path.exists():
            with gzip.open(path, "rb") as handle:
                existing = json.loads(handle.readline())
            if existing == header:
                try:
                    reused = verify_one(model, args, path, end)
                except p.Cap:
                    break
                if reused["open"] == 0:
                    measured[s, i] = reused
                    continue
        # Keep a prior tape if a new attempt does not close and has more
        # unresolved nodes. Every attempt carries its own verified root.
        attempt = path.with_suffix(".attempt.gz") if path.exists() else path
        result = p.produce(model, header, args, min(end, monotonic()+args.cell_seconds), attempt)
        if attempt != path and result["open"] == 0:
            attempt.replace(path)
            result["tape"] = str(path)
        measured[s, i] = result
        p.emit(stage="grid", stratum=s, index=i, hard=(s, i) in hot, **result)

    required = hot | {key for keys in chosen.values() for key in keys}
    complete = required <= measured.keys() and all(row["open"] == 0 for row in measured.values())
    if args.mode == "project":
        total = nodes = 0
        for key in hot:
            if key in measured:
                total += measured[key]["cpu_s"]
                nodes += measured[key]["nodes"]
        for s, keys in chosen.items():
            rows = [measured[k] for k in keys if k in measured]
            if rows:
                weight = len(populations[s])/len(keys)
                total += weight * sum(row["cpu_s"] for row in rows)
                nodes += weight * sum(row["nodes"] for row in rows)
        p.emit(stage="projection", status="ESTIMATE" if complete else "CENSORED",
               hard_done=sum(k in measured and measured[k]["open"] == 0 for k in hot),
               hard_total=len(hot), measured_cpu_s=sum(r["cpu_s"] for r in measured.values()),
               projected_cpu_h=total/3600 if complete else None,
               projected_nodes=round(nodes) if complete else None)
    else:
        p.emit(status="SELECTED_GRID_CLOSED" if complete else "SELECTED_GRID_PARTIAL",
               requested=len(required), closed=sum(r["open"] == 0 for r in measured.values()),
               open_or_unvisited=sorted(required - {
                   k for k, row in measured.items() if row["open"] == 0
               }))
    return 0 if complete else 124


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("mode", choices=("rank9", "refit", "micro", "project", "full", "check"))
    a.add_argument("--out", type=Path, default=HERE/"pc143")
    a.add_argument("--fit", type=Path)
    a.add_argument("--old-coefficients", type=Path,
                   default=HERE/"p122_sweep"/"n13"/"n13_dr4_df2_f.npy")
    a.add_argument("--blind-log", type=Path, default=HERE/"p122run"/"sweep13.jsonl")
    a.add_argument("--old-tapes", type=Path, default=HERE/"pc140")
    a.add_argument("--seconds", type=float, default=1800)
    a.add_argument("--micro-seconds", type=float, default=240)
    a.add_argument("--cell-seconds", type=float, default=300)
    a.add_argument("--samples", type=int, default=12)
    a.add_argument("--max-depth", type=int, default=168)
    a.add_argument("--precision", type=int, default=160)
    a.add_argument("--l1-factor", type=float, default=2)
    a.add_argument("--stratum", choices=p.STRATA)
    a.add_argument("--start", type=int, default=0)
    a.add_argument("--stop", type=int, default=10**9)
    a.add_argument("--tape", type=Path, action="append")
    args = a.parse_args()
    p.need(min(args.seconds, args.micro_seconds, args.cell_seconds, args.samples,
               args.max_depth, args.l1_factor) > 0 and args.precision >= 128
           and 0 <= args.start < args.stop, "invalid budget or range")
    ctx.prec, ctx.threads = args.precision, 1
    end = monotonic() + args.seconds
    args.fit = args.fit or args.out/"fit.json"
    try:
        if args.mode == "rank9":
            rank9()
            return 0
        args.out.mkdir(parents=True, exist_ok=True)
        if args.mode == "check":
            p.need(args.tape, "check requires --tape")
            model = Model(args.fit, p.deadline_guard(end))
            reports = [verify_one(model, args, path, end) for path in args.tape]
            for report in reports:
                p.emit(**report)
            return 124 if any(r["open"] for r in reports) else 0
        witnesses = old_witnesses(args.blind_log)
        if args.mode == "refit":
            return refit(args, end, witnesses)
        model = Model(args.fit, p.deadline_guard(end))
        p.emit(stage="local", radius=str(model.radius), penalty=model.mu,
               multipliers=[str(x) for x in model.lam])
        if args.mode == "micro":
            return micro(model, args, end, witnesses)
        return sweep(model, args, end, witnesses)
    except (p.Cap, TimeoutError):
        p.emit(status="CAP")
        return 124


if __name__ == "__main__":
    raise SystemExit(main())
