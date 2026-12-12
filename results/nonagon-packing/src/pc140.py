import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Arb short-edge transfer pilot and replay for the regular 13-gon."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil, pi, prod
from pathlib import Path
from random import Random
from time import monotonic, process_time

import flint
from flint import arb, arb_mat, arb_series, ctx, fmpq, fmpq_poly


HERE = Path(__file__).resolve().parent
EDGES = ((0, 1), (1, 2), (2, 0))
STRATA = ("mixed", "cutoff", "near_dl")
PAIRS = tuple((i, j) for i in (0, 1, 3) for j in (2, 4))
SIGNS = (1, -1, -1, 1, 1)
KEYS = tuple((k, i, j) for k in range(5) for i, j in PAIRS)
GEOM, AREA, DL, VALUE, TAYLOR, CONTACT, OVERLAP, OPEN = range(16, 24)
END = 255

SPECS = {
    11: (1, 3, (1, 0, 2), -1, 5, (
        (0, 1, 5, 10), (0, 2, 7, 1), (1, 2, 9, 3),
        (2, 0, 1, 7), (2, 1, 3, 9),
    )),
    13: (2, 4, (2, 0, 1), 1, 4, (
        (0, 1, 6, 12), (0, 2, 8, 1), (1, 0, 12, 6),
        (2, 0, 1, 8), (2, 1, 4, 10),
    )),
}


class Cap(Exception):
    pass


def need(ok, message):
    if not ok:
        raise ValueError(message)


def emit(**record):
    print(json.dumps(record, sort_keys=True), flush=True)


def deadline_guard(deadline):
    def check():
        if monotonic() >= deadline:
            raise Cap
    return check


def aq(x):
    x = Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def enclosure(lo, hi):
    return aq(lo).union(aq(hi))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(a, s):
    return tuple(x * s for x in a)


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def series(z, v):
    return tuple(arb_series([x, y], prec=3) for x, y in zip(z, v))


def coef(s, k):
    terms = s.coeffs()
    return terms[k] if k < len(terms) else arb(0)


def chord(n, i, j, trig):
    def vertex(k):
        return trig(2 * (k % n))

    v, w = vertex(i), vertex(j)
    e, f = sub(vertex(i + 1), v), sub(w, vertex(j + 1))
    one = trig(0)[0]
    u = trig(1)[0]
    d = (one + u, one - one)
    rhs = add(scale(d, fmpq(1, 2)), sub(w, v))
    det = cross(e, f)
    a, b = cross(rhs, f), cross(e, rhs)
    top = add(scale(v, det), scale(e, a))
    return d, top, det, a, b


def exact_contacts(n):
    i, j, order, sign, turns, contacts = SPECS[n]
    # Phi_(4n) = 1 - X^2 + X^4 - ... + X^(2n-2) for n=11,13.
    modulus = fmpq_poly([(-1)**(k // 2) if k % 2 == 0 else 0
                        for k in range(2 * n - 1)])
    root = fmpq_poly([0, 1])

    def power(k):
        return (root ** (k % (4 * n))) % modulus

    def trig(k):
        plus, minus = power(2 * k), power(-2 * k)
        return ((plus + minus) * fmpq(1, 2),
                ((plus - minus) * power(-n) * fmpq(1, 2)) % modulus)

    d, top, det, _, _ = chord(n, i, j, trig)
    zero = fmpq_poly([])
    centers = ((zero, zero), scale(d, det), scale(top, 2))
    for a, b, m, k in contacts:
        a, b = order[a], order[b]
        normal = int(a == 2) + sign * (2 * k + 1 - 2 * turns)
        angle = int(b == 2) + sign * (2 * m - 2 * turns)
        residual = (
            dot(trig(normal), sub(centers[b], centers[a]))
            + (trig(angle - normal)[0] - trig(1)[0]) * det
        )
        need(residual % modulus == zero, f"n={n} contact identity failed")


class Geometry:
    def __init__(self, n):
        i, j, order, sign, turns, self.contacts = SPECS[n]
        self.n = n
        self.p = arb.pi() / n
        self.u = self.p.cos()
        self.cutoff = 2 * self.u * arb(2).sqrt()

        def trig(k):
            angle = self.p * k
            return angle.cos(), angle.sin()

        d, top, det, a, b = chord(n, i, j, trig)
        need(det > 0 or det < 0, "unresolved chord determinant")
        need(all(t > 0 and t < 1 for t in (a / det, b / det)),
             "chord parameters are not interior")
        top = scale(top, 1 / det)
        need(top[1] > 0, "top chord lies on wrong side")
        self.crit = d[0] * top[1]
        origin = (arb(0), arb(0))
        centers = (origin, d, scale(top, 2))
        a, b, c = (centers[k] for k in order)
        e, w = sub(b, a), sub(c, a)
        length = dot(e, e).sqrt()
        x, y = dot(e, w) / length, sign * cross(e, w) / length
        need(length**2 > dot(w, w) and length**2 > dot(sub(w, e), sub(w, e))
             and x > 0 and 2 * x < length and y > 0,
             "reference canonical frame is unresolved")
        if n == 11:
            theta = (self.p, self.p, arb(0))
        else:
            phi = -arb.pi() / 2 - (top[0] / top[1]).atan()
            theta = tuple(self.p * (int(k == 2) - 2 * turns) - phi for k in order)
            need(all(t > 0 and t < 2 * self.p for t in theta),
                 "orientation lifts are unresolved")
        self.z0 = (length, x, y, *theta)

    def centers(self, z):
        d, x, y = z[:3]
        zero = d * 0
        return ((zero, zero), (d, zero), (x, y))

    def contact(self, z, c, axis=None):
        i, j, m, k = c
        k = k if axis is None else axis
        centers = self.centers(z)
        dx, dy = sub(centers[j], centers[i])
        a = z[3 + i] + self.p * (2 * k + 1)
        b = z[3 + j] + self.p * (2 * m)
        return dx * a.cos() + dy * a.sin() + (b - a).cos() - self.u

    def implies_contacts(self, z):
        return all(self.contact(z, c, axis) < 0 for c in self.contacts
                   for axis in range(self.n) if axis != c[3])

    def directions(self):
        d, x, y = self.z0[:3]
        del d, x, y
        unit = tuple(tuple(arb(int(i == j)) for i in range(6)) for j in range(6))
        jets = [series(self.z0, v) for v in unit]
        G = [[coef(self.contact(z, c), 1) for z in jets] for c in self.contacts]
        choices = []
        for free in range(6):
            fixed = tuple(i for i in range(6) if i != free)
            M = arb_mat([[row[i] for i in fixed] for row in G])
            det = M.det()
            if det > 0 or det < 0:
                choices.append((float(abs(det).lower()), free, fixed, M))
        need(choices, "contact rank five unresolved")
        _, free, fixed, M = max(choices, key=lambda item: item[0])
        v = M.solve(arb_mat([[-row[free]] for row in G]))
        tangent = list(unit[free])
        for j, i in enumerate(fixed):
            tangent[i] = v[j, 0]
        W = arb_mat(G + [list(unit[free])]).inv()
        frame = tuple(tuple(W[i, j] for i in range(6)) for j in range(6))
        return jets, fixed, M, tuple(tangent), frame

    def rows(self, z, keys):
        d, x, y, *t = z
        rphi = (
            (d, d * 0),
            (((d - x)**2 + y**2).sqrt(), arb.pi() / 2 + ((d - x) / y).atan()),
            ((x**2 + y**2).sqrt(), -arb.pi() / 2 - (x / y).atan()),
        )
        rows = {key: d * 0 for key in keys}

        def angular(a):
            a = a * self.n
            return (a * 0 + 1, a.cos(), a.sin(), (2 * a).cos(), (2 * a).sin())

        for (i, j), (r, phi) in zip(EDGES, rphi):
            u = (2 * r - 2 * self.u - 4) / (4 - 2 * self.u)
            ch = [u * 0 + 1, u]
            for _ in range(3):
                ch.append(2 * u * ch[-1] - ch[-2])
            a, b = angular(t[i] - phi), angular(t[j] - phi)
            angular_rows = {
                (l, m): a[l] * b[m] - SIGNS[l] * SIGNS[m] * a[m] * b[l]
                for l, m in PAIRS
            }
            for key in keys:
                k, l, m = key
                rows[key] += ch[k] * angular_rows[l, m]
        return rows


def jet_rank(geometry, tangent):
    exact_contacts(geometry.n)
    rows = geometry.rows(series(geometry.z0, tangent), KEYS)
    possible = [(float(abs(a).lower()), k, a)
                for k, value in rows.items() for a in (coef(value, 1),)
                if a > 0 or a < 0]
    need(possible, "nonzero flex pivot unresolved")
    # The value row vanishes identically and the two reference frames agree.
    _, pivot, derivative = max(possible, key=lambda row: (row[0], row[1]))
    return rows, pivot, derivative


def raw_coefficients(path):
    import numpy as np

    raw = np.load(path, allow_pickle=False)
    need(raw.shape == (5, 5, 5) and np.isfinite(raw).all(), "bad DR4/DF2 tensor")
    out = {}
    for k, i, j in KEYS:
        a = Q.from_float(float(raw[k, i, j]))
        b = Q.from_float(float(raw[k, j, i]))
        out[k, i, j] = 2 * (a - SIGNS[i] * SIGNS[j] * b)
    return out


class Model:
    def __init__(self, path, guard):
        self.g = g = Geometry(13)
        self.source_hash = sha256(path.read_bytes()).hexdigest()
        self.raw = raw_coefficients(path)
        jets, fixed, matrix, tangent, self.frame = g.directions()
        rows, self.pivot, derivative = jet_rank(g, tangent)
        along = series(g.z0, tangent)
        self.delta = -(
            coef(along[0] * along[2] / 2, 1)
            + sum(aq(v) * coef(rows[k], 1) for k, v in self.raw.items() if v)
        ) / derivative
        self.coeff = {k: aq(v) for k, v in self.raw.items() if v or k == self.pivot}
        self.coeff[self.pivot] += self.delta
        self.keys = tuple(self.coeff)
        self.l1 = sum(abs(c) for c in self.coeff.values())
        value_grad = [coef(self.gap(z), 1) for z in jets]
        lam = matrix.transpose().solve(arb_mat([[value_grad[i]] for i in fixed]))
        self.lam = tuple(lam[i, 0] for i in range(5))
        need(all(x > 0 for x in self.lam), "contact multiplier positivity unresolved")
        # The omitted component of grad L vanishes by the flex equation,
        # since the selected tangent has free component one.
        self.guard = guard
        self.mu, self.radius = self.dl_cube()

    def gap(self, z):
        rows = self.g.rows(z, self.keys)
        return z[0] * z[2] / 2 - self.g.crit + sum(
            rows[k] * self.coeff[k] for k in self.keys
        )

    def lagrange(self, z, mu=0):
        val = self.gap(z)
        for c, lam in zip(self.g.contacts, self.lam):
            a = self.g.contact(z, c)
            val = val + a * (mu * a - lam)
        return val

    def taylor(self, box, contact=False):
        fun = self.lagrange if contact else self.gap
        center = tuple(aq((a + b) / 2) for a, b in box)
        widths = tuple((b - a) / 2 for a, b in box)
        delta = tuple(enclosure(-w, w) for w in widths)
        zone = tuple(enclosure(a, b) for a, b in box)
        return (fun(center) + coef(fun(series(center, delta)), 1)
                + coef(fun(series(zone, delta)), 2))

    def hessian_positive(self, box, mu):
        n = len(self.frame)

        def quad(v):
            return coef(self.lagrange(series(box, v), mu), 2)

        diagonal = [quad(v) for v in self.frame]
        H = [[arb(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            H[i][i] = diagonal[i]
            for j in range(i):
                self.guard()
                H[i][j] = H[j][i] = (
                    quad(add(self.frame[i], self.frame[j])) - diagonal[i] - diagonal[j]
                ) / 2
        # Interval LDL on half the Hessian.
        for i in range(n):
            pivot = H[i][i]
            if not pivot > 0:
                return False
            for j in range(i + 1, n):
                for k in range(j, n):
                    H[k][j] -= H[k][i] * H[j][i] / pivot
        return True

    def dl_cube(self):
        base = self.g.z0
        mu = None
        for candidate in (0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024):
            if self.hessian_positive(base, candidate):
                mu = candidate
                break
        need(mu is not None, "DL penalized Hessian unresolved at the reference")
        for exponent in range(10, 43):
            self.guard()
            radius = Q(1, 2**exponent)
            delta = enclosure(-radius, radius)
            box = tuple(x + delta for x in base)
            if not self.g.implies_contacts(box):
                continue
            if not all(lam - mu * self.g.contact(box, c) > 0
                       for lam, c in zip(self.lam, self.g.contacts)):
                continue
            if self.hessian_positive(box, mu):
                return mu, radius
        raise ValueError("no certified DL cube in the radius ladder")

    def geometry_excludes(self, z):
        d, x, y, *t = z
        a, b = x**2 + y**2, (d - x)**2 + y**2
        u2 = (2 * self.g.u)**2
        conditions = (
            d - 2 * self.g.u, self.g.cutoff - d, x, d - 2 * x, y,
            y**2 - x * (d - x), d**2 - a, d**2 - b,
            a - u2, b - u2, 16 * y**2 - a * b,
            *t, *(2 * self.g.p - a for a in t),
        )
        return any(c < 0 for c in conditions)

    def overlap(self, z):
        n = self.g.n
        for i, j in EDGES:
            separated_axis_unresolved = False
            for a, b in ((i, j), (j, i)):
                for k in range(n):
                    normal = float(z[3 + a].mid()) + (2 * k + 1) * pi / n
                    m = round((normal + pi - float(z[3 + b].mid())) / (2 * pi / n)) % n
                    if not self.g.contact(z, (a, b, m, k)) < 0:
                        separated_axis_unresolved = True
                        break
                if separated_axis_unresolved:
                    break
            if not separated_axis_unresolved:
                return True
        return False

    def leaf(self, tag, box, z):
        if tag == GEOM:
            return self.geometry_excludes(z)
        if tag == AREA:
            return z[0] * z[2] / 2 - self.g.crit - 6 * self.l1 > 0
        if tag == DL:
            return all(abs(a - b) < aq(self.radius) for a, b in zip(z, self.g.z0))
        if tag == VALUE:
            return self.gap(z) > 0
        if tag == TAYLOR:
            return self.taylor(box) > 0
        if tag == CONTACT:
            return self.g.implies_contacts(z) and self.taylor(box, contact=True) > 0
        if tag == OVERLAP:
            return self.overlap(z)
        return False


# Exact rational outer box, followed by a cutoff slab and a near-DL cube.
OUTER = tuple(zip(
    (Q("1.9"), Q(0), Q(".9"), Q(0), Q(0), Q(0)),
    (Q("2.75"), Q("1.375"), Q("2.75"), Q(".5"), Q(".5"), Q(".5")),
))
NEAR = tuple((Q(x) - Q(".015"), Q(x) + Q(".015"))
             for x in ("1.972", ".964", "1.694", ".416", ".174", ".174"))
GRID = tuple(map(Q, (".2", ".22", ".24", ".16", ".16", ".16")))


def slabs():
    cut = Q("2.65")
    low = [(OUTER[0][0], cut), *OUTER[1:]]
    high = ((cut, OUTER[0][1]), *OUTER[1:])
    mixed = []
    for j, (lo, hi) in enumerate(NEAR):
        a, b = low[j]
        mixed.extend((
            tuple(low[:j] + [(a, lo)] + low[j + 1:]),
            tuple(low[:j] + [(hi, b)] + low[j + 1:]),
        ))
        low[j] = (lo, hi)
    # Subdivide the near-DL cube as well, so the pilot samples work within it.
    return {"mixed": mixed, "cutoff": [high], "near_dl": [tuple(low)]}


def grid_rows(stratum):
    width = (Q(".01"),) * 6 if stratum == "near_dl" else GRID
    for root in slabs()[stratum]:
        counts = tuple(ceil((b - a) / h) for (a, b), h in zip(root, width))
        yield root, counts, prod(counts)


def total_cells(stratum):
    return sum(size for _, _, size in grid_rows(stratum))


def cell(stratum, index):
    need(0 <= index < total_cells(stratum), "cell index out of range")
    for root, counts, size in grid_rows(stratum):
        if index >= size:
            index -= size
            continue
        result = []
        for (lo, hi), count in zip(root, counts):
            index, j = divmod(index, count)
            h = (hi - lo) / count
            result.append((lo + h * j, lo + h * (j + 1)))
        return tuple(result)
    raise ValueError("missing grid cell")


def split(box, axis):
    a, b = box[axis]
    m = (a + b) / 2
    return box[:axis] + ((a, m),) + box[axis + 1:], box[:axis] + ((m, b),) + box[axis + 1:]


def source_hash():
    return sha256(Path(__file__).read_bytes()).hexdigest()


def root_from_header(header):
    if header["scope"] == "grid":
        return cell(header["stratum"], header["index"])
    need(header["scope"] == "blind_microbox", "unknown root scope")
    root = tuple(tuple(map(Q, pair)) for pair in header["root"])
    need(len(root) == 6 and all(a < b for a, b in root), "bad microbox root")
    return root


def produce(model, header, args, until, name):
    root = root_from_header(header)
    temporary = name.with_suffix(name.suffix + ".tmp")
    wall, cpu = monotonic(), process_time()
    frontier = [(root, 0)]
    counts = Counter()
    with gzip.open(temporary, "wb", compresslevel=3) as tape:
        blob = (json.dumps(header, sort_keys=True, separators=(",", ":")) + "\n").encode()
        tape.write(blob)
        digest = sha256(blob)
        while frontier:
            box, depth = frontier.pop()
            if monotonic() >= until:
                tag = OPEN
            else:
                z = tuple(enclosure(a, b) for a, b in box)
                near = (header["stratum"] == "near_dl"
                        or all(abs(a.mid() - b) < aq(Q(".05"))
                               for a, b in zip(z, model.g.z0)))
                tags = (GEOM, AREA, DL, OVERLAP)
                if near:
                    tags += (CONTACT, TAYLOR, VALUE)
                else:
                    tags += (VALUE, TAYLOR)
                tag = next((k for k in tags if model.leaf(k, box, z)), OPEN)
                if tag == OPEN and depth < args.max_depth:
                    tag = max(range(6), key=lambda j: (box[j][1] - box[j][0])
                              * (2 if j >= 3 else 1))
                    left, right = split(box, tag)
                    frontier.extend(((right, depth + 1), (left, depth + 1)))
            raw = bytes((tag,))
            tape.write(raw)
            digest.update(raw)
            counts[tag] += 1
        tape.write(bytes((END,)) + digest.digest())
    temporary.replace(name)
    return dict(status="PARTIAL" if counts[OPEN] else "CLOSED",
                nodes=sum(counts.values()), processed=sum(counts.values()) - counts[OPEN],
                open=counts[OPEN], leaves_by_tag=dict(counts),
                cpu_s=process_time() - cpu, wall_s=monotonic() - wall,
                tape=str(name), digest=digest.hexdigest())


def verify(model, path, guard):
    with gzip.open(path, "rb") as tape:
        blob = tape.readline(32768)
        header = json.loads(blob)
        need(header["magic"] == "PC140-1" and header["n"] == 13
             and header["coeff_sha256"] == model.source_hash
             and header["code_sha256"] == source_hash()
             and header["precision"] == ctx.prec, "tape provenance mismatch")
        frontier = [root_from_header(header)]
        digest = sha256(blob)
        count = opened = 0
        while frontier:
            if count % 128 == 0:
                guard()
            raw = tape.read(1)
            need(len(raw) == 1, "truncated tape")
            digest.update(raw)
            count += 1
            box = frontier.pop()
            tag = raw[0]
            if tag < 6:
                left, right = split(box, tag)
                frontier.extend((right, left))
            elif tag == OPEN:
                opened += 1
            else:
                z = tuple(enclosure(a, b) for a, b in box)
                need(model.leaf(tag, box, z), f"unverified leaf at record {count}")
        need(tape.read(33) == bytes((END,)) + digest.digest() and not tape.read(1),
             "invalid tape footer or trailing records")
    return dict(status="PARTIAL_REPLAY" if opened else "CELL_ACCEPT",
                scope=header["scope"], stratum=header["stratum"], index=header["index"],
                nodes=count, open=opened, tape=str(path), sha256=digest.hexdigest())


def run_cells(model, args, end):
    args.out.mkdir(parents=True, exist_ok=True)
    identity = dict(magic="PC140-1", n=13, code_sha256=source_hash(),
                    coeff_sha256=model.source_hash, precision=ctx.prec)
    strata = (args.stratum,) if args.stratum else STRATA

    if args.mode == "pilot":
        with args.blind_log.open(encoding="utf-8-sig") as handle:
            for line in handle:
                row = json.loads(line)
                if row.get("stage") != "sweep_blind" or row.get("family") != "dr4_df2":
                    continue
                s = row["stratum"]
                if s not in strata or monotonic() >= end:
                    continue
                center = tuple(Q(str(x)) for x in row["witness"])
                radius = Q(1, 2**14)
                root = [[str(x - radius), str(x + radius)] for x in center]
                header = dict(identity, scope="blind_microbox", stratum=s, index=0, root=root)
                result = produce(model, header, args, min(end, monotonic() + 25),
                                 args.out / f"blind-{s}.pc140.gz")
                emit(scope="blind_microbox", stratum=s,
                     corrected_point_gap=str(model.gap(tuple(map(aq, center)))), **result)

    complete = True
    for s in strata:
        population = total_cells(s)
        if args.mode == "pilot":
            ids = sorted(Random(args.seed + STRATA.index(s)).sample(
                range(population), min(args.samples, population)))
        else:
            ids = range(args.start, min(population, args.stop if args.stop is not None else population))
        measurements = []
        for i in ids:
            if monotonic() >= end:
                break
            header = dict(identity, scope="grid", stratum=s, index=i)
            until = min(end, monotonic() + args.cell_seconds) if args.mode == "pilot" else end
            result = produce(model, header, args, until, args.out / f"{s}-{i}.pc140.gz")
            measurements.append(result)
            emit(scope="grid", stratum=s, index=i, **result)
        closed = len(measurements) == len(ids) and all(m["open"] == 0 for m in measurements)
        complete &= closed
        if args.mode == "pilot":
            nodes = sum(m["processed"] for m in measurements)
            cpu = sum(m["cpu_s"] for m in measurements)
            scale_factor = population / len(ids) if closed and ids else None
            emit(stage="projection", stratum=s, population=population,
                 sampled=len(measurements), requested=len(ids),
                 closed_cells=sum(m["open"] == 0 for m in measurements),
                 measured_nodes=nodes, measured_cpu_s=cpu,
                 projected_nodes=round(nodes * scale_factor) if scale_factor else None,
                 projected_cpu_h=cpu * scale_factor / 3600 if scale_factor else None)
    emit(status="SELECTED_GRID_CLOSED" if complete else "SELECTED_GRID_PARTIAL")
    return 0 if complete else 124


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("jets", "pilot", "sweep", "check"))
    p.add_argument("--coefficients", type=Path,
                   default=HERE / "p122_sweep" / "n13" / "n13_dr4_df2_f.npy")
    p.add_argument("--blind-log", type=Path, default=HERE / "p122run" / "sweep13.jsonl")
    p.add_argument("--out", type=Path, default=HERE / "pc140")
    p.add_argument("--seconds", type=float, default=1170)
    p.add_argument("--cell-seconds", type=float, default=80)
    p.add_argument("--samples", type=int, default=4)
    p.add_argument("--seed", type=int, default=140)
    p.add_argument("--precision", type=int, default=160)
    p.add_argument("--max-depth", type=int, default=168)
    p.add_argument("--stratum", choices=STRATA)
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--stop", type=int)
    p.add_argument("--tape", type=Path, action="append")
    args = p.parse_args()
    need(min(args.seconds, args.cell_seconds, args.samples, args.max_depth) > 0
         and args.precision >= 128 and args.start >= 0
         and (args.stop is None or args.stop > args.start), "invalid budget or range")
    need(args.mode != "sweep" or args.stratum is not None or
         (args.start == 0 and args.stop is None), "use --stratum for a cell range")
    ctx.prec = args.precision
    ctx.threads = 1
    seconds = min(args.seconds, 1170) if args.mode == "pilot" else args.seconds
    end = monotonic() + seconds
    guard = deadline_guard(end)
    try:
        if args.mode == "jets":
            for n in (11, 13):
                g = Geometry(n)
                _, _, _, tangent, _ = g.directions()
                _, pivot, derivative = jet_rank(g, tangent)
                emit(n=n, projected_jet_rank=1, pivot=pivot, derivative=str(derivative))
            emit(n=9, status="JET_RANK_OPEN")
            return 0
        model = Model(args.coefficients, guard)
        emit(stage="local", critical=str(model.g.crit), rank=1, pivot=model.pivot,
             correction=str(model.delta), correction_effect_bound=str((6 * abs(model.delta)).upper()),
             dl_radius=str(model.radius), penalty=model.mu,
             multipliers=[str(a) for a in model.lam],
             flint_version=flint.__version__, code_sha256=source_hash(),
             coeff_sha256=model.source_hash)
        if args.mode == "check":
            need(args.tape, "check requires at least one --tape")
            reports = [verify(model, path, guard) for path in args.tape]
            for report in reports:
                emit(**report)
            return 124 if any(report["open"] for report in reports) else 0
        return run_cells(model, args, end)
    except Cap:
        emit(status="CAP")
        return 124


if __name__ == "__main__":
    raise SystemExit(main())
