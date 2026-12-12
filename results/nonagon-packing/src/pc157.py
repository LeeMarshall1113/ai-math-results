import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
#!/usr/bin/env python3
"""Produce, independently replay and project the PC152 short-edge grid."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from math import ceil, isfinite, prod
import json
import os
from pathlib import Path
from random import Random
import shutil
import struct
import sys
from time import monotonic, process_time
from types import ModuleType

sys.dont_write_bytecode = True
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import flint
from flint import arb, arb_mat, arb_series, ctx, fmpq

HERE = Path(__file__).resolve().parent
PINS = ("pc140", "pc143", "pc145", "pc147", "pc148", "pc152")
HARD = {9: (301195, 643393), 11: (35569, 616177), 13: (337, 364)}
STRATA = ("mixed", "cutoff", "near_dl")
EDGES = ((0, 1), (1, 2), (2, 0))
SIGNS = (1, -1, -1, 1, 1)
KEYS = tuple((k, i, j) for k in range(5) for i in (0, 1, 3) for j in (2, 4))
W = (0, 2, 3, 4, 5)
GEOM, AREA, DL, VALUE, TAYLOR, CONTACT, OVERLAP, OPEN, TIGHT, DUAL = range(16, 26)
TERM = struct.Struct("<BBBBd")
WIDTH = tuple(map(Q, (".2", ".22", ".24", ".16", ".16", ".16")))


class Deadline(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def guard(end):
    if monotonic() >= end:
        raise Deadline


def emit(**record):
    print(json.dumps(record, sort_keys=True, allow_nan=False), flush=True)


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      allow_nan=False).encode()


def digest(data):
    return sha256(data).hexdigest()


def pin_files():
    return {name + ".py": digest((HERE / (name + ".py")).read_bytes())
            for name in PINS}


def atomic(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("wb") as out:
        out.write(data)
        out.flush()
        os.fsync(out.fileno())
    os.replace(tmp, path)


def load(name):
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


def aq(x):
    x = Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def hull(lo, hi):
    return aq(lo).union(aq(hi))


def bounds(box):
    return tuple(hull(a, b) for a, b in box)


def qbox(lo, hi):
    return tuple(zip(map(Q, lo.split()), map(Q, hi.split())))


def grid(n):
    """Ordered rectangular slabs with their exact Cartesian subdivisions."""
    if n == 13:
        outer = qbox("1.9 0 .9 0 0 0", "2.75 1.375 2.75 .5 .5 .5")
        centers = tuple(map(Q, ("1.972", ".964", "1.694", ".416", ".174", ".174")))
        pad = Q(".015")
        middle = [(outer[0][0], Q("2.65")), *outer[1:]]
        mixed = []
        for j, x in enumerate(centers):
            a, b = middle[j]
            lo, hi = x - pad, x + pad
            need(a < lo < hi < b, "near-DL cube is outside its slab")
            for part in ((a, lo), (hi, b)):
                mixed.append(tuple(middle[:j] + [part] + middle[j + 1:]))
            middle[j] = (lo, hi)
        slabs = {"mixed": mixed, "cutoff": [((Q("2.65"), outer[0][1]), *outer[1:])],
                 "near_dl": [tuple(middle)]}
        near_width = (Q(".01"),) * 6
    else:
        angle = ".7" if n == 9 else ".58"
        outer = qbox("1.85 0 .85 0 0 0", f"2.75 1.375 2.75 {angle} {angle} {angle}")
        spans = {"near_dl": ("1.85", "2.04"), "mixed": ("2.04", "2.65"),
                 "cutoff": ("2.65", "2.75")}
        slabs = {s: [(tuple(map(Q, edges)), *outer[1:])] for s, edges in spans.items()}
        near_width = (Q(".08"),) * 6

    groups = []
    for s in STRATA:
        start = 0
        for box in slabs[s]:
            width = near_width if s == "near_dl" else WIDTH
            counts = tuple(ceil((b-a)/h) for (a, b), h in zip(box, width))
            size = prod(counts)
            groups.append((s, start, box, counts, size))
            start += size
    return outer, groups


def roots(groups):
    for s, start, box, counts, size in groups:
        for offset in range(size):
            index = offset
            cell = []
            for (lo, hi), count in zip(box, counts):
                index, j = divmod(index, count)
                h = (hi-lo)/count
                cell.append((lo+j*h, lo+(j+1)*h))
            yield s, start+offset, tuple(cell)


def split(box, j):
    a, b = box[j]
    m = (a+b)/2
    return (box[:j] + ((a, m),) + box[j+1:],
            box[:j] + ((m, b),) + box[j+1:])


def root_json(box):
    return [[str(a), str(b)] for a, b in box]


def tape_name(s, i):
    return f"{s}-{i}.pc152.gz"


def fit_data(args):
    raw = (args.fit / f"n{args.n}" / "fit.json").read_bytes()
    obj = json.loads(raw)
    need(obj["format"] == "pc148-fit-v1" and obj["n"] == args.n
         and len(obj["base"]) == len(KEYS), "wrong fit")
    return raw, [Q(v) for v in obj["base"]]


def coef(fun, z, direction, k):
    out = fun(tuple(arb_series([a, b], prec=3) for a, b in zip(z, direction)))
    terms = out.coeffs()
    return terms[k] if k < len(terms) else arb(0)


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def sub(v, w):
    return tuple(a-b for a, b in zip(v, w))


class Checker:
    def __init__(self, args, manifest, raw, outer, end):
        self.end, self.retry = end, args.retry
        self.n = args.n
        self.angle = arb.pi()/self.n
        self.u = self.angle.cos()
        self.cut = 2*self.u*arb(2).sqrt()
        self.units = tuple(tuple(arb(int(i == j)) for i in range(6))
                           for j in range(6))
        d, x, y, *t = outer
        need(2*self.u > aq(d[0]) and self.cut < aq(d[1])
             and x[0] == 0 and self.cut/2 <= aq(x[1])
             and arb(2).sqrt()*self.u > aq(y[0]) and self.cut < aq(y[1])
             and all(a == 0 and 2*self.angle < aq(b) for a, b in t),
             "outer domain enclosure failed")

        kk = sys.modules.get("pc145")
        if kk is None:
            for name in ("pc140", "pc143", "pc145"):
                kk = load(name)
        family = kk.Family(self.n)
        self.s0, self.critical = family.s0, family.critical
        self.length, self.charts = family.L, family.charts
        equations, rhs, _, _ = family.jets()
        pivots = manifest["pivots"]
        need(len(pivots) == len(equations) and len(set(pivots)) == len(pivots)
             and all(type(i) is int and 0 <= i < len(KEYS) for i in pivots),
             "bad dependent pivots")
        coeff = [aq(v) for v in raw]
        free = set(range(len(KEYS))) - set(pivots)
        matrix = arb_mat([[row[j] for j in pivots] for row in equations])
        need(not matrix.det().contains(0), "unresolved projected jet matrix")
        solved = matrix.solve(arb_mat(
            [[b-sum(row[j]*coeff[j] for j in free)] for row, b in zip(equations, rhs)]))
        for i, j in enumerate(pivots):
            coeff[j] = solved[i, 0]
        self.weights = [(key, value) for key, value in zip(KEYS, coeff)
                        if not value.is_zero()]
        self.l1 = sum(abs(v) for _, v in self.weights)

        self.atlas = [[] for _ in self.charts]
        need(len(manifest["atlas"]) == len(self.charts), "invalid atlas header")
        for j, rows in enumerate(manifest["atlas"]):
            chart = self.charts[j]
            for side, radius, width in rows:
                guard(end)
                r, w = Q(radius), Q(width)
                need(side in (-1, 1) and r > 0 and w > 0, "invalid chart band")
                lo, hi = sorted((Q(0), side*r))
                k = 2*manifest["pieces"]
                cuts = [lo+(hi-lo)*i/k for i in range(k+1)]
                if all(self.band_tile(chart, self.s0+hull(a, b), (aq(w),)*5)
                       for a, b in zip(cuts, cuts[1:])):
                    self.atlas[j].append((side, r, w))

    def transfer(self, r, a, b):
        v = (2*r-2*self.u-4)/(4-2*self.u)
        pol = (v*0+1, v, 2*v**2-1, 4*v**3-3*v, 8*v**4-8*v**2+1)
        a, b = a*self.n, b*self.n
        A = (a*0+1, a.cos(), a.sin(), (2*a).cos(), (2*a).sin())
        B = (b*0+1, b.cos(), b.sin(), (2*b).cos(), (2*b).sin())
        return sum(c*pol[k]*(A[i]*B[j]-SIGNS[i]*SIGNS[j]*A[j]*B[i])
                   for (k, i, j), c in self.weights)

    def gap(self, z):
        d, x, y, a, b, c = z
        r1, r2 = ((d-x)**2+y*y).sqrt(), (x*x+y*y).sqrt()
        f1 = arb.pi()/2+((d-x)/y).atan()
        f2 = -arb.pi()/2-(x/y).atan()
        return (d*y/2-self.critical+self.transfer(d, a, b)
                +self.transfer(r1, b-f1, c-f1)
                +self.transfer(r2, c-f2, a-f2))

    def contact(self, centers, theta, row, axis=None):
        i, j, m, k = row
        k = k if axis is None else axis
        normal = theta[i]+(2*k+1)*self.angle
        vertex = theta[j]+2*m*self.angle
        dx, dy = sub(centers[j], centers[i])
        return dx*normal.cos()+dy*normal.sin()+(vertex-normal).cos()-self.u

    @staticmethod
    def state(z, local=False):
        a, b, c, d, e, f = z
        zero = a*0
        if local:
            return ((zero, zero), (a, b), (c, d)), (zero, e, f)
        return ((zero, zero), (a, zero), (b, c)), (d, e, f)

    def g(self, z, row, axis=None, local=False):
        C, theta = self.state(z, local)
        return self.contact(C, theta, row, axis)

    def forces_contact(self, z, row, local=False):
        return all(self.g(z, row, k, local) < 0
                   for k in range(self.n) if k != row[3])

    def taylor(self, fun, box, X):
        c = tuple(aq((a+b)/2) for a, b in box)
        h = tuple(hull((a-b)/2, (b-a)/2) for a, b in box)
        base = fun(c)+coef(fun, X, h, 2)
        if base+coef(fun, c, h, 1) > 0:
            return True
        return base+sum(coef(fun, c, u, 1)*r for u, r in zip(self.units, h)) > 0

    def overlap(self, box, X, tighten):
        C, theta = self.state(X)

        def axis_blocked(i, j, k):
            normal = theta[i]+(2*k+1)*self.angle
            m = round(float(((normal+arb.pi()-theta[j])/(2*self.angle)).mid()))
            # Any strictly interior vertex blocks this separating axis.
            for shift in (0, -1, 1):
                row = (i, j, (m+shift) % self.n, k)
                if self.g(X, row) < 0:
                    return True
                if not tighten:
                    continue
                sn, cs = normal.sin_cos()
                dx, dy = sub(C[j], C[i])
                rel = (theta[j]+2*row[2]*self.angle-normal).sin()
                d1 = int(j == 1)-int(i == 1)
                d2 = int(j == 2)-int(i == 2)
                signs = ((0, d1*cs), (1, d2*cs), (2, d2*sn),
                         (i+3, -dx*sn+dy*cs+rel), (j+3, -rel))
                end = list(X)
                for a, derivative in signs:
                    if derivative >= 0:
                        end[a] = aq(box[a][1])
                    elif derivative <= 0:
                        end[a] = aq(box[a][0])
                if self.g(end, row) < 0:
                    return True
            return False

        return any(all(axis_blocked(i, j, k)
                       for i, j in ((a, b), (b, a)) for k in range(self.n))
                   for a, b in EDGES)

    def curve(self, c, s):
        x, y = (v+w*(s-self.s0) for v, w in zip(c.q, c.slope))
        zero = s*0
        return (zero+self.length, s, x, y, zero, zero+self.angle)

    def curved_objective(self, c, s):
        a, b, x, y, _, _ = self.curve(c, s)
        r = (a*a+b*b).sqrt()
        phi = -(b/a).atan()
        return c.hand*((a*y-b*x)/2+self.transfer(r, phi, phi))-self.critical

    def local_objective(self, c, z):
        C, theta = self.state(z, True)
        a, b, x, y = z[:4]
        value = (a*y-b*x)/2
        for (i, j), phi, axis in zip(EDGES, c.phi, c.axes):
            e = sub(C[j], C[i])
            parallel = dot(e, axis)
            transverse = e[1]*axis[0]-e[0]*axis[1]
            direction = phi+(transverse/parallel).atan()
            value += self.transfer(dot(e, e).sqrt(),
                                   theta[i]-direction, theta[j]-direction)
        return c.hand*value-self.critical

    def curvature(self, chart, s):
        return coef(lambda v: self.curved_objective(chart, v[0]), (s,), (arb(1),), 2)

    def multipliers(self, chart, s, widths):
        guard(self.end)
        z = list(self.curve(chart, s))
        for i, w in zip(W, widths):
            z[i] += (-w).union(w)
        C, _ = self.state(z, True)
        if not all(dot(sub(C[j], C[i]), axis) > 0
                   for (i, j), axis in zip(EDGES, chart.axes)):
            return None
        if not all(self.forces_contact(z, c, True) for c in chart.contacts):
            return None
        A = arb_mat([[coef(lambda v: self.g(v, c, local=True), z, self.units[i], 1)
                      for c in chart.contacts] for i in W])
        b = arb_mat([[coef(lambda v: self.local_objective(chart, v),
                           z, self.units[i], 1)] for i in W])
        try:
            mid = arb_mat([[A[i, j].mid() for j in range(5)] for i in range(5)])
            inv = mid.inv()
            R = arb_mat([[inv[i, j].mid() for j in range(5)] for i in range(5)])
            RA = R*A
            E = arb_mat([[arb(int(i == j))-RA[i, j] for j in range(5)]
                         for i in range(5)])
            q = max(sum(E[i, j].abs_upper() for j in range(5)).upper()
                    for i in range(5))
            if q < 1:
                rb = R*b
                u = arb_mat([[rb[i, 0].mid()] for i in range(5)])
                v = R*(b-A*u)
                r = (max(v[i, 0].abs_upper() for i in range(5))/(1-q)).upper()
                e = arb_mat([[(-r).union(r)] for _ in range(5)])
                for _ in range(6):
                    e = v+E*e
                return tuple((u[i, 0]+e[i, 0]).lower() for i in range(5))
        except (ValueError, ArithmeticError):
            pass
        if A.det().contains(0):
            return None
        try:
            solved = A.solve(b)
            return tuple(solved[i, 0].lower() for i in range(5))
        except (ValueError, ArithmeticError):
            return None

    def band_tile(self, c, s, widths):
        lam = self.multipliers(c, s, widths)
        return lam is not None and all(v > 0 for v in lam) and self.curvature(c, s) > 0

    def local_coordinates(self, chart, X):
        C, theta = self.state(X)
        period = 2*self.angle
        theta = [a+period*round(float(((b-a)/period).mid()))
                 for a, b in zip(theta, chart.unwrapped)]
        o, i, j = (chart.order.index(k) for k in range(3))
        sign = chart.reflection
        sn, cs = (-sign*theta[o]).sin_cos()

        def position(i):
            dx, dy = sub(C[i], C[o])
            return (cs*dx-sign*sn*dy, sn*dx+sign*cs*dy)

        return (*position(i), *position(j),
                sign*(theta[i]-theta[o]), sign*(theta[j]-theta[o]))

    def chart(self, X):
        zero = arb(0)
        for j, c in enumerate(self.charts):
            z = self.local_coordinates(c, X)
            offset = z[1]-self.s0
            base = self.curve(c, z[1])
            widths = tuple((z[i]-base[i]).abs_upper() for i in W)
            r = {side: max((r for d, r, w in self.atlas[j] if d == side
                            and all(t <= aq(w) for t in widths)), default=Q(0))
                 for side in (-1, 1)}
            if any(r.values()) and offset >= -aq(r[-1]) and offset <= aq(r[1]):
                return True

            if offset.abs_upper() >= aq(Q(".05")) or max(widths) >= aq(Q(".03")):
                continue
            lam = self.multipliers(c, z[1], widths)
            if lam is None:
                continue
            lo, hi = min(zero, offset.lower()), max(zero, offset.upper())
            ends = [lo+(hi-lo)*k/16 for k in range(17)]
            curvature = min(self.curvature(c, self.s0+a.union(b)).lower()
                            for a, b in zip(ends, ends[1:]))
            if not curvature > 0:
                continue
            if all(v >= 0 for v in lam):
                return True
            cost = sum((-v)*max(zero, self.g(z, row, local=True).upper())
                       for row, v in zip(c.contacts, lam) if v < 0)
            if curvature*offset.abs_lower()**2 > cost:
                return True
        return False

    def leaf(self, tag, box, terms):
        X = bounds(box)
        d, x, y, *theta = X
        if tag == GEOM:
            a, b = x*x+y*y, (d-x)**2+y*y
            lower = (2*self.u)**2
            return any(v < 0 for v in (
                d-2*self.u, self.cut-d, x, d-2*x, y, y*y-x*(d-x),
                d*d-a, d*d-b, a-lower, b-lower, 16*y*y-a*b,
                *theta, *(2*self.angle-t for t in theta)))
        if tag == AREA:
            return d*y/2-self.critical-6*self.l1 > 0
        if tag == VALUE:
            return self.gap(X) > 0
        if tag == TAYLOR:
            return self.taylor(self.gap, box, X)
        if tag in (DL, CONTACT):
            return self.chart(X)
        if tag in (OVERLAP, TIGHT):
            return self.overlap(box, X, tag == TIGHT)
        if tag == DUAL:
            if not all(self.forces_contact(X, row) for row, _ in terms):
                return False
            return self.taylor(
                lambda z: self.gap(z)-sum(w*self.g(z, row) for row, w in terms),
                box, X)
        raise ValueError(f"unknown leaf tag {tag}")

    def verify(self, tag, box, terms, depth=0):
        guard(self.end)
        if self.leaf(tag, box, terms):
            return True
        if depth == self.retry:
            return False
        j = max(range(6), key=lambda i: (box[i][1]-box[i][0])*(2 if i >= 3 else 1))
        return all(self.verify(tag, child, terms, depth+1) for child in split(box, j))


def scan(path, s, i, root, manifest, checker, end):
    """Stream one complete tape, or count its open leaves for the pilot."""
    started = process_time()
    with gzip.open(path, "rb") as stream:
        first = stream.readline(32768)
        header = json.loads(first)
        magic = header["magic"]
        need(magic in ("PC148-1", "PC152-1"), f"unknown tape format {path}")
        names = PINS if magic == "PC152-1" else PINS[:-1]
        expected = dict(
            magic=magic, scope="blind_microbox", n=manifest["n"],
            stratum=s, index=i, root=root_json(root),
            coeff_sha256=manifest["coeff_sha256"], precision=manifest["precision"],
            pieces=manifest["pieces"],
            sources={k+".py": manifest["sources"][k+".py"] for k in names},
        )
        need(header == expected, f"tape header mismatch {s}/{i}")
        h = sha256(first)
        pending = [root]
        nodes = opened = 0
        while pending:
            if nodes % 256 == 0:
                guard(end)
            box = pending.pop()
            record = stream.read(1)
            need(len(record) == 1, f"truncated tape {s}/{i}")
            h.update(record)
            tag = record[0]
            nodes += 1
            if tag < 6:
                a, b = split(box, tag)
                pending.extend((b, a))
                continue
            if tag == OPEN:
                opened += 1
                continue
            terms = []
            if tag == DUAL:
                length = stream.read(1)
                need(length and 1 <= length[0] <= 6, "bad dual length")
                data = stream.read(length[0]*TERM.size)
                need(len(data) == length[0]*TERM.size, "truncated dual payload")
                h.update(length+data)
                for a, b, m, k, w in TERM.iter_unpack(data):
                    need(a < 3 and b < 3 and a != b
                         and m < manifest["n"] and k < manifest["n"]
                         and isfinite(w) and 0 < w <= 4, "bad dual term")
                    terms.append(((a, b, m, k), aq(Q.from_float(w))))
            else:
                need(GEOM <= tag <= TIGHT, f"bad leaf tag {tag}")
            if checker is not None:
                need(checker.verify(tag, box, terms),
                     f"{s}/{i} node {nodes} tag {tag} box {root_json(box)}")
        need(stream.read(33) == b"\xff"+h.digest() and not stream.read(1),
             f"wrong tape hash or trailing bytes {s}/{i}")
    return dict(nodes=nodes, open=opened, digest=h.hexdigest(),
                cpu_s=process_time()-started)


def configure_producer(args, end, raw, fit, out, groups):
    ctx.prec = args.precision
    pc = load("pc152")
    g = pc.p.deadline_guard(end)
    model = pc.base.Model(args.n, fit, g, args.pieces)
    model.build()
    for s in STRATA:
        ours = [(box, counts, size) for t, _, box, counts, size in groups if t == s]
        need(tuple(ours) == pc.kk.grid(args.n, s), f"producer grid mismatch {s}")
    manifest = dict(format="pc157-v1", scope="short_edge", n=args.n,
                    pieces=args.pieces, precision=args.precision, sources=pin_files(),
                    fit_sha256=digest(raw), coeff_sha256=model.source_hash,
                    pivots=list(model.family.jets()[2]), flint=flint.__version__,
                    atlas=[[[d, str(r), str(w)] for d, r, w in rows]
                           for rows in model.entries])
    data = canonical(manifest)+b"\n"
    path = out/"manifest.json"
    if path.exists():
        need(path.read_bytes() == data, "resume manifest changed")
    else:
        atomic(path, data)
    emit(stage="manifest", n=args.n, sha256=digest(data))
    return pc, model, manifest


def seed(args, s, i):
    name = tape_name(s, i)
    candidates = (args.seed/f"n{args.n}"/name,
                  args.seed/f"n{args.n}"/"projection"/name,
                  args.fit/f"n{args.n}"/f"{s}-{i}.pc148.gz")
    return next((p for p in candidates if p.is_file()), None)


def produce(args, pc, model, manifest, out, groups, end):
    totals = Counter()
    for s, i, root in roots(groups):
        guard(end)
        name = tape_name(s, i)
        target = out/"tapes"/name
        if target.is_file():
            totals["already_complete"] += 1
            continue
        folder = out/"partial"
        checkpoint = folder/name
        parent = checkpoint if checkpoint.is_file() else seed(args, s, i)
        path, work = pc.advance(model, parent, folder, s, i, args,
                                min(end, monotonic()+args.cell_seconds))
        totals["nodes_generated"] += work["new_nodes"]
        if work["open"]:
            totals["partial"] += 1
            emit(stage="cell_partial", stratum=s, index=i, **work)
            continue
        # Publish only after the tree, footer and zero-open count agree.
        result = scan(path, s, i, root, manifest, None, end)
        need(not result["open"], "attempted to publish an open tape")
        target.parent.mkdir(parents=True, exist_ok=True)
        if path == checkpoint:
            os.replace(path, target)
        else:
            tmp = target.with_name(target.name+".tmp")
            with path.open("rb") as src, tmp.open("wb") as dst:
                shutil.copyfileobj(src, dst)
                dst.flush()
                os.fsync(dst.fileno())
            os.replace(tmp, target)
        totals["completed"] += 1
    emit(stage="produce", n=args.n, counts=dict(totals),
         status="PRODUCED" if not totals["partial"] else "PARTIAL")
    return 0 if not totals["partial"] else 124


def project(args, pc, model, manifest, fit, outer, groups, out, end):
    ctx.prec = args.check_bits
    checker = Checker(args, manifest, fit, outer, end)
    hard = {("near_dl", i) for i in HARD[args.n]}
    if args.include_hard:
        for s, i, root in roots(groups):
            if (s, i) in hard:
                path = seed(args, s, i)
                need(path is not None, f"missing hard tape {i}")
                result = scan(path, s, i, root, manifest, checker, end)
                need(not result["open"], f"open hard tape {i}")
                emit(stage="hard_independent_replay", n=args.n, index=i, **result)

    rng = Random(157+args.n)
    total = [0., 0., 0.]
    censored = False
    for group in groups:
        s, start, _, _, size = group
        population = [i for i in range(start, start+size) if (s, i) not in hard]
        if not population:
            continue
        sample = set(rng.sample(population, min(args.samples, len(population))))
        measured = []
        for _, i, root in roots([group]):
            if i not in sample:
                continue
            guard(end)
            try:
                ctx.prec = args.precision
                path, work = pc.advance(model, None, out/"pilot", s, i, args,
                                        min(end, monotonic()+args.cell_seconds))
                ctx.prec = args.check_bits
                result = scan(path, s, i, root, manifest, checker, end)
                emit(stage="projection_cell", n=args.n, stratum=s, index=i,
                     producer=work, replay=result)
                if not result["open"]:
                    measured.append((work["cpu_s"], result["cpu_s"], result["nodes"]))
            except (ValueError, pc.p.Cap) as exc:
                emit(stage="projection_cell", n=args.n, stratum=s, index=i,
                     status="CENSORED", reason=str(exc))
        if len(measured) != len(sample):
            censored = True
            emit(stage="projection_slab", stratum=s, first=start,
                 status="CENSORED", completed=len(measured), sampled=len(sample))
            continue
        subtotal = [len(population)*sum(col)/len(sample) for col in zip(*measured)]
        total = [a+b for a, b in zip(total, subtotal)]
        emit(stage="projection_slab", stratum=s, first=start, population=len(population),
             samples=len(sample), produce_cpu_h=subtotal[0]/3600,
             replay_cpu_h=subtotal[1]/3600, nodes=round(subtotal[2]))
    emit(stage="project", n=args.n, scope="short_edge_bulk",
         status="CENSORED" if censored else "ESTIMATE",
         closed_slab_produce_cpu_h=total[0]/3600,
         closed_slab_replay_cpu_h=total[1]/3600, closed_slab_nodes=round(total[2]))
    return 124 if censored else 0


def check(args, raw, fit, outer, groups, out, end):
    data = (out/"manifest.json").read_bytes()
    need(args.pin and digest(data) == args.pin, "manifest does not match --pin")
    manifest = json.loads(data)
    need(manifest["format"] == "pc157-v1" and manifest["scope"] == "short_edge"
         and manifest["n"] == args.n and manifest["fit_sha256"] == digest(raw)
         and manifest["sources"] == pin_files()
         and manifest["pieces"] == args.pieces
         and manifest["precision"] == args.precision,
         "manifest provenance failed")
    canonical_fit = json.dumps([str(v) for v in fit],
                               separators=(",", ":"), allow_nan=False).encode()
    need(manifest["coeff_sha256"] == digest(canonical_fit), "transfer mismatch")
    ctx.prec = args.check_bits
    checker = Checker(args, manifest, fit, outer, end)

    hard = {("near_dl", i) for i in HARD[args.n]}
    folder = out/"tapes"
    if not args.hard_only:
        expected = {tape_name(s, i) for s, i, _ in roots(groups)}
        found = {p.name for p in folder.glob("*.gz")}
        need(found == expected,
             f"tape census mismatch: missing={len(expected-found)} extra={len(found-expected)}")
    h = sha256(data)
    nodes = cells = 0
    for s, i, root in roots(groups):
        if args.hard_only and (s, i) not in hard:
            continue
        path = folder/tape_name(s, i)
        if args.hard_only and not path.is_file():
            path = seed(args, s, i)
            need(path is not None, f"missing hard tape {i}")
        result = scan(path, s, i, root, manifest, checker, end)
        need(not result["open"], f"{s}/{i}: unresolved leaf")
        h.update(canonical([s, i, result["digest"], result["nodes"]])+b"\n")
        cells += 1
        nodes += result["nodes"]
        if args.hard_only:
            emit(stage="hard_independent_replay", n=args.n, index=i, **result)
    emit(stage="check", n=args.n, cells=cells, nodes=nodes, index_sha256=h.hexdigest(),
         status="HARD_ACCEPT" if args.hard_only else "FULL_ACCEPT_SHORT_EDGE",
         manifest_sha256=args.pin, checker_sha256=digest(Path(__file__).read_bytes()),
         flint=flint.__version__, check_bits=args.check_bits)
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("produce", "check", "project"))
    p.add_argument("--n", type=int, choices=tuple(HARD), required=True)
    p.add_argument("--fit", type=Path, default=HERE/"pc148"/"long")
    p.add_argument("--seed", type=Path, default=HERE/"pc152")
    p.add_argument("--out", type=Path, default=HERE/"pc157")
    p.add_argument("--seconds", type=float, default=14400)
    p.add_argument("--cell-seconds", type=float, default=120)
    p.add_argument("--samples", type=int, default=12)
    p.add_argument("--precision", type=int, default=160)
    p.add_argument("--check-bits", type=int, default=256)
    p.add_argument("--pieces", type=int, default=8)
    p.add_argument("--quantum", type=int, default=512)
    p.add_argument("--max-depth", type=int, default=168)
    p.add_argument("--retry", type=int, default=6)
    p.add_argument("--pin")
    p.add_argument("--hard-only", action="store_true")
    p.add_argument("--include-hard", action="store_true")
    args = p.parse_args()
    if min(args.seconds, args.cell_seconds, args.samples, args.pieces,
           args.quantum, args.max_depth) <= 0 or args.retry < 0:
        p.error("invalid budget or depth")
    ctx.threads = 1
    end = monotonic()+args.seconds
    out = args.out/f"n{args.n}"
    pc = None
    try:
        raw, fit = fit_data(args)
        outer, groups = grid(args.n)
        if args.mode == "check":
            return check(args, raw, fit, outer, groups, out, end)
        pc, model, manifest = configure_producer(args, end, raw, fit, out, groups)
        if args.mode == "produce":
            return produce(args, pc, model, manifest, out, groups, end)
        return project(args, pc, model, manifest, fit, outer, groups, out, end)
    except Deadline:
        emit(stage=args.mode, n=args.n, status="CAPPED")
        return 124
    except (ValueError, EOFError, OSError) as exc:
        emit(stage=args.mode, n=args.n, status="FAILED", reason=str(exc))
        return 1
    except Exception as exc:
        # Also classify a PC152 deadline raised during producer initialization.
        module = pc if pc is not None else sys.modules.get("pc152")
        if module is not None and isinstance(exc, module.p.Cap):
            emit(stage=args.mode, n=args.n, status="CAPPED")
            return 124
        raise


if __name__ == "__main__":
    raise SystemExit(main())
