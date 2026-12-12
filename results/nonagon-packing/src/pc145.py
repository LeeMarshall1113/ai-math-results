import ctypes; k=ctypes.windll.kernel32; h=ctypes.c_void_p(-1); k.SetPriorityClass(h,0x40); k.SetProcessAffinityMask(h,0xFFF0)
"""Uniform DR4/DF2 short-edge certificates with explicit KK contact curves."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil, prod
import os
from pathlib import Path
from random import Random
import sys
from time import monotonic

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"
sys.dont_write_bytecode = True

import numpy as np
from flint import arb, arb_mat, arb_series, ctx, fmpq, fmpq_poly
from scipy.optimize import linprog

import pc140 as p
if not hasattr(p, "canonical"):
    p.canonical = lambda v: json.dumps(v, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
import pc143 as previous


HERE = Path(__file__).resolve().parent
Q, KEYS = p.Q, p.KEYS
W = (0, 2, 3, 4, 5)
ZERO, ONE = arb(0), arb(1)


def mid(a):
    return float(a.mid())


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def source_pins():
    return {file: sha(HERE / file) for file in ("pc140.py", "pc143.py", "pc145.py")}


def specs(n):
    if n == 9:
        return (
            ((1, 3), (0, 1, 2), 1, (0, 1, 2), (-1, -1, 0),
             ((0, 2, 6, 0), (1, 0, 8, 3), (1, 2, 7, 2),
              (2, 0, 1, 5), (2, 1, 2, 7))),
            ((7, 6), (0, 1, 2), -1, (0, 1, 2), (0, 0, -1),
             ((0, 2, 5, 1), (1, 0, 0, 4), (1, 2, 7, 2),
              (2, 0, 1, 5), (2, 1, 3, 6))),
        )
    i, j, order, sign, turns, contacts = p.SPECS[n]
    return (
        ((i, j), order, sign, order, (turns,)*3, contacts),
        ((n-1-i, n-1-j), order, -sign, order, (turns,)*3, contacts),
    )


def raw_contacts(n, index, spec):
    _, _, sign, mapping, turns, rows = spec
    if n != 9 and index == 1:
        top = raw_contacts(n, 0, specs(n)[0])
        return tuple((i, j, (-m-int(j == 2)) % n, (-k-1-int(i == 2)) % n)
                     for i, j, m, k in top)
    return tuple((mapping[i], mapping[j], (sign*(m-turns[j])) % n,
                  (k-turns[i] if sign == 1 else turns[i]-k-1) % n)
                 for i, j, m, k in rows)


def chord(n, edges, t, trig):
    v = lambda k: trig(2*(k % n))
    i, j = edges
    h = (n-1)//2
    d = p.add(p.sub(v(0), v(h)), p.scale(p.sub(v(h), v(h+1)), t))
    e, f = p.sub(v(i+1), v(i)), p.sub(v(j), v(j+1))
    rhs = p.add(p.scale(d, fmpq(1, 2)), p.sub(v(j), v(i)))
    det = p.cross(e, f)
    a, b = p.cross(rhs, f), p.cross(e, rhs)
    return d, p.add(p.scale(v(i), det), p.scale(e, a)), det, a, b


def certify_contact_identities(n, edge_specs, contacts):
    X = fmpq_poly([0, 1])
    modulus = (X**12-X**6+1 if n == 9 else
               fmpq_poly([(-1)**(j//2) if j % 2 == 0 else 0 for j in range(2*n-1)]))
    power = lambda j: X**(j % (4*n)) % modulus
    zero = fmpq_poly([])

    def trig(k):
        a, b = power(2*k), power(-2*k)
        return (a+b)*fmpq(1, 2), ((a-b)*power(-n)*fmpq(1, 2)) % modulus

    for spec, rows in zip(edge_specs, contacts):
        for t in (0, 1):
            d, q, det, _, _ = chord(n, spec[0], t, trig)
            C = ((zero, zero), p.scale(d, det), p.scale(q, 2))
            for i, j, m, k in rows:
                a, b = int(i == 2)+2*k+1, int(j == 2)+2*m
                residue = p.dot(trig(a), p.sub(C[j], C[i]))
                residue += (trig(b-a)[0]-trig(1)[0])*det
                p.need(residue % modulus == zero, "KK affine contact identity failed")


def angular_rows(n, pangle, u, r, a, b, keys):
    def angular(x):
        x = n*x
        return (x*0+1, x.cos(), x.sin(), (2*x).cos(), (2*x).sin())

    A, B = angular(a), angular(b)
    x = (2*r-2*u-4)/(4-2*u)
    radial = [x*0+1, x]
    for _ in range(3):
        radial.append(2*x*radial[-1]-radial[-2])
    return {key: radial[k]*(A[i]*B[j]-p.SIGNS[i]*p.SIGNS[j]*A[j]*B[i])
            for key in keys for k, i, j in (key,)}


class Family:
    def __init__(self, n):
        self.n = n
        self.p = arb.pi()/n
        self.u = self.p.cos()
        self.L = 1+self.u
        self.cutoff = 2*self.u*arb(2).sqrt()
        edge_specs = specs(n)
        contacts = [raw_contacts(n, j, spec) for j, spec in enumerate(edge_specs)]
        certify_contact_identities(n, edge_specs, contacts)

        def trig(k):
            a = self.p*k
            return a.cos(), a.sin()

        def point(pair, t):
            d, q, det, a, b = chord(n, pair, t, trig)
            p.need(det > 0 or det < 0, "KK chord denominator unresolved")
            return d, p.scale(q, 2/det), (a/det, b/det)

        top = [point(edge_specs[0][0], t) for t in (0, 1)]
        bottom = [point(edge_specs[1][0], t) for t in (0, 1)]
        d0 = top[0][0]
        dd = p.sub(top[1][0], d0)
        w0 = p.sub(top[0][1], bottom[0][1])
        dw = p.sub(p.sub(top[1][1], bottom[1][1]), w0)
        second = p.cross(dd, dw)
        p.need(second > 0 and dd[1] > 0, "KK parameter curvature unresolved")
        t0 = (-(p.cross(d0, dw)+p.cross(dd, w0))/(2*second)
              if n == 9 else arb(1)/2)
        self.s0 = d0[1]+t0*dd[1] if n == 9 else arb(0)
        p.need(t0 > 0 and t0 < 1, "KK reference is not interior")
        self.charts = []
        for j, (spec, rows, ends) in enumerate(zip(edge_specs, contacts, (top, bottom))):
            _, q, params = point(spec[0], t0)
            p.need(all(a > 0 and a < 1 for a in params), "inactive KK chord")
            slope = p.scale(p.sub(ends[1][1], ends[0][1]), 1/dd[1])
            chart = Chart(self, q, slope, rows, spec[1], spec[2], 1 if j == 0 else -1)
            self.charts.append(chart)
        self.critical = sum(chart.path(self.s0, ())[0] for chart in self.charts)/2

    def jets(self):
        chart = self.charts[0]
        a, rows = chart.path(arb_series([self.s0, ONE], prec=3), KEYS)
        orders = (0, 1) if self.n == 9 else (1,)
        equations = [[p.coef(rows[k], j) for k in KEYS] for j in orders]
        rhs = [(self.critical if j == 0 else ZERO)-p.coef(a, j) for j in orders]
        options = []
        for pivots in combinations(range(len(KEYS)), len(orders)):
            matrix = arb_mat([[row[k] for k in pivots] for row in equations])
            det = matrix.det()
            if det > 0 or det < 0:
                options.append((mid(abs(det).lower()), pivots, matrix))
        p.need(options, "exact flex pivot is unresolved")
        _, pivots, matrix = max(options, key=lambda a: a[0])
        return equations, rhs, pivots, matrix


class Chart:
    def __init__(self, family, q, slope, contacts, order, reflection, hand):
        self.f = family
        self.q, self.slope, self.contacts = q, slope, contacts
        self.order, self.reflection, self.hand = order, reflection, hand
        z = self.curve(family.s0)
        C, T = self.state(z)
        i, j, k = order
        e, w = p.sub(C[j], C[i]), p.sub(C[k], C[i])
        r = p.dot(e, e).sqrt()
        phi = arb.atan2(e[1], e[0])
        x, y = p.dot(e, w)/r, reflection*p.cross(e, w)/r
        p.need(r*r > p.dot(w, w) and r*r > p.dot(p.sub(w, e), p.sub(w, e))
               and x > 0 and 2*x < r and y > 0, "canonical DL frame unresolved")
        self.unwrapped = tuple(reflection*(T[i]-phi) for i in order)
        self.canonical = (r, x, y, *self.unwrapped)
        self.phi = tuple(arb.atan2(C[j][1]-C[i][1], C[j][0]-C[i][0]) for i, j in p.EDGES)
        self.axes = tuple((a.cos(), a.sin()) for a in self.phi)

    def curve(self, s):
        q = p.add(self.q, p.scale(self.slope, s-self.f.s0))
        return (s*0+self.f.L, s, *q, s*0, s*0+self.f.p)

    def state(self, z):
        a, b, x, y, t, w = z
        return ((a*0, a*0), (a, b), (x, y)), (a*0, t, w)

    def g(self, z, row, axis=None):
        i, j, m, k = row
        k = k if axis is None else axis
        C, T = self.state(z)
        dx, dy = p.sub(C[j], C[i])
        a = T[i]+(2*k+1)*self.f.p
        angle = T[j]+2*m*self.f.p-a
        return dx*a.cos()+dy*a.sin()+angle.cos()-self.f.u

    def path(self, s, keys):
        z = self.curve(s)
        C, _ = self.state(z)
        r = (self.f.L**2+s**2).sqrt()
        a = -(s/self.f.L).atan()
        rows = angular_rows(self.f.n, self.f.p, self.f.u, r, a, a, keys)
        return self.hand*p.cross(C[1], C[2])/2, {k: self.hand*v for k, v in rows.items()}

    def objective(self, z, keys):
        C, T = self.state(z)
        out = {k: z[0]*0 for k in keys}
        for (i, j), phi, (c, s) in zip(p.EDGES, self.phi, self.axes):
            dx, dy = p.sub(C[j], C[i])
            r = (dx**2+dy**2).sqrt()
            direction = phi + ((dy*c-dx*s)/(dx*c+dy*s)).atan()
            rows = angular_rows(self.f.n, self.f.p, self.f.u, r,
                                T[i]-direction, T[j]-direction, keys)
            for k in keys:
                out[k] += self.hand*rows[k]
        return self.hand*p.cross(C[1], C[2])/2, out

    def coordinates(self, X):
        d, x, y, *t = X
        C = ((ZERO, ZERO), (d, ZERO), (x, y))
        period = 2*self.f.p
        T = [a+period*round(mid((b-a)/period)) for a, b in zip(t, self.unwrapped)]
        raw = tuple(self.order.index(i) for i in range(3))
        i = raw[0]
        alpha = -self.reflection*T[i]
        sn, cs = alpha.sin_cos()

        def position(j):
            dx, dy = p.sub(C[j], C[i])
            dy *= self.reflection
            return cs*dx-sn*dy, sn*dx+cs*dy

        a, b = raw[1:]
        return (*position(a), *position(b),
                self.reflection*(T[a]-T[i]), self.reflection*(T[b]-T[i]))

    def gradient_data(self, z, keys):
        jets = [p.series(z, tuple(arb(int(i == j)) for i in range(6))) for j in W]
        matrix = arb_mat([[p.coef(self.g(v, c), 1) for v in jets] for c in self.contacts])
        terms = []
        for v in jets:
            a, rows = self.objective(v, keys)
            terms.append([p.coef(a, 1), *(p.coef(rows[k], 1) for k in keys)])
        return matrix, terms

    def certify(self, s, widths, model):
        z = list(self.curve(s))
        for j, bound in zip(W, widths):
            z[j] += (-bound).union(bound)
        C, _ = self.state(z)
        for (i, j), (c, t) in zip(p.EDGES, self.axes):
            dx, dy = p.sub(C[j], C[i])
            if not dx*c+dy*t > 0:
                return False
        if not all(self.g(z, row, axis) < 0 for row in self.contacts
                   for axis in range(self.f.n) if axis != row[3]):
            return False
        J, gradients = self.gradient_data(z, model.keys)
        # An interval inverse encloses the solve for every average Jacobian
        # and objective gradient along the fixed-s transverse segment.
        if J.det().contains(0):
            return False
        try:
            gradient = arb_mat([[row[0]+sum(a*model.coeff[k]
                                           for k, a in zip(model.keys, row[1:]))]
                                for row in gradients])
            weights = J.transpose().solve(gradient)
        except (ValueError, ZeroDivisionError):
            return False
        if not all(weights[i, 0] > 0 for i in range(5)):
            return False
        a, rows = self.path(arb_series([s, ONE], prec=3), model.keys)
        return p.coef(a, 2)+sum(model.coeff[k]*p.coef(rows[k], 2)
                               for k in model.keys) > 0


def jet_map(family):
    E, rhs, pivots, matrix = family.jets()
    free = [j for j in range(len(KEYS)) if j not in pivots]
    affine = matrix.solve(arb_mat([
        [b, *(-row[j] for j in free)] for row, b in zip(E, rhs)
    ]))
    lift, base = np.eye(len(KEYS))[:, free], np.zeros(len(KEYS))
    for i, j in enumerate(pivots):
        base[j] = mid(affine[i, 0])
        lift[j] = [mid(affine[i, k+1]) for k in range(len(free))]
    return E, rhs, pivots, matrix, free, lift, base


class Model(p.Model):
    def __init__(self, family, raw, guard):
        self.family = family
        self.g = p.Geometry.__new__(p.Geometry)
        g = self.g
        g.n, g.p, g.u, g.cutoff = family.n, family.p, family.u, family.cutoff
        g.crit = family.critical
        def representative(x):
            return x - int(mid(x/(2*g.p))//1)*2*g.p
        ref = family.charts[0].canonical
        g.z0 = (*ref[:3], *(representative(a) for a in ref[3:]))
        E, rhs, pivots, matrix, free, _, _ = jet_map(family)
        c = [p.aq(x) for x in raw]
        sol = matrix.solve(arb_mat([[b-sum(row[j]*c[j] for j in free)]
                                    for row, b in zip(E, rhs)]))
        for i, j in enumerate(pivots):
            c[j] = sol[i, 0]
        self.coeff = dict(zip(KEYS, c))
        self.keys = tuple(k for k, v in self.coeff.items() if not v.is_zero())
        self.l1 = sum(abs(v) for v in c)
        raw_payload = json.dumps([str(x) for x in raw],
                                 separators=(",", ":"), allow_nan=False).encode()
        self.source_hash = sha256(raw_payload).hexdigest()
        self.atlas = [[] for _ in family.charts]
        self.guard = guard

    def gap(self, z):
        rows = self.g.rows(z, self.keys)
        return z[0]*z[2]/2-self.g.crit+sum(self.coeff[k]*rows[k] for k in self.keys)

    def atlas_build(self):
        for chart, entries in zip(self.family.charts, self.atlas):
            for radius in map(Q, (".04", ".02", ".01", ".005", ".0025", ".00125")):
                for power in range(5, 17):
                    self.guard()
                    width = Q(1, 2**power)
                    if any(r >= radius and w >= width for r, w in entries):
                        break
                    # A fixed one-dimensional partition certifies the
                    # entire flex interval at this transverse width.
                    edges = [-radius+2*radius*j/8 for j in range(9)]
                    ok = True
                    for a, b in zip(edges, edges[1:]):
                        self.guard()
                        s = self.family.s0+p.enclosure(a, b)
                        if not chart.certify(s, (p.aq(width),)*5, self):
                            ok = False
                            break
                    if ok:
                        entries.append((radius, width))
                        break

    def chart_leaf(self, X, direct=False):
        for chart, entries in zip(self.family.charts, self.atlas):
            z = chart.coordinates(X)
            r = abs(z[1]-self.family.s0).upper()
            curve = chart.curve(z[1])
            widths = tuple(abs(z[j]-curve[j]).upper() for j in W)
            if any(r <= p.aq(a) and all(w <= p.aq(b) for w in widths)
                   for a, b in entries):
                return True
            # Use a local certificate sized to a specific hard box.
            # Include s0 in the arc so Taylor starts at the exact stationary point.
            if direct and r < p.aq(Q(".05")) and max(widths) < p.aq(Q(".03")):
                s = z[1].union(self.family.s0)
                if chart.certify(s, widths, self):
                    return True
        return False

    def leaf(self, tag, box, X):
        if tag == p.DL:
            return self.chart_leaf(X)
        if tag == p.CONTACT:
            return self.chart_leaf(X, direct=True)
        if tag == p.TAYLOR:
            if self.taylor(box) > 0:
                return True
            return max(b-a for a, b in box) <= Q(1, 512) and (
                previous.Model.centered(self, box, self.gap) > 0
            )
        return super().leaf(tag, box, X)


def float_features(n, z):
    d, x, y, *t = z.T
    result = np.zeros((len(z), len(KEYS)))
    u = np.cos(np.pi/n)
    for (i, j), (r, phi) in zip(p.EDGES, (
        (d, np.zeros_like(d)),
        (np.hypot(d-x, y), np.pi/2+np.arctan((d-x)/y)),
        (np.hypot(x, y), -np.pi/2-np.arctan(x/y)),
    )):
        radial = np.polynomial.chebyshev.chebvander((2*r-2*u-4)/(4-2*u), 4)
        def angular(t0):
            a = n*(t0-phi)
            return (np.ones_like(a), np.cos(a), np.sin(a), np.cos(2*a), np.sin(2*a))
        A, B = angular(t[i]), angular(t[j])
        result += np.column_stack([
            radial[:, k]*(A[l]*B[m]-p.SIGNS[l]*p.SIGNS[m]*A[m]*B[l])
            for k, l, m in KEYS
        ])
    return result


def fit(family, old, args, end):
    _, _, pivots, _, free, lift, base = jet_map(family)
    geom, sampler, _ = previous.load_sampler()
    n = family.n
    refs = np.array([f["z"] for c, t in geom.instances(geom.double_lattice(n))
                     for f in geom.frames(c, t, n)])
    rng = np.random.default_rng(14500+n)
    z = np.vstack([sampler(n, refs, rng, count, end, s)
                   for s, count in zip(p.STRATA, (6000, 3000, 5000))])
    F = float_features(n, z)
    gap = z[:, 0]*z[:, 2]/2-mid(family.critical)
    delta = z[:, None, :]-refs[None, :, :]
    period = 2*np.pi/n
    delta[:, :, 3:] = (delta[:, :, 3:]+period/2) % period-period/2
    weight = np.minimum(1, (delta**2).sum(2).min(1)/.3**2)
    J, rhs = [], []
    for chart in family.charts:
        matrix, grad = chart.gradient_data(chart.curve(family.s0), KEYS)
        lam = matrix.transpose().solve(arb_mat(grad))
        J.extend([[mid(lam[i, j]) for j in range(1, len(KEYS)+1)] for i in range(5)])
        rhs.extend([mid(lam[i, 0])-.001 for i in range(5)])
        a, rows = chart.path(arb_series([family.s0, ONE], prec=3), KEYS)
        J.append([2*mid(p.coef(rows[k], 2)) for k in KEYS])
        rhs.append(2*mid(p.coef(a, 2))-.002)
    J, rhs = np.array(J), np.array(rhs)
    m, k = len(free), len(KEYS)
    budget = 2*sum(abs(float(x)) for x in old)
    A = np.vstack((
        np.c_[-F@lift, np.zeros((len(z), k)), weight],
        np.c_[lift, -np.eye(k), np.zeros(k)],
        np.c_[-lift, -np.eye(k), np.zeros(k)],
        np.r_[np.zeros(m), np.ones(k), 0][None, :],
        np.c_[-J@lift, np.zeros((len(J), k)), np.zeros(len(J))],
    ))
    b = np.r_[gap+F@base, -base, base, budget, rhs+J@base]
    left = end-monotonic()
    if left <= 0:
        raise p.Cap
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Unrecognized options detected")
        result = linprog(np.r_[np.zeros(m+k), -1], A_ub=A, b_ub=b,
                         bounds=[(None, None)]*m+[(0, None)]*k+[(None, None)],
                         method="highs", options={"threads": 1, "time_limit": left})
    p.need(result.success, f"maximin LP did not solve: {result.message}")
    exact = [Q(0)]*k
    for j, value in zip(free, result.x[:m]):
        exact[j] = Q.from_float(float(value))
    p.emit(stage="fit", n=n, margin=float(result.x[-1]), pivots=pivots, train_rows=len(z))
    return exact, sampler, refs


def grid(n, stratum):
    if n == 13:
        return tuple(p.grid_rows(stratum))
    # Exact partition. The near band is scheduled by center distance
    # from the two KK points rather than by clipping orientation seams.
    hi = Q(".7" if n == 9 else ".58")
    outer = [(Q("1.85"), Q("2.75")), (Q(0), Q("1.375")),
             (Q(".85"), Q("2.75")), *((Q(0), hi),)*3]
    edges = {"near_dl": (Q("1.85"), Q("2.04")),
             "mixed": (Q("2.04"), Q("2.65")),
             "cutoff": (Q("2.65"), Q("2.75"))}
    outer[0] = edges[stratum]
    widths = ((Q(".08"),)*6 if stratum == "near_dl" else p.GRID)
    sizes = tuple(ceil((b-a)/w) for (a, b), w in zip(outer, widths))
    return ((tuple(outer), sizes, prod(sizes)),)


def cell(n, stratum, index):
    p.need(type(index) is int and index >= 0, "invalid grid index")
    for root, counts, size in grid(n, stratum):
        if index >= size:
            index -= size
            continue
        box = []
        for (lo, hi), count in zip(root, counts):
            index, j = divmod(index, count)
            h = (hi-lo)/count
            box.append((lo+h*j, lo+h*(j+1)))
        return tuple(box)
    raise ValueError("grid index out of range")


def hard_cells(model):
    n = model.family.n
    if n == 13:
        return {("near_dl", 337), ("near_dl", 364)}
    out = set()
    period = 2*model.g.p
    for chart in model.family.charts:
        z = chart.canonical
        wrapped = [mid(a-period*int(mid(a/period)//1)) for a in z[3:]]
        for angles in product(*[(a, a+mid(period), a-mid(period)) for a in wrapped]):
            point = (*map(mid, z[:3]), *angles)
            s = "near_dl"
            index = 0
            for root, counts, _ in grid(n, s):
                if all(float(a)-1e-12 <= x <= float(b)+1e-12
                       for (a, b), x in zip(root, point)):
                    step = 1
                    for (a, b), k, x in zip(root, counts, point):
                        j = min(k-1, max(0, int((x-float(a))/float(b-a)*k)))
                        index += step*j
                        step *= k
                    out.add((s, index))
    return out


def header(model, s, i):
    box = cell(model.family.n, s, i)
    # Reuse pc140's binary tape writer. The production root is explicit;
    # pc145's verifier additionally reconstructs it from the grid index.
    return dict(magic="PC145-1", scope="blind_microbox", n=model.family.n,
                stratum=s, index=i, root=[[str(a), str(b)] for a, b in box],
                coeff_sha256=model.source_hash, sources=source_pins(), precision=ctx.prec)


def replay(model, path, guard):
    with gzip.open(path, "rb") as file:
        first = file.readline(32768)
        h = json.loads(first)
        p.need(h == header(model, h["stratum"], h["index"]), "wrong grid or inputs")
        stack = [cell(model.family.n, h["stratum"], h["index"])]
        digest = sha256(first)
        opened = nodes = 0
        while stack:
            if nodes % 128 == 0:
                guard()
            raw = file.read(1)
            p.need(len(raw) == 1, "truncated tape")
            digest.update(raw)
            nodes += 1
            box = stack.pop()
            tag = raw[0]
            if tag < 6:
                a, b = p.split(box, tag)
                stack.extend((b, a))
            elif tag == p.OPEN:
                opened += 1
            else:
                p.need(model.leaf(tag, box, tuple(p.enclosure(a, b) for a, b in box)),
                       f"unverified record {nodes}")
        p.need(file.read(33) == bytes((p.END,))+digest.digest() and not file.read(1),
               "bad tape footer")
    return dict(status="CELL_ACCEPT" if not opened else "PARTIAL_REPLAY",
                tape=str(path), nodes=nodes, open=opened)


def run(args):
    end = monotonic()+args.seconds
    guard = p.deadline_guard(end)
    family = Family(args.n)
    args.out = args.out / f"n{args.n}"
    args.out.mkdir(parents=True, exist_ok=True)
    fit_path = args.out / "fit.json"
    old_path = HERE/"p122_sweep"/f"n{args.n}"/f"n{args.n}_dr4_df2_f.npy"
    old = list(p.raw_coefficients(old_path).values())
    if args.mode == "fit":
        raw, sampler, refs = fit(family, old, args, end)
    elif fit_path.exists() and not args.old:
        raw = [Q(x) for x in json.loads(fit_path.read_text(encoding="utf-8"))["base"]]
    else:
        raw = old
    model = Model(family, raw, guard)
    model.atlas_build()
    p.emit(stage="atlas", n=args.n, jet_rank=len(family.jets()[2]),
           charts=[[[str(r), str(w)] for r, w in entries] for entries in model.atlas])
    if args.mode == "fit":
        p.need(all(model.atlas), "frozen fit did not certify both local charts")
        p.need(not fit_path.exists(), "fit.json already exists; use a different output root")
        fit_path.write_text(json.dumps({"base": list(map(str, raw))})+"\n", encoding="utf-8")
        c = np.array([mid(model.coeff[k]) for k in KEYS])
        rng = np.random.default_rng(14509+args.n)
        for s in p.STRATA:
            z = sampler(args.n, refs, rng, 5000, end, s)
            gap = z[:, 0]*z[:, 2]/2-mid(family.critical)+float_features(args.n, z)@c
            p.emit(stage="fresh_blind", n=args.n, stratum=s, min_raw=float(gap.min()))
        return 0
    if args.mode == "check":
        p.need(args.tape, "check needs at least one tape")
        results = [replay(model, name, guard) for name in args.tape]
        for result in results:
            p.emit(**result)
        return 124 if any(row["open"] for row in results) else 0

    strata = (args.stratum,) if args.stratum else p.STRATA
    hard = sorted(k for k in hard_cells(model)
                  if k[0] in strata and args.start <= k[1] < args.stop)
    if args.mode == "local":
        passed = True
        for s, i in hard:
            guard()
            X = tuple(p.enclosure(a, b) for a, b in cell(args.n, s, i))
            ok = model.chart_leaf(X, direct=True)
            p.emit(stage="hard_cell", stratum=s, index=i,
                   status="CHART_COVERS_CELL" if ok else "CHART_PARTIAL")
            passed &= ok
        return 0 if hard and passed else 124

    chosen, pop = {}, {}
    for s in strata:
        total = sum(row[2] for row in grid(args.n, s))
        pool = [(s, i) for i in range(args.start, min(args.stop, total))
                if (s, i) not in hard]
        pop[s] = len(pool)
        chosen[s] = (Random(145+p.STRATA.index(s)).sample(pool, min(args.samples, len(pool)))
                     if args.mode == "project" else pool)
    todo = [*hard, *(key for s in strata for key in chosen[s])]
    rows = {}
    for s, i in todo:
        if monotonic() >= end:
            break
        name = args.out / f"{s}-{i}.pc145.gz"
        result = p.produce(model, header(model, s, i), args,
                           min(end, monotonic()+args.cell_seconds), name)
        rows[s, i] = result
        p.emit(stage="grid", n=args.n, stratum=s, index=i, hard=(s, i) in hard, **result)
    complete = len(rows) == len(todo) and all(r["open"] == 0 for r in rows.values())
    if args.mode == "project":
        total = None
        if complete:
            total = sum(rows[k]["cpu_s"] for k in hard)
            for s in strata:
                if chosen[s]:
                    total += pop[s]/len(chosen[s])*sum(rows[k]["cpu_s"] for k in chosen[s])
        p.emit(stage="projection", status="ESTIMATE" if complete else "CENSORED",
               hard=hard, hard_closed=sum(k in rows and rows[k]["open"] == 0 for k in hard),
               measured_cpu_s=sum(r["cpu_s"] for r in rows.values()),
               projected_cpu_h=None if total is None else total/3600)
    else:
        p.emit(status="SELECTED_GRID_CLOSED" if complete else "SELECTED_GRID_PARTIAL",
               requested=len(todo), closed=sum(r["open"] == 0 for r in rows.values()))
    return 0 if complete else 124


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fit", "local", "project", "full", "check"))
    parser.add_argument("--n", type=int, choices=(9, 11, 13), default=13)
    parser.add_argument("--out", type=Path, default=HERE/"pc145")
    parser.add_argument("--seconds", type=float, default=1800)
    parser.add_argument("--cell-seconds", type=float, default=300)
    parser.add_argument("--max-depth", type=int, default=168)
    parser.add_argument("--samples", type=int, default=12)
    parser.add_argument("--precision", type=int, default=160)
    parser.add_argument("--stratum", choices=p.STRATA)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--stop", type=int, default=10**9)
    parser.add_argument("--old", action="store_true")
    parser.add_argument("--tape", type=Path, action="append")
    args = parser.parse_args()
    p.need(min(args.seconds, args.cell_seconds, args.samples, args.max_depth) > 0
           and 0 <= args.start < args.stop and args.precision >= 128, "invalid budget")
    ctx.prec, ctx.threads = args.precision, 1
    try:
        return run(args)
    except (p.Cap, TimeoutError):
        p.emit(status="CAP", n=args.n)
        return 124


if __name__ == "__main__":
    raise SystemExit(main())
