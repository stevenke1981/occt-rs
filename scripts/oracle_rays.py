"""Volume and area of a stress_boolean case, computed from the operands alone.

Neither Boolean engine is involved: the volume sums the length of parallel
lines inside the set the operations define, and the area the parts of every
operand surface that separate inside from outside. Box, cylinder, ball and the
periodic_prism fixture are supported. Settles a disagreement between occt-rs
and Open CASCADE to about 5 parts per million.

    python scripts/oracle_rays.py case.txt STEP [--grid 4000] [--fixtures DIR]

`case.txt` holds one line of the stress_boolean case format.

The values it gave for the cases where Open CASCADE is wrong are recorded in
`PROVEN` in stress_boolean.py. Volumes are good to about 5e-6 relative and
areas to about 1e-5.
"""

import argparse
import math

import numpy as np


class Frame:
    def __init__(self, o, z, x):
        self.o = np.array(o, float)
        self.z = np.array(z, float) / np.linalg.norm(z)
        x = np.array(x, float)
        x -= self.z * x.dot(self.z)
        self.x = x / np.linalg.norm(x)
        self.y = np.cross(self.z, self.x)
        self.m = np.stack([self.x, self.y, self.z])

    def local(self, p):
        return (p - self.o) @ self.m.T

    def world(self, q):
        return self.o + q @ self.m


def slab(o, d, lo, hi):
    """Parameters of the line o + t d between two parallel planes."""
    if abs(d) < 1e-15:
        inside = (o > lo) & (o < hi)
        return np.where(inside, -np.inf, np.inf), np.where(inside, np.inf, -np.inf)
    a, b = (lo - o) / d, (hi - o) / d
    return np.minimum(a, b), np.maximum(a, b)


def quadratic(a, b, c):
    """Where a t^2 + 2 b t + c <= 0, for a >= 0."""
    if a < 1e-15:
        inside = c < 0
        return np.where(inside, -np.inf, np.inf), np.where(inside, np.inf, -np.inf)
    disc = b * b - a * c
    root = np.sqrt(np.maximum(disc, 0))
    empty = disc <= 0
    return np.where(empty, np.inf, (-b - root) / a), np.where(empty, -np.inf, (-b + root) / a)


class Box:
    def __init__(self, frame, size):
        self.f, self.size = frame, size

    def inside(self, p):
        q = self.f.local(p)
        return np.all((q > 0) & (q < np.array(self.size)), axis=-1)

    def interval(self, o, d):
        q, e = self.f.local(o), self.f.m @ d
        t0, t1 = -np.inf, np.inf
        for k in range(3):
            a, b = slab(q[..., k], e[k], 0.0, self.size[k])
            t0, t1 = np.maximum(t0, a), np.minimum(t1, b)
        return t0, t1

    def surfaces(self):
        for k in range(3):
            i, j = [a for a in range(3) if a != k]
            for side in (0.0, self.size[k]):
                def patch(u, v, i=i, j=j, k=k, side=side):
                    q = np.zeros(u.shape + (3,))
                    q[..., i], q[..., j], q[..., k] = u * self.size[i], v * self.size[j], side
                    n = np.zeros(3)
                    n[k] = 1.0
                    return self.f.world(q), np.broadcast_to(n @ self.f.m, q.shape)

                area = self.size[i] * self.size[j]
                yield patch, lambda u, a, b, area=area: area * (b - a)


class Cylinder:
    def __init__(self, frame, r, h):
        self.f, self.r, self.h = frame, r, h

    def inside(self, p):
        q = self.f.local(p)
        return (q[..., 0] ** 2 + q[..., 1] ** 2 < self.r ** 2) & (q[..., 2] > 0) & (q[..., 2] < self.h)

    def interval(self, o, d):
        q, e = self.f.local(o), self.f.m @ d
        a = e[0] ** 2 + e[1] ** 2
        b = q[..., 0] * e[0] + q[..., 1] * e[1]
        c = q[..., 0] ** 2 + q[..., 1] ** 2 - self.r ** 2
        t0, t1 = quadratic(a, b, c)
        s0, s1 = slab(q[..., 2], e[2], 0.0, self.h)
        return np.maximum(t0, s0), np.minimum(t1, s1)

    def surfaces(self):
        def side(u, v):
            t = u * math.tau
            n = np.stack([np.cos(t), np.sin(t), np.zeros_like(t)], -1)
            q = n * self.r
            q[..., 2] = v * self.h
            return self.f.world(q), n @ self.f.m

        yield side, lambda u, a, b: math.tau * self.r * self.h * (b - a)
        for z in (0.0, self.h):
            def cap(u, v, z=z):
                t = u * math.tau
                rho = v * self.r
                q = np.stack([rho * np.cos(t), rho * np.sin(t), np.full_like(t, z)], -1)
                return self.f.world(q), np.broadcast_to(self.f.z, q.shape)

            yield cap, lambda u, a, b: math.pi * self.r ** 2 * (b * b - a * a)


class Ball:
    def __init__(self, frame, r):
        self.f, self.r = frame, r

    def inside(self, p):
        return np.sum((p - self.f.o) ** 2, -1) < self.r ** 2

    def interval(self, o, d):
        q = o - self.f.o
        return quadratic(1.0, q @ d, np.sum(q * q, -1) - self.r ** 2)

    def surfaces(self):
        # The height is uniform in area on a sphere.
        def skin(u, v):
            t, z = u * math.tau, 2 * v - 1
            rho = np.sqrt(np.maximum(1 - z * z, 0))
            n = np.stack([rho * np.cos(t), rho * np.sin(t), z], -1)
            return self.f.world(n * self.r), n @ self.f.m

        yield skin, lambda u, a, b: 4 * math.pi * self.r ** 2 * (b - a)


class Prism:
    """A prism along the local z of a closed polygon, fine enough to stand for
    the spline it samples."""

    def __init__(self, frame, ring, z0, z1):
        self.f, self.ring, self.z0, self.z1 = frame, ring, z0, z1
        a, b = ring, np.roll(ring, -1, axis=0)
        self.lo, hi = ring[:, 1].min(), ring[:, 1].max()
        self.slabs = 2048
        self.step = (hi - self.lo) / self.slabs
        low = np.clip(((np.minimum(a[:, 1], b[:, 1]) - self.lo) / self.step).astype(int), 0, self.slabs - 1)
        high = np.clip(((np.maximum(a[:, 1], b[:, 1]) - self.lo) / self.step).astype(int), 0, self.slabs - 1)
        buckets = [[] for _ in range(self.slabs)]
        for i, (s, t) in enumerate(zip(low, high)):
            for k in range(s, t + 1):
                buckets[k].append(i)
        self.edges = [(a[e], b[e]) for e in (np.array(x, int) for x in buckets)]

    def inside_profile(self, x, y):
        out = np.zeros(x.shape, bool)
        k = np.floor((y - self.lo) / self.step).astype(int)
        valid = np.nonzero((k >= 0) & (k < self.slabs))[0]
        order = valid[np.argsort(k[valid], kind="stable")]
        keys, starts = np.unique(k[order], return_index=True)
        for key, group in zip(keys, np.split(order, starts[1:])):
            a, b = self.edges[key]
            if not len(a):
                continue
            px, py = x[group][:, None], y[group][:, None]
            spans = (a[:, 1] > py) != (b[:, 1] > py)
            with np.errstate(divide="ignore", invalid="ignore"):
                at = a[:, 0] + (py - a[:, 1]) * (b[:, 0] - a[:, 0]) / (b[:, 1] - a[:, 1])
            out[group] = np.sum(spans & (at > px), axis=1) % 2 == 1
        return out

    def inside(self, p):
        q = self.f.local(p)
        flat = q.reshape(-1, 3)
        level = (flat[:, 2] > self.z0) & (flat[:, 2] < self.z1)
        out = np.zeros(len(flat), bool)
        out[level] = self.inside_profile(flat[level, 0], flat[level, 1])
        return out.reshape(q.shape[:-1])

    def interval(self, o, d):
        q, e = self.f.local(o), self.f.m @ d
        assert abs(abs(e[2]) - 1) < 1e-12, "lines must run along the prism"
        flat = q.reshape(-1, 3)
        inside = self.inside_profile(flat[:, 0], flat[:, 1]).reshape(q.shape[:-1])
        t0, t1 = slab(q[..., 2], e[2], self.z0, self.z1)
        return np.where(inside, t0, np.inf), np.where(inside, t1, -np.inf)

    def surfaces(self):
        a, b = self.ring, np.roll(self.ring, -1, axis=0)
        edge = b - a
        length = np.hypot(edge[:, 0], edge[:, 1])
        along = np.concatenate([[0], np.cumsum(length)])
        total, height = along[-1], self.z1 - self.z0

        def side(u, v):
            s = u * total
            i = np.clip(np.searchsorted(along, s, side="right") - 1, 0, len(a) - 1)
            f = (s - along[i]) / length[i]
            xy = a[i] + edge[i] * f[..., None]
            q = np.concatenate([xy, (self.z0 + v * height)[..., None]], -1)
            n = np.stack([edge[i, 1], -edge[i, 0], np.zeros_like(s)], -1) / length[i][..., None]
            return self.f.world(q), n @ self.f.m

        yield side, lambda u, lo, hi: total * height * (hi - lo)
        low, high = self.ring.min(0), self.ring.max(0)
        size = high - low
        for z in (self.z0, self.z1):
            def cap(u, v, z=z):
                q = np.stack([low[0] + u * size[0], low[1] + v * size[1], np.full_like(u, z)], -1)
                return self.f.world(q), np.broadcast_to(self.f.z, q.shape)

            def only_inside(p, z=z):
                q = self.f.local(p)
                flat = q.reshape(-1, 3)
                return self.inside_profile(flat[:, 0], flat[:, 1]).reshape(q.shape[:-1])

            cap.trim = only_inside
            yield cap, lambda u, lo, hi: size[0] * size[1] * (hi - lo)


def periodic_prism(frame, fixtures):
    """The profile and height of the fixture, sampled from its STEP file."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
    from OCP.BRepTools import BRepTools, BRepTools_WireExplorer
    from OCP.GeomAbs import GeomAbs_Plane
    from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS
    from oracle_general_boolean import read_step

    shape = read_step(f"{fixtures}/periodic_prism.stp")
    explorer, caps = TopExp_Explorer(shape, TopAbs_FACE), []
    while explorer.More():
        face = TopoDS.Face_s(explorer.Current())
        explorer.Next()
        surface = BRepAdaptor_Surface(face)
        if surface.GetType() == GeomAbs_Plane:
            normal = surface.Plane().Axis().Direction()
            assert abs(abs(normal.Z()) - 1) < 1e-12
            caps.append((surface.Plane().Location().Z(), face))
    caps.sort(key=lambda c: c[0])
    ring = []
    walk = BRepTools_WireExplorer(BRepTools.OuterWire_s(caps[0][1]), caps[0][1])
    while walk.More():
        edge = walk.Current()
        curve = BRepAdaptor_Curve(edge)
        ts = np.linspace(curve.FirstParameter(), curve.LastParameter(), 40001)[:-1]
        if edge.Orientation() == TopAbs_REVERSED:
            ts = np.linspace(curve.LastParameter(), curve.FirstParameter(), 40001)[:-1]
        for t in ts:
            p = curve.Value(float(t))
            ring.append((p.X(), p.Y()))
        walk.Next()
    ring = np.array(ring)
    area = 0.5 * np.sum(ring[:, 0] * np.roll(ring[:, 1], -1) - np.roll(ring[:, 0], -1) * ring[:, 1])
    if area < 0:
        ring = ring[::-1]
    return Prism(frame, ring, caps[0][0], caps[-1][0])


def parse(line, fixtures):
    parts = [p.split() for p in line.split("|")]
    out = []
    for i, part in enumerate(parts[1:]):
        op = None if i == 0 else part.pop(0)
        kind, numbers = part[0], [float(v) for v in part[1:]]
        frame = Frame(numbers[0:3], numbers[3:6], numbers[6:9])
        p = numbers[9:]
        if kind == "box":
            shape = Box(frame, p)
        elif kind == "cyl":
            shape = Cylinder(frame, *p)
        elif kind == "ball":
            shape = Ball(frame, *p)
        elif kind.startswith("periodic_prism"):
            shape = periodic_prism(frame, fixtures)
        else:
            raise SystemExit(f"unsupported operand {kind}")
        out.append((op, shape))
    return out


def combine(state, op, other):
    if op == "fuse":
        return state | other
    if op == "cut":
        return state & ~other
    return state & other


def truth(operands, p):
    state = operands[0][1].inside(p)
    for op, shape in operands[1:]:
        state = combine(state, op, shape.inside(p))
    return state


def volume(operands, grid):
    prisms = [s for _, s in operands if isinstance(s, Prism)]
    d = prisms[0].f.z if prisms else np.array([0.3, 0.5, math.sqrt(1 - 0.34)])
    helper = np.array([1.0, 0, 0]) if abs(d[0]) < 0.9 else np.array([0, 1.0, 0])
    a = np.cross(d, helper)
    a /= np.linalg.norm(a)
    b = np.cross(d, a)
    # Every operand lies within this half width of the origin.
    reach = 0.0
    for _, shape in operands:
        points = np.concatenate([patch(*np.meshgrid(np.linspace(0, 1, 65), np.linspace(0, 1, 65)))[0].reshape(-1, 3)
                                 for patch, _ in shape.surfaces()])
        reach = max(reach, np.abs(points @ a).max(), np.abs(points @ b).max())
    step = 2 * reach / grid
    total = 0.0
    offsets = -reach + (np.arange(grid) + 0.5) * step
    for i, x in enumerate(offsets):
        # An irrational stagger keeps straight edges from lining up.
        shift = (i * 0.6180339887498949) % 1.0 - 0.5
        o = a * (x + 0.0137 * step) + np.outer(offsets + shift * step, b)
        ends = [s.interval(o, d) for _, s in operands]
        cuts = np.sort(np.stack([e for pair in ends for e in pair], 1), axis=1)
        cuts = np.where(np.isfinite(cuts), cuts, 0.0)
        cuts.sort(axis=1)
        mid = 0.5 * (cuts[:, 1:] + cuts[:, :-1])
        state = (mid > ends[0][0][:, None]) & (mid < ends[0][1][:, None])
        for (op, _), (t0, t1) in zip(operands[1:], ends[1:]):
            state = combine(state, op, (mid > t0[:, None]) & (mid < t1[:, None]))
        total += np.sum((cuts[:, 1:] - cuts[:, :-1]) * state)
    return total * step * step


def area(operands, grid):
    total = 0.0
    u = (np.arange(grid) + 0.5) / grid
    samples = max(grid // 4, 200)
    v = np.linspace(0, 1, samples + 1)
    for _, shape in operands:
        for patch, measure in shape.surfaces():
            trim = getattr(patch, "trim", None)

            def boundary(uu, vv):
                p, n = patch(uu, vv)
                sides = truth(operands, p + 1e-7 * n) != truth(operands, p - 1e-7 * n)
                return sides & trim(p) if trim else sides

            for block in np.array_split(np.arange(grid), max(1, grid // 100)):
                uu = np.repeat(u[block][:, None], samples + 1, 1)
                vv = np.repeat(v[None, :], len(block), 0)
                # Stay off the edges of the patch, which lie on other patches.
                vv = np.clip(vv, 1e-9, 1 - 1e-9)
                on = boundary(uu, vv)
                rows, cols = np.nonzero(on[:, 1:] != on[:, :-1])
                lo, hi = vv[rows, cols], vv[rows, cols + 1]
                first = on[rows, cols]
                for _ in range(30):
                    m = 0.5 * (lo + hi)
                    same = boundary(uu[rows, 0], m) == first
                    lo, hi = np.where(same, m, lo), np.where(same, hi, m)
                cut = 0.5 * (lo + hi)
                for r in range(len(block)):
                    marks = np.concatenate([[0.0], cut[rows == r], [1.0]])
                    state = on[r, 0]
                    for s, t in zip(marks[:-1], marks[1:]):
                        if state:
                            total += measure(u[block][r], s, t) / grid
                        state = not state
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case")
    parser.add_argument("step", type=int)
    parser.add_argument("--grid", type=int, default=4000)
    parser.add_argument("--fixtures", default="target/r09/stress/fixtures")
    parser.add_argument("--no-area", action="store_true")
    args = parser.parse_args()
    with open(args.case) as source:
        operands = parse(source.readline().strip(), args.fixtures)[: args.step + 1]
    print(f"volume {volume(operands, args.grid):.6f}", flush=True)
    if not args.no_area:
        print(f"area {area(operands, args.grid):.6f}")


if __name__ == "__main__":
    main()
