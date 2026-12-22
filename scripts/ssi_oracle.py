"""OCCT oracle for the traced surface-surface intersection.

Writes crates/occt-rs/tests/r01_data/ssi_cases.txt: surface definitions plus
what GeomAPI_IntSS finds (curve count, total length, worst residual).
tests/r01_ssi_oracle.rs rebuilds the surfaces and compares.

Curve count is topological: pieces that meet two at a time (seams, knot splits)
are one curve; points where three or more ends meet stay split.

    python scripts/ssi_oracle.py                 # regenerate the fixture
    python scripts/ssi_oracle.py --check DUMP    # residual of our points in OCCT
        (DUMP is written by the Rust test when SSI_DUMP=<path> is set)

Requires Open CASCADE through the OCP bindings (cadquery-ocp).
"""

import math
import pathlib
import sys

from OCP.GCPnts import GCPnts_AbscissaPoint
from OCP.Geom import (
    Geom_BSplineSurface,
    Geom_ConicalSurface,
    Geom_CylindricalSurface,
    Geom_Plane,
    Geom_RectangularTrimmedSurface,
    Geom_SphericalSurface,
    Geom_ToroidalSurface,
)
from OCP.GeomAdaptor import GeomAdaptor_Curve
from OCP.GeomAPI import GeomAPI_IntSS, GeomAPI_ProjectPointOnSurf
from OCP.gp import gp_Ax3, gp_Dir, gp_Pnt, gp_Vec
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal, TColStd_Array2OfReal

OUT = pathlib.Path(__file__).resolve().parents[1] / "crates/occt-rs/tests/r01_data/ssi_cases.txt"
TAU = 2 * math.pi
HALF = math.pi / 2


def norm(v):
    n = math.sqrt(sum(c * c for c in v))
    return [c / n for c in v]


def frame(o=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0)):
    z = norm(z)
    d = sum(a * b for a, b in zip(x, z))
    x = norm([a - d * b for a, b in zip(x, z)])
    return list(o) + z + x


def plane(o=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0), u=(-10, 10), v=(-10, 10)):
    return ("plane", frame(o, z, x), [], [*u, *v])


def cylinder(r, o=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0), v=(-5, 5), u=(0, TAU)):
    return ("cylinder", frame(o, z, x), [r], [*u, *v])


def cone(r, a, o=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0), v=(0, 5), u=(0, TAU)):
    return ("cone", frame(o, z, x), [r, a], [*u, *v])


def sphere(r, o=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0), u=(0, TAU), v=(-HALF, HALF)):
    return ("sphere", frame(o, z, x), [r], [*u, *v])


def torus(big, small, o=(0, 0, 0), z=(0, 0, 1), x=(1, 0, 0), u=(0, TAU), v=(0, TAU)):
    return ("torus", frame(o, z, x), [big, small], [*u, *v])


def knots(n, p):
    spans = n - p
    return [0.0] * (p + 1) + [i / spans for i in range(1, spans)] + [1.0] * (p + 1)


def patch(nu, nv, half, height, weight=None, p=3):
    """Clamped bicubic over [-half, half]^2 with z = height(i, j)."""
    grid = []
    for i in range(nu):
        row = []
        for j in range(nv):
            x = -half + 2 * half * i / (nu - 1)
            y = -half + 2 * half * j / (nv - 1)
            w = 1.0 if weight is None else weight(i, j)
            row.append((x, y, height(i, j), w))
        grid.append(row)
    return ("nurbs", p, p, knots(nu, p), knots(nv, p), grid)


def revolved(profile, spans=4):
    """Rational quadratic full revolution of a (radius, z, weight) profile."""
    c = math.sqrt(0.5)
    ring = [(1, 0, 1), (1, 1, c), (0, 1, 1), (-1, 1, c), (-1, 0, 1), (-1, -1, c), (0, -1, 1), (1, -1, c), (1, 0, 1)]
    ku = [0.0] * 3 + [i / spans for i in range(1, spans) for _ in range(2)] + [1.0] * 3
    n = len(profile)
    kv = [0.0] * 3 + [i / ((n - 1) // 2) for i in range(1, (n - 1) // 2) for _ in range(2)] + [1.0] * 3
    grid = [[(r * x, r * y, z, w * wr) for r, z, w in profile] for x, y, wr in ring]
    return ("nurbs", 2, 2, ku, kv, grid)


def nurbs_sphere(r):
    c = math.sqrt(0.5)
    return revolved([(0, -r, 1), (r, -r, c), (r, 0, 1), (r, r, c), (0, r, 1)])


def linear(half, rows):
    """Degree-1 grid of heights: every interior knot is a crease."""
    nu, nv = len(rows), len(rows[0])
    grid = [[(-half + 2 * half * i / (nu - 1), -half + 2 * half * j / (nv - 1), rows[i][j], 1.0) for j in range(nv)] for i in range(nu)]
    return ("nurbs", 1, 1, knots(nu, 1), knots(nv, 1), grid)


def saddle(half=1.0):
    q = [1.0, -1.0, 1.0]
    xs = [-half, 0.0, half]
    grid = [[(xs[i], xs[j], q[i] - q[j], 1.0) for j in range(3)] for i in range(3)]
    return ("nurbs", 2, 2, knots(3, 2), knots(3, 2), grid)


def rational(i, j):
    return 0.5 + ((3 * i + 5 * j) % 7) / 4.0


def bumps(nu, nv, peaks, base=-1.0):
    return lambda i, j: peaks.get((i, j), base)


def waves(a, fi, fj):
    return lambda i, j: a * math.sin(fi * i) * math.sin(fj * j)


def scaled(surf, s):
    if surf[0] == "nurbs":
        _, pu, pv, ku, kv, grid = surf
        return ("nurbs", pu, pv, ku, kv, [[(x * s, y * s, z * s, w) for x, y, z, w in r] for r in grid])
    kind, fr, shape, dom = surf
    fr = [c * s for c in fr[:3]] + fr[3:]
    lengths = {"plane": 0, "cylinder": 1, "cone": 1, "sphere": 1, "torus": 2}[kind]
    shape = [c * s if i < lengths else c for i, c in enumerate(shape)]
    dom = list(dom)
    if kind == "plane":
        dom = [c * s for c in dom]
    elif kind in ("cylinder", "cone"):
        dom[2], dom[3] = dom[2] * s, dom[3] * s
    return (kind, fr, shape, dom)


def cases():
    one = patch(4, 4, 3, bumps(4, 4, {(1, 1): 4, (1, 2): 4, (2, 1): 4, (2, 2): 4}))
    one_r = patch(4, 4, 3, bumps(4, 4, {(1, 1): 4, (1, 2): 4, (2, 1): 4, (2, 2): 4}), rational)
    two_h = bumps(7, 4, {(1, 1): 5, (1, 2): 5, (5, 1): 5, (5, 2): 5})
    two = patch(7, 4, 3, two_h)
    two_r = patch(7, 4, 3, two_h, rational)
    many_h = bumps(7, 7, {(1, 1): 6, (1, 5): 6, (5, 1): 6, (5, 5): 6, (3, 3): 6})
    many = patch(7, 7, 4, many_h)
    many_r = patch(7, 7, 4, many_h, rational)
    wavy = patch(9, 9, 4, waves(1.5, 1.3, 1.1))
    wavy_r = patch(9, 9, 4, waves(1.5, 1.3, 1.1), rational)
    other = patch(6, 6, 3.7, waves(1.0, 0.9, 2.0))
    flat = plane(u=(-6, 6), v=(-6, 6))
    out = [
        ("poly_1loop", one, flat),
        ("rat_1loop", one_r, flat),
        ("poly_2loops", two, flat),
        ("rat_2loops", two_r, flat),
        ("poly_5loops", many, flat),
        ("rat_5loops", many_r, plane((0, 0, 0.3), (0.05, 0.02, 1), u=(-6, 6), v=(-6, 6))),
        ("wavy_plane", wavy, plane((0, 0, 0.35), u=(-6, 6), v=(-6, 6))),
        ("wavy_cylinder", wavy_r, cylinder(2.5, v=(-3, 3))),
        ("wavy_wavy", wavy, other),
        ("cyl_cyl", cylinder(2.0), cylinder(1.2, z=(1, 0, 0), x=(0, 1, 0))),
        ("cyl_cyl_skew", cylinder(2.0), cylinder(1.5, o=(0, 1, 0.3), z=(1, 0, 0.4), x=(0, 1, 0))),
        ("steinmetz", cylinder(1.5), cylinder(1.5, z=(1, 0, 0), x=(0, 1, 0))),
        ("cyl_sphere", cylinder(1.5, o=(1.0, 0, 0)), sphere(3.0)),
        ("cyl_sphere_axis", cylinder(3.0, v=(-6, 6)), sphere(5.0)),
        ("cone_sphere", cone(0.5, 0.5, o=(0.3, 0.2, -3), v=(0, 7)), sphere(2.5)),
        ("cone_cyl", cone(0.2, 0.6, o=(0, 0, -2), v=(0, 6)), cylinder(1.0, o=(0, 0.4, 0), z=(1, 0, 0), x=(0, 1, 0))),
        ("cone_plane_apex", cone(0.0, 0.5, v=(-3, 3)), plane((0, 0, 0.5), (1, 0, 0.3), x=(0, 1, 0))),
        ("torus_plane", torus(3, 1), plane((0, 0, 0.4))),
        ("torus_plane_tilt", torus(3, 1), plane(z=(0, 0.25, 1))),
        ("torus_cylinder", torus(3, 1), cylinder(2.5, o=(1.0, 0, 0), v=(-2, 2))),
        ("torus_sphere", torus(3, 1), sphere(2.0, o=(3, 0, 0.3))),
        ("torus_torus", torus(3, 1), torus(3, 0.8, o=(2.5, 0, 0.2), z=(0, 1, 0))),
        ("sphere_sphere", sphere(2.0), sphere(1.5, o=(2.2, 0.3, 0.4))),
        ("sphere_plane_poles", sphere(2.0), plane(z=(1, 0, 0), x=(0, 1, 0), u=(-4, 4), v=(-4, 4))),
        ("tiny_1e-2", scaled(many_r, 1e-2 / 4), scaled(flat, 1e-2 / 4)),
        ("tiny_torus_1e-2", scaled(torus(3, 1), 2e-3), scaled(sphere(2.0, o=(3, 0, 0.3)), 2e-3)),
        ("huge_1e3", scaled(wavy_r, 250.0), scaled(cylinder(2.5, v=(-3, 3)), 250.0)),
        ("huge_cyl_1e3", scaled(cylinder(2.0), 400.0), scaled(cylinder(1.2, z=(1, 0, 0), x=(0, 1, 0)), 400.0)),
        ("tangent_sphere_plane", sphere(2.0), plane((0, 0, 2.0))),
        ("tangent_cyl_plane", cylinder(1.5), plane((1.5, 0, 0), (1, 0, 0), x=(0, 1, 0), u=(-3, 3), v=(-8, 8))),
        ("coincident_cyl", cylinder(1.5), cylinder(1.5, x=(0, 1, 0), v=(-2, 7))),
        ("coincident_patch", wavy_r, wavy_r),
        ("disjoint", sphere(1.0), torus(5, 1)),
        ("near_steinmetz", cylinder(1.5), cylinder(1.5001, z=(1, 0, 0), x=(0, 1, 0))),
        ("close_saddle", saddle(), plane((0, 0, 1e-4), u=(-3, 3), v=(-3, 3))),
        ("close_circles", torus(3, 1), plane((0, 0, 1 - 1e-4), u=(-6, 6), v=(-6, 6))),
        ("small_loop", sphere(2.0), plane((0, 0, 2.0 - 1e-5), u=(-3, 3), v=(-3, 3))),
        ("crease_pyramid", linear(2.0, [[0, 0, 0], [0, 2, 0], [0, 0, 0]]), plane((0, 0, 0.7), u=(-3, 3), v=(-3, 3))),
        ("crease_sharp", linear(1.0, [[0, 0], [6, 6], [0, 0]]), plane((0.0, 0.0, 3.0), (0.3, 1, 1), x=(1, 0, 0), u=(-2, 2), v=(-8, 8))),
        ("nurbs_sphere_poles", nurbs_sphere(2.0), plane(z=(1, 0.3, 0), x=(0, 0, 1), u=(-4, 4), v=(-4, 4))),
        ("nurbs_sphere_cyl", nurbs_sphere(2.0), cylinder(1.0, o=(0.7, 0.1, 0))),
        ("huge_plane", sphere(1.0, o=(3, 4, 0.2)), plane(u=(-1000, 1000), v=(-1000, 1000))),
        ("half_cylinder", cylinder(2.0, u=(0, math.pi)), sphere(2.5)),
        # A cone apex just inside a cylinder: two branches nearly touch there.
        (
            "apex_near_cylinder",
            ("cylinder", [-0.21234465110170397, 1.185211230665591, -0.9522052802131681, -0.49016298756937887, 0.2770000028769742, 0.8264449431288313, 0.6297381072669795, 0.7680891891808919, 0.11605564923450357], [1.1382782976985795], [0.0, TAU, -4.0, 4.0]),
            ("cone", [0.3064412090393829, 0.7334041686351953, -0.018927394063478875, -0.145481983224006, -0.8376765759698959, -0.5264341807183129, 0.9875586739831862, -0.15505509482823762, -0.026187458990461217], [0.26517278675045547, 0.5439259659170019], [0.0, TAU, -1.0, 4.0]),
        ),
        # The apex just inside a sphere: the two nappes carry separate curves.
        (
            "apex_inside_sphere",
            ("cone", [-1.0896280448120652, 0.7453067131286235, -0.28632258104877994, 0.6509513940464458, 0.6611514485523137, 0.3730161453156767, -0.2751845805628734, 0.6634769699916896, -0.6957526549795423], [0.29972285372435165, 0.5715106458013617], [0.0, TAU, -1.0, 4.0]),
            ("sphere", [0.8636508231557432, -0.6677382661312316, -0.6400165032510685, -0.46653715989911176, -0.35828286283573496, -0.8086881157971227, -0.8494964031441143, -0.07316801629788647, 0.5224962224133723], [2.5219065488291417], [0.0, TAU, -HALF, HALF]),
        ),
    ]
    return out


def build(surf):
    if surf[0] == "nurbs":
        _, pu, pv, ku, kv, grid = surf
        nu, nv = len(grid), len(grid[0])
        poles = TColgp_Array2OfPnt(1, nu, 1, nv)
        weights = TColStd_Array2OfReal(1, nu, 1, nv)
        for i, row in enumerate(grid):
            for j, (x, y, z, w) in enumerate(row):
                poles.SetValue(i + 1, j + 1, gp_Pnt(x, y, z))
                weights.SetValue(i + 1, j + 1, w)

        def pack(kn):
            vals = sorted(set(kn))
            k = TColStd_Array1OfReal(1, len(vals))
            m = TColStd_Array1OfInteger(1, len(vals))
            for i, v in enumerate(vals):
                k.SetValue(i + 1, v)
                m.SetValue(i + 1, kn.count(v))
            return k, m

        (k1, m1), (k2, m2) = pack(ku), pack(kv)
        return Geom_BSplineSurface(poles, weights, k1, k2, m1, m2, pu, pv)
    kind, fr, shape, dom = surf
    ax = gp_Ax3(gp_Pnt(*fr[0:3]), gp_Dir(*fr[3:6]), gp_Dir(*fr[6:9]))
    basis = {
        "plane": lambda: Geom_Plane(ax),
        "cylinder": lambda: Geom_CylindricalSurface(ax, shape[0]),
        "cone": lambda: Geom_ConicalSurface(ax, shape[1], shape[0]),
        "sphere": lambda: Geom_SphericalSurface(ax, shape[0]),
        "torus": lambda: Geom_ToroidalSurface(ax, shape[0], shape[1]),
    }[kind]()
    return Geom_RectangularTrimmedSurface(basis, *dom)


def text(surf):
    num = lambda values: " ".join(repr(float(v)) for v in values)
    if surf[0] == "nurbs":
        _, pu, pv, ku, kv, grid = surf
        flat = [c for row in grid for pt in row for c in pt]
        return f"nurbs {pu} {pv} {len(grid)} {len(grid[0])} {num(ku)} {num(kv)} {num(flat)}"
    kind, fr, shape, dom = surf
    return f"{kind} {num(fr + shape + dom)}"


def topological_count(ends, closed, merge):
    """Curves after joining pieces at points where exactly two ends meet."""
    nodes = []
    ids = []
    for p in ends:
        for k, q in enumerate(nodes):
            if p.Distance(q) <= merge:
                ids.append(k)
                break
        else:
            nodes.append(p)
            ids.append(len(nodes) - 1)
    degree = [ids.count(k) for k in range(len(nodes))]
    parent = list(range(len(ends) // 2))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for k, d in enumerate(degree):
        if d == 2:
            a, b = [e // 2 for e, n in enumerate(ids) if n == k]
            parent[root(a)] = root(b)
    return closed + len({root(i) for i in range(len(parent))})


def occt(a, b, size):
    s1, s2 = build(a), build(b)
    inter = GeomAPI_IntSS(s1, s2, 1e-7)
    if not inter.IsDone():
        return None
    ends, closed, total, worst = [], 0, 0.0, 0.0
    projectors = []
    for i in range(1, inter.NbLines() + 1):
        curve = inter.Line(i)
        t0, t1 = curve.FirstParameter(), curve.LastParameter()
        length = GCPnts_AbscissaPoint.Length_s(GeomAdaptor_Curve(curve), 1e-10 * size)
        if length <= 1e-6 * size:
            continue
        total += length
        p0, p1 = curve.Value(t0), curve.Value(t1)
        if p0.Distance(p1) <= 1e-6 * size:
            closed += 1
        else:
            ends += [p0, p1]
        for k in range(41):
            p = curve.Value(t0 + (t1 - t0) * k / 40)
            for s in (s1, s2):
                proj = GeomAPI_ProjectPointOnSurf(p, s)
                if proj.NbPoints():
                    worst = max(worst, proj.LowerDistance())
    return topological_count(ends, closed, 1e-5 * size), total, worst


def size_of(surf):
    if surf[0] == "nurbs":
        pts = [pt for row in surf[5] for pt in row]
        return max(max(p[k] for p in pts) - min(p[k] for p in pts) for k in range(3))
    kind, _, shape, dom = surf
    if kind == "plane":
        return dom[1] - dom[0]
    return 2 * sum(shape[: 2 if kind == "torus" else 1]) or (dom[3] - dom[2])


def distance(p, s):
    """Distance to a bounded surface. The projector reports perpendicular feet
    only and can miss the nearest one, so doubtful values are re-measured by a
    grid search refined with Gauss-Newton."""
    proj = GeomAPI_ProjectPointOnSurf(p, s)
    found = proj.LowerDistance() if proj.NbPoints() else math.inf
    if found <= 1e-7:
        return found
    u0, u1, v0, v1 = s.Bounds()
    _, u, v = min(
        (s.Value(u, v).Distance(p), u, v)
        for u in (u0 + (u1 - u0) * i / 200 for i in range(201))
        for v in (v0 + (v1 - v0) * j / 200 for j in range(201))
    )
    at, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    for _ in range(20):
        s.D1(u, v, at, du, dv)
        r = gp_Vec(at, p)
        a, b, c = du.Dot(du), du.Dot(dv), dv.Dot(dv)
        det = a * c - b * b
        if det <= 0:
            break
        g, h = du.Dot(r), dv.Dot(r)
        u = min(u1, max(u0, u + (c * g - b * h) / det))
        v = min(v1, max(v0, v + (a * h - b * g) / det))
    return min(found, s.Value(u, v).Distance(p))


def check(dump):
    """Worst distance of the dumped Rust points from both surfaces, per case."""
    table = {name: (build(a), build(b)) for name, a, b in cases()}
    worst = {}
    for line in pathlib.Path(dump).read_text().splitlines():
        name, *xyz = line.split()
        p = gp_Pnt(*map(float, xyz))
        for s in table[name]:
            worst[name] = max(worst.get(name, 0.0), distance(p, s))
    for name, value in worst.items():
        print(f"{name:24s} {value:.2e}")


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--check":
        check(sys.argv[2])
        return
    lines = ["# Generated by scripts/ssi_oracle.py; do not edit."]
    for name, a, b in cases():
        size = min(size_of(a), size_of(b))
        lines.append(f"case {name}")
        lines.append(f"a {text(a)}")
        lines.append(f"b {text(b)}")
        if name.startswith("coincident"):
            lines.append("occt none")
            continue
        result = occt(a, b, size)
        if result is None:
            lines.append("occt none")
            continue
        count, total, worst = result
        lines.append(f"occt {count} {total!r} {worst!r}")
        print(f"{name:24s} curves={count:2d} length={total:.9g} residual={worst:.1e}")
    OUT.write_text("\n".join(lines) + "\n", newline="\n")
    print("wrote", OUT, OUT.stat().st_size, "bytes")


if __name__ == "__main__":
    main()
