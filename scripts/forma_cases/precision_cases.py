"""`precision`: booleans, spline surfaces, prisms, revolutions, lofts, pipes."""
import math

from forma_cases import shapes as s
from forma_cases.common import IDENTITY, Case, move


def arc(center=(0, 0, 0), radius=0.5):
    return {"kind": "arc", "center": list(center), "radius": radius}


def polyline(points, closed=True):
    return {"kind": "polyline", "closed": closed, "points": [list(p) for p in points]}


def nurbs(degree, poles, knots=None):
    """Poles as Forma sends them: x, y, z, weight."""
    poles = [list(p) + [1.0] * (4 - len(p)) for p in poles]
    if knots is None:
        spans = len(poles) - degree
        knots = [0.0] * degree + [k / spans for k in range(spans + 1)] + [1.0] * degree
    return {"kind": "nurbs", "degree": degree, "poles": poles, "knots": knots}


SQUARE = [(-0.5, -0.5, 0), (0.5, -0.5, 0), (0.5, 0.5, 0), (-0.5, 0.5, 0)]
OBLONG = [(-0.6, -0.3, 0), (0.6, -0.3, 0), (0.6, 0.3, 0), (-0.6, 0.3, 0)]
ELL = [(0, 0, 0), (2, 0, 0), (2, 1, 0), (1, 1, 0), (1, 2, 0), (0, 2, 0)]


def case(name, kind, **options):
    extra = {key: options.pop(key) for key in ("tolerance", "faces", "differs") if key in options}
    job = {"op": "precision", "kind": kind, "tolerance": 0.02, "sections": [], "values": [],
           "rail": None, "operands": [], "net": None}
    job.update(options)
    return Case(f"precision/{name}", job, **extra)


def booleans():
    def item(shape, matrix=IDENTITY):
        return {"brep": s.brep(shape), "matrix": matrix}

    stock = s.box(0, 0, 0, 10, 8, 4)
    pairs = {
        "boxes": (item(stock), item(s.box(6, 5, 2, 6, 6, 4))),
        "box-hole": (item(stock), item(s.cylinder((4, 4, -1), 1.5, 6))),
        "box-blind": (item(stock), item(s.cylinder((4, 4, 2), 1.5, 6))),
        "box-boss": (item(stock), item(s.cylinder((4, 4, 3), 1.5, 3))),
        "box-side-hole": (item(stock), item(s.cylinder((-1, 4, 2), 1.0, 12, (1, 0, 0)))),
        "cylinders": (item(s.cylinder((0, 0, 0), 2, 6)), item(s.cylinder((0, 0, 2), 1, 8))),
        "crossing-cylinders": (item(s.cylinder((0, 0, -4), 2, 8)),
                               item(s.cylinder((-4, 0, 0), 1, 8, (1, 0, 0)))),
        "sphere-box": (item(s.sphere((0, 0, 0), 3)), item(s.box(0, -4, -4, 4, 8, 8))),
        "placed": (item(stock, move(1, 2, 3)), item(s.box(), move(2, 3, 4))),
        "mesh": ({**s.mesh_box(4, 4, 4), "matrix": IDENTITY},
                 {**s.mesh_box(4, 4, 4), "matrix": move(2, 1, 1)}),
        "drilled-box": (item(s.drilled()), item(s.box(2, 2, 1, 4, 4, 4))),
    }
    for name, operands in pairs.items():
        for kind in ("cut", "union", "common"):
            yield case(f"{kind}-{name}", kind, operands=list(operands),
                       faces=(kind, name) not in s.SPLIT_FACES)
    yield case("bad-common-apart", "common",
               operands=[item(s.box()), item(s.box(20))])
    yield case("bad-cut-everything", "cut",
               operands=[item(s.box()), item(s.box(-1, -1, -1, 6, 6, 8))])
    yield case("bad-union-apart", "union", operands=[item(s.box()), item(s.box(20))])
    yield case("bad-cut-in-two", "cut",
               operands=[item(stock), item(s.box(4, -1, -1, 2, 12, 8))])
    yield case("bad-shell-operand", "cut",
               operands=[item(s.shell_of(s.box())), item(s.box(1, 1, 1))])


def surfaces():
    def net(degree=(2, 2), poles=(3, 3), lift=1.0, weight=1.0, knots=None, trim=(), splines=()):
        rows = [[[float(i), float(j), lift if 0 < i < poles[0] - 1 and 0 < j < poles[1] - 1 else 0.0,
                  weight if i == 1 and j == 1 else 1.0]
                 for j in range(poles[1])] for i in range(poles[0])]
        if knots is None:
            knots = [nurbs(degree[k], [[0]] * poles[k])["knots"] for k in (0, 1)]
        return {"rows": rows, "degree": list(degree), "knots": knots, "trim": list(trim),
                "splines": list(splines)}

    def surface(name, value, **options):
        return case(f"surface-{name}", "surface", net=value, **options)

    square = [[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.1, 0.9]]
    hole = [[0.3, 0.3], [0.6, 0.3], [0.6, 0.6], [0.3, 0.6]]

    def circle(cx, cy, r, turn=1):
        w = math.sqrt(0.5)
        points = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0)]
        poles = [[cx + r * x, cy + turn * r * y, w if k % 2 else 1.0]
                 for k, (x, y) in enumerate(points)]
        return {"degree": 2, "poles": poles,
                "knots": [0, 0, 0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1, 1, 1]}

    yield surface("natural", net())
    yield surface("rational", net(weight=3.0))
    yield surface("cubic", net((3, 3), (6, 5), 2.0))
    yield surface("degree-5", net((5, 4), (7, 6), 1.5))
    yield surface("flat-bilinear", net((1, 1), (2, 2)))
    yield surface("unclamped", net((2, 2), (4, 4), knots=[[0, 1, 2, 3, 4, 5, 6]] * 2))
    yield surface("trim", net(trim=[square]))
    yield surface("trim-clockwise", net(trim=[square[::-1]]))
    yield surface("trim-hole", net(trim=[square, hole]))
    yield surface("trim-two-holes", net(trim=[
        square, [[0.2, 0.2], [0.4, 0.2], [0.3, 0.4]], [[0.6, 0.6], [0.8, 0.6], [0.7, 0.8]]]))
    yield surface("trim-spline", net(splines=[circle(0.5, 0.5, 0.35)]))
    yield surface("trim-spline-hole", net(splines=[circle(0.5, 0.5, 0.4), circle(0.5, 0.5, 0.15)]))
    yield surface("trim-spline-clockwise", net(splines=[circle(0.5, 0.5, 0.35, -1)]))
    yield surface("bad-zero-area", net(trim=[[[0.1, 0.1], [0.5, 0.5], [0.9, 0.9]]]))
    open_spline = {"degree": 1, "poles": [[0.1, 0.1, 1], [0.9, 0.1, 1], [0.9, 0.9, 1]],
                   "knots": [0, 0, 0.5, 1, 1]}
    yield surface("bad-open-spline", net(splines=[open_spline]))
    yield surface("bad-outside", net(trim=[[[0.1, 0.1], [1.9, 0.1], [0.9, 0.9]]]),
                  differs="a trim loop leaving the surface is refused")
    yield surface("bad-self-crossing", net(trim=[[[0.1, 0.1], [0.9, 0.8], [0.9, 0.1], [0.1, 0.9]]]))


def sweeps():
    def one(name, kind, section, values, **options):
        return case(name, kind, sections=[section], values=values, **options)

    square = polyline(SQUARE)
    ell = polyline(ELL)
    circle = arc((1, 0, 0), 0.75)
    yield one("sweep-square", "sweep", square, [0, 0, 3])
    yield one("sweep-slanted", "sweep", ell, [1, 0.5, 2])
    yield one("sweep-backwards", "sweep", ell, [0, 0, -2])
    yield one("sweep-circle", "sweep", circle, [0, 0, 2])
    yield one("sweep-circle-slanted", "sweep", circle, [1, 0, 2],
              differs="the area is 13.5230426 by quadrature of r sqrt(4 + cos^2 t); Open CASCADE "
                      "gives 13.5262539")
    yield one("bad-sweep-in-plane", "sweep", square, [3, 0, 0],
              differs="a sweep without volume is refused")
    yield one("bad-sweep-zero", "sweep", square, [0, 0, 0])
    yield one("bad-sweep-bowtie", "sweep",
              polyline([(0, 0, 0), (2, 2, 0), (2, 0, 0), (0, 2, 0)]), [0, 0, 1])
    yield one("revolve-square", "revolve", square, [3, 360])
    yield one("revolve-quarter", "revolve", square, [3, 90])
    yield one("revolve-ell", "revolve", ell, [-1, 200])
    yield one("revolve-other-side", "revolve", square, [-4, 270])
    yield one("revolve-circle", "revolve", arc((3, 0, 0), 0.8), [0, 360])
    yield one("revolve-circle-part", "revolve", arc((3, 0, 0), 0.8), [0, 135])
    yield one("revolve-on-axis", "revolve", ell, [0, 360])
    yield one("bad-revolve-across", "revolve", square, [0, 360])
    yield one("bad-revolve-angle", "revolve", square, [3, 400],
              differs="more than a full turn is refused")

    def loft(name, sections, pitch, **options):
        return case(name, "loft", sections=sections, values=[pitch], **options)

    big = polyline([(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0)])
    loft_box = dict(tolerance=1e-4)
    yield loft("loft-two-squares", [big, square], 3)
    yield loft("loft-three-squares", [square, big, square], 2, **loft_box)
    yield loft("loft-circles", [arc((0, 0, 0), 2), arc((0, 0, 0), 1)], 3)
    yield loft("loft-three-circles", [arc((0, 0, 0), 1), arc((0, 0, 0), 2), arc((0, 0, 0), 1)], 2,
               differs="Open CASCADE's box stops at y = 1.9966; its own fine mesh reaches 2",
               **loft_box)
    yield loft("loft-offset-circles", [arc((0, 0, 0), 1), arc((1, 0, 0), 1)], 3)
    yield loft("loft-square-circle", [big, arc((0, 0, 0), 1)], 3, faces=False, **loft_box)
    yield loft("bad-loft-one", [square], 2)
    yield loft("bad-loft-flat", [big, square], 0,
               differs="a loft without volume is refused")

    def pipe(name, section, path, angles=(), **options):
        return case(name, "pipe", sections=[section], rail=path, values=list(angles), **options)

    line = polyline([(0, 0, 0), (0, 0, 5)], closed=False)
    slant = polyline([(1, 1, 0), (2, 3, 4)], closed=False)
    corner = polyline([(0, 0, 0), (0, 0, 4), (3, 0, 4)], closed=False)
    zigzag = polyline([(0, 0, 0), (0, 0, 3), (2, 0, 5), (2, 3, 8)], closed=False)
    bend = nurbs(3, [(0, 0, 0), (0, 0, 3), (2, 0, 5), (5, 0, 5)])
    wave = nurbs(3, [(0, 0, 0), (0, 0, 2), (2, 1, 4), (1, 3, 6), (3, 3, 8)])
    loose = dict(tolerance=2e-4, faces=False)
    oblong = polyline(OBLONG)
    for name, section in (("square", square), ("circle", arc((0, 0, 0), 0.4)), ("ell", ell)):
        yield pipe(f"pipe-{name}-line", section, line)
        yield pipe(f"pipe-{name}-slant", section, slant)
        yield pipe(f"pipe-{name}-corner", section, corner)
    yield pipe("pipe-square-zigzag", square, zigzag)
    yield pipe("pipe-square-bend", square, bend, **loose)
    yield pipe("pipe-circle-bend", arc((0, 0, 0), 0.4), bend, **loose)
    yield pipe("pipe-square-wave", square, wave,
               differs="our end section is that of the rotation-minimising frame (double "
                       "reflection, 2000 steps); Open CASCADE's is turned by 2e-3 rad", **loose)
    yield pipe("pipe-roll-line", oblong, line, (30, 0))
    yield pipe("pipe-roll-corner", oblong, corner, (45, 0))
    yield pipe("pipe-roll-bend", oblong, bend, (-60, 0), **loose)
    yield pipe("pipe-twist-line", oblong, line, (0, 90), **loose)
    yield pipe("pipe-twist-roll-line", oblong, line, (30, 180), **loose)
    yield pipe("pipe-twist-bend", oblong, bend, (0, 90), **loose)
    yield pipe("pipe-twist-wave", square, wave, (15, -120), **loose)
    yield pipe("bad-pipe-repeat", square,
               polyline([(0, 0, 0), (0, 0, 0), (0, 0, 3)], closed=False))
    yield pipe("bad-pipe-closed", square,
               nurbs(2, [(0, 0, 0), (3, 0, 0), (0, 3, 0), (0, 0, 0)]))
    yield pipe("bad-pipe-twist-circle", arc((0, 0, 0), 0.4), line, (0, 90))
    yield pipe("bad-pipe-twist-corner", oblong, corner, (0, 90))
    yield pipe("bad-pipe-twist-linear", oblong, nurbs(1, [(0, 0, 0), (0, 0, 2), (1, 0, 4)]), (0, 45))
    yield pipe("bad-pipe-too-wide", arc((0, 0, 0), 3), nurbs(2, [(0, 0, 0), (0, 0, 1), (1, 0, 1)]),
               differs="a pipe thicker than its bend intersects itself and is refused")


def cases():
    yield from booleans()
    yield from surfaces()
    yield from sweeps()
