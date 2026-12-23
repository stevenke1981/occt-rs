"""`solid-gaps` and `intersection`: distances, shared volumes, sections."""
from forma_cases import shapes as s
from forma_cases.common import IDENTITY, Case, move


def gaps():
    def case(name, items, gap, **options):
        items = [{"id": k, "brep": s.brep(shape), "matrix": matrix}
                 for k, (shape, matrix) in items.items()]
        return Case(f"gaps/{name}", {"op": "solid-gaps", "gap": gap, "items": items}, **options)

    box = s.box()
    yield case("clearance", {"a": (box, IDENTITY), "b": (box, move(2.05, 0, 0))}, 0.1)
    yield case("beyond-gap", {"a": (box, IDENTITY), "b": (box, move(2.05, 0, 0))}, 0.01)
    yield case("contact", {"a": (box, IDENTITY), "b": (box, move(2, 0, 0))}, 0.1)
    yield case("contact-edge", {"a": (box, IDENTITY), "b": (box, move(2, 3, 0))}, 0)
    yield case("overlap", {"a": (box, IDENTITY), "b": (box, move(1, 1, 1))}, 0.1)
    yield case("contained", {"a": (s.box(0, 0, 0, 9, 9, 9), IDENTITY), "b": (box, move(3, 3, 3))},
               0.1)
    yield case("sphere-over-box", {"a": (s.box(-3, -3, -1, 6, 6, 1), IDENTITY),
                                   "b": (s.sphere(), move(0, 0, 2.03))}, 0.1)
    yield case("cylinders-skew", {"a": (s.cylinder((0, 0, -4), 1, 8), IDENTITY),
                                  "b": (s.cylinder((-4, 2.04, 0), 1, 8, (1, 0, 0)), IDENTITY)},
               0.1)
    yield case("shaft-in-hole", {"a": (s.drilled(), IDENTITY),
                                 "b": (s.cylinder((4, 4, -1), 1.45, 5), IDENTITY)}, 0.1)
    yield case("shaft-too-thick", {"a": (s.drilled(), IDENTITY),
                                   "b": (s.cylinder((4, 4, -1), 1.6, 5), IDENTITY)}, 0.1)
    yield case("torus-sphere", {"a": (s.torus(), IDENTITY), "b": (s.sphere(r=2.95), IDENTITY)},
               0.1)
    yield case("many", {k: (box, move(2.05 * (k % 3), 3 * (k // 3), 0)) for k in range(9)}, 0.1)
    yield case("bad-shell", {"a": (s.shell_of(box), IDENTITY), "b": (box, move(1, 1, 1))}, 0.1)


def intersections():
    def case(name, mode, a, b, **options):
        job = {"op": "intersection", "mode": mode, "a": s.step(a), "b": s.step(b)}
        return Case(f"intersection/{name}", job, **options)

    stock = s.box(0, 0, 0, 10, 8, 4)
    pairs = {
        "boxes": (stock, s.box(6, 5, 2, 6, 6, 4)),
        "box-hole": (stock, s.cylinder((4, 4, -1), 1.5, 6)),
        "crossing-cylinders": (s.cylinder((0, 0, -4), 2, 8),
                               s.cylinder((-4, 0, 0), 1, 8, (1, 0, 0))),
        "sphere-box": (s.sphere((0, 0, 0), 3), s.box(0, -4, -4, 4, 8, 8)),
    }
    for name, (a, b) in pairs.items():
        yield case(f"section-{name}", "section", a, b)
        for mode in ("cut", "intersect", "add"):
            yield case(f"{mode}-{name}", mode, a, b,
                       faces=(mode, name) not in s.SPLIT_FACES)
    yield case("section-face-box", "section",
               s.face((-1, -1, 2), (11, -1, 2), (11, 9, 2), (-1, 9, 2)), stock)
    yield case("cut-in-two", "cut", stock, s.box(4, -1, -1, 2, 12, 8))
    for mode in ("section", "intersect"):
        yield case(f"bad-{mode}-apart", mode, stock, s.box(20))
    yield case("bad-cut-face", "cut", stock, s.face((0, 0, 1), (1, 0, 1), (1, 1, 1)))


def compare(report, case, a, b):
    """`result.json` of `solid-gaps`; the name of the broad phase is our own."""
    report.check("fields", sorted(a) == sorted(b), f"{sorted(a)} / {sorted(b)}")
    for key in ("method", "objects", "pairs", "unknown", "complete", "gap"):
        report.check(key, a[key] == b[key], f"OCCT {a[key]} ours {b[key]}")
    report.check("tallies", b["checked"] + b["pruned"] == b["pairs"], str(b))
    theirs, ours = ({tuple(i["ids"]): i for i in x["issues"]} for x in (a, b))
    report.check("pairs reported", sorted(theirs) == sorted(ours),
                 f"OCCT {sorted(theirs)} ours {sorted(ours)}")
    for ids in theirs.keys() & ours.keys():
        x, y = theirs[ids], ours[ids]
        report.check(f"{ids} status", x["status"] == y["status"],
                     f"OCCT {x['status']} ours {y['status']}")
        report.check(f"{ids} distance", abs(x["distance"] - y["distance"]) <= 1e-6,
                     f"OCCT {x['distance']!r} ours {y['distance']!r}")
        report.number(f"{ids} volume", x["volume"], y["volume"], case.tolerance, 1e-3)


def cases():
    yield from gaps()
    yield from intersections()
