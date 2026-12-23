"""`import`, `export` and `sew`."""
from forma_cases import shapes as s
from forma_cases.common import IDENTITY, Case, move


def imports():
    def case(name, format, data, **options):
        if isinstance(data, str):
            data = data.encode("ascii")
        return Case(f"import/{name}", {"op": "import", "format": format, "tolerance": 0.02},
                    {f"input.{format}": data}, **options)

    solids = {"box": s.box(), "cylinder": s.cylinder(), "sphere": s.sphere(),
              "cone": s.cone(), "torus": s.torus(), "drilled": s.drilled(),
              "two-solids": s.compound(s.box(), s.cylinder((8, 0, 0)))}
    for name, shape in solids.items():
        yield case(f"step-{name}", "step", s.step(shape))
        yield case(f"brep-{name}", "brep", s.brep(shape))
    yield case("step-inch", "step", s.step(s.box(), "INCH"))
    yield case("step-shell", "step", s.step(s.shell_of(s.box())))
    yield case("step-face", "step", s.step(s.faces(s.cylinder())[0]))
    yield case("iges-box-faces", "iges", s.iges(s.box()))
    yield case("iges-box-brep", "iges", s.iges(s.box(), 1))
    yield case("iges-drilled", "iges", s.iges(s.drilled(), 1))
    yield case("iges-cylinder", "iges", s.iges(s.cylinder()))
    yield case("brep-face", "brep", s.brep(s.face((0, 0, 0), (2, 0, 0), (0, 2, 0))))
    yield case("brep-shell", "brep", s.brep(s.shell_of(s.cone())))
    yield case("bad-step-text", "step", "this is not a STEP file\n")
    yield case("bad-step-truncated", "step", s.step(s.box())[:600])
    yield case("bad-step-empty-data", "step",
               "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\nENDSEC;\nEND-ISO-10303-21;\n")
    yield case("bad-iges", "iges", "not IGES at all\n" * 4)
    yield case("bad-brep", "brep", "CASCADE Topology V3, (c) Open Cascade\nLocations x\n")
    edge_only = s.face((0, 0, 0), (1, 0, 0), (0, 1, 0))
    from OCP.TopAbs import TopAbs_EDGE
    yield case("bad-brep-edge-only", "brep", s.brep(s.children(edge_only, TopAbs_EDGE)[0]))


def exports():
    mirror = [-1, 0, 0, 3, 0, 1, 0, 0, 0, 0, 1, 0]
    turned = [0, -1, 0, 1, 1, 0, 0, 2, 0, 0, 1, 3]
    double = [2, 0, 0, 0, 0, 2, 0, 0, 0, 0, 2, 0]
    stretched = [2, 0, 0, 0, 0, 1, 0, 0, 0, 0, 3, 0]
    rz = [1, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0, 0]

    def item(data, matrix=IDENTITY):
        return {**data, "matrix": matrix}

    groups = {
        "mesh-tetrahedron": [item(s.tetrahedron())],
        "mesh-open": [item({"p": [0, 0, 0, 2, 0, 0, 2, 2, 0, 0, 2, 0], "i": [0, 1, 2, 0, 2, 3]},
                           turned)],
        "mesh-stretched": [item(s.mesh_box(), stretched)],
        "mesh-mirrored": [item(s.mesh_box(), mirror)],
        "brep-box-placed": [item({"brep": s.brep(s.box())}, turned)],
        "brep-cylinder-scaled": [item({"brep": s.brep(s.cylinder())}, double)],
        "brep-drilled-rotated": [item({"brep": s.brep(s.drilled())}, rz)],
        "brep-box-mirrored": [item({"brep": s.brep(s.box())}, mirror)],
        "brep-cylinder-mirrored": [item({"brep": s.brep(s.cylinder())}, mirror)],
        "history-step": [item({"step": s.step(s.drilled())}, move(1, 2, 3))],
        "patch": [item(s.patch())],
        "patch-domain": [item(s.patch(domain=(0.2, 0.1, 0.8, 0.7)), turned)],
        "patch-hole": [item(s.patch(hole=(0.3, 0.3, 0.6, 0.7)))],
        "patch-domain-hole": [item(s.patch(domain=(0.1, 0.0, 0.9, 1.0), hole=(0.2, 0.3, 0.5, 0.6)))],
        "patch-stretched": [item(s.patch(), stretched)],
        "patch-mirrored": [item(s.patch(), mirror)],
        "two-objects": [item({"brep": s.brep(s.box())}), item(s.tetrahedron(), move(10, 0, 0))],
    }
    for name, objects in groups.items():
        for format in ("brep", "step", "iges"):
            options = {}
            if name.startswith("brep-") and name.endswith("mirrored"):
                options["differs"] = "mirroring a B-Rep shape is unsupported (Forma scales are positive)"
            yield Case(f"export/{name}-{format}",
                       {"op": "export", "format": format, "objects": objects}, **options)
    degenerate = {
        "bad-degenerate": [item({"p": [0, 0, 0, 1, 0, 0, 2, 0, 0], "i": [0, 1, 2]})],
        "bad-repeated-corner": [item({"p": [0, 0, 0, 1, 0, 0, 0, 1, 0], "i": [0, 1, 1]})],
    }
    for name, objects in degenerate.items():
        yield Case(f"export/{name}", {"op": "export", "format": "step", "objects": objects},
                   differs="a zero-area triangle is refused; Open CASCADE builds a degenerate face")
    refused = {
        "bad-history-two-solids": [item({"step": s.step(s.compound(s.box(), s.box(9)))})],
        "bad-history-shell": [item({"step": s.step(s.shell_of(s.box()))})],
        "bad-history-text": [item({"step": "junk"})],
        "bad-brep": [item({"brep": "junk"})],
        "bad-hole-outside": [item(s.patch(hole=(0.3, 0.3, 1.6, 0.7)))],
    }
    for name, objects in refused.items():
        yield Case(f"export/{name}", {"op": "export", "format": "step", "objects": objects})
    yield Case("export/brep-stretched",
               {"op": "export", "format": "step",
                "objects": [item({"brep": s.brep(s.cylinder())}, stretched)]},
               differs="non-uniform scale of a B-Rep shape is unsupported")


def sews():
    def case(name, objects, seam=1e-4, **options):
        return Case(f"sew/{name}", {"op": "sew", "objects": objects, "seam": seam,
                                    "tolerance": 0.02}, **options)

    def item(data, matrix=IDENTITY):
        return {**data, "matrix": matrix}

    def brep(shape, matrix=IDENTITY):
        return item({"brep": s.brep(shape)}, matrix)

    a = s.face((0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0))
    b = s.face((2, 0, 0), (4, 0, 1), (4, 2, 1), (2, 2, 0))
    yield case("planar-pair", [brep(a), brep(b)])
    yield case("planar-pair-placed", [brep(a, move(1, 2, 3)), brep(b, move(1, 2, 3))])
    yield case("gap-within", [brep(a), brep(b, move(0.00005, 0, 0))],
               differs="closing a gap moves one face's edge onto the other (area changes by "
                       "gap x length); Open CASCADE keeps both faces and widens the tolerance")
    yield case("flat-patches", [item(s.flat_patch(0, 2)), item(s.flat_patch(2, 5))])
    left, right = s.patch(), s.patch()
    for k, pole in enumerate(right["poles"]):
        # Mirror the default patch across its edge x = 1.5.
        source = left["poles"][k - k % 4 + 3 - k % 4]
        pole[:] = [3 - source[0], source[1], source[2], source[3]]
    yield case("curved-patches", [item(left), item(right)])
    yield case("box-faces", [brep(f) for f in s.faces(s.box())])
    yield case("cylinder-faces", [brep(f) for f in s.faces(s.cylinder())])
    yield case("open-shell-and-face", [brep(s.compound(a)), brep(b)])
    yield case("bad-apart", [brep(a), brep(b, move(1, 0, 0))])
    yield case("bad-gap-too-wide", [brep(a), brep(b, move(0.01, 0, 0))])
    yield case("bad-solid", [brep(s.box()), brep(a)])
    yield case("bad-one-face", [brep(a)])
    third = s.face((2, 0, 0), (2, 2, 0), (2, 2, 2), (2, 0, 2))
    yield case("bad-three-on-an-edge", [brep(a), brep(b), brep(third)])


def cases():
    yield from imports()
    yield from exports()
    yield from sews()
