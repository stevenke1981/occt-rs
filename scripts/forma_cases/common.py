"""Cases, Open CASCADE measurements and the comparison of two answers."""
import json
import math
from dataclasses import dataclass, field

from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Builder
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepTools import BRepTools
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Reader
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS_Shape

IDENTITY = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0]


@dataclass
class Case:
    name: str
    job: dict
    files: dict = field(default_factory=dict)
    # "step" or "brep" for an Img2CAD request.
    model: str = ""
    # Relative tolerance on exact volume and area; box in the same proportion.
    tolerance: float = 1e-5
    # Compare face counts.
    faces: bool = True
    # A refusal of ours where OCCT succeeds, or another known difference.
    differs: str = ""


@dataclass
class Outcome:
    directory: object
    code: object
    error: object
    seconds: float


def move(x, y, z):
    return [1, 0, 0, x, 0, 1, 0, y, 0, 0, 1, z]


def count(shape, kind):
    found = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, found)
    return found.Size()


def measure(shape):
    """Counts, exact volume of the solids, area, box and validity."""
    out = {"solids": count(shape, TopAbs_SOLID), "shells": count(shape, TopAbs_SHELL),
           "faces": count(shape, TopAbs_FACE), "volume": 0.0, "area": 0.0, "length": 0.0,
           "bbox": None, "valid": None}
    out["valid"] = BRepCheck_Analyzer(shape).IsValid()
    solids = TopExp_Explorer(shape, TopAbs_SOLID)
    while solids.More():
        props = GProp_GProps()
        BRepGProp.VolumePropertiesGK_s(solids.Current(), props, 1e-9)
        out["volume"] += props.Mass()
        solids.Next()
    if out["faces"]:
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(shape, props, 1e-9)
        out["area"] = props.Mass()
    elif count(shape, TopAbs_EDGE):
        props = GProp_GProps()
        BRepGProp.LinearProperties_s(shape, props)
        out["length"] = props.Mass()
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box, False, False)
    if not box.IsVoid():
        out["bbox"] = [*box.CornerMin().Coord(), *box.CornerMax().Coord()]
    return out


def read_brep(path):
    shape = TopoDS_Shape()
    BRepTools.Read_s(shape, str(path), BRep_Builder())
    return shape


def read_shape(path):
    if path.suffix == ".brep" or path.name == "solid" and path.read_bytes()[:64].strip().startswith(
            (b"DBRep", b"CASCADE")):
        return read_brep(path)
    head = path.read_bytes()[:64]
    reader = STEPControl_Reader() if head.startswith(b"ISO-10303") else IGESControl_Reader()
    if reader.ReadFile(str(path)) != 1:
        raise ValueError(f"Open CASCADE cannot read {path}")
    reader.TransferRoots()
    return reader.OneShape()


def mesh_measure(p, i):
    """Signed volume and area of a triangle list."""
    volume = area = 0.0
    for t in range(0, len(i), 3):
        a, b, c = (p[3 * k:3 * k + 3] for k in i[t:t + 3])
        u = [b[k] - a[k] for k in range(3)]
        v = [c[k] - a[k] for k in range(3)]
        n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
        area += math.sqrt(sum(x * x for x in n)) / 2
        volume += sum(a[k] * n[k] for k in range(3)) / 6
    return volume, area


def closed(p, i, tolerance=1e-6):
    """Whether every mesh edge is shared by two triangles running opposite ways."""
    key = {}
    for k in range(len(p) // 3):
        key[k] = tuple(round(x / tolerance) for x in p[3 * k:3 * k + 3])
    edges = {}
    for t in range(0, len(i), 3):
        for a, b in ((0, 1), (1, 2), (2, 0)):
            e = (key[i[t + a]], key[i[t + b]])
            if e[0] != e[1]:
                edges[e] = edges.get(e, 0) + 1
    return all(edges.get((b, a), 0) == n for (a, b), n in edges.items())


class Report:
    def __init__(self):
        self.notes = []
        self.bad = False

    def check(self, what, ok, detail=""):
        if not ok:
            self.bad = True
            self.notes.append(f"{what}: {detail}")

    def number(self, what, a, b, tolerance, scale=None):
        scale = max(abs(a), scale or 0.0, 1e-9)
        self.check(what, abs(a - b) <= tolerance * scale,
                   f"OCCT {a!r} ours {b!r} (rel {abs(a - b) / scale:.1e})")

    def shapes(self, case, a, b, what="shape"):
        for key in ("solids", "valid") + (("faces",) if case.faces else ()):
            self.check(f"{what} {key}", a[key] == b[key], f"OCCT {a[key]} ours {b[key]}")
        size = 1.0
        if a["bbox"]:
            size = max(a["bbox"][k + 3] - a["bbox"][k] for k in range(3))
        self.number(f"{what} volume", a["volume"], b["volume"], case.tolerance,
                    size ** 3 * 1e-3)
        self.number(f"{what} area", a["area"], b["area"], case.tolerance)
        self.number(f"{what} length", a["length"], b["length"], case.tolerance)
        self.check(f"{what} box", (a["bbox"] is None) == (b["bbox"] is None), "one is empty")
        if a["bbox"] and b["bbox"]:
            slack = max(case.tolerance * max(size, 1.0), 2e-6)
            worst = max(abs(x - y) for x, y in zip(a["bbox"], b["bbox"]))
            self.check(f"{what} box", worst <= slack, f"differs by {worst:.2e}")

    def mesh(self, a, b, chord, what="mesh"):
        for name, m in (("OCCT", a), ("ours", b)):
            top = len(m["p"]) // 3
            self.check(f"{what} indices", m["i"] and len(m["i"]) % 3 == 0 and
                       max(m["i"]) < top and min(m["i"]) >= 0, f"{name} out of range")
        (va, aa), (vb, ab) = mesh_measure(a["p"], a["i"]), mesh_measure(b["p"], b["i"])
        if closed(a["p"], a["i"]):
            self.check(f"{what} closed", closed(b["p"], b["i"]), "ours leaks")
        slack = 2 * chord * aa + 1e-9
        self.check(f"{what} volume", abs(va - vb) <= slack,
                   f"OCCT {va:.6f} ours {vb:.6f} (chord bound {slack:.3g})")
        self.check(f"{what} area", abs(aa - ab) <= 0.02 * aa + chord,
                   f"OCCT {aa:.6f} ours {ab:.6f}")


def compare_json(report, case, a, b):
    """`result.json` of import, sew and precision."""
    report.check("fields", sorted(a) == sorted(b), f"{sorted(a)} / {sorted(b)}")
    shapes = []
    for outcome, data in (("ocp", a), ("ours", b)):
        path = report.directory / f"{outcome}.brep"
        path.write_text(data["brep"], encoding="ascii")
        shapes.append(measure(read_brep(path)))
    report.shapes(case, *shapes)
    report.mesh(a, b, case.job.get("tolerance", 0.02))


def compare(case, ocp, ours):
    """Returns the status of a case and its notes."""
    report = Report()
    report.directory = ours.directory
    if ocp.error or ours.error:
        notes = [f"OCCT: {ocp.error or 'succeeded'}", f"ours: {ours.error or 'succeeded'}"]
        if ocp.error and ours.error:
            report.check("exit", ocp.code != 0 and ours.code != 0, f"{ocp.code} {ours.code}")
            return ("FAIL" if report.bad else "refused"), notes + report.notes
        if case.differs:
            return "differs", [case.differs] + notes
        return "FAIL", notes
    try:
        outputs = sorted(p.name for p in ocp.directory.iterdir()
                         if p.name.startswith("result.") or p.name == "solid")
        for name in outputs:
            a, b = ocp.directory / name, ours.directory / name
            report.check(name, b.exists(), "we wrote no such file")
            if not b.exists():
                continue
            if name == "result.json":
                a, b = (json.loads(x.read_text(encoding="utf8")) for x in (a, b))
                special = case.job.get("op")
                if special in ("solid-gaps", "shell", "shell-audit"):
                    from forma_cases import gap_cases, shell_cases
                    owner = gap_cases if special == "solid-gaps" else shell_cases
                    owner.compare(report, case, a, b)
                else:
                    compare_json(report, case, a, b)
            else:
                report.shapes(case, measure(read_shape(a)), measure(read_shape(b)), name)
        report.check("outputs", bool(outputs), "OCCT wrote nothing")
    except Exception as error:  # a broken answer is a failure of the case
        report.check("comparison", False, f"{type(error).__name__}: {error}")
    if report.bad:
        if case.differs:
            return "differs", [case.differs] + report.notes
        return "FAIL", report.notes
    return "same", report.notes
