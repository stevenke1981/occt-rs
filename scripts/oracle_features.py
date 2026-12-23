"""Oracle for `occt_rs::features` against Open CASCADE (OCP 7.9).

  python scripts/oracle_features.py gen    writes the table of OCCT results
  python scripts/oracle_features.py check DIR
        reads the STEP files `r14_oracle.rs` wrote to DIR (`R14_OUT=DIR cargo
        test -p occt-rs --test r14_oracle`) and compares volume, area, face
        count and BRepCheck validity with the same operations done by OCCT.

A case is a list of steps: a first solid, Booleans with further solids, and
blends of the edges closest to the given points.
"""
import math
import sys
from pathlib import Path

from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon,
                                BRepBuilderAPI_MakeVertex)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeSphere)
from OCP.GProp import GProp_GProps
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp
from OCP.TopTools import TopTools_IndexedMapOfShape
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Vec

TABLE = Path(__file__).resolve().parents[1] / "crates/occt-rs/tests/r14_data/features.txt"


def around(x, y, r, z):
    """A point of a circle about a vertical axis, away from the seam."""
    return (round(x + r * math.cos(1.9), 9), round(y + r * math.sin(1.9), 9), z)


def box_edges(dx, dy, dz):
    out = []
    for a in (0, 1):
        for b in (0, 1):
            out += [(dx / 2, a * dy, b * dz), (a * dx, dy / 2, b * dz), (a * dx, b * dy, dz / 2)]
    return out


def fillet(r, *points):
    return ("fillet", r, list(points))


def chamfer(d, *points):
    return ("chamfer", d, list(points))


BOX = "box 0 0 0 10 8 6"
TOP = [(5, 0, 6), (5, 8, 6), (0, 4, 6), (10, 4, 6)]
VERTICAL = [(0, 0, 3), (10, 0, 3), (10, 8, 3), (0, 8, 3)]
AT_CORNER = [(5, 0, 6), (0, 4, 6), (0, 0, 3)]
ELL = "prism 5 0 0 10 0 10 4 4 4 4 10 0 10"
ELL_TOP = [(5, 0, 5), (10, 2, 5), (7, 4, 5), (4, 7, 5), (2, 10, 5), (0, 5, 5)]
TRIANGLE = "prism 6 0 0 10 0 4 7"
HEXAGON = "prism 4 " + " ".join(
    f"{6 * math.cos(math.pi * k / 3):.12f} {6 * math.sin(math.pi * k / 3):.12f}" for k in range(6))
HEXAGON_TOP = [(5.196152422706632 * math.cos(math.pi * (2 * k + 1) / 6),
                5.196152422706632 * math.sin(math.pi * (2 * k + 1) / 6), 4) for k in range(6)]
SLANT = "prism 6 0 0 10 0 7 6 0 6"
CYLINDER = "cyl 0 0 0 5 8"
CONE = "cone 0 0 0 6 3 5"
BOSS = ["box 0 0 0 20 20 4", "fuse cyl 10 10 4 4 5"]
DRILLED = ["box 0 0 0 20 20 6", "cut cyl 10 10 -1 3 8"]
SHAFT = ["cyl 0 0 0 6 4", "fuse cyl 0 0 4 3 6"]
POCKET = ["box 0 0 0 10 10 5", "cut sphere 5 5 5 3"]
STEP_BLOCK = ["box 0 0 0 10 8 6", "cut box 6 -1 3 6 10 5"]
FLAT = ["cyl 0 0 0 5 10", "cut box 3 -6 -1 6 12 12"]
BLIND = ["box 0 0 0 20 20 8", "cut cyl 10 10 3 4 6"]

CASES = [
    ("box_edge_fillet", [BOX, fillet(2, (5, 0, 6))]),
    ("box_edge_chamfer", [BOX, chamfer(2, (5, 0, 6))]),
    ("box_vertical_fillet", [BOX, fillet(1.5, *VERTICAL)]),
    ("box_vertical_chamfer", [BOX, chamfer(1.5, *VERTICAL)]),
    ("box_top_fillet", [BOX, fillet(1.5, *TOP)]),
    ("box_top_chamfer", [BOX, chamfer(1.5, *TOP)]),
    ("box_all_fillet", [BOX, fillet(1.2, *box_edges(10, 8, 6))]),
    ("box_all_chamfer", [BOX, chamfer(1.2, *box_edges(10, 8, 6))]),
    ("box_corner_fillet", [BOX, fillet(1.5, *AT_CORNER)]),
    ("box_corner_chamfer", [BOX, chamfer(1.5, *AT_CORNER)]),
    ("box_two_adjacent", [BOX, fillet(2, (5, 0, 6), (10, 4, 6))]),
    ("ell_concave_fillet", [ELL, fillet(2, (4, 4, 2.5))]),
    ("ell_concave_chamfer", [ELL, chamfer(2, (4, 4, 2.5))]),
    ("ell_top_fillet", [ELL, fillet(1, *ELL_TOP)]),
    ("ell_top_chamfer", [ELL, chamfer(1, *ELL_TOP)]),
    ("triangle_vertical_fillet", [TRIANGLE, fillet(1, (0, 0, 3), (10, 0, 3), (4, 7, 3))]),
    ("triangle_vertical_chamfer", [TRIANGLE, chamfer(1, (0, 0, 3), (10, 0, 3))]),
    ("hexagon_top_fillet", [HEXAGON, fillet(1, *HEXAGON_TOP)]),
    ("hexagon_top_chamfer", [HEXAGON, chamfer(1, *HEXAGON_TOP)]),
    ("slanted_end_fillet", [SLANT, fillet(1.5, (5, 0, 6))]),
    ("slanted_end_chamfer", [SLANT, chamfer(1.5, (5, 0, 6))]),
    ("cylinder_rim_fillet", [CYLINDER, fillet(1, around(0, 0, 5, 8))]),
    ("cylinder_wide_tube_fillet", [CYLINDER, fillet(3, around(0, 0, 5, 8))]),
    ("cylinder_rim_chamfer", [CYLINDER, chamfer(1.5, around(0, 0, 5, 8), around(0, 0, 5, 0))]),
    ("cone_rim_fillet", [CONE, fillet(1, around(0, 0, 3, 5), around(0, 0, 6, 0))]),
    ("cone_rim_chamfer", [CONE, chamfer(1, around(0, 0, 3, 5), around(0, 0, 6, 0))]),
    ("boss_fillet", BOSS + [fillet(1.5, around(10, 10, 4, 4), around(10, 10, 4, 9))]),
    ("boss_chamfer", BOSS + [chamfer(1.5, around(10, 10, 4, 4))]),
    ("hole_fillet", DRILLED + [fillet(1, around(10, 10, 3, 6), around(10, 10, 3, 0))]),
    ("hole_chamfer", DRILLED + [chamfer(1, around(10, 10, 3, 6))]),
    ("blind_floor_fillet", BLIND + [fillet(1, around(10, 10, 4, 3), around(10, 10, 4, 8))]),
    ("shaft_fillet", SHAFT + [fillet(1, around(0, 0, 3, 4), around(0, 0, 6, 4),
                                     around(0, 0, 3, 10))]),
    ("shaft_chamfer", SHAFT + [chamfer(1, around(0, 0, 3, 4), around(0, 0, 3, 10))]),
    ("spherical_pocket_fillet", POCKET + [fillet(0.8, around(5, 5, 3, 5))]),
    ("step_concave_fillet", STEP_BLOCK + [fillet(1, (6, 4, 3), (6, 4, 6))]),
    ("flat_shaft_fillet", FLAT + [fillet(1, (3, 4, 5), (3, -4, 5))]),
    ("rounded_plate", [BOX, fillet(2, *VERTICAL), fillet(1, (5, 0, 6))]),
    ("rounded_plate_chamfer", [BOX, fillet(2, *VERTICAL), chamfer(1, (5, 0, 6))]),
]


def primitive(words):
    kind, v = words[0], [float(w) for w in words[1:]]
    if kind == "box":
        return BRepPrimAPI_MakeBox(gp_Pnt(*v[:3]), *v[3:]).Shape()
    axis = lambda: gp_Ax2(gp_Pnt(*v[:3]), gp_Dir(0, 0, 1))
    if kind == "cyl":
        return BRepPrimAPI_MakeCylinder(axis(), v[3], v[4]).Shape()
    if kind == "cone":
        return BRepPrimAPI_MakeCone(axis(), v[3], v[4], v[5]).Shape()
    if kind == "sphere":
        return BRepPrimAPI_MakeSphere(gp_Pnt(*v[:3]), v[3]).Shape()
    height, points = v[0], v[1:]
    wire = BRepBuilderAPI_MakePolygon()
    for i in range(0, len(points), 2):
        wire.Add(gp_Pnt(points[i], points[i + 1], 0))
    wire.Close()
    face = BRepBuilderAPI_MakeFace(wire.Wire()).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, height)).Shape()


def subshapes(shape, kind):
    found = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, found)
    return [found.FindKey(i) for i in range(1, found.Size() + 1)]


def edge_near(shape, point):
    vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*point)).Vertex()
    return TopoDS.Edge_s(min(
        subshapes(shape, TopAbs_EDGE),
        key=lambda e: BRepExtrema_DistShapeShape(vertex, e).Value()))


def build(steps):
    shape = primitive(steps[0].split())
    for step in steps[1:]:
        if isinstance(step, str):
            words = step.split()
            op = BRepAlgoAPI_Cut if words[0] == "cut" else BRepAlgoAPI_Fuse
            shape = op(shape, primitive(words[1:])).Shape()
            continue
        kind, size, points = step
        make = (BRepFilletAPI_MakeFillet if kind == "fillet" else BRepFilletAPI_MakeChamfer)(shape)
        chosen = []
        for point in points:
            edge = edge_near(shape, point)
            # One edge of a tangent chain brings the whole chain.
            if any(edge.IsSame(c) for c in chosen) or make.Contour(edge) != 0:
                continue
            chosen.append(edge)
            make.Add(float(size), edge)
        shape = make.Shape()
    return shape


def measure(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, 1e-9)
    BRepGProp.SurfaceProperties_s(shape, area, 1e-9)
    return volume.Mass(), area.Mass(), len(subshapes(shape, TopAbs_FACE))


def text(step):
    if isinstance(step, str):
        return step
    kind, size, points = step
    return f"{kind} {size} " + " ".join(f"{c:.12g}" for p in points for c in p)


def generate():
    lines = []
    for name, steps in CASES:
        try:
            shape = build(steps)
            valid = BRepCheck_Analyzer(shape).IsValid()
            volume, area, faces = measure(shape)
        except Exception as error:  # OCCT could not build the case
            print("OCCT failed:", name, error)
            continue
        lines.append(f"{name} | {' ; '.join(map(text, steps))} | "
                     f"{volume:.12f} {area:.12f} {faces} {int(valid)}")
        print(lines[-1].split("|")[0], volume, area, faces, valid)
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    TABLE.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def check(directory):
    bad = 0
    for line in TABLE.read_text(encoding="utf-8").splitlines():
        name, _, expected = (part.strip() for part in line.split("|"))
        volume, area, faces, _ = expected.split()
        path = Path(directory) / f"{name}.step"
        if not path.exists():
            print(f"{name}: no file")
            bad += 1
            continue
        reader = STEPControl_Reader()
        reader.ReadFile(str(path))
        reader.TransferRoots()
        shape = reader.OneShape()
        found = measure(shape)
        valid = BRepCheck_Analyzer(shape).IsValid()
        solids = len(subshapes(shape, TopAbs_SOLID))
        ev = abs(found[0] - float(volume)) / float(volume)
        ea = abs(found[1] - float(area)) / float(area)
        ok = valid and solids == 1 and ev <= 1e-5 and ea <= 1e-5 and found[2] == int(faces)
        bad += not ok
        print(f"{name:28} ours {found[0]:14.8f} occt {float(volume):14.8f} "
              f"dV {ev:.1e} dA {ea:.1e} faces {found[2]}/{faces} valid {valid} "
              f"{'OK' if ok else 'FAIL'}")
    print(f"{bad} failures")
    return bad


if __name__ == "__main__":
    if sys.argv[1] == "gen":
        generate()
    else:
        sys.exit(1 if check(sys.argv[2]) else 0)
