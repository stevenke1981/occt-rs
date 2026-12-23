"""Imperfect geometry derived from Open CASCADE files, for `oracle_repair.py`.

Each case is a file Open CASCADE wrote and then perturbed: faces moved apart,
edges split differently on their two sides, faces duplicated or reversed,
loops reversed, seam edges or p-curves removed, curves displaced.
"""
from __future__ import annotations

import re

from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import (BRepBuilderAPI_Copy, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakePolygon,
                                BRepBuilderAPI_Transform)
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec


def explore(shape, kind):
    it = TopExp_Explorer(shape, kind)
    while it.More():
        yield it.Current()
        it.Next()


def faces(shape):
    return [BRepBuilderAPI_Copy(f).Shape() for f in explore(shape, TopAbs_FACE)]


def compound(shapes):
    builder, out = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(out)
    for shape in shapes:
        builder.Add(out, shape)
    return out


def moved(shape, dx, dy, dz):
    trsf = gp_Trsf()
    trsf.SetTranslation(gp_Vec(dx, dy, dz))
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


def scattered(shapes, gap):
    """Moves every face differently, no two farther apart than `gap`."""
    signs = [(1, 0, 0), (-1, 1, 0), (0, -1, 1), (0, 0, -1), (1, 1, 1), (-1, 0, -1),
             (1, -1, 0), (0, 1, -1), (-1, -1, 1), (1, 0, -1)]
    return [moved(s, *(c * gap / 4 for c in signs[i % len(signs)])) for i, s in enumerate(shapes)]


def polygon(points):
    wire = BRepBuilderAPI_MakePolygon()
    for p in points:
        wire.Add(gp_Pnt(*p))
    wire.Close()
    return BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()


def split_box(first, second):
    """A 10 x 6 x 4 box whose top front edge is cut at `first` by the top face
    and at `second` by the front face."""
    a, b, c, d = (0, 0, 0), (10, 0, 0), (10, 6, 0), (0, 6, 0)
    e, f, g, h = (0, 0, 4), (10, 0, 4), (10, 6, 4), (0, 6, 4)
    top = [e, (first, 0, 4), f, g, h]
    front = [a, b, f, (second, 0, 4), e]
    rest = [[a, d, c, b], [b, c, g, f], [c, d, h, g], [d, a, e, h]]
    return [polygon(p) for p in [top, front] + rest]


def box():
    return BRepPrimAPI_MakeBox(10.0, 6.0, 4.0).Shape()


def cylinder():
    return BRepPrimAPI_MakeCylinder(3.0, 8.0).Shape()


def cone():
    return BRepPrimAPI_MakeCone(4.0, 2.0, 5.0).Shape()


def torus():
    return BRepPrimAPI_MakeTorus(6.0, 1.5).Shape()


def drilled():
    tool = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(5, 3, -1), gp_Dir(0, 0, 1)), 1.5, 6.0).Shape()
    return BRepAlgoAPI_Cut(box(), tool).Shape()


def filleted():
    shape = box()
    fillet = BRepFilletAPI_MakeFillet(shape)
    for edge in explore(shape, TopAbs_EDGE):
        fillet.Add(0.75, TopoDS.Edge_s(edge))
    return fillet.Shape()


def write_step(shape, path):
    writer = STEPControl_Writer()
    Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
    assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone
    assert writer.Write(str(path)) == IFSelect_RetDone


def write_iges(shape, path):
    writer = IGESControl_Writer("MM", 0)
    assert writer.AddShape(shape)
    writer.ComputeModel()
    assert writer.Write(str(path))


class Data:
    """The DATA section of a STEP file as `{number: body}`."""

    def __init__(self, text):
        self.head, rest = text.split("DATA;", 1)
        body, self.tail = rest.split("ENDSEC;", 1)
        self.items = {}
        for found in re.finditer(r"#(\d+)\s*=\s*((?:'(?:[^']|'')*'|[^;'])*);", body):
            self.items[int(found.group(1))] = " ".join(found.group(2).split())

    def of(self, kind):
        return [n for n, body in self.items.items() if body.startswith(kind + "(")]

    def refs(self, number):
        return [int(n) for n in re.findall(r"#(\d+)", self.items[number])]

    def add(self, body):
        number = max(self.items) + 1
        self.items[number] = body
        return number

    def text(self):
        lines = "".join(f"#{n} = {body};\n" for n, body in self.items.items())
        return f"{self.head}DATA;\n{lines}ENDSEC;{self.tail}"


def flip_flag(body):
    """Toggles the last logical of an entity."""
    at = max(body.rfind(".T."), body.rfind(".F."))
    other = ".F." if body[at:at + 3] == ".T." else ".T."
    return body[:at] + other + body[at + 3:]


def faces_on(data, surface):
    return [f for f in data.of("ADVANCED_FACE") if data.items[data.refs(f)[-1]].startswith(surface)]


def reverse_face(data, surface="PLANE", which=0):
    face = faces_on(data, surface)[which]
    data.items[face] = flip_flag(data.items[face])


def reverse_loop(data, surface="PLANE", which=0, bound=0):
    """Reverses the traversal of one wire, leaving the face's sense."""
    face = faces_on(data, surface)[which]
    loop = data.refs(data.refs(face)[bound])[0]
    edges = data.refs(loop)
    for edge in edges:
        data.items[edge] = flip_flag(data.items[edge])
    listed = ",".join(f"#{e}" for e in reversed(edges))
    data.items[loop] = f"EDGE_LOOP('',({listed}))"


def drop_seam(data, surface):
    """Splits a periodic face's one loop through its seam into two loops."""
    face = faces_on(data, surface)[0]
    bounds = data.refs(face)[:-1]
    assert len(bounds) == 1, "the face has one bound"
    loop = data.refs(bounds[0])[0]
    edges = data.refs(loop)
    curves = [data.refs(e)[-1] for e in edges]
    seam = {c for c in curves if curves.count(c) == 2}
    assert seam, "no seam edge"
    rings = [e for e, c in zip(edges, curves) if c not in seam]
    made = []
    for ring in rings:
        loop = data.add(f"EDGE_LOOP('',(#{ring}))")
        made.append(data.add(f"FACE_BOUND('',#{loop},.T.)"))
    listed = ",".join(f"#{b}" for b in made)
    sense = data.items[face][-4:-1]
    data.items[face] = f"ADVANCED_FACE('',({listed}),#{data.refs(face)[-1]},{sense})"


def drop_pcurves(data):
    """Points every edge at its 3D curve."""
    replaced = {n: data.refs(n)[0] for n in data.of("SURFACE_CURVE") + data.of("SEAM_CURVE")}
    for number in data.of("EDGE_CURVE"):
        data.items[number] = re.sub(
            r"#(\d+)", lambda m: f"#{replaced.get(int(m.group(1)), int(m.group(1)))}",
            data.items[number])
    for number in replaced:
        del data.items[number]


def pcurve_points(data):
    out = []
    for number, body in data.items.items():
        if body.startswith("CARTESIAN_POINT(") and body.count(",") == 2:
            out.append(number)
    return out


def shift_pcurves(data, amount):
    """Moves the parameter-space points of every p-curve."""
    for number in pcurve_points(data):
        found = re.search(r"\(([^()]*)\)\s*\)$", data.items[number])
        u, v = (float(x) for x in found.group(1).split(","))
        data.items[number] = f"CARTESIAN_POINT('',({u + amount!r},{v - amount!r}))"


def shift_curve(data, amount):
    """Moves one straight edge's 3D line off its faces and vertices."""
    for edge in data.of("EDGE_CURVE"):
        curve = data.refs(edge)[2]
        if data.items[curve].startswith("SURFACE_CURVE("):
            curve = data.refs(curve)[0]
        if data.items[curve].startswith("LINE("):
            point = data.refs(curve)[0]
            found = re.search(r"\(([^()]*)\)\s*\)$", data.items[point])
            x, y, z = (float(n) for n in found.group(1).split(","))
            moved_point = data.add(
                f"CARTESIAN_POINT('',({x + amount!r},{y + amount!r},{z + amount!r}))")
            data.items[curve] = data.items[curve].replace(f"#{point},", f"#{moved_point},")
            return
    raise AssertionError("no line edge")


def step(shape_of, edit=None):
    """A case written as STEP by Open CASCADE and then edited."""
    def make(folder, name):
        path = folder / f"{name}.step"
        write_step(shape_of(), path)
        if edit:
            data = Data(path.read_text())
            edit(data)
            path.write_text(data.text())
        return path
    return make


def iges(shape_of):
    def make(folder, name):
        path = folder / f"{name}.igs"
        write_iges(shape_of(), path)
        return path
    return make


def loose(shape_of, gap=0.0, extra=None, drop=None):
    def shape():
        parts = faces(shape_of()) if callable(shape_of) else list(shape_of)
        parts = scattered(parts, gap) if gap else parts
        if extra:
            parts += extra(parts)
        if drop is not None:
            del parts[drop]
        return compound(parts)
    return shape


def one_moved(shape_of, amount):
    def shape():
        parts = faces(shape_of())
        parts[0] = moved(parts[0], amount, 0, 0)
        return compound(parts)
    return shape


def small_extra(size):
    """A triangle smaller than the tolerance at a box corner."""
    def make(_):
        return [polygon([(0, 0, 4), (size, 0, 4), (0, size, 4)])]
    return make


def sliver_extra(width):
    def make(_):
        return [polygon([(0, 0, 4), (10, 0, 4), (5, width, 4)])]
    return make


# name: (maker, tolerance, what Open CASCADE and we must agree on)
#   "closed": both give a valid closed solid of the same volume;
#   "open": both leave the same number of free edges;
#   "error": we report that the tolerance cannot close it.
CASES = {
    "gap_1e-5": (step(loose(box, 1e-5)), 1e-4, "closed"),
    "gap_1e-3_splits": (step(loose(split_box(3.0, 7.0), 1e-3)), 5e-3, "closed"),
    "gap_1e-2_splits": (step(loose(split_box(4.999, 5.002), 1e-2)), 2e-2, "closed"),
    "gap_cylinder": (step(loose(cylinder, 1e-4)), 1e-3, "closed"),
    "gap_cone": (step(loose(cone, 1e-3)), 5e-3, "closed"),
    "gap_fillets": (step(loose(filleted, 1e-4)), 1e-3, "closed"),
    "gap_drilled": (step(loose(drilled, 1e-4)), 1e-3, "closed"),
    "iges_box": (iges(box), 1e-6, "closed"),
    "iges_fillets": (iges(filleted), 1e-4, "closed"),
    "iges_drilled_gaps": (iges(loose(drilled, 1e-3)), 5e-3, "closed"),
    "iges_torus": (iges(torus), 1e-4, "closed"),
    "gap_too_wide": (step(one_moved(box, 0.05)), 1e-3, "open"),
    "missing_face": (step(loose(box, 1e-5, drop=0)), 1e-4, "open"),
    "duplicate_face": (step(loose(box, extra=lambda p: [faces(p[2])[0]])), 1e-4, "closed"),
    "duplicate_near": (step(loose(box, extra=lambda p: [moved(p[3], 0, 0, 5e-5)])), 1e-3,
                       "closed"),
    "overlapping_face": (step(loose(box, extra=lambda _: [
        polygon([(2, 1, 4), (8, 1, 4), (8, 5, 4), (2, 5, 4)])])), 1e-3, "error"),
    "tiny_face": (step(loose(box, extra=small_extra(2e-4))), 1e-3, "closed"),
    "sliver_face": (step(loose(box, extra=sliver_extra(2e-4))), 1e-3, "closed"),
    "reversed_face": (step(box, lambda d: reverse_face(d, which=1)), 1e-4, "closed"),
    "reversed_cylinder_face": (step(cylinder, lambda d: reverse_face(d, "CYLINDRICAL")), 1e-4,
                               "closed"),
    "reversed_loop": (step(box, lambda d: reverse_loop(d, which=2)), 1e-4, "closed"),
    "reversed_hole_loop": (step(drilled, lambda d: reverse_loop(d, which=4, bound=1)), 1e-4,
                           "closed"),
    "no_seam_cylinder": (step(cylinder, lambda d: drop_seam(d, "CYLINDRICAL")), 1e-4, "closed"),
    "no_seam_cone": (step(cone, lambda d: drop_seam(d, "CONICAL")), 1e-4, "closed"),
    "no_seam_hole": (step(drilled, lambda d: drop_seam(d, "CYLINDRICAL")), 1e-4, "closed"),
    "no_pcurves": (step(cylinder, drop_pcurves), 1e-4, "closed"),
    "wrong_pcurves": (step(cylinder, lambda d: shift_pcurves(d, 0.3)), 1e-4, "closed"),
    "curve_off_within": (step(box, lambda d: shift_curve(d, 2e-4)), 1e-3, "closed"),
    "curve_off_beyond": (step(box, lambda d: shift_curve(d, 0.05)), 1e-3, "error"),
}
