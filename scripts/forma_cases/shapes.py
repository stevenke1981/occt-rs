"""Input shapes made with Open CASCADE."""
import io
import tempfile
from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder,
                             BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus)
from OCP.BRepTools import BRepTools
from OCP.IGESControl import IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopTools import TopTools_FormatVersion
from OCP.TopoDS import TopoDS_Compound
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt


# Booleans whose faces are cut along different seams in the two kernels. The
# shapes agree in volume, area, box and validity; only the face counts differ.
SPLIT_FACES = {("cut", "crossing-cylinders"), ("union", "crossing-cylinders"),
               ("add", "crossing-cylinders"), ("common", "sphere-box"),
               ("intersect", "sphere-box")}


def box(x=0, y=0, z=0, dx=2, dy=3, dz=4):
    return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), dx, dy, dz).Shape()


def axis(at=(0, 0, 0), direction=(0, 0, 1)):
    return gp_Ax2(gp_Pnt(*at), gp_Dir(*direction))


def cylinder(at=(0, 0, 0), r=1, h=3, direction=(0, 0, 1)):
    return BRepPrimAPI_MakeCylinder(axis(at, direction), r, h).Shape()


def sphere(at=(0, 0, 0), r=2):
    return BRepPrimAPI_MakeSphere(gp_Pnt(*at), r).Shape()


def cone(r1=2, r2=1, h=3):
    return BRepPrimAPI_MakeCone(axis(), r1, r2, h).Shape()


def torus(major=4, minor=1):
    return BRepPrimAPI_MakeTorus(axis(), major, minor).Shape()


def drilled():
    return BRepAlgoAPI_Cut(box(0, 0, 0, 10, 8, 3), cylinder((4, 4, -1), 1.5, 5)).Shape()


def compound(*shapes):
    group = TopoDS_Compound()
    builder = BRep_Builder()
    builder.MakeCompound(group)
    for shape in shapes:
        builder.Add(group, shape)
    return group


def children(shape, kind):
    it = TopExp_Explorer(shape, kind)
    out = []
    while it.More():
        out.append(it.Current())
        it.Next()
    return out


def faces(shape):
    return children(shape, TopAbs_FACE)


def shell_of(shape):
    return children(shape, TopAbs_SHELL)[0]


def face(*points):
    polygon = BRepBuilderAPI_MakePolygon()
    for p in points:
        polygon.Add(gp_Pnt(*p))
    polygon.Close()
    return BRepBuilderAPI_MakeFace(polygon.Wire()).Face()


def brep(shape):
    out = io.BytesIO()
    BRepTools.Write_s(shape, out, False, False,
                      TopTools_FormatVersion.TopTools_FormatVersion_CURRENT)
    return out.getvalue().decode("ascii")


def step(shape, unit="MM"):
    writer = STEPControl_Writer()
    Interface_Static.SetCVal_s("write.step.unit", unit)
    writer.Transfer(shape, STEPControl_AsIs)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "out.step"
        writer.Write(str(path))
        Interface_Static.SetCVal_s("write.step.unit", "MM")
        return path.read_text(encoding="ascii")


def iges(shape, mode=0, unit="MM"):
    writer = IGESControl_Writer(unit, mode)
    writer.AddShape(shape)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "out.iges"
        writer.Write(str(path))
        return path.read_bytes()


def patch(x=0.0, lift=1.3, domain=(0, 0, 1, 1), hole=None, weight=1.3):
    """Forma's default patch, shifted along x."""
    poles = []
    for j in range(16):
        px, pz = (j % 4) - 1.5, (j // 4) - 1.5
        center = abs(px) < 1 and abs(pz) < 1
        poles.append([px + x, lift if center else 0.12 * px * pz, pz,
                      weight if center else 1.0])
    return {"poles": poles, "domain": list(domain), "hole": list(hole) if hole else None}


def flat_patch(x0, x1, z0=0.0, z1=3.0):
    poles = [[x0 + (x1 - x0) * (j % 4) / 3, 0.0, z0 + (z1 - z0) * (j // 4) / 3, 1.0]
             for j in range(16)]
    return {"poles": poles, "domain": [0, 0, 1, 1], "hole": None}


def tetrahedron(s=4.0):
    p = [0, 0, 0, s, 0, 0, 0, s, 0, 0, 0, s]
    return {"p": p, "i": [0, 2, 1, 0, 1, 3, 1, 2, 3, 0, 3, 2]}


def mesh_box(dx=2.0, dy=3.0, dz=4.0):
    p = [c for z in (0, dz) for y in (0, dy) for x in (0, dx) for c in (x, y, z)]
    quads = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
    i = [k for a, b, c, d in quads for k in (a, b, c, a, c, d)]
    return {"p": p, "i": i}
