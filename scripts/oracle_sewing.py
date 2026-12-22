"""Compare sewing of loose faces with Open CASCADE BRepBuilderAPI_Sewing.

Test oracle only (needs the OCP package). First export our results, then:

    R07_EXPORT=1 cargo test -p occt-rs --test r07_sewing -- --nocapture \
        --test-threads=1 > rows.txt
    python scripts/oracle_sewing.py rows.txt
"""
import math
import pathlib
import re
import sys

from OCP.BRep import BRep_Tool
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_Copy,
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_Sewing,
)
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.Geom import Geom_BSplineSurface
from OCP.gp import gp_Ax2, gp_Circ, gp_Dir, gp_Pnt
from OCP.GProp import GProp_GProps
from OCP.ShapeFix import ShapeFix_Solid
from OCP.TColgp import TColgp_Array2OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS

TOL = 1e-3


def explore(shape, kind):
    it = TopExp_Explorer(shape, kind)
    while it.More():
        yield it.Current()
        it.Next()


def loose(shape):
    return [BRepBuilderAPI_Copy(face).Shape() for face in explore(shape, TopAbs_FACE)]


def polygon(points):
    wire = BRepBuilderAPI_MakePolygon()
    for p in points:
        wire.Add(gp_Pnt(*p))
    wire.Close()
    return BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()


def box_faces(top_z=30.0, x=10.0, y=20.0, z=30.0):
    return [
        polygon(q)
        for q in (
            [(0, 0, 0), (0, y, 0), (x, y, 0), (x, 0, 0)],
            [(0, 0, 0), (x, 0, 0), (x, 0, z), (0, 0, z)],
            [(x, y, 0), (0, y, 0), (0, y, z), (x, y, z)],
            [(x, 0, 0), (x, y, 0), (x, y, z), (x, 0, z)],
            [(0, y, 0), (0, 0, 0), (0, 0, z), (0, y, z)],
            [(0, 0, top_z), (x, 0, top_z), (x, y, top_z), (0, y, top_z)],
        )
    ]


def disk(radius, z, seam, up):
    frame = gp_Ax2(
        gp_Pnt(0, 0, z),
        gp_Dir(0, 0, 1 if up else -1),
        gp_Dir(math.cos(seam), math.sin(seam), 0),
    )
    edge = BRepBuilderAPI_MakeEdge(gp_Circ(frame, radius)).Edge()
    return BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(edge).Wire(), True).Face()


def cylinder_faces():
    return loose(BRepPrimAPI_MakeCylinder(5.0, 12.0).Shape())


def turned_caps():
    side = cylinder_faces()[0]
    return [side, disk(5.0, 12.0, math.pi / 2, True), disk(5.0, 0.0, 2.5, False)]


def filleted():
    box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape()
    fillet = BRepFilletAPI_MakeFillet(box)
    for edge in explore(box, TopAbs_EDGE):
        fillet.Add(2.0, TopoDS.Edge_s(edge))
    return loose(fillet.Shape())


def bulged():
    poles = TColgp_Array2OfPnt(1, 4, 1, 4)
    for i in range(4):
        for j in range(4):
            inner = 1 <= i <= 2 and 1 <= j <= 2
            poles.SetValue(i + 1, j + 1, gp_Pnt(10 * i / 3, 10 * j / 3, 13 if inner else 10))
    knots = TColStd_Array1OfReal(1, 2)
    knots.SetValue(1, 0.0)
    knots.SetValue(2, 1.0)
    mults = TColStd_Array1OfInteger(1, 2)
    mults.SetValue(1, 4)
    mults.SetValue(2, 4)
    surface = Geom_BSplineSurface(poles, knots, knots, mults, mults, 3, 3)
    top = BRepBuilderAPI_MakeFace(surface, 1e-7).Face()
    return box_faces(10.0, 10.0, 10.0, 10.0)[:5] + [top]


def t_junction():
    halves = [
        polygon([(a, 0, 30), (b, 0, 30), (b, 20, 30), (a, 20, 30)])
        for a, b in ((0, 4), (4, 10))
    ]
    return box_faces()[:5] + halves


def flipped():
    faces = box_faces()
    for i in (0, 3):
        faces[i] = faces[i].Reversed()
    return faces


def duplicated():
    faces = box_faces()
    return faces + [BRepBuilderAPI_Copy(faces[5]).Shape()]


CASES = {
    "box": box_faces,
    "cylinder": cylinder_faces,
    "cylinder_turned_caps": turned_caps,
    "filleted_box": filleted,
    "sphere": lambda: loose(BRepPrimAPI_MakeSphere(4.0).Shape()),
    "torus": lambda: loose(BRepPrimAPI_MakeTorus(8.0, 2.0).Shape()),
    "nurbs_bulge": bulged,
    "t_junction": t_junction,
    "gap_below": lambda: box_faces(30.0 + 0.5 * TOL),
    "gap_above": lambda: box_faces(30.0 + 5.0 * TOL),
    "flipped_faces": flipped,
    "duplicated_face": duplicated,
    "missing_face": lambda: box_faces()[:5],
}


def measure(faces):
    sewing = BRepBuilderAPI_Sewing(TOL)
    for face in faces:
        sewing.Add(face)
    sewing.Perform()
    shape = sewing.SewedShape()
    free = sewing.NbFreeEdges()
    shells = [TopoDS.Shell_s(s) for s in explore(shape, TopAbs_SHELL)]
    if not shells and len(faces) == 1:
        # A single closed face is returned as itself.
        shells_closed = free == 0
        solids = []
    else:
        shells_closed = bool(shells) and all(BRep_Tool.IsClosed_s(s) for s in shells)
        solids = [ShapeFix_Solid().SolidFromShell(s) for s in shells]
    closed = free == 0 and shells_closed
    volume = area = 0.0
    if closed:
        for solid in solids or [shape]:
            v, a = GProp_GProps(), GProp_GProps()
            BRepGProp.VolumePropertiesGK_s(solid, v, 1e-9)
            BRepGProp.SurfaceProperties_s(solid, a, 1e-9)
            volume += abs(v.Mass())
            area += a.Mass()
    return free, int(closed), volume, area


def relative(ours, theirs):
    return abs(ours - theirs) / abs(theirs) if theirs else abs(ours)


def main():
    text = pathlib.Path(sys.argv[1]).read_text(errors="replace")
    ours = {
        m[1]: (int(m[2]), int(m[3]), float(m[4]), float(m[5]))
        for m in re.finditer(r"R07 (\w+) (\d+) (\d+) (\S+) (\S+)", text)
    }
    mismatches = 0
    print(f"{'case':22} {'free':>9} {'closed':>8} {'volume ours/OCCT':>27} {'rel':>9} {'area ours/OCCT':>27} {'rel':>9}")
    for name, build in CASES.items():
        if name not in ours:
            print(f"{name:22} missing from our rows")
            mismatches += 1
            continue
        a, b = ours[name], measure(build())
        dv, da = relative(a[2], b[2]), relative(a[3], b[3])
        same = a[0] == b[0] and a[1] == b[1] and dv < 3e-3 and da < 3e-3
        mismatches += not same
        print(
            f"{name:22} {a[0]:>4}/{b[0]:<4} {a[1]:>3}/{b[1]:<3} "
            f"{a[2]:13.4f}/{b[2]:<13.4f} {dv:9.1e} {a[3]:13.4f}/{b[3]:<13.4f} {da:9.1e}"
            f"{'' if same else '  DIFF'}"
        )
    print(f"{len(CASES) - mismatches}/{len(CASES)} cases agree")


if __name__ == "__main__":
    main()
