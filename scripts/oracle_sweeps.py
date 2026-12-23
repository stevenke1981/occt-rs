"""Compare the swept solids (lofts, pipes, revolutions, prisms, threads) with
Open CASCADE.

Test oracle only (needs the OCP package). Run from the repository root:

    python scripts/oracle_sweeps.py

It exports our solids to target/sweep_oracle with cargo, reads the STEP files
into Open CASCADE, and compares volume, area, face count and validity with the
same shapes built by Open CASCADE the way Forma 3D builds them.
Pass --no-export to reuse the files of the previous run.
"""
import math
import os
import pathlib
import subprocess
import sys

from OCP.BRepAdaptor import BRepAdaptor_CompCurve, BRepAdaptor_Curve
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (
    BRepBuilderAPI_MakeEdge,
    BRepBuilderAPI_MakeFace,
    BRepBuilderAPI_MakePolygon,
    BRepBuilderAPI_MakeWire,
    BRepBuilderAPI_RightCorner,
    BRepBuilderAPI_Transform,
)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepLib import BRepLib
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipeShell, BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeRevol
from OCP.BRepTools import BRepTools_WireExplorer
from OCP.GC import GC_MakeArcOfCircle
from OCP.GCPnts import GCPnts_UniformAbscissa
from OCP.GProp import GProp_GProps
from OCP.Geom import Geom_BSplineCurve, Geom_CylindricalSurface
from OCP.Geom2d import Geom2d_Line
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax1, gp_Ax2, gp_Ax3, gp_Circ, gp_Dir, gp_Dir2d, gp_Pnt, gp_Pnt2d, gp_Trsf, gp_Vec

ORIGIN = (0, 0, 0)
Z = gp_Dir(0, 0, 1)


def pnt(p):
    return gp_Pnt(*p)


def wire(*edges):
    maker = BRepBuilderAPI_MakeWire()
    for edge in edges:
        maker.Add(edge)
    return maker.Wire()


def polygon(points):
    maker = BRepBuilderAPI_MakePolygon()
    for p in points:
        maker.Add(pnt(p))
    maker.Close()
    return maker.Wire()


def polyline(points):
    maker = BRepBuilderAPI_MakePolygon()
    for p in points:
        maker.Add(pnt(p))
    return maker.Wire()


def circle(center, radius, normal=(0, 0, 1)):
    ring = gp_Circ(gp_Ax2(pnt(center), gp_Dir(*normal)), radius)
    return wire(BRepBuilderAPI_MakeEdge(ring).Edge())


def line(a, b):
    return BRepBuilderAPI_MakeEdge(pnt(a), pnt(b)).Edge()


def spline_edge(points):
    """Clamped uniform cubic, as BSplineCurve3d::clamped_uniform builds it."""
    poles = TColgp_Array1OfPnt(1, len(points))
    for i, p in enumerate(points):
        poles.SetValue(i + 1, pnt(p))
    spans = len(points) - 3
    knots, counts = TColStd_Array1OfReal(1, spans + 1), TColStd_Array1OfInteger(1, spans + 1)
    for i in range(spans + 1):
        knots.SetValue(i + 1, i)
        counts.SetValue(i + 1, 4 if i in (0, spans) else 1)
    return BRepBuilderAPI_MakeEdge(Geom_BSplineCurve(poles, knots, counts, 3)).Edge()


def square(z, side):
    h = side / 2
    return polygon([(-h, -h, z), (h, -h, z), (h, h, z), (-h, h, z)])


def hexagon(z, r):
    return polygon([(r * math.cos(math.pi * i / 3), r * math.sin(math.pi * i / 3), z) for i in range(6)])


def loft(sections, ruled=False, check=True):
    job = BRepOffsetAPI_ThruSections(True, ruled, 1e-7)
    job.CheckCompatibility(check)
    for section in sections:
        job.AddWire(section)
    job.Build()
    assert job.IsDone()
    return job.Shape()


def face(profile):
    return BRepBuilderAPI_MakeFace(profile, True).Face()


def revolve_about(direction, profile, angle):
    axis = gp_Ax1(pnt(ORIGIN), gp_Dir(*direction))
    return BRepPrimAPI_MakeRevol(face(profile), axis, angle, True).Shape()


def revolve(profile, angle):
    return revolve_about((0, 0, 1), profile, angle)


def prism(profile, vector):
    return BRepPrimAPI_MakePrism(face(profile), gp_Vec(*vector)).Shape()


def vase():
    arc = GC_MakeArcOfCircle(pnt((3, 0, 0)), pnt((3.5, 0, 1)), pnt((3, 0, 2))).Value()
    return wire(
        line((1, 0, 0), (3, 0, 0)),
        BRepBuilderAPI_MakeEdge(arc).Edge(),
        spline_edge([(3, 0, 2), (2, 0, 3), (1.5, 0, 2), (1, 0, 2)]),
        line((1, 0, 2), (1, 0, 0)),
    )


def spline_rail():
    return wire(spline_edge([(0, 0, 0), (10, 0, 0), (10, 10, 0), (20, 10, 5), (25, 0, 10)]))


def corner_rail():
    return polyline([(0, 0, 0), (10, 0, 0), (10, 10, 0), (10, 10, 10)])


def arc_rail():
    a = math.sqrt(0.5) * 3
    arc = GC_MakeArcOfCircle(pnt((5, 0, 0)), pnt((5 + a, 3 - a, 0)), pnt((8, 3, 0))).Value()
    return wire(
        line((0, 0, 0), (5, 0, 0)),
        BRepBuilderAPI_MakeEdge(arc).Edge(),
        line((8, 3, 0), (8, 8, 0)),
    )


RECTANGLE = [(-1, -0.5, 0), (1, -0.5, 0), (1, 0.5, 0), (-1, 0.5, 0)]
TRIANGLE = [(-1, -1, 0), (1, -1, 0), (0, 1.5, 0)]


def displaced(shape, frame):
    motion = gp_Trsf()
    motion.SetDisplacement(gp_Ax3(pnt(ORIGIN), Z), frame)
    return TopoDS.Wire(BRepBuilderAPI_Transform(shape, motion, True).Shape())


def pipe(section, rail, frenet=False):
    """cad.pipe: place the section on the rail start, then MakePipeShell."""
    edge = BRepAdaptor_Curve(BRepTools_WireExplorer(rail).Current())
    origin, tangent = gp_Pnt(), gp_Vec()
    edge.D1(edge.FirstParameter(), origin, tangent)
    job = BRepOffsetAPI_MakePipeShell(rail)
    job.SetMode(frenet)
    job.SetTransitionMode(BRepBuilderAPI_RightCorner)
    job.Add(displaced(section, gp_Ax3(origin, gp_Dir(tangent))), False, False)
    job.Build()
    assert job.IsDone() and job.MakeSolid()
    return job.Shape()


def twist_rail(section, rail, twist):
    """cad.twist_rail with no roll."""
    curve = BRepAdaptor_CompCurve(rail, True)
    count = max(33, 1 + math.ceil(abs(twist) / 7.5))
    samples = GCPnts_UniformAbscissa(curve, count, 1e-7)
    sections, previous, x = [], None, None
    for k in range(count):
        point, tangent = gp_Pnt(), gp_Vec()
        curve.D1(samples.Parameter(k + 1), point, tangent)
        z = gp_Dir(tangent)
        if previous is None:
            x = gp_Ax3(point, z).XDirection()
        elif previous.Angle(z) > 1e-10:
            x.Rotate(gp_Ax1(point, previous.Crossed(z)), previous.Angle(z))
        turned = x.Rotated(gp_Ax1(point, z), math.radians(twist * k / (count - 1)))
        sections.append(displaced(section, gp_Ax3(point, z, turned)))
        previous = z
    return loft(sections, check=False)


def thread(z, turns, internal):
    """cad_enclosure.helix."""
    surface = Geom_CylindricalSurface(gp_Ax3(), 1.23)
    path = Geom2d_Line(gp_Pnt2d(0, z), gp_Dir2d(math.tau, 0.5))
    edge = BRepBuilderAPI_MakeEdge(path, surface, 0.0, turns * math.hypot(math.tau, 0.5)).Edge()
    BRepLib.BuildCurves3d_s(edge)
    job = BRepOffsetAPI_MakePipeShell(wire(edge))
    job.SetMode(True)
    crest, half, flat = (1.57, 0.233, 0.095) if internal else (1.48, 0.19, 0.042)
    job.Add(polygon([(1.16, 0, z - half), (crest, 0, z - flat), (crest, 0, z + flat), (1.16, 0, z + half)]))
    job.Build()
    assert job.IsDone() and job.MakeSolid()
    return job.Shape()


def cylinder(z, r, h):
    return BRepPrimAPI_MakeCylinder(gp_Ax2(pnt((0, 0, z)), Z), r, h).Shape()


def fuse(a, b):
    return BRepAlgoAPI_Fuse(a, b).Shape()


def cut(a, b):
    return BRepAlgoAPI_Cut(a, b).Shape()


def screw():
    body = fuse(cylinder(-3.2, 1.23, 3.2), thread(-2.95, 4.5, False))
    body = fuse(body, cylinder(0, 2.38, 1.05))
    return cut(body, prism(hexagon(0.35, 1.18), (0, 0, 1)))


def post():
    tube = cut(cylinder(-4, 2.52, 3.2), cylinder(-4.2, 1.31, 4))
    return cut(tube, thread(-3.45, 6, True))


# name: (Open CASCADE builder, relative tolerance, compare face count)
# 1e-6 for analytic results, 1e-5 for lofts, 5e-5 where either side
# approximates a sweep by B-splines. The screw and post keep one face per turn
# on our side, so their face counts differ by construction.
CASES = {
    "loft_square_circle": (lambda: loft([square(0, 2), circle((0, 0, 3), 1)]), 1e-5, True),
    "loft_square_hexagon": (lambda: loft([square(0, 2), hexagon(3, 1)]), 1e-5, True),
    "loft_offset_circles": (lambda: loft([circle((0, 0, 0), 2), circle((0.5, 0, 3), 1)]), 1e-5, True),
    "loft_three_circles": (
        lambda: loft([circle((0, 0, 0), 1), circle((0, 0, 2), 2), circle((0, 0, 5), 1)]),
        1e-5,
        True,
    ),
    "loft_ruled_squares": (lambda: loft([square(0, 2), square(2, 4), square(5, 1)], ruled=True), 1e-6, True),
    "loft_five_squares": (
        lambda: loft([square(z, s) for z, s in [(0, 2), (1, 3), (2, 4), (5, 1), (7, 2)]]),
        1e-5,
        True,
    ),
    "revolve_circle_quarter": (lambda: revolve(circle((3, 0, 0), 1, (0, 1, 0)), math.pi / 2), 1e-6, True),
    "revolve_triangle_on_axis": (lambda: revolve(polygon([(0, 0, 0), (2, 0, 0), (0, 0, 3)]), 2.0), 1e-6, True),
    "revolve_line_arc_spline": (lambda: revolve(vase(), 3.5), 1e-6, True),
    "revolve_offset_circle": (lambda: revolve_about((0, 1, 0), circle((3, 0, 2), 1), 2.0), 1e-6, True),
    "prism_circle_oblique": (lambda: prism(circle(ORIGIN, 1), (2, 1, 3)), 1e-6, True),
    "prism_line_arc_spline": (lambda: prism(vase(), (0.5, 2, 0.25)), 1e-6, True),
    "pipe_corners_rectangle": (lambda: pipe(polygon(RECTANGLE), corner_rail()), 1e-6, True),
    "pipe_corners_circle": (lambda: pipe(circle(ORIGIN, 1), corner_rail()), 1e-6, True),
    "pipe_arc_rail_circle": (lambda: pipe(circle(ORIGIN, 1), arc_rail()), 1e-6, True),
    "pipe_spline_circle": (lambda: pipe(circle(ORIGIN, 1), spline_rail()), 5e-5, True),
    "pipe_spline_triangle": (lambda: pipe(polygon(TRIANGLE), spline_rail()), 5e-5, True),
    "pipe_spline_frenet": (lambda: pipe(polygon(TRIANGLE), spline_rail(), True), 5e-5, True),
    "twist_spline_90": (lambda: twist_rail(polygon(RECTANGLE), spline_rail(), 90), 5e-5, True),
    "twist_line_360": (
        lambda: twist_rail(polygon(RECTANGLE), polyline([(0, 0, 0), (0, 0, 10)]), 360),
        1e-5,
        True,
    ),
    "thread_external": (lambda: thread(-2.95, 4.5, False), 5e-5, True),
    "thread_internal": (lambda: thread(-3.45, 6, True), 5e-5, True),
    "screw": (screw, 5e-5, False),
    "post": (post, 5e-5, False),
}


# Open CASCADE's adaptive area integral is 4e-4 off on its own oblique prism
# of a circle (the exact value is 27.5268563300); its plain one is right there.
PLAIN_AREA = {"prism_circle_oblique", "prism_line_arc_spline"}


def measure(shape, plain_area=False):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumePropertiesGK_s(shape, volume, 1e-8)
    if plain_area:
        BRepGProp.SurfaceProperties_s(shape, area)
    else:
        BRepGProp.SurfaceProperties_s(shape, area, 1e-8)
    counts = []
    for kind in (TopAbs_FACE, TopAbs_SOLID):
        explorer, count = TopExp_Explorer(shape, kind), 0
        while explorer.More():
            count += 1
            explorer.Next()
        counts.append(count)
    return abs(volume.Mass()), area.Mass(), counts[0], counts[1]


def read(path):
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, path
    reader.TransferRoots()
    return reader.OneShape()


def export(root, directory):
    directory.mkdir(parents=True, exist_ok=True)
    for old in directory.glob("*"):
        old.unlink()
    environment = dict(os.environ, R11_EXPORT=str(directory))
    subprocess.run(
        ["cargo", "test", "--release", "-p", "occt-rs", "--test", "r11_export", "--", "--include-ignored"],
        cwd=root,
        env=environment,
        check=True,
    )


def main():
    root = pathlib.Path(__file__).resolve().parent.parent
    directory = root / "target" / "sweep_oracle"
    if "--no-export" not in sys.argv:
        export(root, directory)
    failed = []
    print(f"{'case':26} {'volume':>16} {'OCCT':>16} {'rel V':>8} {'rel A':>8} faces valid")
    for name, (build, tolerance, faces_compared) in CASES.items():
        ours = read(directory / f"{name}.step")
        exact_volume, exact_area, exact_faces = (directory / f"{name}.txt").read_text().split()[:3]
        volume, area, faces, solids = measure(ours)
        reference = measure(build(), name in PLAIN_AREA)
        valid = BRepCheck_Analyzer(ours).IsValid() and solids == 1
        errors = [abs(volume - reference[0]) / reference[0], abs(area - reference[1]) / reference[1]]
        # What Open CASCADE reads from the file must also match our own measure.
        kept = [abs(volume - float(exact_volume)) / volume, abs(area - float(exact_area)) / area]
        good = (
            valid
            and max(errors) <= tolerance
            and max(kept) <= 1e-5
            and faces == int(exact_faces)
            and (not faces_compared or faces == reference[2])
        )
        if not good:
            failed.append(name)
        print(
            f"{name:26} {volume:16.10f} {reference[0]:16.10f} {errors[0]:8.1e} {errors[1]:8.1e}"
            f" {faces}/{reference[2]} {valid}{'' if good else f'  FAIL (kept {max(kept):.1e})'}"
        )
    print(f"{len(CASES) - len(failed)}/{len(CASES)} passed" + (f"; failed: {failed}" if failed else ""))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
