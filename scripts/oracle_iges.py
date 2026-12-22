#!/usr/bin/env python3
"""IGES oracle against original Open CASCADE (OCP).

    python scripts/oracle_iges.py generate target/iges_corpus
        writes every case with write.iges.brep.mode 0 (trimmed surfaces) and 1
        (B-Rep solids) plus manifest.tsv: case, mode, solids, faces, volume, area
    cargo test -p occt-rs --release --test r08_iges_corpus -- --ignored --nocapture
        reads them, compares with the manifest and writes them back to
        target/iges_corpus/ours
    python scripts/oracle_iges.py check target/iges_corpus
        reads the files of `ours` with OCP and compares with the manifest
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeSolid,
                                BRepBuilderAPI_NurbsConvert, BRepBuilderAPI_Sewing,
                                BRepBuilderAPI_Transform)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Reader, IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.Message import Message, Message_Gravity
from OCP.ShapeFix import ShapeFix_Solid
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shell
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec


def pnt(x, y, z):
    return gp_Pnt(float(x), float(y), float(z))


def axis(x=0.0, y=0.0, z=0.0, d=(0, 0, 1)):
    return gp_Ax2(pnt(x, y, z), gp_Dir(*d))


def explore(shape, kind):
    it = TopExp_Explorer(shape, kind)
    while it.More():
        yield it.Current()
        it.Next()


def compound(*shapes):
    builder, out = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(out)
    for shape in shapes:
        builder.Add(out, shape)
    return out


def moved(shape, *steps):
    for step in steps:
        shape = BRepBuilderAPI_Transform(shape, step, True).Shape()
    return shape


def filleted_box():
    box = BRepPrimAPI_MakeBox(20, 14, 8).Shape()
    fillet = BRepFilletAPI_MakeFillet(box)
    for edge in explore(box, TopAbs_EDGE):
        fillet.Add(2.0, TopoDS.Edge_s(edge))
    return fillet.Shape()


def holed_plate():
    plate = BRepPrimAPI_MakeBox(40, 30, 5).Shape()
    for x, y in ((8, 8), (32, 8), (8, 22), (32, 22)):
        hole = BRepPrimAPI_MakeCylinder(axis(x, y, -1), 3, 7).Shape()
        plate = BRepAlgoAPI_Cut(plate, hole).Shape()
    return plate


def boolean_result():
    box = BRepPrimAPI_MakeBox(pnt(-6, -6, -6), 12, 12, 12).Shape()
    ball = BRepPrimAPI_MakeSphere(pnt(6, 6, 6), 5).Shape()
    bore = BRepPrimAPI_MakeCylinder(axis(0, 0, -10), 3, 20).Shape()
    return BRepAlgoAPI_Cut(BRepAlgoAPI_Fuse(box, ball).Shape(), bore).Shape()


def transformed_compound():
    turn, shift, mirror = gp_Trsf(), gp_Trsf(), gp_Trsf()
    turn.SetRotation(gp_Ax1(pnt(1, 2, 3), gp_Dir(1, 1, 1)), 0.7)
    shift.SetTranslation(gp_Vec(30, -12, 5))
    mirror.SetMirror(gp_Ax2(pnt(0, 0, 0), gp_Dir(1, 0, 0)))
    box = moved(BRepPrimAPI_MakeBox(4, 5, 6).Shape(), turn, shift)
    cone = moved(BRepPrimAPI_MakeCone(axis(), 5, 2, 9).Shape(), turn, mirror)
    ring = moved(BRepPrimAPI_MakeTorus(axis(0, 0, 40), 8, 2).Shape(), mirror)
    return compound(box, cone, ring)


CASES = {
    "box": lambda: BRepPrimAPI_MakeBox(10, 20, 30).Shape(),
    "cylinder": lambda: BRepPrimAPI_MakeCylinder(axis(1, 2, 3), 5, 10).Shape(),
    "cone": lambda: BRepPrimAPI_MakeCone(axis(), 6, 2, 9).Shape(),
    "cone_apex": lambda: BRepPrimAPI_MakeCone(axis(0, 0, 0, (1, 0, 1)), 6, 0, 9).Shape(),
    "sphere": lambda: BRepPrimAPI_MakeSphere(7).Shape(),
    "torus": lambda: BRepPrimAPI_MakeTorus(axis(2, 0, 0), 10, 3).Shape(),
    "filleted_box": filleted_box,
    "holed_plate": holed_plate,
    "boolean": boolean_result,
    "nurbs": lambda: BRepBuilderAPI_NurbsConvert(
        BRepPrimAPI_MakeCylinder(5, 10).Shape()).Shape(),
    "compound": transformed_compound,
}


def measure(shape):
    area, volume = GProp_GProps(), GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, area, 1e-9)
    BRepGProp.VolumeProperties_s(shape, volume, 1e-9)
    return abs(volume.Mass()), area.Mass()


def count(shape, kind):
    return sum(1 for _ in explore(shape, kind))


def write(shape, path, mode):
    # Keep the machine account out of committed fixtures.
    IGESControl_Writer()
    Interface_Static.SetCVal_s("write.iges.header.author", "occt-rs")
    writer = IGESControl_Writer("MM", mode)
    assert writer.AddShape(shape), path
    writer.ComputeModel()
    assert writer.Write(str(path)), path


def read(path):
    reader = IGESControl_Reader()
    reader.ReadFile(str(path))
    reader.TransferRoots()
    return reader.OneShape()


def solids_of(shape):
    """Solids as read, or sewn from loose faces as a consumer of IGES would."""
    solids = list(explore(shape, TopAbs_SOLID))
    if solids:
        return solids
    sewing = BRepBuilderAPI_Sewing(1e-4)
    for face in explore(shape, TopAbs_FACE):
        sewing.Add(face)
    sewing.Perform()
    sewn = sewing.SewedShape()
    shells = [TopoDS.Shell_s(shell) for shell in explore(sewn, TopAbs_SHELL)]
    loose = TopExp_Explorer(sewn, TopAbs_FACE, TopAbs_SHELL)
    while loose.More():
        # Sewing leaves a face that closes on itself outside any shell.
        builder, shell = BRep_Builder(), TopoDS_Shell()
        builder.MakeShell(shell)
        builder.Add(shell, loose.Current())
        shells.append(shell)
        loose.Next()
    return [ShapeFix_Solid().SolidFromShell(shell) for shell in shells]


def generate(folder):
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, build in CASES.items():
        shape = build()
        volume, area = measure(shape)
        for mode in (0, 1):
            write(shape, folder / f"{name}.{mode}.igs", mode)
            rows.append((name, mode, count(shape, TopAbs_SOLID), count(shape, TopAbs_FACE),
                         repr(volume), repr(area)))
    (folder / "manifest.tsv").write_text(
        "".join("\t".join(map(str, row)) + "\n" for row in rows))
    print(f"wrote {len(rows)} files to {folder}")


def check(folder):
    want = {}
    for line in (folder / "manifest.tsv").read_text().splitlines():
        name, mode, solids, faces, volume, area = line.split("\t")
        want[name] = (int(solids), int(faces), float(volume), float(area))
    failures = 0
    print("file\tsolids\tfaces\tvalid\tvolume\tOCCT\trel\tarea rel")
    for path in sorted((folder / "ours").glob("*.igs")):
        name = path.name.split(".")[0]
        solids, faces, volume, area = want[name]
        shape = read(path)
        found = solids_of(shape)
        got_faces = count(shape, TopAbs_FACE)
        valid = all(BRepCheck_Analyzer(s).IsValid() for s in found) and bool(found)
        got_volume = sum(measure(s)[0] for s in found)
        got_area = measure(shape)[1]
        dv, da = abs(got_volume - volume) / volume, abs(got_area - area) / area
        ok = valid and len(found) == solids and dv < 1e-6 and da < 1e-6
        failures += not ok
        print(f"{path.name}\t{len(found)}/{solids}\t{got_faces}/{faces}\t{valid}\t"
              f"{got_volume:.9g}\t{volume:.9g}\t{dv:.1e}\t{da:.1e}{'' if ok else '  FAIL'}")
    print(f"{failures} failures")
    return failures


if __name__ == "__main__":
    for printer in Message.DefaultMessenger_s().Printers():
        printer.SetTraceLevel(Message_Gravity.Message_Fail)
    command, target = sys.argv[1], Path(sys.argv[2])
    if command == "generate":
        generate(target)
    else:
        sys.exit(1 if check(target) else 0)
