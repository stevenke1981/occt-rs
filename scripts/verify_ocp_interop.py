#!/usr/bin/env python3
"""Compare the release CLI with OCP. Run with Python 3 and cadquery-ocp.

Only --optional allows an absent OCP package. Broken installations, failed
transfers, invalid B-Reps and numeric mismatches always fail the check.
"""
from __future__ import annotations

import argparse
import math
import re
import subprocess
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def close(label, actual, expected):
    if len(actual) != len(expected) or not all(
        math.isclose(a, b, abs_tol=1e-7, rel_tol=1e-9)
        for a, b in zip(actual, expected)
    ):
        raise RuntimeError(f"{label} got {actual}, expected {expected}")


def cli(*args):
    subprocess.run(
        ["cargo", "run", "--quiet", "--release", "-p", "occt-rs", "--", *args],
        cwd=REPO, check=True,
    )


def properties(shape, label):
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    require(not shape.IsNull() and BRepCheck_Analyzer(shape).IsValid(), f"invalid {label}")
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    volume, centre = props.Mass(), props.CentreOfMass().Coord()
    BRepGProp.SurfaceProperties_s(shape, props)
    return volume, props.Mass(), *centre


def read_shape(path):
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader

    reader = STEPControl_Reader()
    require(reader.ReadFile(str(path)) == IFSelect_RetDone, f"read failed {path}")
    require(reader.TransferRoots() == 1, f"expected one transferred root in {path}")
    return reader.OneShape()


def check_units(path, expected):
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader
    from OCP.TColStd import TColStd_SequenceOfAsciiString as Strings

    reader = STEPControl_Reader()
    require(reader.ReadFile(str(path)) == IFSelect_RetDone, f"unit read failed {path}")
    lengths = Strings()
    reader.FileUnits(lengths, Strings(), Strings())
    units = {lengths.Value(i).ToCString().lower() for i in range(1, lengths.Length() + 1)}
    require(units == expected, f"unexpected units {units} in {path}")


def document():
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.TDocStd import TDocStd_Document
    from OCP.XCAFDoc import XCAFDoc_DocumentTool as XDoc

    doc = TDocStd_Document(TCollection_ExtendedString("BinXCAF"))
    return doc, XDoc.ShapeTool_s(doc.Main()), XDoc.ColorTool_s(doc.Main())


def write_assembly(path, shape, instances):
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
    from OCP.STEPCAFControl import STEPCAFControl_Writer
    from OCP.STEPControl import STEPControl_AsIs
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.TDataStd import TDataStd_Name
    from OCP.TopLoc import TopLoc_Location
    from OCP.XCAFDoc import XCAFDoc_ColorSurf
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

    doc, shapes, colors = document()
    root = shapes.NewShape()
    part = shapes.AddShape(shape, False)
    for name, (xyz, radians, rgb) in instances.items():
        pose = gp_Trsf()
        pose.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(0, 0, 1)), radians)
        pose.SetTranslationPart(gp_Vec(*xyz))
        label = shapes.AddComponent(root, part, TopLoc_Location(pose))
        TDataStd_Name.Set_s(label, TCollection_ExtendedString(name))
        if rgb is not None:
            colors.SetColor(label, Quantity_Color(*rgb, Quantity_TOC_sRGB), XCAFDoc_ColorSurf)
    shapes.UpdateAssemblies()
    writer = STEPCAFControl_Writer()
    require(writer.Transfer(doc, STEPControl_AsIs), f"export transfer failed {path}")
    require(writer.Write(str(path)) == IFSelect_RetDone, f"export failed {path}")


def check_assembly(path, expected):
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
    from OCP.STEPCAFControl import STEPCAFControl_Reader
    from OCP.TDataStd import TDataStd_Name
    from OCP.TDF import TDF_Label, TDF_LabelSequence
    from OCP.XCAFDoc import XCAFDoc_ColorSurf, XCAFDoc_ColorGen, XCAFDoc_ShapeTool as ST

    doc, shapes, colors = document()
    reader = STEPCAFControl_Reader()
    require(reader.ReadFile(str(path)) == IFSelect_RetDone, f"XCAF read failed {path}")
    require(reader.Transfer(doc), f"XCAF transfer failed {path}")
    roots, children = TDF_LabelSequence(), TDF_LabelSequence()
    shapes.GetFreeShapes(roots)
    require(roots.Length() == 1, f"unexpected root count {path}")
    ST.GetComponents_s(roots.Value(1), children)
    require(children.Length() == len(expected), f"wrong component count {path}")
    remaining = expected.copy()
    definition = None
    for i in range(1, children.Length() + 1):
        label = children.Value(i)
        ref, title = TDF_Label(), TDataStd_Name()
        require(ST.GetReferredShape_s(label, ref), f"missing definition {path}")
        if definition is None:
            definition = ref
        require(ref.IsEqual(definition), f"duplicated part definition {path}")
        require(label.FindAttribute(TDataStd_Name.GetID_s(), title), f"unnamed part {path}")
        name = title.Get().ToExtString()
        require(name in remaining, f"unexpected occurrence {name} in {path}")
        xyz, angle, rgb = remaining.pop(name)
        transform = ST.GetLocation_s(label).Transformation()
        close(name, transform.TranslationPart().Coord(), xyz)
        close(name, [transform.Value(j, 1) for j in (1, 2, 3)],
              [math.cos(angle), math.sin(angle), 0])
        color = Quantity_Color()
        present = any(colors.GetColor_s(label, kind, color)
                      for kind in (XCAFDoc_ColorSurf, XCAFDoc_ColorGen))
        require(present == (rgb is not None), f"incorrect color presence for {name} in {path}")
        if present:
            close(name, color.Values(Quantity_TOC_sRGB), rgb)
        for kind in (XCAFDoc_ColorSurf, XCAFDoc_ColorGen):
            require(not colors.GetColor_s(ref, kind, color), f"color leaked to definition {path}")
    return properties(ST.GetShape_s(roots.Value(1)), path.name)


def inch_parent(path):
    # OCP writes a separate mm unit for each context. Replace only the first
    # (assembly) unit in this generated two-context fixture, preserving the pin.
    text = path.read_text(encoding="ascii")
    units = re.findall(
        r"#(\d+)\s*=\s*\(\s*LENGTH_UNIT\(\)\s*NAMED_UNIT\(\*\)\s*"
        r"SI_UNIT\(\.MILLI\.,\.METRE\.\)\s*\);", text,
    )
    require(len(units) == 2, "expected separate parent and child units")
    parent, child = units
    length = int(max(map(int, re.findall(r"#(\d+)\s*=", text)))) + 1
    dims = length + 1
    replacement = (
        f"#{length} = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{child});\n"
        f"#{dims} = DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n"
        f"#{parent} = (CONVERSION_BASED_UNIT('INCH',#{length}) "
        f"LENGTH_UNIT() NAMED_UNIT(#{dims}));"
    )
    text = re.sub(rf"#{parent}\s*=[^;]+;", replacement, text, count=1)
    path.write_text(text, encoding="ascii")


def check_exchange(tmp):
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder

    parts = {
        "red_part": ((0, 0, 0), 0, (0.9, 0.1, 0.1)),
        "blue_part": ((30, 0, 0), 0, (0.1, 0.2, 0.9)),
        "plain_part": ((0, 40, 0), 0, None),
    }
    source, out = tmp / "parts.step", tmp / "parts_out.step"
    write_assembly(source, BRepPrimAPI_MakeBox(10, 20, 5).Shape(), parts)
    baseline = check_assembly(source, parts)
    cli("convert", source, out, "--unit", "in")
    check_units(out, {"inch"})
    close("parts", check_assembly(out, parts), baseline)
    print("PASS shared definition, red/blue/uncolored placements and names")

    pin, converted = tmp / "mixed.step", tmp / "pin_mm.step"
    write_assembly(pin, BRepPrimAPI_MakeCylinder(5, 20).Shape(),
                   {"pin": ((2, 1, 0), math.pi / 2, None)})
    inch_parent(pin)
    # FileUnits on OCP 7.9.3.1 lists only the root unit for this model.
    # The pin's mm dimensions are checked below via area, volume and centroid.
    check_units(pin, {"inch"})
    expected = {"pin": ((50.8, 25.4, 0), math.pi / 2, None)}
    cli("convert", pin, converted, "--unit", "mm")
    check_units(converted, {"millimetre"})
    for path in (pin, converted):
        close(path.name, check_assembly(path, expected),
              (500 * math.pi, 250 * math.pi, 50.8, 25.4, 10))
    print("PASS inch parent, 90 degree rotation, millimetre pin and mass properties")


def check_booleans(tmp):
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

    def cylinder(z, radius, height):
        axis = gp_Ax2(gp_Pnt(4, 6, z), gp_Dir(0, 0, 1))
        return BRepPrimAPI_MakeCylinder(axis, radius, height).Shape()

    parts = {
        "box": BRepPrimAPI_MakeBox(10, 10, 10).Shape(),
        "offset": BRepPrimAPI_MakeBox(gp_Pnt(5, 2, 3), 10, 6, 12).Shape(),
        "shaft": cylinder(0, 3, 10),
        "through": cylinder(-1, 2, 12),
        "top": cylinder(4, 2, 8),
        "bottom": cylinder(-2, 2, 8),
        "step": cylinder(5, 2, 10),
        "flush": cylinder(10, 2, 5),
        "collar": cylinder(3, 4, 4),
        # Keep the original CLI fixture at the origin. This cuts a quarter
        # cylinder through a corner, not an interior circular through-bore.
        "corner": BRepPrimAPI_MakeCylinder(2, 12).Shape(),
    }
    for name, x in [("side", 10), ("minor", 11), ("major", 9)]:
        axis = gp_Ax2(gp_Pnt(x, 5, -1), gp_Dir(0, 0, 1))
        parts[name] = BRepPrimAPI_MakeCylinder(axis, 2, 12).Shape()
    # Wave 12/13 additions: partial side notch, eccentric parallel & blind/boss, oblique miter cut.
    parts["side_mid"] = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(10, 5, 3), gp_Dir(0, 0, 1)), 2, 4).Shape()
    parts["ecc_outer"] = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 5, 10).Shape()
    parts["ecc_eq"] = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(6, 6, 0), gp_Dir(0, 0, 1)), 3, 10).Shape()
    parts["ecc_blind"] = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(2, 0, 6), gp_Dir(0, 0, 1)), 1.5, 6).Shape()
    parts["ecc_boss"] = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(2, 0, 6), gp_Dir(0, 0, 1)), 1.5, 8).Shape()
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.gp import gp_Ax1, gp_Trsf, gp_Vec
    miter_trsf = gp_Trsf()
    miter_trsf.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), -math.pi / 4)
    miter_trsf.SetTranslationPart(gp_Vec(5, 0, 5))
    parts["miter"] = BRepBuilderAPI_Transform(
        BRepPrimAPI_MakeBox(gp_Pnt(0, -20, -20), 40, 60, 40).Shape(), miter_trsf, True
    ).Shape()
    files = {key: tmp / f"{key}.step" for key in parts}
    for name, shape in parts.items():
        writer = STEPControl_Writer()
        require(writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone, name)
        require(writer.Write(str(files[name])) == IFSelect_RetDone, name)

    operations = {"cut": BRepAlgoAPI_Cut, "fuse": BRepAlgoAPI_Fuse, "common": BRepAlgoAPI_Common}
    cases = [
        ("box", "offset", "cut fuse common"),
        ("box", "through", "cut common"),
        ("shaft", "through", "cut common"),
        ("box", "top", "cut"),
        ("box", "bottom", "cut"),
        ("shaft", "top", "cut"),
        ("shaft", "bottom", "cut"),
        ("shaft", "step", "fuse"),
        ("shaft", "flush", "fuse"),
        ("shaft", "collar", "fuse"),
        ("box", "corner", "cut"),
        ("box", "side", "cut common fuse"),
        ("box", "side_mid", "cut fuse"),
        ("box", "minor", "cut"),
        ("box", "major", "cut"),
        ("shaft", "ecc_eq", "cut common fuse"),
        ("ecc_outer", "ecc_blind", "cut"),
        ("ecc_outer", "ecc_boss", "fuse"),
        ("box", "miter", "cut common"),
    ]
    for left, right, ops in cases:
        for op in ops.split():
            label = f"{left}-{op}-{right}"
            result = tmp / f"{label}.step"
            reference = operations[op](parts[left], parts[right])
            require(reference.IsDone(), f"OCCT operation failed {label}")
            expected = properties(reference.Shape(), label)
            cli("boolean", op, files[left], files[right], result)
            actual = properties(read_shape(result), label)
            close(label, actual, expected)
            print(f"PASS {label} volume={actual[0]:.6f} area={actual[1]:.6f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--optional", action="store_true")
    args = parser.parse_args()
    try:
        import OCP
    except ModuleNotFoundError as exc:
        if exc.name != "OCP":
            raise
        print("SKIP OCP is not installed" if args.optional else "ERROR OCP is required")
        return 0 if args.optional else 1
    print("OCP", OCP.__version__)
    with tempfile.TemporaryDirectory() as tmp:
        check_exchange(Path(tmp))
        check_booleans(Path(tmp))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
