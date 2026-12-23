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
    # OCCT's BRepGProp quadrature uses its own degree-8 p-curve approximation
    # on trimmed faces, which leaves ~1.5e-7 noise on curved-cap volumes and
    # areas. A 5e-7 absolute floor compares analytic B-Rep geometry without
    # conflating that integration noise with real mismatches.
    if len(actual) != len(expected) or not all(
        math.isclose(a, b, abs_tol=5e-7, rel_tol=1e-9)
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
    # Use the adaptive overload (Eps) instead of the default fixed quadrature.
    # The fast path integrates BSpline-trimmed cylindrical faces with a coarse
    # rule that drifts by ~1e-4 on unequal-cylinder intersections, while the
    # adaptive Gauss-Kronrod result converges to the analytic value.
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props, 1e-9)
    volume, centre = props.Mass(), props.CentreOfMass().Coord()
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, props, 1e-9)
    return volume, props.Mass(), *centre


def read_shape(path):
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader

    reader = STEPControl_Reader()
    require(reader.ReadFile(str(path)) == IFSelect_RetDone, f"read failed {path}")
    count = reader.NbRootsForTransfer()
    require(count > 0 and reader.TransferRoots() == count, f"incomplete STEP transfer {path}")
    return reader.OneShape()


def solid_count(shape):
    from OCP.TopAbs import TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer

    explorer = TopExp_Explorer(shape, TopAbs_SOLID)
    count = 0
    while explorer.More():
        count += 1
        explorer.Next()
    return count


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


def write_assembly(path, shape, instances, attributes=False):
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
    if attributes:
        add_test_attributes(doc, shapes, colors, part, shape)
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
    writer.SetMaterialMode(True)
    writer.SetLayerMode(True)
    require(writer.Transfer(doc, STEPControl_AsIs), f"export transfer failed {path}")
    require(writer.Write(str(path)) == IFSelect_RetDone, f"export failed {path}")


def check_assembly(path, expected, attributes=False):
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
    from OCP.STEPCAFControl import STEPCAFControl_Reader
    from OCP.TDataStd import TDataStd_Name
    from OCP.TDF import TDF_Label, TDF_LabelSequence
    from OCP.XCAFDoc import XCAFDoc_ColorSurf, XCAFDoc_ColorGen, XCAFDoc_ShapeTool as ST

    doc, shapes, colors = document()
    reader = STEPCAFControl_Reader()
    reader.SetMatMode(True)
    reader.SetLayerMode(True)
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
    if attributes:
        check_test_attributes(doc, colors, definition, path)
    return properties(ST.GetShape_s(roots.Value(1)), path.name)


def add_test_attributes(doc, shapes, colors, part, shape):
    from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
    from OCP.TCollection import TCollection_ExtendedString, TCollection_HAsciiString
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopExp import TopExp_Explorer
    from OCP.XCAFDoc import XCAFDoc_ColorSurf, XCAFDoc_DocumentTool

    layers = XCAFDoc_DocumentTool.LayerTool_s(doc.Main())
    explorer = TopExp_Explorer(shape, TopAbs_FACE)
    for name, rgb in (("copper", (0.9, 0.2, 0.1)), ("paint", (0.1, 0.3, 0.8))):
        require(explorer.More(), "box has too few faces")
        label = shapes.AddSubShape(part, explorer.Current())
        colors.SetColor(label, Quantity_Color(*rgb, Quantity_TOC_sRGB), XCAFDoc_ColorSurf)
        layers.SetLayer(label, TCollection_ExtendedString(name))
        explorer.Next()
    layers.SetLayer(part, TCollection_ExtendedString("Stock"))
    string = TCollection_HAsciiString
    XCAFDoc_DocumentTool.MaterialTool_s(doc.Main()).SetMaterial(
        part, string("6061-T6"), string("aluminium"), 2.7,
        string("density"), string("g/cm3"),
    )


def check_test_attributes(doc, colors, definition, path):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.TDataStd import TDataStd_TreeNode
    from OCP.TDF import TDF_LabelSequence
    from OCP.XCAFDoc import (XCAFDoc, XCAFDoc_ColorSurf, XCAFDoc_DocumentTool,
                             XCAFDoc_Material, XCAFDoc_ShapeTool)

    link, material = TDataStd_TreeNode(), XCAFDoc_Material()
    require(definition.FindAttribute(XCAFDoc.MaterialRefGUID_s(), link) and link.HasFather(),
            f"missing material reference {path}")
    require(link.Father().Label().FindAttribute(XCAFDoc_Material.GetID_s(), material),
            f"missing material {path}")
    require(material.GetName().ToCString() == "6061-T6", f"wrong material name {path}")
    require(material.GetDescription().ToCString() == "aluminium", f"wrong material description {path}")
    close("material density", (material.GetDensity(),), (2.7,))

    layers = XCAFDoc_DocumentTool.LayerTool_s(doc.Main())
    labels = TDF_LabelSequence()
    layers.GetLayerLabels(labels)
    expected = {"copper": ((0, 10, 2.5), (0.9, 0.2, 0.1)),
                "paint": ((10, 10, 2.5), (0.1, 0.3, 0.8)), "Stock": None}
    for i in range(1, labels.Length() + 1):
        layer = labels.Value(i)
        title = TCollection_ExtendedString()
        require(layers.GetLayer(layer, title), f"invalid layer {path}")
        name = title.ToExtString()
        require(name in expected, f"unexpected layer {name} in {path}")
        target = expected.pop(name)
        items = TDF_LabelSequence()
        layers.GetShapesOfLayer_s(layer, items)
        require(items.Length() == 1, f"wrong shape count on layer {name} in {path}")
        label = items.Value(1)
        if target is None:
            require(label.IsEqual(definition), f"Stock layer is not on definition {path}")
        else:
            centre, rgb = target
            props = GProp_GProps()
            BRepGProp.SurfaceProperties_s(XCAFDoc_ShapeTool.GetShape_s(label), props)
            close(f"{name} face centre", props.CentreOfMass().Coord(), centre)
            color = Quantity_Color()
            require(colors.GetColor_s(label, XCAFDoc_ColorSurf, color),
                    f"missing {name} face color in {path}")
            close(f"{name} face color", color.Values(Quantity_TOC_sRGB), rgb)
    require(not expected, f"missing layers {list(expected)} in {path}")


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


def check_box_face(path, target, scale):
    """Identify the plane of a styled box face independently of face order."""
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader
    from OCP.StepShape import StepShape_AdvancedFace

    reader = STEPControl_Reader()
    require(reader.ReadFile(str(path)) == IFSelect_RetDone, f"read failed {path}")
    # The two fixture writers emit contiguous STEP record numbers.
    records = re.findall(r"#(\d+)\s*=", path.read_text(encoding="ascii"))
    require(records == [str(i) for i in range(1, len(records) + 1)], "unexpected STEP numbering")
    face = reader.StepModel().Value(int(target))
    require(isinstance(face, StepShape_AdvancedFace), f"style does not target a face {path}")
    frame = face.FaceGeometry().Position()
    normal = [frame.Axis().DirectionRatiosValue(i) for i in range(1, 4)]
    origin = [frame.Location().CoordinatesValue(i) * scale for i in range(1, 4)]
    # Only the left face of this box lies in the x=0 plane.
    close("face plane", (abs(normal[0]), normal[1], normal[2], origin[0]), (1, 0, 0, 0))


def check_exchange(tmp):
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder

    attribute_parts = {"left": ((0, 0, 0), 0, None), "right": ((30, 0, 0), 0, None)}
    attribute_source, attribute_out = tmp / "attributes.step", tmp / "attributes_out.step"
    write_assembly(attribute_source, BRepPrimAPI_MakeBox(10, 20, 5).Shape(),
                   attribute_parts, attributes=True)
    baseline = check_assembly(attribute_source, attribute_parts, attributes=True)
    cli("convert", attribute_source, attribute_out, "--unit", "in")
    check_units(attribute_out, {"inch"})
    close("attributes", check_assembly(attribute_out, attribute_parts, attributes=True), baseline)
    print("PASS shared part material, three layers, and two colored faces")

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

    # Redirect the generated occurrence styles from the solid to a single
    # shared face. OCP exposes these colors on occurrences, so check the
    # underlying STEP target independently as well.
    source_text = source.read_text(encoding="ascii")
    solid, = re.findall(r"#(\d+)\s*=\s*MANIFOLD_SOLID_BREP\(", source_text)
    face = re.findall(r"#(\d+)\s*=\s*ADVANCED_FACE\(", source_text)[0]
    scoped, replacements = re.subn(
        rf"(STYLED_ITEM\([^;]*?,\s*)#{solid}(\s*\);)",
        rf"\g<1>#{face}\g<2>", source_text,
    )
    require(replacements >= 2, "missing occurrence style targets")
    face_source, face_out = tmp / "face.step", tmp / "face_out.step"
    face_source.write_text(scoped, encoding="ascii")
    check_box_face(face_source, face, 1)
    close("face source", check_assembly(face_source, parts), baseline)
    cli("convert", face_source, face_out, "--unit", "in")
    check_units(face_out, {"inch"})
    close("face output", check_assembly(face_out, parts), baseline)
    output = face_out.read_text(encoding="ascii")
    overrides = re.findall(
        r"CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM\('',\([^)]*\),#(\d+),", output
    )
    require(len(overrides) == 2 and len(set(overrides)) == 1, "lost scoped face targets")
    check_box_face(face_out, overrides[0], 25.4)
    print("PASS per-occurrence colors with shared face targets")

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


def check_protocols(tmp):
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader

    base = tmp / "protocol_base.step"
    cli("box", "2", "3", "4", str(base))
    expected_properties = (24.0, 52.0, 1.0, 1.5, 2.0)
    schemas = {
        "ap203": ("CONFIG_CONTROL_DESIGN", "configuration controlled 3d designs"),
        "ap214": ("AUTOMOTIVE_DESIGN", "core data for automotive mechanical design"),
        "ap242": ("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
                  "Managed model based 3d engineering"),
    }
    for protocol, (schema, context) in schemas.items():
        out = tmp / f"protocol_{protocol}.step"
        cli("convert", str(base), str(out), "--protocol", protocol, "--unit", "in")
        text = out.read_text(encoding="ascii")
        require(f"FILE_SCHEMA(('{schema}" in text,
                f"missing {schema} declaration in {out}")
        require(f"APPLICATION_CONTEXT('{context}" in text,
                f"missing application context in {out}")
        require("APPLICATION_PROTOCOL_DEFINITION(" in text,
                f"missing application protocol definition in {out}")
        require("LENGTH_MEASURE_WITH_UNIT(25.4" in text,
                f"missing inch conversion in {out}")
        reader = STEPControl_Reader()
        require(reader.ReadFile(str(out)) == IFSelect_RetDone, f"read failed {out}")
        count = reader.NbRootsForTransfer()
        require(count > 0 and reader.TransferRoots() == count, f"incomplete transfer {out}")
        shape = reader.OneShape()
        require(BRepCheck_Analyzer(shape).IsValid(), f"invalid B-Rep {out}")
        close(protocol, properties(shape, protocol), expected_properties)
        print(f"PASS STEP {protocol} schema, header, unit conversion and mass properties")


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
        "enclosed": cylinder(3, 2, 4),
        "through": cylinder(-1, 2, 12),
        "top": cylinder(4, 2, 8),
        "bottom": cylinder(-2, 2, 8),
        "both": cylinder(-2, 2, 14),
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
    notch = gp_Trsf()
    notch.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(0, 0, 1)), math.pi / 4)
    notch.SetTranslationPart(gp_Vec(5, -2, 0))
    parts["notch"] = BRepBuilderAPI_Transform(
        BRepPrimAPI_MakeBox(gp_Pnt(0, 0, -1), 5, 5, 12).Shape(), notch, True
    ).Shape()
    parts["split"] = BRepBuilderAPI_Transform(
        BRepPrimAPI_MakeBox(gp_Pnt(0, 0, -1), 8, 8, 12).Shape(), notch, True
    ).Shape()
    notch.SetTranslationPart(gp_Vec(5, 3, 0))
    parts["cavity"] = BRepBuilderAPI_Transform(
        BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 2), 2, 2, 3).Shape(), notch, True
    ).Shape()
    rotation = gp_Trsf()
    rotation.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(0, 0, 1)), 0.3)
    parts["rotated"] = BRepBuilderAPI_Transform(parts["box"], rotation, True).Shape()
    rotation.SetRotation(gp_Ax1(gp_Pnt(5, 5, 5), gp_Dir(1, 2, 3)), 0.41)
    parts["tilted"] = BRepBuilderAPI_Transform(parts["box"], rotation, True).Shape()
    # Wave 16-19 additions: end-contact eccentric, face-touching rotated boxes,
    # centered oblique mitered cylinder, and unequal-radius orthogonal/oblique tees.
    parts["ecc_touch_top"] = BRepPrimAPI_MakeCylinder(
        gp_Ax2(gp_Pnt(1.5, 0, 5), gp_Dir(0, 0, 1)), 1.0, 4.0
    ).Shape()
    parts["rot_touch_a"] = BRepBuilderAPI_Transform(parts["box"], rotation, True).Shape()
    touch_shift = gp_Trsf()
    touch_shift.SetTranslationPart(gp_Vec(10, 0, 0))
    parts["rot_touch_b"] = BRepBuilderAPI_Transform(
        BRepBuilderAPI_Transform(parts["box"], touch_shift, True).Shape(), rotation, True
    ).Shape()
    miter_mid_trsf = gp_Trsf()
    miter_mid_trsf.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 1, 0)), -math.pi / 4)
    miter_mid_trsf.SetTranslationPart(gp_Vec(0, 0, 5))
    parts["miter_mid"] = BRepBuilderAPI_Transform(
        BRepPrimAPI_MakeBox(gp_Pnt(0, -15, -15), 30, 30, 30).Shape(), miter_mid_trsf, True
    ).Shape()
    for name, base, axis, radius, height in [
        ("multi", (5, 5, -1), (0, 0, 1), 6, 12),
        ("vertex", (2, -1, -1), (0, 0, 1), math.sqrt(5), 12),
        ("side_top", (10, 5, 3), (0, 0, 1), 2, 12),
        ("base", (0, 0, 0), (0, 0, 1), 3, 5),
        ("protrusion", (1, 0, -2), (0, 0, 1), 1, 9),
        ("partial", (3, 0, 2), (0, 0, 1), 2, 5),
        ("recess", (3, 0, 1), (0, 0, 1), 2, 3),
        ("pocket", (1, 0, 1), (0, 0, 1), 1, 2),
        ("tangent", (2, 0, 0), (0, 0, 1), 1, 5),
        ("vertical", (0, 0, -6), (0, 0, 1), 2, 12),
        ("across", (-6, 0, 0), (1, 0, 0), 2, 12),
        ("diagonal", (-5, -5, -5), (1, 1, 1), 2, 10 * math.sqrt(3)),
        ("miter_cyl", (0, 0, 0), (0, 0, 1), 2, 12),
        ("big_z", (0, 0, -7), (0, 0, 1), 3, 14),
        ("small_x", (-7, 0, 0), (1, 0, 0), 1.5, 14),
        ("small_x_skew", (-7, 1.0, 0), (1, 0, 0), 1.5, 14),
        ("big_z_long", (0, 0, -10), (0, 0, 1), 3, 20),
        (
            "small_oblique",
            (-10 * math.sin(math.pi / 3), 0, -10 * math.cos(math.pi / 3)),
            (math.sin(math.pi / 3), 0, math.cos(math.pi / 3)),
            1.5,
            20,
        ),
    ]:
        frame = gp_Ax2(gp_Pnt(*base), gp_Dir(*axis))
        parts[name] = BRepPrimAPI_MakeCylinder(frame, radius, height).Shape()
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
        ("box", "top", "cut fuse"),
        ("box", "bottom", "cut fuse"),
        ("box", "both", "cut fuse"),
        ("top", "box", "fuse"),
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
        ("box", "miter", "cut common fuse"),
        ("box", "rotated", "fuse"),
        ("rotated", "box", "fuse"),
        ("box", "tilted", "cut common fuse"),
        ("box", "enclosed", "cut"),
        ("shaft", "enclosed", "cut"),
        ("base", "pocket", "cut"),
        ("base", "tangent", "common fuse"),
        ("box", "multi", "cut common"),
        ("box", "vertex", "cut common fuse"),
        ("box", "side_top", "cut common fuse"),
        ("base", "protrusion", "cut common fuse"),
        ("base", "partial", "common cut fuse"),
        ("base", "recess", "common cut fuse"),
        ("recess", "base", "cut"),
        ("box", "notch", "cut common"),
        ("box", "split", "cut"),
        ("box", "cavity", "cut"),
        ("vertical", "across", "common cut fuse"),
        ("vertical", "diagonal", "common cut fuse"),
        ("base", "ecc_touch_top", "cut fuse"),
        ("rot_touch_a", "rot_touch_b", "fuse"),
        ("miter_cyl", "miter_mid", "cut common"),
        ("big_z", "small_x", "common cut fuse"),
        ("small_x", "big_z", "cut"),
        ("big_z_long", "small_oblique", "common cut fuse"),
        ("big_z", "small_x_skew", "common cut fuse"),
        ("small_x_skew", "big_z", "cut"),
    ]
    for left, right, ops in cases:
        for op in ops.split():
            label = f"{left}-{op}-{right}"
            result = tmp / f"{label}.step"
            reference = operations[op](parts[left], parts[right])
            require(reference.IsDone(), f"OCCT operation failed {label}")
            expected = properties(reference.Shape(), label)
            cli("boolean", op, files[left], files[right], result)
            restored = read_shape(result)
            actual = properties(restored, label)
            require(solid_count(restored) == solid_count(reference.Shape()),
                    f"wrong solid count {label}")
            close(label, actual, expected)
            if left == "vertical" and op == "common":
                inches = tmp / f"{label}_in.step"
                cli("convert", result, inches, "--unit", "in")
                check_units(inches, {"inch"})
                close(f"{label} in inches", properties(read_shape(inches), label), expected)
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
        check_protocols(Path(tmp))
        check_booleans(Path(tmp))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
