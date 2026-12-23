#!/usr/bin/env python3
"""STEP product structure and attributes through Open CASCADE XCAF.

For each case Open CASCADE writes a document with STEPCAFControl_Writer,
`occt-exchange convert` reads it and writes it again, and both files are read
with STEPCAFControl_Reader (names, colours, layers, materials and validation
properties). The two XCAF trees must agree, and so must what `occt-exchange
info` reports for the two files. Run with cadquery-ocp:

    cargo build --release -p occt-rs --bin occt-exchange
    python scripts/oracle_step_attributes.py
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder,
                             BRepPrimAPI_MakeSphere)
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
from OCP.STEPCAFControl import STEPCAFControl_Reader, STEPCAFControl_Writer
from OCP.STEPControl import STEPControl_AsIs
from OCP.TCollection import TCollection_ExtendedString, TCollection_HAsciiString
from OCP.TDF import TDF_Label, TDF_LabelSequence
from OCP.TDataStd import TDataStd_Name, TDataStd_TreeNode
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS_Shell
from OCP.XCAFDoc import (XCAFDoc, XCAFDoc_Area, XCAFDoc_Centroid, XCAFDoc_ColorGen,
                         XCAFDoc_ColorSurf, XCAFDoc_DocumentTool, XCAFDoc_Material,
                         XCAFDoc_ShapeTool, XCAFDoc_Volume)
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

ROOT = Path(__file__).resolve().parents[1]
TOLERANCE = 1e-6


def faces(shape):
    it = TopExp_Explorer(shape, TopAbs_FACE)
    while it.More():
        yield it.Current()
        it.Next()


def rgb(r, g, b):
    return Quantity_Color(r, g, b, Quantity_TOC_sRGB)


def name_of(label):
    attribute = TDataStd_Name()
    if (label.IsAttribute(TDataStd_Name.GetID_s())
            and label.FindAttribute(TDataStd_Name.GetID_s(), attribute)):
        return attribute.Get().ToExtString()
    return ""


class Doc:
    def __init__(self):
        self.doc = TDocStd_Document(TCollection_ExtendedString("BinXCAF"))
        main = self.doc.Main()
        self.shapes = XCAFDoc_DocumentTool.ShapeTool_s(main)
        self.colors = XCAFDoc_DocumentTool.ColorTool_s(main)
        self.layers = XCAFDoc_DocumentTool.LayerTool_s(main)
        self.materials = XCAFDoc_DocumentTool.MaterialTool_s(main)

    def name(self, label, text):
        TDataStd_Name.Set_s(label, TCollection_ExtendedString(text, True))

    def part(self, name, shape, color=None, layer=None, material=None, properties=True):
        label = self.shapes.AddShape(shape, False)
        self.name(label, name)
        if color:
            self.colors.SetColor(label, rgb(*color), XCAFDoc_ColorSurf)
        if layer:
            self.layers.SetLayer(label, TCollection_ExtendedString(layer))
        if material:
            text = TCollection_HAsciiString
            self.materials.SetMaterial(label, text(material[0]), text(material[1]),
                                       material[2], text("density"), text("g/cm3"))
        if properties:
            solid = TopExp_Explorer(shape, TopAbs_SOLID).More()
            area = GProp_GProps()
            BRepGProp.SurfaceProperties_s(shape, area, 1e-9)
            XCAFDoc_Area.Set_s(label, area.Mass())
            if solid:
                volume = GProp_GProps()
                BRepGProp.VolumeProperties_s(shape, volume, 1e-9)
                XCAFDoc_Volume.Set_s(label, volume.Mass())
                XCAFDoc_Centroid.Set_s(label, volume.CentreOfMass())
        return label

    def face(self, part, shape, index, color=None, layer=None):
        face = list(faces(shape))[index]
        label = self.shapes.AddSubShape(part, face)
        if color:
            self.colors.SetColor(label, rgb(*color), XCAFDoc_ColorSurf)
        if layer:
            self.layers.SetLayer(label, TCollection_ExtendedString(layer))

    def assembly(self, name):
        label = self.shapes.NewShape()
        self.name(label, name)
        return label

    def place(self, parent, child, name, xyz=(0, 0, 0), angle=0.0, axis=(0, 0, 1), color=None):
        pose = gp_Trsf()
        pose.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(*axis)), angle)
        pose.SetTranslationPart(gp_Vec(*xyz))
        label = self.shapes.AddComponent(parent, child, TopLoc_Location(pose))
        self.name(label, name)
        if color:
            self.colors.SetColor(label, rgb(*color), XCAFDoc_ColorSurf)
        return label

    def write(self, path, schema):
        self.shapes.UpdateAssemblies()
        Interface_Static.SetCVal_s("write.step.schema", schema)
        writer = STEPCAFControl_Writer()
        # The first writer of a process resets the schema.
        Interface_Static.SetCVal_s("write.step.schema", schema)
        writer.SetColorMode(True)
        writer.SetNameMode(True)
        writer.SetLayerMode(True)
        writer.SetPropsMode(True)
        writer.SetMaterialMode(True)
        assert writer.Transfer(self.doc, STEPControl_AsIs), "export transfer failed"
        assert writer.Write(str(path)) == IFSelect_RetDone, "export failed"


def read(path):
    out = Doc()
    reader = STEPCAFControl_Reader()
    for mode in (reader.SetColorMode, reader.SetNameMode, reader.SetLayerMode,
                 reader.SetPropsMode, reader.SetMatMode):
        mode(True)
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, f"cannot read {path}"
    assert reader.Transfer(out.doc), f"cannot transfer {path}"
    return out


def measures(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, 1e-9)
    BRepGProp.SurfaceProperties_s(shape, area, 1e-9)
    solid = TopExp_Explorer(shape, TopAbs_SOLID).More()
    centre = volume.CentreOfMass() if solid else area.CentreOfMass()
    return [volume.Mass() if solid else 0.0, area.Mass(), *centre.Coord()]


def attributes(doc, label):
    out = {}
    color = Quantity_Color()
    for kind, title in ((XCAFDoc_ColorSurf, "surface"), (XCAFDoc_ColorGen, "generic")):
        if doc.colors.GetColor_s(label, kind, color):
            out["color"] = list(color.Values(Quantity_TOC_sRGB))
            break
    names = TDF_LabelSequence()
    doc.layers.GetLayerLabels(names)
    found = []
    for i in range(1, names.Length() + 1):
        items = TDF_LabelSequence()
        doc.layers.GetShapesOfLayer_s(names.Value(i), items)
        if any(items.Value(j).IsEqual(label) for j in range(1, items.Length() + 1)):
            title = TCollection_ExtendedString()
            doc.layers.GetLayer(names.Value(i), title)
            found.append(title.ToExtString())
    if found:
        out["layers"] = sorted(found)
    link = TDataStd_TreeNode()
    # FindAttribute crashes on labels without the attribute.
    if (label.IsAttribute(XCAFDoc.MaterialRefGUID_s())
            and label.FindAttribute(XCAFDoc.MaterialRefGUID_s(), link) and link.HasFather()):
        material = XCAFDoc_Material()
        assert link.Father().Label().FindAttribute(XCAFDoc_Material.GetID_s(), material)
        out["material"] = [material.GetName().ToCString(),
                           material.GetDescription().ToCString(), material.GetDensity()]
    for attribute, title in ((XCAFDoc_Volume, "declared volume"), (XCAFDoc_Area, "declared area")):
        value = attribute()
        if label.IsAttribute(attribute.GetID_s()) and label.FindAttribute(attribute.GetID_s(), value):
            out[title] = value.Get()
    centroid = XCAFDoc_Centroid()
    if (label.IsAttribute(XCAFDoc_Centroid.GetID_s())
            and label.FindAttribute(XCAFDoc_Centroid.GetID_s(), centroid)):
        out["declared centroid"] = list(centroid.Get().Coord())
    return out


def part_tree(doc, label):
    """A label and everything below it, independent of label numbering."""
    out = attributes(doc, label)
    out["name"] = name_of(label)
    if XCAFDoc_ShapeTool.IsAssembly_s(label):
        children = TDF_LabelSequence()
        XCAFDoc_ShapeTool.GetComponents_s(label, children)
        out["components"] = []
        for i in range(1, children.Length() + 1):
            child, ref = children.Value(i), TDF_Label()
            assert XCAFDoc_ShapeTool.GetShape_s(child) is not None
            assert XCAFDoc_ShapeTool.GetReferredShape_s(child, ref)
            trsf = XCAFDoc_ShapeTool.GetLocation_s(child).Transformation()
            entry = attributes(doc, child)
            entry["name"] = name_of(child)
            entry["placement"] = [trsf.Value(r, c) for r in (1, 2, 3) for c in (1, 2, 3, 4)]
            entry["of"] = part_tree(doc, ref)
            out["components"].append(entry)
        out["components"].sort(key=lambda c: (c["name"], c["placement"][3::4]))
        return out
    shape = XCAFDoc_ShapeTool.GetShape_s(label)
    out["measures"] = measures(shape)
    out["faces"] = sum(1 for _ in faces(shape))
    subs = TDF_LabelSequence()
    XCAFDoc_ShapeTool.GetSubShapes_s(label, subs)
    listed = []
    for i in range(1, subs.Length() + 1):
        entry = attributes(doc, subs.Value(i))
        if entry:
            entry["at"] = measures(XCAFDoc_ShapeTool.GetShape_s(subs.Value(i)))[1:]
            listed.append(entry)
    out["subshapes"] = sorted(listed, key=lambda s: [round(v, 4) for v in s["at"]])
    return out


def tree(path):
    doc = read(path)
    roots = TDF_LabelSequence()
    doc.shapes.GetFreeShapes(roots)
    out = [part_tree(doc, roots.Value(i)) for i in range(1, roots.Length() + 1)]
    valid = all(BRepCheck_Analyzer(XCAFDoc_ShapeTool.GetShape_s(roots.Value(i))).IsValid()
                for i in range(1, roots.Length() + 1))
    return sorted(out, key=lambda r: r["name"]), valid


def differences(a, b, where="root"):
    if isinstance(a, dict) and isinstance(b, dict):
        for key in sorted(set(a) | set(b)):
            if key not in a or key not in b:
                yield f"{where}.{key}: {a.get(key, 'absent')} became {b.get(key, 'absent')}"
            else:
                yield from differences(a[key], b[key], f"{where}.{key}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            yield f"{where}: {len(a)} entries became {len(b)}"
        for i, (x, y) in enumerate(zip(a, b)):
            yield from differences(x, y, f"{where}[{i}]")
    elif isinstance(a, float) or isinstance(b, float):
        if not math.isclose(a, b, rel_tol=TOLERANCE, abs_tol=TOLERANCE):
            yield f"{where}: {a} became {b}"
    elif a != b:
        yield f"{where}: {a!r} became {b!r}"


def open_shell():
    builder, shell = BRep_Builder(), TopoDS_Shell()
    builder.MakeShell(shell)
    all_faces = list(faces(BRepPrimAPI_MakeBox(gp_Pnt(40, 0, 0), 4, 5, 6).Shape()))
    for index in (0, 2, 4):
        builder.Add(shell, all_faces[index])
    return shell


# The committed fixtures use a smaller trimmed NURBS solid.
SMALL_NURBS = False


def nurbs_solid():
    if SMALL_NURBS:
        cylinder = BRepPrimAPI_MakeCylinder(3, 4).Shape()
        return BRepBuilderAPI_NurbsConvert(cylinder, True).Shape()
    box = BRepPrimAPI_MakeBox(10, 8, 6).Shape()
    drill = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(5, 4, -1), gp_Dir(0, 0, 1)), 2, 8).Shape()
    return BRepBuilderAPI_NurbsConvert(BRepAlgoAPI_Cut(box, drill).Shape(), True).Shape()


def flat_case():
    doc = Doc()
    box = BRepPrimAPI_MakeBox(10, 8, 6).Shape()
    part = doc.part("block \u00e9 'q'", box, (0.2, 0.4, 0.6), "stock", ("steel", "mild", 7.85))
    doc.face(part, box, 0, (1, 0, 0), "datum")
    doc.face(part, box, 3, (0, 1, 0))
    nurbs = nurbs_solid()
    doc.part("drilled", nurbs, (0.9, 0.5, 0.1), "stock", ("brass", "", 8.5))
    return doc


def two_level_case():
    doc = Doc()
    box = BRepPrimAPI_MakeBox(10, 8, 6).Shape()
    block = doc.part("block", box, (0.2, 0.4, 0.6), "stock", ("steel", "mild", 7.85))
    doc.face(block, box, 1, (1, 0, 0), "datum")
    nurbs = nurbs_solid()
    drilled = doc.part("drilled", nurbs, None, "machined", ("brass", "cast", 8.5))
    doc.face(drilled, nurbs, 2, (0.5, 0.0, 0.5))
    skin = doc.part("skin", open_shell(), (1, 1, 0), "skins")
    sub = doc.assembly("sub")
    doc.place(sub, block, "left", (20, 0, 0), color=(0, 1, 0))
    doc.place(sub, block, "right", (0, 30, 0), 0.5)
    doc.place(sub, drilled, "hole", (0, 0, 20), 1.1, (1, 1, 0))
    top = doc.assembly("top")
    doc.place(top, sub, "subA", (0, 0, 50))
    doc.place(top, sub, "subB", (60, 0, 0), math.pi / 3, (0, 1, 0))
    doc.place(top, skin, "skinA")
    doc.place(top, drilled, "loose", (-30, 0, 0), color=(0, 0.5, 1))
    return doc


def occurrence_colors_case():
    doc = Doc()
    sphere = BRepPrimAPI_MakeSphere(3).Shape()
    ball = doc.part("ball", sphere, None, material=("glass", "clear", 2.5))
    cylinder = BRepPrimAPI_MakeCylinder(2, 5).Shape()
    pin = doc.part("pin", cylinder, (0.3, 0.3, 0.3))
    pair = doc.assembly("pair")
    doc.place(pair, ball, "ball1", (10, 0, 0))
    doc.place(pair, pin, "pin1")
    top = doc.assembly("top")
    doc.place(top, pair, "magenta", (0, 0, 0), color=(1, 0, 1))
    doc.place(top, pair, "plain", (0, 25, 0))
    doc.place(top, ball, "red ball", (0, 50, 0), color=(1, 0, 0))
    return doc


def surfaces_case():
    doc = Doc()
    skin = doc.part("skin", open_shell(), None, "skins")
    shell = XCAFDoc_ShapeTool.GetShape_s(skin)
    doc.face(skin, shell, 1, (0, 1, 1), "edge faces")
    top = doc.assembly("panels")
    doc.place(top, skin, "a")
    doc.place(top, skin, "b", (0, 20, 0), 0.3, color=(0.5, 0.5, 0))
    return doc


CASES = {
    "flat": flat_case,
    "two_level": two_level_case,
    "occurrence_colors": occurrence_colors_case,
    "surface_assembly": surfaces_case,
}
PROTOCOLS = {"ap214": "AP214IS", "ap242": "AP242DIS"}


def info(binary, path):
    done = subprocess.run([binary, "info", str(path)], capture_output=True)
    out = json.loads(done.stdout.decode("utf-8"))
    assert out.get("ok"), out.get("error")
    bodies = []
    for body, details in zip(out["bodies"], out["details"]):
        entry = {key: body.get(key) for key in
                 ("type", "name", "color", "placement", "volume", "area", "valid")}
        entry.update(details)
        entry["declared"] = [[c["quantity"], c["declared"]] for c in body.get("validation", [])]
        bodies.append(entry)
    return sorted(bodies, key=lambda b: (b["name"], [round(v, 4) for v in b["placement"]]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    suffix = ".exe" if (ROOT / "target/release/occt-exchange.exe").exists() else ""
    parser.add_argument("--binary", default=str(ROOT / f"target/release/occt-exchange{suffix}"))
    parser.add_argument("--only", default="", help="run the cases whose name contains this")
    parser.add_argument("--fixtures", type=Path,
                        help="write the Rust test fixtures there and stop")
    args = parser.parse_args()
    if args.fixtures:
        global SMALL_NURBS
        SMALL_NURBS = True
        args.fixtures.mkdir(parents=True, exist_ok=True)
        for name in ("two_level", "occurrence_colors"):
            CASES[name]().write(args.fixtures / f"occt_{name}.step", PROTOCOLS["ap214"])
        return
    work = ROOT / "target" / "oracle_step_attributes"
    work.mkdir(parents=True, exist_ok=True)
    total, failures = 0, 0
    for name, build in CASES.items():
        for protocol, schema in PROTOCOLS.items():
            if args.only not in f"{name}_{protocol}":
                continue
            total += 1
            source = work / f"{name}_{protocol}_occt.step"
            ours = work / f"{name}_{protocol}_ours.step"
            again = work / f"{name}_{protocol}_again.step"
            try:
                build().write(source, schema)
                for output, start in ((ours, source), (again, ours)):
                    output.unlink(missing_ok=True)
                    done = subprocess.run([args.binary, "convert", str(start), str(output),
                                           "--protocol", protocol], capture_output=True)
                    result = json.loads(done.stdout.decode("utf-8"))
                    assert result.get("ok"), result.get("error")
                truth, _ = tree(source)
                problems = []
                for label, path in (("XCAF", ours), ("XCAF second cycle", again)):
                    found, valid = tree(path)
                    assert valid, f"OCCT finds {path.name} invalid"
                    problems += [f"{label} {d}" for d in differences(truth, found)]
                problems += [f"ours {d}" for d in
                             differences(info(args.binary, source), info(args.binary, ours))]
                assert not problems, "\n    ".join(problems[:12]) + f" ({len(problems)} in all)"
                print(f"{name:20} {protocol}  ok")
            except (AssertionError, RuntimeError) as problem:
                failures += 1
                print(f"{name:20} {protocol}  FAILED\n    {problem}")
    print(f"{total - failures}/{total} passed")
    raise SystemExit(1 if failures else 0)


if __name__ == "__main__":
    main()
