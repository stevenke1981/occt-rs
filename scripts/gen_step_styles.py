#!/usr/bin/env python3
"""Write SYNTHETIC STEP files that imitate the style differences of CATIA,
SolidWorks, NX, Creo and Inventor exports.

No file of those systems is available or used: everything here is written by
hand from the documented habits (entity order and numbering, optional fields
given as $ and *, seam conventions, nested mapped items, units, uncertainty,
non-ASCII names). A passing test says nothing certified about real exports.

    python scripts/gen_step_styles.py crates/occt-rs/tests/r12_data

The expected volume, area and names are asserted in r12_step_styles.rs, and
scripts/oracle_step_exchange.py reads the same files with Open CASCADE.
"""
from __future__ import annotations

import argparse
import math
import random
import re
from pathlib import Path


class Step:
    """Entities with symbolic references, numbered when the file is written."""

    def __init__(self) -> None:
        self.entities: list[str] = []
        self.cache: dict[tuple, str] = {}

    def add(self, text: str) -> str:
        self.entities.append(text)
        return f"@{len(self.entities) - 1}@"

    def once(self, key: tuple, text) -> str:
        if key not in self.cache:
            self.cache[key] = self.add(text())
        return self.cache[key]

    def write(self, path: Path, header: str, schema: str, order: str, step: int = 1) -> None:
        indices = list(range(len(self.entities)))
        if order == "roots-first":
            indices.reverse()
        elif order == "shuffled":
            random.Random(7).shuffle(indices)
        number = {old: (new + 1) * step for new, old in enumerate(indices)}
        lines = [
            f"#{number[i]}=" + re.sub(r"@(\d+)@", lambda m: f"#{number[int(m[1])]}", self.entities[i]) + ";"
            for i in indices
        ]
        text = (
            "ISO-10303-21;\nHEADER;\n"
            f"/* SYNTHETIC test file, not exported by any CAD system */\n{header}\n"
            f"FILE_SCHEMA(('{schema}'));\nENDSEC;\nDATA;\n" + "\n".join(lines) + "\nENDSEC;\nEND-ISO-10303-21;\n"
        )
        path.write_bytes(text.encode("utf-8"))


def real(value: float) -> str:
    text = f"{value:.15G}"
    if "E" in text:
        mantissa, exponent = text.split("E")
        return (mantissa if "." in mantissa else mantissa + ".") + "E" + exponent
    return text if "." in text else text + "."


class Model(Step):
    """Geometry helpers. Coordinates are millimetres divided by `unit`."""

    def __init__(self, unit: float = 1.0, names: str = "") -> None:
        super().__init__()
        self.unit = unit
        self.label = names

    def length(self, value: float) -> str:
        return real(value / self.unit)

    def point(self, p) -> str:
        xyz = ",".join(self.length(c) for c in p)
        return self.once(("p", xyz), lambda: f"CARTESIAN_POINT('{self.label}',({xyz}))")

    def direction(self, d) -> str:
        xyz = ",".join(real(c) for c in d)
        return self.once(("d", xyz), lambda: f"DIRECTION('{self.label}',({xyz}))")

    def axis(self, origin, z=(0, 0, 1), x=(1, 0, 0), omit: bool = False) -> str:
        """`omit` writes $ for directions that have their default value."""
        o = self.point(origin)
        zed = "$" if omit and tuple(z) == (0, 0, 1) else self.direction(z)
        ex = "$" if omit and tuple(x) == (1, 0, 0) else self.direction(x)
        return self.add(f"AXIS2_PLACEMENT_3D('{self.label}',{o},{zed},{ex})")

    def vertex(self, p) -> str:
        key = tuple(round(c, 9) for c in p)
        return self.once(("v", key), lambda: f"VERTEX_POINT('{self.label}',{self.point(p)})")

    def line(self, a, b):
        def build():
            d = [q - p for p, q in zip(a, b)]
            n = math.sqrt(sum(c * c for c in d))
            vector = self.add(f"VECTOR('{self.label}',{self.direction([c / n for c in d])},{self.length(n)})")
            curve = self.add(f"LINE('{self.label}',{self.point(a)},{vector})")
            return f"EDGE_CURVE('{self.label}',{self.vertex(a)},{self.vertex(b)},{curve},.T.)"

        return self.once(("line", tuple(a), tuple(b)), build)

    def arc(self, a, b, centre, radius, omit=False):
        """A counterclockwise arc about +z from `a` to `b`."""
        def build():
            circle = self.add(f"CIRCLE('{self.label}',{self.axis(centre, omit=omit)},{self.length(radius)})")
            return f"EDGE_CURVE('{self.label}',{self.vertex(a)},{self.vertex(b)},{circle},.T.)"

        return self.once(("arc", tuple(a), tuple(b), tuple(centre)), build)

    def loop(self, edges) -> str:
        """`edges` is a list of `(edge, forward)`."""
        refs = [
            self.add(f"ORIENTED_EDGE('{self.label}',*,*,{e},{'.T.' if f else '.F.'})") for e, f in edges
        ]
        return self.add(f"EDGE_LOOP('{self.label}',({','.join(refs)}))")

    def face(self, surface, loops, sense=True, outer_kind="FACE_OUTER_BOUND", flip_bounds=False) -> str:
        bounds = []
        for i, edges in enumerate(loops):
            kind = outer_kind if i == 0 else "FACE_BOUND"
            flag = ".T."
            if flip_bounds:
                edges = [(e, not f) for e, f in reversed(edges)]
                flag = ".F."
            bounds.append(self.add(f"{kind}('{self.label}',{self.loop(edges)},{flag})"))
        return self.add(
            f"ADVANCED_FACE('{self.label}',({','.join(bounds)}),{surface},{'.T.' if sense else '.F.'})"
        )

    def segment(self, a, b):
        """A straight edge and the direction `a` to `b` runs along it."""
        first, second = sorted([a, b])
        return self.line(first, second), a == first

    def polygon(self, points):
        return [self.segment(a, b) for a, b in zip(points, points[1:] + points[:1])]

    def drilled_block(self, split: bool, omit=False, outer_kind="FACE_OUTER_BOUND", inward=False) -> list[str]:
        """40 x 30 x 10 with a hole of radius 6 through (20, 15). `split` cuts
        the hole into two half cylinders instead of one face with a seam.
        `inward` gives some planes a normal into the body and sense .F."""
        def plane(origin, normal, x, loops, flip_bounds=False):
            n = [-c for c in normal] if inward else list(normal)
            surface = self.add(f"PLANE('{self.label}',{self.axis(origin, tuple(n), x, omit)})")
            return self.face(surface, loops, not inward, outer_kind, flip_bounds)

        a0, a1, b0, b1 = (26, 15, 0), (26, 15, 10), (14, 15, 0), (14, 15, 10)
        low, high = (20, 15, 0), (20, 15, 10)
        seam_a = self.line(a0, a1)
        cylinder = self.add(f"CYLINDRICAL_SURFACE('{self.label}',{self.axis(low, omit=omit)},{self.length(6)})")
        if split:
            seam_b = self.line(b0, b1)
            c1, c2 = self.arc(a0, b0, low, 6, omit), self.arc(b0, a0, low, 6, omit)
            d1, d2 = self.arc(a1, b1, high, 6, omit), self.arc(b1, a1, high, 6, omit)
            bottom_hole, top_hole = [(c1, True), (c2, True)], [(d2, False), (d1, False)]
            walls = [
                [(seam_a, True), (d1, True), (seam_b, False), (c1, False)],
                [(seam_b, True), (d2, True), (seam_a, False), (c2, False)],
            ]
        else:
            c, d = self.arc(a0, a0, low, 6, omit), self.arc(a1, a1, high, 6, omit)
            bottom_hole, top_hole = [(c, True)], [(d, False)]
            walls = [[(seam_a, True), (d, True), (seam_a, False), (c, False)]]
        faces = [
            plane((0, 0, 0), (0, 0, -1), (1, 0, 0),
                  [self.polygon([(0, 0, 0), (0, 30, 0), (40, 30, 0), (40, 0, 0)]), bottom_hole]),
            plane((0, 0, 10), (0, 0, 1), (1, 0, 0),
                  [self.polygon([(0, 0, 10), (40, 0, 10), (40, 30, 10), (0, 30, 10)]), top_hole]),
            plane((0, 0, 0), (0, -1, 0), (1, 0, 0),
                  [self.polygon([(0, 0, 0), (40, 0, 0), (40, 0, 10), (0, 0, 10)])]),
            plane((0, 30, 0), (0, 1, 0), (1, 0, 0),
                  [self.polygon([(40, 30, 0), (0, 30, 0), (0, 30, 10), (40, 30, 10)])], inward),
            plane((0, 0, 0), (-1, 0, 0), (0, 1, 0),
                  [self.polygon([(0, 30, 0), (0, 0, 0), (0, 0, 10), (0, 30, 10)])]),
            plane((40, 0, 0), (1, 0, 0), (0, 1, 0),
                  [self.polygon([(40, 0, 0), (40, 30, 0), (40, 30, 10), (40, 0, 10)])], inward),
        ]
        faces += [self.face(cylinder, [w], False, outer_kind) for w in walls]
        return faces

    def solid(self, faces, name="") -> str:
        shell = self.add(f"CLOSED_SHELL('{self.label}',({','.join(faces)}))")
        return self.add(f"MANIFOLD_SOLID_BREP('{name}',{shell})")

    def context(self, uncertainty: float, unit: str = "mm", angle: str = "radian") -> str:
        mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))")
        if unit == "mm":
            length = mm
        elif unit == "cm":
            length = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.))")
        else:
            measure = self.add(f"LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),{mm})")
            dims = self.add("DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)")
            length = self.add(f"(CONVERSION_BASED_UNIT('INCH',{measure})LENGTH_UNIT()NAMED_UNIT({dims}))")
        radian = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))")
        plane = radian
        if angle == "degree":
            measure = self.add(f"PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(1.745329251994E-2),{radian})")
            dims = self.add("DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.)")
            plane = self.add(f"(CONVERSION_BASED_UNIT('DEGREE',{measure})NAMED_UNIT({dims})PLANE_ANGLE_UNIT())")
        solid = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())")
        error = self.add(
            f"UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({real(uncertainty)}),{length},'distance_accuracy_value','')")
        parts = [
            "GEOMETRIC_REPRESENTATION_CONTEXT(3)",
            f"GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(({error}))",
            f"GLOBAL_UNIT_ASSIGNED_CONTEXT(({length},{plane},{solid}))",
            "REPRESENTATION_CONTEXT('','')",
        ]
        return self.add("(" + "".join(parts) + ")")

    def product(self, name: str, representation: str, source: bool = False) -> str:
        app = self.add("APPLICATION_CONTEXT('automotive design')")
        self.add(f"APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,{app})")
        context = self.add(f"PRODUCT_CONTEXT('',{app},'mechanical')")
        product = self.add(f"PRODUCT('{name}','{name}',$,({context}))")
        if source:
            formation = self.add(f"PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('',$,{product},.NOT_KNOWN.)")
        else:
            formation = self.add(f"PRODUCT_DEFINITION_FORMATION('',$,{product})")
        use = self.add(f"PRODUCT_DEFINITION_CONTEXT('part definition',{app},'design')")
        definition = self.add(f"PRODUCT_DEFINITION('design',$,{formation},{use})")
        shape = self.add(f"PRODUCT_DEFINITION_SHAPE('',$,{definition})")
        self.add(f"SHAPE_DEFINITION_REPRESENTATION({shape},{representation})")
        return definition

    def colour(self, item: str, rgb) -> str:
        colour = self.add(f"COLOUR_RGB('',{','.join(real(c) for c in rgb)})")
        fill = self.add(f"FILL_AREA_STYLE_COLOUR('',{colour})")
        style = self.add(f"FILL_AREA_STYLE('',({fill}))")
        area = self.add(f"SURFACE_STYLE_FILL_AREA({style})")
        side = self.add(f"SURFACE_SIDE_STYLE('',({area}))")
        usage = self.add(f"SURFACE_STYLE_USAGE(.BOTH.,{side})")
        assignment = self.add(f"PRESENTATION_STYLE_ASSIGNMENT(({usage}))")
        return self.add(f"STYLED_ITEM('color',({assignment}),{item})")


def header(description: str, name: str, system: str) -> str:
    return (f"FILE_DESCRIPTION(('SYNTHETIC imitation of {description}'),'2;1');\n"
            f"FILE_NAME('{name}','2026-01-01T00:00:00',(''),(''),'{system}','hand written','');")


def catia(out: Path) -> None:
    """Halved hole, FACE_BOUND only, some reversed planes, referrers first."""
    m = Model(names="NONE")
    solid = m.solid(m.drilled_block(True, outer_kind="FACE_BOUND", inward=True), "PartBody")
    context = m.context(0.005)
    rep = m.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('NONE',({m.axis((0, 0, 0))},{solid}),{context})")
    m.product("Part1", rep, source=True)
    m.write(out / "synthetic_catia_block.step", header("a CATIA V5 export", "Part1.stp", "CATIA V5"),
            "AUTOMOTIVE_DESIGN", "roots-first")


def solidworks(out: Path) -> None:
    """Inch units, one seamed hole face, a coloured solid, sparse numbering."""
    m = Model(unit=25.4)
    solid = m.solid(m.drilled_block(False), "Boss-Extrude1")
    context = m.context(1e-5, unit="inch")
    rep = m.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',({solid},{m.axis((0, 0, 0))}),{context})")
    m.product("Block", rep)
    styled = m.colour(solid, (0.8, 0.2, 0.2))
    m.add(f"MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({styled}),{context})")
    m.write(out / "synthetic_solidworks_block_inch.step",
            header("a SolidWorks export", "Block.STEP", "SwSTEP 2.0"), "AUTOMOTIVE_DESIGN", "shuffled", 10)


def nx(out: Path) -> None:
    """A frustum with its angle in degrees and default directions left out."""
    m = Model()
    low, high = m.arc((5, 0, 0), (5, 0, 0), (0, 0, 0), 5, True), m.arc((2, 0, 4), (2, 0, 4), (0, 0, 4), 2, True)
    seam = m.line((5, 0, 0), (2, 0, 4))
    bottom = m.add(f"PLANE('',{m.axis((0, 0, 0), (0, 0, -1), (1, 0, 0), True)})")
    top = m.add(f"PLANE('',{m.axis((0, 0, 4), omit=True)})")
    frame = m.axis((0, 0, 4), (0, 0, -1), (1, 0, 0), True)
    cone = m.add(f"CONICAL_SURFACE('',{frame},2.,{real(math.degrees(math.atan2(3, 4)))})")
    faces = [
        m.face(bottom, [[(low, False)]]),
        m.face(top, [[(high, True)]]),
        m.face(cone, [[(low, True), (seam, True), (high, False), (seam, False)]]),
    ]
    solid = m.solid(faces)
    context = m.context(1e-5, angle="degree")
    rep = m.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',({solid}),{context})")
    m.product("model1", rep)
    m.write(out / "synthetic_nx_cone_degrees.step",
            header("an NX export", "model1.stp", "SIEMENS PLM Software NX"),
            "AP214 AUTOMOTIVE_DESIGN", "dependencies-first", 1)


def creo(out: Path) -> None:
    """Two levels of mapped items: a pair of blocks used twice."""
    m = Model()
    solid = m.solid(m.drilled_block(False, outer_kind="FACE_BOUND"), "SOLID1")
    context = m.context(1e-3)
    origin = m.axis((0, 0, 0))
    part = m.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('BLOCK',({origin},{solid}),{context})")

    def pair(name, source, targets):
        mapping = m.add(f"REPRESENTATION_MAP({origin},{source})")
        items = [m.add(f"MAPPED_ITEM('',{mapping},{t})") for t in targets]
        return m.add(f"SHAPE_REPRESENTATION('{name}',({','.join([origin] + items)}),{context})")

    sub = pair("PAIR", part, [m.axis((0, 0, 0)), m.axis((0, 0, 30), (0, 0, 1), (0, 1, 0))])
    top = pair("MACHINE", sub, [m.axis((100, 0, 0)), m.axis((0, 200, 0), (0, 0, -1), (1, 0, 0))])
    m.product("MACHINE", top)
    m.write(out / "synthetic_creo_assembly_mapped.step",
            header("a Creo Parametric export", "MACHINE", "PRO/ENGINEER by PTC"),
            "AUTOMOTIVE_DESIGN", "shuffled")


def inventor(out: Path) -> None:
    """Centimetres, an escaped and a raw UTF-8 name, bounds written reversed."""
    m = Model(unit=10.0)
    faces = m.drilled_block(True)
    solid = m.solid(faces, "")
    context = m.context(0.001, unit="cm")
    rep = m.add(f"ADVANCED_BREP_SHAPE_REPRESENTATION('',({m.axis((0, 0, 0))},{solid}),{context})")
    m.product("Geh\\X2\\00E4\\X0\\use \u5e95\u5ea7", rep)
    m.write(out / "synthetic_inventor_block_cm.step",
            header("an Autodesk Inventor export", "Gehaeuse.stp", "Autodesk Inventor"),
            "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }", "shuffled", 3)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    out = parser.parse_args().directory
    out.mkdir(parents=True, exist_ok=True)
    for build in (catia, solidworks, nx, creo, inventor):
        build(out)


if __name__ == "__main__":
    main()
